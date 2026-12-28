"""Refine the same .ins with shelxl and with takanawa and compare (spec §2, §10).

Both get the same DISP (spec §6.3): if the .ins has none, shelxl is run once
with ACTA for one cycle to learn the f', f'' it would use, and DISP lines
with those values are added for both programs.

Criteria (spec §2), with the rounding of the printed values allowed for:
- R1: equal to the digits shelxl prints
- wR2, GooF, Restrained GooF: within the digits shelxl prints, widened by
  shelxl's printing noise, NOISE_ULPS ulp(A) in sum w(Fo^2 - Fc^2)^2 (D-52,
  printed_band below)
- numbers of reflections, parameters and restraints: equal, except that the
  Fo > 4 sigma count may be higher by the reflections exactly at 2 sigma
  (TIE_TOLERANCE, D-53)
- refined coordinates, sof, U and free variables: |difference| < 0.05 su
  (su from shelxl's .lst) + half a unit in the last digit of the .res
- su: |difference| <= 1% of shelxl's su + half a unit in its last digit; the
  .lst prints su to 5 decimals, so for su below 0.0005 the 1% cannot be
  resolved: such a row is not counted as agreeing (ok None) unless the
  difference exceeds even the rounding, which is a failure
- riding atoms (no su for x, y, z): positions within 0.001 A
Anything that keeps a comparison from being made (a program stopping, atom
counts or names that do not match) is a failure, not a silent pass.
"""

from __future__ import annotations

import math
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

from cctbx import adptbx, uctbx
from cctbx.array_family import flex

from .. import fourier_data, job, reflections
from .. import stats as stats_module
from ..shelx import build, insfile
from . import shelxl

U_NAMES = ("U11", "U22", "U33", "U23", "U13", "U12")
# smtbx order of u_star in the parameter map
_USTAR_TO_CIF = (("U11", 0, 0), ("U22", 1, 1), ("U33", 2, 2),
                 ("U12", 0, 1), ("U13", 0, 2), ("U23", 1, 2))


@dataclass
class Row:
    item: str
    shelxl: object
    takanawa: object
    tolerance: str
    ok: bool | None             # None: not compared
    summary: bool = False       # always shown by format_comparison


@dataclass
class Comparison:
    name: str
    rows: list[Row] = field(default_factory=list)
    shelxl_errors: list[str] = field(default_factory=list)   # ' ** ... ** ' lines
    notes: list[str] = field(default_factory=list)

    @property
    def failures(self):
        return [r for r in self.rows if r.ok is False]



def _round_equal(a, b, digits):
    return a is not None and b is not None and round(a, digits) == round(b, digits)


# D-52 (spec §2, §8.4; decisions D48; findings/i1-final-noise.md): shelxl's final sums carry a
# single-precision spread that the printed digits do not show, 18 to 39 ulp rms in the COD set
# (69 and 45 ulp at most outside the printed digits).  wR2, GooF and Restrained GooF are judged in
# sum w(Fo^2 - Fc^2)^2 with the printed digits widened by NOISE_ULPS ulp(A) at both ends, A = sum w
# Fo^4.  100 is the owner's choice from those measurements; the slack is largest for a small wR2
# (wR2 0.02: GooF by about 0.01).
NOISE_ULPS = 100

# D-53 (spec §2, §8.4; decisions D49; findings/fo4sig-count.md): a reflection with
# |Fo^2 - 2 sigma(Fo^2)| <= TIE_TOLERANCE |Fo^2| is a tie at 2 sigma.  shelxl may count such a
# reflection as Fo > 4 sigma; takanawa does not (spec §8.4), so the comparison allows for them.
TIE_TOLERANCE = 1e-6


def ulp_single(a):
    """ulp(A) = 2^(floor(log2 A) - 23), the single-precision unit at A (D-52).

    math.frexp gives A = m 2^e with 0.5 <= m < 1, so floor(log2 A) = e - 1.
    """
    return math.ldexp(1.0, math.frexp(a)[1] - 24)


def _half_unit(digits):
    """Half a unit in the last printed digit: the rounding of a value with `digits` decimals."""
    return 0.5 * 10 ** -digits


def _band(printed, digits, factor):
    """[lo, hi] of factor * x^2 for x in [printed - d, printed + d], d half a unit, not widened."""
    d = _half_unit(digits)
    return max(printed - d, 0.0) ** 2 * factor, (printed + d) ** 2 * factor


def noise_margin(a):
    """NOISE_ULPS ulp(a): the printing noise at both ends, in sum w(Fo^2 - Fc^2)^2 (D-52).  It is 0
    where A cannot be estimated (a is not finite or not positive; see _units)."""
    if not (math.isfinite(a) and a > 0):
        return 0.0
    return NOISE_ULPS * ulp_single(a)


def _units(factor, a):
    """(factor, margin) to judge a printed statistic with (D-52).

    A factor that is not finite or not positive gives no band in sum w(Fo^2 - Fc^2)^2.  That is
    the wR2 where A cannot be estimated (sum_w_fo4 and sum_w_fo4_estimate give inf): the statistic
    is then judged in its own units, with the printed rounding alone (factor 1, margin 0).  A wR2
    test does not depend on the factor when the margin is 0, so this is the criterion without the
    printing noise, which is never looser than the criterion with it.  Otherwise the margin is
    noise_margin(a).
    """
    if not (math.isfinite(factor) and factor > 0):
        return 1.0, 0.0
    return factor, noise_margin(a)


def _judged_band(printed, digits, factor, a):
    """(lo, hi, factor): the sums of squares that a printed statistic allows, with the printing
    noise (D-52), and the factor they are in (see _units)."""
    factor, margin = _units(factor, a)
    lo, hi = _band(printed, digits, factor)
    return lo - margin, hi + margin, factor


def printed_band(printed, digits, factor, a):
    """The sums of squares that a printed statistic allows, with shelxl's printing noise (D-52).

    A statistic x is x^2 * factor in sum w(Fo^2 - Fc^2)^2: factor is n - p for GooF, n - p + the
    restraints, divided by 1 + R/n, for Restrained GooF, and A for wR2 (so the band is in the units of A).  The printed
    value stands for [x - d, x + d], so the band is [max(x - d, 0)^2 factor, (x + d)^2 factor] (not
    symmetric in x), widened by NOISE_ULPS ulp(a) at both ends.  Where A cannot be estimated, the
    band is the printed rounding alone, in the units of 1 (see _units).
    """
    lo, hi, _ = _judged_band(printed, digits, factor, a)
    return lo, hi


def within_printed_noise(printed, ours, digits, factor, a):
    """Is takanawa's value `ours` within the printed digits, widened by the printing noise?"""
    lo, hi, f = _judged_band(printed, digits, factor, a)
    return lo <= ours ** 2 * f <= hi


def printed_range(printed, digits, factor, a):
    """(low, high): the values of takanawa's statistic that pass (the report shows them)."""
    lo, hi, f = _judged_band(printed, digits, factor, a)
    return math.sqrt(max(lo, 0.0) / f), math.sqrt(hi / f)


def printed_pair_agrees(shelxl_printed, takanawa_printed, digits, factor, a):
    """Both values are printed (the listing has no more): each stands for its rounding band, and
    they agree when the bands overlap, shelxl's widened by the printing noise (D-52).  Where A
    cannot be estimated, see _units."""
    factor, margin = _units(factor, a)
    s_lo, s_hi = _band(shelxl_printed, digits, factor)
    t_lo, t_hi = _band(takanawa_printed, digits, factor)
    return t_lo <= s_hi + margin and s_lo - margin <= t_hi


def sum_w_fo4(goof, wr2, n_terms):
    """A = sum w Fo^4 = goof^2 (n - p) / wr2^2 (D-52), from one program's GooF and wR2.  inf where
    wr2 is 0: A is not estimated then (see _units)."""
    if wr2 == 0:
        return math.inf
    return goof ** 2 * n_terms / wr2 ** 2


def sum_w_fo4_estimate(goof, wr2, n_terms):
    """A = sum w Fo^4 from the printed GooF (3 decimals) and wR2 (4 decimals) of a statistics block:
    the value at the printed values, and the largest one the printed digits allow.  The listing
    takes the ulp of the second: a power of 2 may lie inside the estimate's error (D-52).  Where
    the printed wR2 is 0.0000, wR2 may be below 0.00005 and the largest A is unbounded: the second
    is inf, and so is the first when wR2 is 0 (see _units)."""
    a_mid = sum_w_fo4(goof, wr2, n_terms)
    low = wr2 - _half_unit(4)
    a_top = sum_w_fo4(goof + _half_unit(3), low, n_terms) if low > 0 else math.inf
    return a_mid, a_top


def ties_left_out(fo_sq, sigmas):
    """Indices of the reflections at 2 sigma(Fo^2) within TIE_TOLERANCE that takanawa does not
    count as Fo > 4 sigma (gt_mask is the test of stats.compute).  shelxl may count these (D-53,
    D-63).  This one definition gives T of the count row and the choices of R1 (D-63)."""
    fo2 = fo_sq
    gt = stats_module.gt_mask(fo2, sigmas)
    tie = flex.abs(fo2 - 2 * sigmas) <= TIE_TOLERANCE * flex.abs(fo2)
    return [i for i in range(fo2.size()) if tie[i] and not gt[i]]


def two_sigma_ties(fo_sq, sigmas):
    """T (D-53): the ties at 2 sigma that takanawa does not count (ties_left_out)."""
    return len(ties_left_out(fo_sq, sigmas))


def fo4sig_agrees(shelxl_count, takanawa_count, ties):
    """shelxl's count of Fo > 4 sigma may exceed takanawa's by up to the ties at 2 sigma (D-53);
    with no ties the two must be equal."""
    return takanawa_count <= shelxl_count <= takanawa_count + ties


# D-63 (decisions D60, spec §2): shelxl's R1(Fo>4sig) may include k of the T ties at 2 sigma that
# takanawa leaves out (k = n_shelxl - n_takanawa).  The k are chosen in every way; more than this
# many ways is refused rather than passed (a row that cannot be judged is a failure).
R1_TIE_CHOICES = 10000


def fo4sig_r1_agrees(printed, shelxl_count, takanawa_count, takanawa_r1,
                     fo_sq, sigmas, fc_sq, r1_scale):
    """(ok, basis) for shelxl's printed R1(Fo>4sig) (4 digits) against takanawa's (D-63).

    The R1 is recomputed from the Fo^2, sigma and Fc^2 given and r1_scale (the scale R1 was taken
    with: Fc^2 * r1_scale, as Statistics.r1_scale records).  If it does not agree with takanawa_r1
    to 1e-9 relative, the row fails: the arrays and the scale are not the ones takanawa used.
    k = 0 compares takanawa_r1 as before.  For 0 < k <= T, with T the ties left out (ties_left_out),
    ok if some choice of k of them gives the printed value.  k outside 0..T, a missing count or
    printed value, or more than R1_TIE_CHOICES choices, is not ok.  basis is the tolerance text.
    """
    from itertools import combinations
    if printed is None or shelxl_count is None or takanawa_r1 is None or r1_scale is None:
        return False, "4 digits"
    # stats.compute's Fo and Fc, after the scale (the same values as R1 itself)
    fo2 = fo_sq
    fo = flex.sqrt(fo2.deep_copy().set_selected(fo2 < 0, 0))
    fc_sq = fc_sq * r1_scale
    fc = flex.sqrt(fc_sq.deep_copy().set_selected(fc_sq < 0, 0))        # |Fc| of a negative Fc^2 is 0
    diff = flex.abs(fo - fc)
    gt = stats_module.gt_mask(fo2, sigmas)
    num0 = flex.sum(diff.select(gt))
    den0 = flex.sum(fo.select(gt))
    recomputed = num0 / den0 if den0 > 0 else math.nan
    if not abs(recomputed - takanawa_r1) <= 1e-9 * abs(takanawa_r1):
        return False, "4 digits; recomputed R1 does not match takanawa's"
    k = shelxl_count - takanawa_count
    cands = ties_left_out(fo2, sigmas)
    if k == 0:
        return _round_equal(printed, takanawa_r1, 4), "4 digits"
    if k < 0 or k > len(cands):
        return False, "4 digits (k = %d outside 0..%d ties at 2 sigma)" % (k, len(cands))
    if math.comb(len(cands), k) > R1_TIE_CHOICES:
        return False, "4 digits (k = %d of %d ties: more than %d choices)" % (
            k, len(cands), R1_TIE_CHOICES)
    basis = "4 digits (+%d of %d ties at 2 sigma)" % (k, len(cands))
    for choice in combinations(cands, k):
        num = num0 + sum(diff[i] for i in choice)
        den = den0 + sum(fo[i] for i in choice)
        if den > 0 and round(num / den, 4) == printed:
            return True, basis
    return False, basis


def takanawa_ties(ins_text, hkl_text):
    """T (D-53) for the reflections that takanawa merges from these .ins and .hkl texts, read the
    way job.refine_files reads them."""
    parsed = insfile.read(ins_text)
    model = build.build(ins_text)
    if parsed.hklf_format == 5:
        # HKLF 5: the measurements that hklf5.prepare keeps (the ties are among them)
        from .. import hklf5
        after = {id(record) for record in parsed.after_hklf}
        basf = [w for record in parsed.by_keyword("BASF") if id(record) not in after for w in record.words]
        has_basf = any(id(record) not in after for record in parsed.by_keyword("BASF"))
        data, _ = hklf5.prepare(hklf5.read(hkl_text, len(basf) if has_basf else None),
                                model.xray_structure.crystal_symmetry(), model.wavelength,
                                reflections.options_for(model))
        return two_sigma_ties(data.fo_sq.data(), data.fo_sq.sigmas())
    raw = reflections.read_hklf4(hkl_text, build.crystal_symmetry(parsed))
    fo_sq, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return two_sigma_ties(fo_sq.data(), fo_sq.sigmas())


def takanawa_su(refinement):
    """{scatterer index: {'x','y','z','occ','U' or 'U11'..: su}} from the
    covariance matrix of a fresh build of the normal equations.

    Note (SWAT, review O3 of step 27b): `_setup()` makes a fresh `r.ls` that has not been built
    up; with SWAT `build_covariance()` builds the matrix on an object of its own
    (`covariance_ls()`, the form of the cycles without the spacing limit) and leaves `r.ls` as
    `_setup()` made it.  The matrix is therefore read from `covariance_ls()`, never from `r.ls`;
    `r.ls` here is a least-squares object without the normal matrix."""
    r = refinement
    r._setup()
    if r.block_sites():         # BLOC: the su are those of the cycles (full_covariance has SHELXL's scale)
        diag = r.full_covariance().matrix_packed_u_diagonal()
        names = r.reparametrisation.component_annotations
    else:
        r.build_covariance()
        cov = r.covariance_ls().covariance_matrix_and_annotations()
        scale = r.su_scale()
        diag = cov.diagonal() * scale ** 2
        names = cov.annotations
    xs = r.model.xray_structure
    rp = xs.unit_cell().reciprocal_parameters()[:3]
    pm = xs.parameter_map()
    out = {}
    for i, sc in enumerate(xs.scatterers()):
        e = pm[i]
        su = {}
        if e.site >= 0:
            assert names[e.site] == sc.label + ".x", (names[e.site], sc.label)
            for k, c in enumerate("xyz"):
                su[c] = math.sqrt(max(diag[e.site + k], 0.0))
        if e.u_iso >= 0:
            su["U"] = math.sqrt(max(diag[e.u_iso], 0.0))
        if e.u_aniso >= 0:
            for k, (cif, a, b) in enumerate(_USTAR_TO_CIF):
                su[cif] = math.sqrt(max(diag[e.u_aniso + k], 0.0)) / (rp[a] * rp[b])
        if e.occupancy >= 0:
            su["occ"] = math.sqrt(max(diag[e.occupancy], 0.0))
        out[i] = su
    return out


def _free_variable_su(model, su):
    out = {}
    for n, link in model.free_variable_links.items():
        s = su.get(link.scatterer, {}).get("occ")
        if s is not None:
            out[n] = s / abs(link.a)
    return out


def learn_disp(ins_text, hkl_text, directory, name, mem=None, fab_text=None):
    """f', f'' shelxl uses for this .ins, from an ACTA run of one cycle
    (shelxl refuses ACTA with L.S. 0)."""
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    for suffix in (".cif", ".res", ".lst", ".fcf"):
        (d / (name + suffix)).unlink(missing_ok=True)
    text = shelxl.edited(ins_text, drop={"ACTA", "L.S.", "CGLS"}, add=["ACTA", "L.S. 1"])
    (d / (name + ".ins")).write_text(text, encoding="latin-1")
    (d / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
    if fab_text is not None:
        (d / (name + ".fab")).write_text(fab_text, encoding="latin-1")
    shelxl.run(d, name, flags=("-t1",), mem=mem)
    cif = d / (name + ".cif")
    if not cif.exists() or cif.stat().st_size == 0:
        raise RuntimeError("shelxl wrote no CIF in %s" % d)
    return shelxl.dispersion_from_cif(cif.read_text(encoding="latin-1"))


def compare(ins_text, hkl_text, workdir, name="cmp", mem=None, experimental_twin=False, fab_text=None, shelxl_may_stop=False):
    """Run both programs in workdir/shelxl and workdir/takanawa and compare.  `fab_text`: the name.fab of an ABIN input.

    If shelxl does not go through (it stops with an error, it crashes), the run raises ShelxlStopped: a test that looks at some rows
    only would otherwise compare nothing and pass (a misplaced DISP line stopped shelxl so for a whole test of twins).  `shelxl_may_stop`:
    the comparison has a row `shelxl finished` that fails instead, for a test of a run where shelxl is to stop."""
    workdir = Path(workdir)
    result = Comparison(name)
    ins = insfile.read(ins_text)
    have = {k.upper() for k in ins.disp} | {e.label.upper() for e in ins.sfac_long.values()}
    if any(el.upper() not in have for el in ins.sfac):
        disp = learn_disp(ins_text, hkl_text, workdir / "disp", name, mem=mem, fab_text=fab_text)
        ins_text = shelxl.with_disp(ins_text, disp)
        result.notes.append("DISP added from shelxl's CIF: " + ", ".join(
            "%s %.4f %.4f" % (k, *v) for k, v in sorted(disp.items())
            if k.upper() not in have))

    dirs = {}
    for program in ("shelxl", "takanawa"):
        d = workdir / program
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf", ".cif"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins_text, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
        (d / (name + ".fab")).unlink(missing_ok=True)
        if fab_text is not None:
            (d / (name + ".fab")).write_text(fab_text, encoding="latin-1")
        dirs[program] = d

    # one thread: with several, shelxl's sums (and so the last printed digit
    # of wR2) vary from run to run (docs/findings/command-line.md)
    process = shelxl.run(dirs["shelxl"], name, flags=("-t1",), mem=mem)
    lst_path = dirs["shelxl"] / (name + ".lst")
    lst_text = lst_path.read_text(encoding="latin-1") if lst_path.exists() else ""
    if not shelxl_may_stop:
        shelxl.require_finished(lst_text, "shelxl on %s" % name, process)
    lst = shelxl.read_listing(lst_text)
    # ' ** ... ** ' lines; shelxl finished if it wrote the final statistics
    # (when it stops, the .res may be empty or, after some errors, written)
    result.shelxl_errors = list(lst.errors)
    res_path = dirs["shelxl"] / (name + ".res")
    res_s = res_path.read_text(encoding="latin-1") if res_path.exists() else ""
    if not res_s or lst.wr2 is None:
        if not shelxl_may_stop:
            raise shelxl.ShelxlStopped("shelxl on %s wrote no .res or no final statistics that can be read" % name)
        result.rows.append(Row("shelxl finished", False, None, "-", False, summary=True))
        return result
    try:
        tk = job.refine_files(dirs["takanawa"] / (name + ".ins"),
                              strict=not experimental_twin, experimental_twin=experimental_twin)
    except Exception as e:      # noqa: BLE001 - reported as a failed comparison
        result.notes.append("takanawa: %s: %s" % (type(e).__name__, e))
        result.rows.append(Row("takanawa finished", True, False, "-", False, summary=True))
        return result
    res_t = (dirs["takanawa"] / (name + ".res")).read_text(encoding="latin-1")
    _statistics(result, lst, tk)
    # each atom's own line of both .res files, values and codes (shared.apply would copy the first
    # atom's to the rest of an EADP or EXYZ group, so a second atom's line would not be compared)
    _parameters(result, lst, insfile.read(res_s, apply_shared=False),
                insfile.read(res_t, apply_shared=False), tk)
    return result


def _noise_row(item, printed, value, digits, factor, a):
    """A row of a statistic judged with the printing noise (D-52).  Its tolerance is the range of
    takanawa's values that pass."""
    shown = None if value is None else round(value, digits)
    if printed is None or value is None:
        return Row(item, printed, shown, "-", False, summary=True)
    if not factor > 0:              # n - p <= 0: there is no range to give; compare as printed
        return Row(item, printed, shown, "%d digits" % digits,
                   _round_equal(printed, value, digits), summary=True)
    low, high = printed_range(printed, digits, factor, a)
    return Row(item, printed, shown, "%.5f..%.5f" % (low, high),
               within_printed_noise(printed, value, digits, factor, a), summary=True)


def _restrained_factor(n, p, r, restraint_r):
    """Convert restrained GooF squared back to the data residual Q."""
    return (n - p + r) / (1 + restraint_r / n) if n else 0


def _statistics(result, lst, tk):
    s = tk.final
    rows = result.rows
    restrained = tk.refinement.restrained_goof(s)
    n_terms = s.n_all - s.n_parameters          # the denominator of GooF (n - p, D-52)
    a = sum_w_fo4(s.goof, s.wr2, n_terms)       # A = sum w Fo^4, from takanawa's own values (decisions D48)
    observed = tk.refinement.ls.observations.fo_sq
    # R1(Fo>4sig): the Fo and Fc that R1 was taken with (decisions D-63): Fc^2 on the scale
    # s.r1_scale (the least squares scale, or k_res at L.S. 0 with an osf of the input).
    r1_fo, r1_sigma, r1_fc = (observed.data(), observed.sigmas(),
                                tk.refinement.ls.fc_sq.data())
    extinction = tk.refinement.extinction
    if extinction is not None:
        import numpy as np
        r = tk.refinement
        if r.twin_components or r.hklf5 is not None:
            # (the mixed intensity of a twin or of the group of an HKLF 5 measurement, before the correction)
            raw = np.asarray(r.ls.fc_sq.data(), dtype=float) / r.ls.extinction_multipliers
        else:
            full, _ = fourier_data.structure_factors(observed.indices(), observed.crystal_symmetry(),
                                                      r.model.xray_structure, held=r._held)
            raw = np.abs(full) ** 2
        # (the multiplier is made from the index of the label with HKLF 5 data: Refinement.extinction_indices)
        multipliers = flex.double([extinction.compute(h, float(value), False)[0]
                                   for h, value in zip(r.extinction_indices(), raw)])
        r1_fo, r1_sigma, r1_fc = r1_fo / multipliers, r1_sigma / multipliers, flex.double(raw)
    r1_ok, r1_basis = fo4sig_r1_agrees(
        lst.r1_gt, lst.n_gt, s.n_gt, s.r1_gt,
        r1_fo, r1_sigma, r1_fc, s.r1_scale)
    rows.append(Row("R1(Fo>4sig)", lst.r1_gt,
                    None if s.r1_gt is None else round(s.r1_gt, 4),
                    r1_basis, r1_ok, summary=True))
    value = s.r1_all
    rows.append(Row("R1(all)", lst.r1_all, None if value is None else round(value, 4),
                    "4 digits", _round_equal(lst.r1_all, value, 4), summary=True))
    for item, printed, value, digits, factor in (
            ("wR2", lst.wr2, s.wr2, 4, a),
            ("GooF", lst.goof, s.goof, 3, n_terms),
            ("Restrained GooF", lst.restrained_goof, restrained, 3,
             _restrained_factor(s.n_all, s.n_parameters, tk.refinement.n_restraints,
                                getattr(tk.refinement.ls, "restraint_R", 0)))):
        rows.append(_noise_row(item, printed, value, digits, factor, a))
    observed = tk.refinement.ls.observations.fo_sq
    ties = two_sigma_ties(observed.data(), observed.sigmas())
    rows.append(Row("reflections", lst.n_all, s.n_all, "equal",
                    lst.n_all == s.n_all, summary=True))
    if getattr(lst, "r1_merged", None) is not None and getattr(tk.refinement, "twin_law_rows", None) is not None:
        # a general twin: R1 over the Friedel classes of the Fourier data (`R1 = ... after merging for Fourier`) and their number, where a
        # measurement is written under the index of another component the classes are those of the written indices (docs/findings/twin.md, 0.4.0)
        try:
            merged, n_merged = tk.refinement.r1_after_friedel_merging()
        except Exception:      # noqa: BLE001 - a run with no Fourier data is judged by the rows that it has
            merged = n_merged = None
        rows.append(Row("R1 after merging", lst.r1_merged, None if merged is None else round(merged, 4), "4 digits",
                        merged is not None and _round_equal(lst.r1_merged, merged, 4), summary=True))
        rows.append(Row("reflections after merging", lst.n_merged, n_merged, "equal", lst.n_merged == n_merged, summary=True))
    rows.append(Row("reflections Fo>4sig", lst.n_gt, s.n_gt,
                    "equal" if not ties else "+0..%d (ties at 2 sigma)" % ties,
                    lst.n_gt is not None and fo4sig_agrees(lst.n_gt, s.n_gt, ties),
                    summary=True))
    for item, printed, value in (("parameters", lst.n_parameters, s.n_parameters),
                                 ("restraints", lst.n_restraints, tk.refinement.n_restraints)):
        rows.append(Row(item, printed, value, "equal", printed == value, summary=True))
    last = tk.cycles[-1].max_shift_over_su if tk.cycles else None
    rows.append(Row("max shift/su, last cycle", lst.max_shift_over_su,
                    None if last is None else round(last, 3), "-", None, summary=True))


UNREFINED_FVAR_SU = 9.99999        # the su shelxl prints for an FVAR that is not refined


def _free_variable_rows(rows, printed, shelxl_fvar, takanawa_fvar, used, takanawa_su,
                        written_fvar=None):
    """FVAR rows. `used` is the set of FVARs that a parameter carries (a refined occupancy or a
    restraint target): each must be on both sides with a value and a su from each program, and
    a missing one is a failure, not a row left out.  An FVAR outside `used` that shelxl prints
    with the su 9.99999 (docs/findings/unused-fvar.md) is compared by its value to the printed
    half unit, and takanawa must have no su for it (none, or zero).  Any other FVAR is compared
    as before."""
    if written_fvar is None:
        written_fvar = takanawa_fvar
    for n in sorted(set(range(2, len(shelxl_fvar) + 1)) | used):
        s_value, s_su = printed.get("FVAR %d" % n, (None, None))
        s_fv = shelxl_fvar[n - 1] if n - 1 < len(shelxl_fvar) else None
        t_value = takanawa_fvar[n - 1] if n - 1 < len(takanawa_fvar) else None
        t_su = takanawa_su.get(n)
        if n not in used and s_su is not None and abs(s_su - UNREFINED_FVAR_SU) < 1e-9:
            half = 0.5 * 10 ** -5
            w_value = written_fvar[n - 1] if n - 1 < len(written_fvar) else None
            # as for a used one, a value missing on either side fails; the .res value too
            value_ok = (s_fv is not None and t_value is not None and w_value is not None
                        and abs(s_fv - t_value) <= half + 1e-12
                        and abs(s_fv - w_value) <= half + 1e-12)
            rows.append(Row("FVAR %d" % n, s_fv, t_value, "%.2g" % half, value_ok))
            rows.append(Row("FVAR %d su" % n, UNREFINED_FVAR_SU, t_su, "takanawa has no su",
                            t_su is None or t_su == 0.0))
            continue
        if n in used:
            absent = [what for what, v in (
                ("shelxl listing", s_value), ("shelxl .res", s_fv),
                ("takanawa .res", written_fvar[n - 1] if n - 1 < len(written_fvar) else None),
                ("takanawa value", t_value), ("shelxl su", s_su),
                ("takanawa su", t_su)) if v is None]
            if absent:
                rows.append(Row("FVAR %d (used, missing: %s)" % (n, ", ".join(absent)),
                                s_fv, t_value, "present on both sides", False))
                continue
        elif s_value is None:
            continue
        _compare_value(rows, "FVAR %d" % n, s_fv, t_value, s_su, t_su, 5)


def _parameters(result, lst, ins_s, ins_t, tk):
    ls0 = lst.max_shift_over_su is None and not lst.parameters
    # (an HKLF 5 run at L.S. 0 compares no su: the normal equations of its rows are not made for it)
    su_t = {} if ls0 and getattr(tk.refinement, "hklf5", None) is not None else takanawa_su(tk.refinement)
    rows = result.rows
    cell = uctbx.unit_cell(ins_s.cell)
    structure = tk.refinement.stored_structure()
    scatterers = structure.scatterers()
    twin_components = getattr(tk.refinement, "basf_fractions", ())
    if twin_components and twin_components[0].grad and not ls0:
        s_basf = [w for record in ins_s.by_keyword("BASF") for w in record.words]
        t_basf = [w for record in ins_t.by_keyword("BASF") for w in record.words]
        cycles = tk.refinement.cycles
        basf_rows = cycles[-1].basf_rows if cycles else ()
        for i, component in enumerate(twin_components):
            name = "BASF" if len(twin_components) == 1 else "BASF %d" % (i + 1)
            entry = lst.parameters.get("BASF %d" % (i + 1))
            if i >= len(s_basf) or i >= len(t_basf) or entry is None or i >= len(basf_rows):
                rows.append(Row(name, i < len(s_basf) and entry is not None, i < len(t_basf),
                                "listing, .res and final cycle row required", False))
            else:
                _compare_value(rows, name, float(s_basf[i]), component.value,
                               entry[1], basf_rows[i][2], 5)
    if tk.refinement.extinction is not None:
        s_ext = ins_s.by_keyword("EXTI")
        t_ext = ins_t.by_keyword("EXTI")
        if not s_ext or not t_ext:
            rows.append(Row("EXTI", bool(s_ext), bool(t_ext), "present on both sides", False))
        else:
            s_value, t_value = float(s_ext[-1].words[0]), float(t_ext[-1].words[0])
            if ls0:
                rows.append(Row("EXTI", s_value, t_value, "6 digits",
                                abs(s_value - t_value) <= 0.5e-6 + 1e-12))
            else:
                entry = lst.parameters.get("EXTI")
                if entry is None:
                    rows.append(Row("EXTI", None, t_value, "listing parameter required", False))
                else:
                    r = tk.refinement
                    last_row = tk.cycles[-1].extinction_row if r.block_sites() else None
                    if last_row is not None:    # (BLOC: the su of the last cycle; no matrix is built again)
                        uncertainty = last_row[2]
                    else:
                        variance = r.ls.covariance_matrix().matrix_packed_u_diagonal()[r.extinction.grad_index]
                        uncertainty = math.sqrt(max(variance, 0)) * r.su_scale()
                    _compare_value(rows, "EXTI", s_value, r.extinction.value,
                                   entry[1], uncertainty, 6)
    if getattr(tk.refinement, "swat", None) is not None:
        s_swat = ins_s.by_keyword("SWAT")
        t_swat = ins_t.by_keyword("SWAT")
        if not s_swat or not t_swat or len(s_swat[-1].words) != 2 or len(t_swat[-1].words) != 2:
            rows.append(Row("SWAT", bool(s_swat), bool(t_swat), "present on both sides", False))
        else:
            r = tk.refinement
            last = tk.cycles[-1].swat_rows if tk.cycles else None
            # (at L.S. 0 the values are compared to the printed digits, with no su: an HKLF 5 run has no matrix then)
            variances = None if ls0 or last else r.covariance_ls().covariance_matrix().matrix_packed_u_diagonal()
            for k, (name, decimals) in enumerate((("g", 6), ("U", 4))):
                s_value, t_value = float(s_swat[-1].words[k]), float(t_swat[-1].words[k])
                if ls0:
                    rows.append(Row("SWAT " + name, s_value, t_value, "%d digits" % decimals,
                                    abs(s_value - t_value) <= 0.5 * 10 ** -decimals + 1e-12))
                    continue
                entry = lst.parameters.get("SWAT %d" % (k + 1))
                if entry is None:
                    rows.append(Row("SWAT " + name, None, t_value, "listing parameter required",
                                    False))
                    continue
                # the su of the listing's last cycle (from the matrix the cycle solved, with its
                # damping), as the parameter table of shelxl's listing has it; the matrix built
                # again here has none, which g and U (correlated 0.8) feel more than the atoms
                uncertainty = (last[k][2] if last else
                               math.sqrt(max(variances[r.swat.grad_indices[k]], 0)) * r.su_scale())
                _compare_value(rows, "SWAT " + name, s_value, r.swat.values[k],
                               entry[1], uncertainty, decimals)
    counts = (len(lst.atoms), len(ins_s.atoms), len(ins_t.atoms))
    if len(set(counts)) > 1:
        rows.append(Row("atoms (.lst, shelxl .res / takanawa .res)", counts[:2], counts[2],
                        "equal", False, summary=True))
        return
    for k, (entry, a_s, a_t) in enumerate(zip(lst.atoms, ins_s.atoms, ins_t.atoms)):
        # the .lst writes NAME_resi, with ^a, ^b, ... for PART 1, 2, ...
        names = (entry.name.split("^")[0].upper(), a_s.label.upper(), a_t.label.upper())
        if len(set(names)) > 1:
            rows.append(Row("atom %d name" % (k + 1), names[:2], names[2], "equal", False,
                            summary=True))
            return
        label = a_s.label
        sc = scatterers[k]
        weight = sc.weight_without_occupancy()
        coded = [("x", a_s.site[0], sc.site[0], 0, 6), ("y", a_s.site[1], sc.site[1], 1, 6),
                 ("z", a_s.site[2], sc.site[2], 2, 6),
                 ("occ", a_s.sof, sc.occupancy * weight, 3, 5)]
        if a_s.is_isotropic:
            coded.append(("U", a_s.u[0], sc.u_iso, 4, 5))
        else:
            u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(
                structure.unit_cell(), sc.u_star)
            values = (u11, u22, u33, u23, u13, u12)
            coded.extend((n, a_s.u[j], values[j], 4 + j, 5) for j, n in enumerate(U_NAMES))
        mine = su_t.get(k, {})
        constrained = not ls0 and all(entry.su[j] is None for j in range(3))
        if constrained:
            # riding (no su in the .lst): the positions themselves must agree
            d = cell.distance([c.value(ins_s.fvar) for c in a_s.site],
                              [c.value(ins_t.fvar) for c in a_t.site])
            rows.append(Row("%s position (A)" % label, 0.0, round(d, 6), "0.001", d < 0.001))
            coded = coded[3:]
        for pname, c_s, value_t, col, decimals in coded:
            coded_u = col >= 4 and c_s.kind in ("fv", "fv_minus_1", "fixed", "zero")
            if coded_u:
                written = a_t.u[col - 4].written
                rows.append(Row('%s %s code' % (label, pname), c_s.written, written,
                                '5 digits', abs(c_s.written - written) <= 0.5e-5 + 1e-12))
            if ls0:
                if col < len(entry.values):
                    value_s = entry.values[col]
                    rows.append(Row('%s %s' % (label, pname), value_s, value_t,
                                    '5 digits', abs(value_s - value_t) <= 0.5e-5 + 1e-12))
                continue
            if coded_u:
                s_su = entry.su[col] if col < len(entry.su) else None
                t_su = mine.get(pname, 0)
                value_s = entry.values[col]
                if s_su is None:
                    rows.append(Row('%s %s coded' % (label, pname), value_s, value_t,
                                    '5 digits', abs(value_s - value_t) <= 0.5e-5 + 1e-12))
                else:
                    _compare_value(rows, '%s %s coded' % (label, pname), value_s, value_t,
                                   s_su, t_su, decimals)
                    if s_su == 0 and abs(t_su) > 1e-12:
                        rows.append(Row('%s %s zero su' % (label, pname), s_su, t_su, 'zero', False))
                continue
            if c_s.kind != "free" or c_s.is_riding_u:
                continue
            s_su = entry.su[col] if col < len(entry.su) else None
            t_su = mine.get(pname)
            if pname == "occ" and t_su is not None and scatterers[k].occupancy:
                t_su *= a_t.sof.p / scatterers[k].occupancy   # sof = occupancy x site factor
            _compare_value(rows, "%s %s" % (label, pname), c_s.p, value_t, s_su, t_su, decimals)
    # the FVARs a parameter of takanawa carries (refine.carried_free_variables): the same set
    # that decides the unused ones, so a free variable that is only a fixed occupancy's is not
    # required to have a su
    if ls0:
        # L.S. 0 has no parameter/esd table: the .res still has FVAR values.
        if len(ins_s.fvar) != len(ins_t.fvar):
            rows.append(Row('FVAR count', len(ins_s.fvar), len(ins_t.fvar),
                            'equal', False, summary=True))
        for n, (s, t) in enumerate(zip(ins_s.fvar[1:], ins_t.fvar[1:]), start=2):
            rows.append(Row('FVAR %d' % n, s, t, '5 digits',
                            abs(s - t) <= 0.5e-5 + 1e-12))
    else:
        _free_variable_rows(rows, lst.parameters, ins_s.fvar, tk.fvar,
                            tk.refinement.carried_free_variables,
                            tk.refinement.free_variable_su(), ins_t.fvar)


SU_HALF_UNIT = 0.5e-5       # the .lst prints su to 5 decimals
# shelxl never prints a su of a coordinate below 0.00002 (U can show
# 0.00001; docs/findings/cod-comparison.md): there a printed 0.00002 only
# says the su is at most that
SU_FLOOR = 2e-5


@contextmanager
def using_parameters(parameters):
    """Use `parameters` in place of _parameters inside the block, then restore _parameters.

    A probe that checks more than _parameters wraps the runs that need the check in this block.
    It does not set _parameters when it is imported, so the comparison does not depend on the
    order of the imports.
    """
    global _parameters
    original = _parameters
    _parameters = parameters
    try:
        yield
    finally:
        _parameters = original


def _compare_value(rows, item, s_value, t_value, s_su, t_su, decimals):
    half = 0.5 * 10 ** -decimals
    if s_su is None or t_value is None:
        rows.append(Row(item, s_value, t_value, "-", None))
        return
    tol = 0.05 * s_su + half
    rows.append(Row(item, s_value, t_value, "%.2g" % tol, abs(s_value - t_value) < tol))
    if s_su <= 0:
        return
    if t_su is None:
        # shelxl refined it, takanawa did not
        rows.append(Row(item + " su", s_su, None, "refined by both", False))
        return
    tol_su = 0.01 * s_su + SU_HALF_UNIT
    within = abs(s_su - t_su) <= tol_su
    if item.split()[-1] in ("x", "y", "z") and abs(s_su - SU_FLOOR) < 1e-12 and t_su < s_su:
        within = True
    resolvable = SU_HALF_UNIT <= 0.01 * s_su
    rows.append(Row(item + " su", s_su, round(t_su, 6),
                    "%.2g" % tol_su if resolvable else "%.2g (print precision)" % tol_su,
                    within if (resolvable or not within) else None))


def format_comparison(c, all_rows=False):
    """Markdown: notes, the summary rows, the FVAR rows and every row outside
    the criteria (all rows with `all_rows`)."""
    lines = ["## %s" % c.name, ""]
    lines += ["- %s" % n for n in c.notes]
    lines += ["- shelxl: %s" % e for e in c.shelxl_errors]
    n_compared = sum(r.ok is not None for r in c.rows)
    n_unresolved = sum(r.ok is None and r.tolerance.endswith("(print precision)")
                       for r in c.rows)
    lines += ["- %d compared, %d outside the criteria; %d su not resolvable at 1%% from "
              "the .lst" % (n_compared, len(c.failures), n_unresolved),
              "", "| item | shelxl | takanawa | tolerance | ok |", "|---|---|---|---|---|"]
    for r in c.rows:
        if all_rows or r.summary or r.ok is False or r.item.startswith("FVAR"):
            lines.append("| %s | %s | %s | %s | %s |" % (
                r.item, r.shelxl, r.takanawa, r.tolerance,
                {True: "yes", False: "**no**", None: "-"}[r.ok]))
    return "\n".join(lines) + "\n"
