"""Runs of shelxl and takanawa for the fixes after the review of step T-1c (issue takanawa_private#12): which index SHELXL makes the extinction
multiplier from when the observation of a group is systematically absent (M1), the LIST 6 merge of HKLF 4 data with EXTI
(decision A), `EXTI` without a number and with DAMP (L4).  Each `exp_*` function writes its inputs under out/t1c/exp/<name>/, runs
both programs and prints what differs; run one with
`PYTHONPATH=src env/bin/python scripts/dev/probe_t1c_fix.py exp_name [args]`.  The findings are in docs/findings/hklf5-abin-twst.md
(`T-1c fix`)."""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
import hklf5_synth as hs            # noqa: E402
import probe_t1c_exti as p          # noqa: E402

from takanawa.dev import compare, fcf_check, listing_check   # noqa: E402

LAW2, LAW3 = p.LAW2, p.LAW3


def absent_groups(s, n_absent=40, n_normal=100, x_basf=0.3, x_exti=0.5, which="label", seed=1, kinds=("-1", "-2")):
    """The lines of `hs.absent_observation_groups` with Fo^2 = K m I, m made from the spacing of the observation line (`which`
    'observation'), of the last line of the group that is not absent, the label ('label'), or no extinction ('none'); a negative
    `seed` is no noise."""
    uc = s.xs.unit_cell()
    groups = hs.absent_observation_groups(s, LAW2, n_absent=n_absent, n_normal=n_normal, kinds=tuple(int(k) for k in kinds),
                                          seed=abs(seed))
    scale_of = lambda b: (1 - x_basf) if abs(b) == 1 else x_basf

    def transform(g, fsq):
        intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
        if which == "none":
            return intensity
        line = g[-1][0] if which == "observation" else next(h for h, _ in reversed(g) if not hs.is_absent(s, h))
        return intensity * hs.exti_multiplier(x_exti, intensity, uc.d(tuple(line)))
    return hs.raw_lines(s, groups, scale_of, noise=0.0 if seed < 0 else 1.0, seed=abs(seed), transform=transform)


def exp_m1(ls="0", which="label", x_exti="0.5", noise="1", n_absent="40", kinds="-1,-2", exti_ins=None):
    """The multiplier of a group whose observation is systematically absent: shelxl and takanawa on data whose Fo^2 are made with the
    multiplier of the observation line ('observation') or of the label ('label'), L.S. 0 or 15."""
    s = p.synth(d_min=1.0)
    lines = absent_groups(s, n_absent=int(n_absent), which=which, x_exti=float(x_exti), seed=1 if noise == "1" else -1,
                          kinds=tuple(kinds.split(",")))
    start = float(x_exti) * (0.6 if int(ls) else 1.0) if exti_ins is None else float(exti_ins)
    ins = hs.ins_for(s, ls=int(ls), basf=[0.3], lists=("LIST 4",), extra_lines=(("EXTI %g" % start,) if which != "none" else ()))
    if not int(ls):
        ins = ins.replace("FVAR 1.0", "FVAR " + p.osf_of(ins, lines, p.ROOT / "osf"))
    name = "m1_%s_%s_%s_%s_%s_%s" % (ls, which, x_exti, noise, n_absent, kinds.replace(",", ""))
    c, out = p.run(name, ins, lines)
    p.report(c, out)
    return c, out




def exp_m1_three(ls="15", variant="absent last component"):
    """Groups of three lines whose last two lines are absent (the label is the first line, a component of batch -2), or whose
    observation is absent and whose two components are present (the label is the second one, batch -1 or -2): the multiplier is made
    from the label (data made so), L.S. 0 or 15."""
    import random
    s = p.synth(d_min=1.0)
    uc = s.xs.unit_cell()
    rng = random.Random(3)
    groups = hs.absent_observation_groups(s, LAW2, n_absent=0, n_normal=100, seed=3)
    absent_pool = [(h, 0, l) for l in range(1, 14, 2) for h in range(-9, 10) if hs.is_absent(s, (h, 0, l)) and 0.95 <= uc.d((h, 0, l)) <= 1.5]
    near = [h for h in s.indices if not hs.is_absent(s, h) and uc.d(tuple(h)) > 2.2]
    for i in range(40):
        a1, a2 = rng.sample(absent_pool, 2)
        c1, c2 = rng.sample(near, 2)
        if variant == "absent last component":
            groups.append([(c1, -2), (a1, -1), (a2, 1)])
        else:
            groups.append([(c1, -2), (c2, -1 if i % 2 else -2), (a2, 1)])
    rng.shuffle(groups)
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3

    def transform(g, fsq):
        intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
        line = next(h for h, _ in reversed(g) if not hs.is_absent(s, h))
        return intensity * hs.exti_multiplier(0.5, intensity, uc.d(tuple(line)))
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=3, transform=transform)
    ins = hs.ins_for(s, ls=int(ls), basf=[0.3], lists=("LIST 4",), extra_lines=("EXTI %g" % (0.3 if int(ls) else 0.5),))
    if not int(ls):
        ins = ins.replace("FVAR 1.0", "FVAR " + p.osf_of(ins, lines, p.ROOT / "osf"))
    c, out = p.run("m1three_%s_%s" % (ls, variant.replace(" ", "")), ins, lines)
    p.report(c, out)


# ---- decision A: the merge of LIST 6 of HKLF 4 data weighs the lines by m ------------------------------------------------------

def build_without_m_weights(indices, symmetry, fo_sq, sigmas, fc_sq, f0, k, extinction_multipliers=None, skip_unusable=False):
    """fourier_data.build before decision A: the weights of the merge do not carry the multiplier (what it did for HKLF 4 data)."""
    import numpy as np
    from takanawa import fourier_data
    fo_sq = np.asarray(fo_sq, dtype=float)
    sigmas = np.asarray(sigmas, dtype=float)
    f_sq = np.asarray(fc_sq, dtype=float)
    f0 = np.asarray(f0, dtype=float)
    ratio = np.ones_like(f_sq)
    np.divide(f0 * f0, f_sq, out=ratio, where=f_sq > 0)
    multipliers = np.ones_like(f_sq) if extinction_multipliers is None else np.asarray(extinction_multipliers, dtype=float)
    corrected = fo_sq / (k * multipliers) * ratio
    weight = np.where(fo_sq > 3 * sigmas, fo_sq / sigmas ** 2, 3.0 / sigmas)
    usable = f_sq >= fourier_data.ZERO_F ** 2
    inverse_sigma_sq = 1.0 / (sigmas / multipliers) ** 2
    if skip_unusable:
        weight = np.where(usable, weight, 0.0)
        inverse_sigma_sq = np.where(usable, inverse_sigma_sq, 0.0)
    unique, inverse = fourier_data.classes(indices, symmetry)
    n = len(unique)
    counts = np.bincount(inverse, minlength=n).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.bincount(inverse, weights=weight * corrected, minlength=n) / np.bincount(inverse, weights=weight, minlength=n)
        sigma = np.sqrt(1.0 / np.bincount(inverse, weights=inverse_sigma_sq, minlength=n))
    live = np.bincount(inverse, weights=usable.astype(float), minlength=n) > 0
    return fourier_data.FourierData(indices=unique[live], fo_sq=np.maximum(mean, 0.0)[live], sigma=(sigma / k)[live],
                                    f0=(np.bincount(inverse, weights=f0, minlength=n) / counts)[live])


def hklf4_form(form, ls, x=0.5):
    """(ins, lines, whether a map is made) of an HKLF 4 input with EXTI x (the data are made with it), L.S. ls, LIST 6."""
    ls = int(ls)
    start = 0.6 * x if ls else x
    if form.startswith("cod:"):
        from takanawa.dev import cifref, shelxl
        name = form[4:]
        found = [q for q in (Path(__file__).resolve().parents[2] / "tests" / "data" / "cod").glob("*/" + name + ".cif")]
        deposit = cifref.read_deposit(found[0])
        ins = shelxl.edited(deposit.res_text, drop={"LIST", "FMAP", "PLAN", "GRID", "ACTA"}, add=["LIST 6", "FMAP 2", "PLAN 20"], ls_cycles=ls)
        return ins, deposit.hkl_text.rstrip("\n").split("\n"), True
    if form == "general twin":
        import random
        import numpy as np
        from cctbx import xray
        from takanawa import fourier_data
        from takanawa.shelx import build
        import probe_twin_general_refine as g
        ins, _ = g.make_input("plain")
        ins = ins.replace("TWIN ", "EXTI %g\nLIST 6\nTWIN " % start).replace("L.S. 40", "L.S. %d" % ls)
        model = build.build(ins)
        xs = model.xray_structure
        indices = [tuple(int(v) for v in h) for h in xs.build_miller_set(anomalous_flag=True, d_min=1.0).indices()]
        exchange = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
        intensities = np.zeros(len(indices))
        for fraction, law in ((.7, np.eye(3, dtype=int)), (.3, exchange)):
            factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
            intensities += fraction * np.abs(np.asarray(factors)) ** 2
        correction = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, x)
        intensities = np.asarray([v * correction.compute(h, v, False)[0] for h, v in zip(indices, intensities)])
        intensities *= 3000 / max(intensities)
        rng = random.Random(79)
        lines = []
        for h, v in zip(indices, intensities):
            sigma = .03 * abs(v) + 2
            lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, v + rng.gauss(0, sigma), sigma))
        lines.append("   0   0   0    0.00    0.00")
        return ins, lines, False
    if form.startswith("inversion twin"):
        import random
        import numpy as np
        from cctbx import xray
        from takanawa import fourier_data
        from takanawa.shelx import build
        from probe_twin_synth import case
        ins, _ = case(79, .3, cycles=max(ls, 1) if ls else 1)
        ins = ins.replace("TWIN\n", "TWIN -1 0 0 0 -1 0 0 0 -1 2\n")
        ins = ins.replace("TWIN ", "EXTI %g\nLIST 6\nTWIN " % start)
        if not ls:
            ins = ins.replace("L.S. 1", "L.S. 0")
        model = build.build(ins)
        xs = model.xray_structure
        indices = list(xs.build_miller_set(anomalous_flag=True, d_min=1.0).indices())
        indices = [tuple(int(v) for v in h) for h in indices]
        unit = np.eye(3, dtype=int)
        intensities = np.zeros(len(indices))
        for fraction, law in ((.7, unit), (.3, -unit)):
            factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
            intensities += fraction * np.abs(np.asarray(factors)) ** 2
        correction = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, x)
        intensities = np.asarray([v * correction.compute(h, v, False)[0] for h, v in zip(indices, intensities)])
        intensities *= 3000 / max(intensities)
        rng = random.Random(79)
        lines = []
        for h, v in zip(indices, intensities):
            sigma = .03 * abs(v) + 2
            lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, v + rng.gauss(0, sigma), sigma))
        lines.append("   0   0   0    0.00    0.00")
        if not ls:
            # (L.S. 0 with BASF 0.3, the true fraction)
            ins = ins.replace("BASF 0.2", "BASF 0.3")
        return ins, lines, False
    symbol, anomalous, cell, extra = {
        "p212121": ("P 21 21 21", True, (7.9, 6.4, 10.8, 90.0, 90.0, 90.0), []),
        "p212121 merg3": ("P 21 21 21", True, (7.9, 6.4, 10.8, 90.0, 90.0, 90.0), ["MERG 3"]),
        "p21": ("P 1 21 1", True, p.CELL, []),
        "p21c": ("P 1 21/c 1", False, p.CELL, []),
    }[form]
    s = p.synth(symbol, seed=6, d_min=0.9, anomalous=anomalous, cell=cell)
    lines = [l[:28] for l in hs.hklf5(s, [], [], noise=1.0, seed=3, extinction=x)[0]]
    keep = [0, 1, 2, 3, 4, 6]
    ins = hs.subset_ins(s, keep, ls=ls, hklf="HKLF 4", extra_lines=["EXTI %g" % start, "FMAP 2", "PLAN 20"] + extra, fvar="1.0", lists=("LIST 6",))
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + p.osf_of(ins, lines, p.ROOT / "osf"))
    return ins, lines, True


def exp_a(form="p212121", ls="0", x="0.5"):
    """Decision A: the LIST 6 of HKLF 4 data with EXTI x against shelxl, with the weights of the merge as before (no m) and as now (m)."""
    import io
    import re
    import shutil
    from takanawa import fourier_data, job
    ins, lines, has_map = hklf4_form(form, ls, float(x))
    name = "a_%s_%s_%s" % (form.replace(" ", "").replace(":", "_"), ls, x)
    c, out = p.run(name, ins, lines)
    print("== %s L.S. %s EXTI %s: %s" % (form, ls, x, p.show(c, 8).splitlines()[0]))
    keys = re.compile(r"after merging|Highest peak|Deepest hole")
    results = {}
    original = fourier_data.build
    for label, fn in (("before (no m in the weights)", build_without_m_weights), ("after (m)", original)):
        fourier_data.build = fn
        w = p.ROOT / name / ("run_" + label.split()[0])
        w.mkdir(parents=True, exist_ok=True)
        # (the input that takanawa was run on in `p.run`: the .ins has the DISP lines that were learned from shelxl)
        (w / "cmp.ins").write_text((p.ROOT / name / "check" / "takanawa" / "cmp.ins").read_text())
        (w / "cmp.hkl").write_text((p.ROOT / name / "check" / "takanawa" / "cmp.hkl").read_text())
        job.run(str(w / "cmp"), threads=1, stream=io.StringIO())
        fcf_text = (w / "cmp.fcf").read_text()
        report = fcf_check.compare(out["shelxl_fcf"], fcf_text, label)
        lst = (w / "cmp.lst").read_text(encoding="latin-1")
        r = job.refine_files(w / "cmp.ins", w / "cmp.hkl", w / "tmp.res", strict=True)
        print("  %-28s Fo'^2 max %.4f sigma (%d rows over the printed unit), sigma max %.4f; R1 after merging %.6f; %s"
              % (label, report.fo2_max, report.fo2_over, report.sigma_max if hasattr(report, "sigma_max") else -1,
                 r.refinement.r1_after_friedel_merging()[0], [l.strip() for l in lst.splitlines() if keys.search(l)]))
        results[label] = report
    fourier_data.build = original
    print("  shelxl", [l.strip() for l in p.lst_lines(out, "shelxl", keys)])
    r = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "now")
    print("  (the .fcf of this run, after:)", fcf_check.format_report(r).splitlines()[3:5])


if __name__ == "__main__":
    fn = globals()[sys.argv[1]]
    fn(*sys.argv[2:])
