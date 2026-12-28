"""HKLF 5 reflection data: batch numbers, the groups of lines, the filters of the lines (step T-1a, D-130).

SHELXL reads an HKLF 5 file line by line (3I4, 2F8.0, I4): a line with a negative batch number is a
component of the observation that the next line with a positive batch number closes, so a group is
the components (any number, in the order of the file) and one observation.  Nothing is merged.  The
calculated intensity of the observation is k^2 sum_j s(|batch_j|) |F(h_j)|^2 over the lines of the group,
the index of each line being its own; s(1) is 1 - sum(BASF), s(n) is BASF n-1 (or 1/N for every
domain when there is no BASF, N the largest |batch|).  The Fo^2 and sigma of the lines of the
components are not used, except for a group whose observation is absent (below; docs/findings/hklf5-abin-twst.md,
sections 3.1 and `T-1a, first part`).

What is kept, per line (findings, `T-1a, first part` section 3 and `T-1a fix` section 2): the lines are taken in the order
of the file.  A line whose index is not integral under a matrix of HKLF, or has sin(theta) > 1 at the wavelength of CELL,
is taken out first, by itself (docs/findings/hklf-matrix.md).  The resolution limits (SHEL, OMIT 2-theta) and OMIT h k l judge a component line alone (only that line is
left out of Fc).  An observation line closes the group of the component lines before it that were not left out, and
that includes the ones that earlier groups, dropped, did not use: the group is dropped when the observation is outside the
limits, or when all its lines are systematically absent; its measurement is its last line that is not absent (the
observation, or the last such component: the index, Fo^2 and sigma of that line), and OMIT h k l drops the group when it
names the index of that line.  A group that is dropped leaves its component lines for the next group, as SHELXL leaves
them in the file.

The design for the rest of takanawa (the arrays that Refinement takes) is in the same findings section:
`Hklf5Set.fo_sq` is a miller.array of the measurements (the observation lines kept, in the order of the file,
the indices as written, which may repeat); everything that is done per measurement uses it by position, and what
needs the set of indices is handled apart.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from cctbx import miller, xray
from cctbx.array_family import flex

from .reflections import LIST_LIMIT, SIGMA_ZERO, NoData, Report, beyond_limit, ends_data, transform_indices

# the columns of a line: 3I4, 2F8.0, I4 and, after them, the wavelength F8.4 of a line of another
# wavelength, which takanawa does not read (docs/findings/hklf5-abin-twst.md, section 5, item 10)
_COLUMNS = ((0, 4), (4, 8), (8, 12), (12, 20), (20, 28), (28, 32))
_WAVELENGTH = (32, 40)


class FormatError(Exception):
    """A line that SHELXL stops at with ` ** REFLECTION n  HAS WRONG FORMAT **` (n: its number in the file)."""

    def __init__(self, number, text):
        super().__init__("REFLECTION%8d  HAS WRONG FORMAT" % number)
        self.number = number
        self.text = text

    @property
    def lines(self):
        """The lines SHELXL writes before the error: the ruler of the columns and the line between >> and << ??."""
        return ["   11112222333344444444555555556666", " >>%s<< ??" % self.text]


class Unsupported(ValueError):
    """An HKLF 5 file that SHELXL may read but takanawa does not (takanawa's own wording)."""


@dataclass
class Lines:
    """The lines of the file up to the line 0 0 0: indices, Fo^2 and sigma as written, batch numbers, and
    the number of each line in the file (from 1)."""
    hkl: np.ndarray
    fo: np.ndarray
    sigma: np.ndarray
    batch: np.ndarray
    number: np.ndarray
    # N of the whole file, for the lines that are left after a matrix of HKLF took some out (transformed)
    domains: int = 0

    @property
    def n_domains(self):
        """N, the largest |batch| (the number of domains when there is no BASF)."""
        return self.domains or (int(np.abs(self.batch).max()) if self.batch.size else 0)

    def take(self, places, hkl):
        """The lines `places` of these with the indices `hkl`; N stays that of all the lines, as SHELXL takes it."""
        return Lines(hkl, self.fo[places], self.sigma[places], self.batch[places], self.number[places], self.n_domains)


def _field(text, columns):
    chunk = text[columns[0]:columns[1]]
    return chunk if chunk.strip() else "0"


def read(text, n_basf=None):
    """The lines of an HKLF 5 file.  `n_basf`: how many BASF values the .ins has (None for no BASF
    instruction); a batch number beyond n_basf + 1 is wrong, as SHELXL takes it.

    Raises FormatError for the first line SHELXL stops at (a batch number 0, one beyond the BASF values,
    a field that is no number), NoData for a file with no line, and Unsupported for a file that ends
    with components and no observation after them, and for a wavelength column."""
    hkl, fo, sigma, batch, number = [], [], [], [], []
    limit = None if n_basf is None else n_basf + 1
    for position, line in enumerate(text.split("\n"), 1):
        line = line.rstrip("\r")
        try:
            h, k, l = (int(_field(line, c)) for c in _COLUMNS[:3])
            if ends_data(line):
                break
            value, error = (float(_field(line, c)) for c in _COLUMNS[3:5])
            b = int(_field(line, _COLUMNS[5]))
        except ValueError:
            raise FormatError(position, line) from None
        if not (math.isfinite(value) and math.isfinite(error)) or b == 0 or (limit is not None and abs(b) > limit):
            raise FormatError(position, line)
        if line[_WAVELENGTH[0]:_WAVELENGTH[1]].strip():
            raise Unsupported("takanawa does not read the wavelength column of HKLF 5 data (line %d)" % position)
        hkl.append((h, k, l))
        fo.append(value)
        sigma.append(error)
        batch.append(b)
        number.append(position)
    if not hkl:
        raise NoData("NO REFLECTION DATA")
    if batch[-1] < 0:
        raise Unsupported("takanawa does not read HKLF 5 data that end with component lines (negative batch "
                          "numbers) and no observation after them (line %d)" % number[-1])
    return Lines(np.array(hkl, dtype=np.int64).reshape(-1, 3), np.array(fo), np.array(sigma),
                 np.array(batch, dtype=np.int64), np.array(number, dtype=np.int64))


@dataclass
class Hklf5Set:
    """The data of an HKLF 5 refinement after the filters.

    `fo_sq`: the measurements (observation lines kept, in file order, indices as written and not mapped to
    the asymmetric unit, Fo^2 after OMIT s and the HKLF scales; the Fo^2 and sigma are those of the observation
    line, or of the last component line that is not absent when the observation is); `scale_index`: |batch| of each.  The
    components of measurement i are the lines `offsets[i]:offsets[i + 1]` of `component_hkl` and
    `component_scale_index`.  `n_domains`: N, the largest |batch| of the file."""
    fo_sq: object
    scale_index: np.ndarray
    offsets: np.ndarray
    component_hkl: np.ndarray
    component_scale_index: np.ndarray
    n_domains: int
    # the numbers (from 0) of the lines of the file that these measurements and components are
    measurement_lines: np.ndarray = None
    component_lines: np.ndarray = None
    # the index that SHELXL shows a measurement under (the table of the most disagreeable reflections): the index of
    # the observation, or, when the observation is systematically absent, that of the last component that is not
    # (SHELXL's index of a group is that of the last line it did not set aside)
    labels: np.ndarray = None
    # the number (from 0) of the line of the file that each label is (the measurement line: `measurement_lines` has the
    # observation lines); where the two differ the observation is systematically absent
    label_lines: np.ndarray = None
    # where the label is in its group: -1 when it is the observation line, k when it is the k-th (from 0) of the component lines
    # of the group (the observation is absent and the label is the last component that is not)
    label_component: np.ndarray = None
    # the component lines after the last group that is kept (the last observation was taken out or dropped): no
    # measurement is made of them, but SHELXL counts them for the resolution in the header of the .fcf (findings)
    trailing_hkl: np.ndarray = None
    # `labelled` builds once
    _labelled: object = field(default=None, repr=False, compare=False)
    # what `as_xray_observations` builds once: the miller array of all the lines (as cctbx wants them: the lines of the
    # components in front of their measurement) and the scale indices of the lines; the least squares asks for them in
    # every cycle (63949 measurements of COD 2023253: 0.14 s each time as Python lists)
    _lines: object = field(default=None, repr=False, compare=False)

    @property
    def n_components(self):
        return len(self.component_hkl)

    def as_xray_observations(self, twin_fractions):
        """cctbx's xray.observations of the HKLF 5 form (the lines of the components, with the negative
        scale index, in front of the line of their measurement), with `fo_sq` the measurements.  The values
        of Fc^2 come out right with it; its derivative with respect to a fraction does not (the findings,
        section 2), which is why the normal equations are not built from it."""
        if self._lines is None:
            n, m = len(self.scale_index), self.n_components
            counts = np.diff(self.offsets)
            owner = np.repeat(np.arange(n), counts)
            position_of_component = np.arange(m) + owner
            position_of_measurement = self.offsets[1:] + np.arange(n)
            hkl = np.zeros((n + m, 3), dtype=np.int64)
            scales = np.zeros(n + m, dtype=np.int32)
            data = np.zeros(n + m)
            sigmas = np.ones(n + m)
            hkl[position_of_measurement] = np.array(list(self.fo_sq.indices()), dtype=np.int64).reshape(-1, 3)
            scales[position_of_measurement] = self.scale_index
            data[position_of_measurement] = self.fo_sq.data().as_numpy_array()
            sigmas[position_of_measurement] = self.fo_sq.sigmas().as_numpy_array()
            hkl[position_of_component] = self.component_hkl
            scales[position_of_component] = -self.component_scale_index
            indices = flex.miller_index([tuple(int(v) for v in row) for row in hkl])
            everything = miller.array(
                miller.set(self.fo_sq.crystal_symmetry(), indices, anomalous_flag=self.fo_sq.anomalous_flag()),
                data=flex.double(data), sigmas=flex.double(sigmas)).set_observation_type_xray_intensity()
            self._lines = (everything, flex.int(scales.tolist()))
        everything, scales = self._lines
        return everything.as_xray_observations(scale_indices=scales, twin_fractions=tuple(twin_fractions))

    def labelled(self):
        """The measurements (`fo_sq`: Fo^2 and sigma) under their labels: the miller array that the .fcf and the Fourier
        data are made of (SHELXL names a measurement by the index of the last line of its group that is not
        systematically absent; the index of the observation line is the same one unless the observation is absent)."""
        if self._labelled is None:
            fo = self.fo_sq
            indices = flex.miller_index([tuple(int(v) for v in h) for h in self.labels])
            self._labelled = miller.array(
                miller.set(fo.crystal_symmetry(), indices, anomalous_flag=fo.anomalous_flag()),
                data=fo.data(), sigmas=fo.sigmas()).set_observation_type_xray_intensity()
        return self._labelled

    def relabelled(self):
        """The positions of the measurements whose label is not the index of their observation line (the observation is
        systematically absent and the measurement is its last component that is not): the extinction multiplier of such a
        measurement is made from the label, as SHELXL's is (`T-1c fix`, M1), and not from the observation line that the
        calculation of the mixed intensity ends with."""
        return np.flatnonzero(self.label_lines != self.measurement_lines)

    def twin_fractions(self, basf=None):
        """xray.twin_fraction objects for BASF (a list of values, refined) or, with none, the fractions
        1/N of every domain, fixed (N - 1 of them, as the first domain takes the rest).  Never empty: smtbx
        reads the lines of the components only with a fraction in hand, so one domain (N = 1, whose lines of
        the components SHELXL adds with the scale 1) has one fixed fraction of 0, which leaves the scale of
        the first domain at 1 - 0 = 1 (the findings, `T-1a fix`, section 1)."""
        if basf is not None:
            return [xray.twin_fraction(float(v), True) for v in basf]
        if self.n_domains <= 1:
            return [xray.twin_fraction(0.0, False)]
        return [xray.twin_fraction(1.0 / self.n_domains, False) for _ in range(self.n_domains - 1)]

    def d_min(self, present_only=False):
        """The smallest d (Angstrom) of all the lines kept, the components as well as the measurements: the resolution
        that the Debye-Waller floor of an atom's U is taken at (`adp.calc_floor`), as every line is calculated.
        `present_only`: without the lines that are systematically absent, an observation or a component, where their group is
        kept: the resolution that SHELXL writes in the header of the .fcf and sets the grid of the map from (findings,
        `T-1b fix`).  It takes the component lines left after the last group too (`trailing_hkl`)."""
        trailing = [self.trailing_hkl] if present_only and self.trailing_hkl is not None else []
        indices = np.concatenate([np.array(list(self.fo_sq.indices()), dtype=np.int64).reshape(-1, 3), self.component_hkl]
                                 + trailing)
        every = miller.set(self.fo_sq.crystal_symmetry(), flex.miller_index([tuple(int(v) for v in h) for h in indices]),
                           anomalous_flag=False)
        if present_only:
            present = ~np.asarray(every.sys_absent_flags().data().as_numpy_array(), dtype=bool)
            if present.any():
                return float(np.asarray(every.d_spacings().data().as_numpy_array())[present].min())
        return every.d_min()

    def groups_not_verified(self):
        """(the number of the groups, the number (from 1) of the line in the file of the first one's observation) of the
        groups of two or more components of |batch| = 1 and an observation of another |batch| (components that a dropped
        group left count), or None.  With a refined BASF, the su of BASF that SHELXL writes for such groups is up to 5 %
        above the one of the normal equations made here (the findings, `T-1a, second part`, group form H): they are named in a
        warning."""
        first_domain = np.concatenate([[0], np.cumsum(self.component_scale_index == 1)])
        count = first_domain[self.offsets[1:]] - first_domain[self.offsets[:-1]]
        bad = np.flatnonzero((count >= 2) & (self.scale_index != 1))
        if not bad.size:
            return None
        return int(bad.size), int(self.measurement_lines[bad[0]]) + 1

    def domains_without_lines(self, n_basf):
        """The domains k (2 <= k <= n_basf + 1, the ones whose fraction a BASF value is) that none of the lines kept belongs
        to: the file has none, or SHEL and OMIT left none.  The column of that BASF is then the first domain's alone (a
        copy of the overall scale), and the su of the BASF values that SHELXL writes (0.13 where the normal equations here
        have 1300; a second domain that is there changes the su of the first as well) is not reproduced: the run is
        refused when BASF is refined (the findings, `T-1a, second fix`)."""
        present = set(np.unique(np.concatenate([self.scale_index, self.component_scale_index])).tolist())
        return [k for k in range(2, n_basf + 2) if k not in present]

    def class_indices(self, batch=None):
        """The indices (as written) of all the lines kept, the components and the measurements, or of those
        with |batch| = `batch`: what `Reflection statistics` counts (section 3.8)."""
        indices = np.array(list(self.fo_sq.indices()), dtype=np.int64).reshape(-1, 3)
        both = np.concatenate([indices, self.component_hkl])
        scale = np.concatenate([self.scale_index, self.component_scale_index])
        return both if batch is None else both[scale == batch]


def _scaled(lines, options):
    """(Fo^2, sigma) of the lines with the factors of HKLF, and a sigma of 0 as SHELXL takes it."""
    fo = lines.fo * options.hklf_scale
    sigma = np.abs(lines.sigma) * (options.hklf_scale * options.hklf_sigma_scale)
    return fo, np.where(sigma == 0, SIGMA_ZERO, sigma)


def _apply_matrix(lines, matrix, options, report):
    """(lines, places, rows): the lines under the matrix of HKLF, with the place of each in `lines`, and the rows of `Why
    rejected` of the lines that are taken out.  A line is transformed by itself, a component as an observation, and one
    whose h' is not integral is taken out before the groups are made: the component lines before a non-integral observation
    belong to the next one, as SHELXL leaves them (docs/findings/hklf-matrix.md).  `report` gets the count (of the lines;
    the `rejected` of `Reflections read` counts the observation lines among them, which the caller adds)."""
    unrounded, kept, nearest = transform_indices(lines.hkl, matrix)
    places = np.flatnonzero(kept)
    report.n_non_integral = int(len(lines.batch) - len(places))
    fo, sigma = _scaled(lines, options)
    rows = [(int(i), "nonint", *(float(v) for v in unrounded[i]), float(np.float32(fo[i])), float(np.float32(sigma[i])))
            for i in np.flatnonzero(~kept)[:LIST_LIMIT]]
    moved = lines.take(places, nearest[places])
    report.zero_index = bool(np.any(np.all(moved.hkl == 0, axis=1)))
    return moved, places, rows


def _reject_beyond_limit(lines, places, crystal_symmetry, wavelength, options, report):
    """(lines, places, rows): without the lines with sin(theta) > 1, which SHELXL takes out one by one before the groups are
    made, as it takes out the lines that are not integral (with a matrix of HKLF or without; a component goes alone, and the
    component lines before an observation that goes belong to the next one; docs/findings/hklf-matrix.md).  `places`: the
    place of each of `lines` in the file."""
    beyond = beyond_limit(lines.hkl, crystal_symmetry.unit_cell().parameters(), wavelength)
    report.n_beyond_limit = int(beyond.sum())
    if not report.n_beyond_limit:
        return lines, places, []
    fo, sigma = _scaled(lines, options)
    rows = [(int(places[i]), "sintheta", *(int(v) for v in lines.hkl[i]), float(np.float32(fo[i])),
             float(np.float32(sigma[i]))) for i in np.flatnonzero(beyond)[:LIST_LIMIT]]
    kept = np.flatnonzero(~beyond)
    return lines.take(kept, lines.hkl[kept]), places[kept], rows


def prepare(lines, crystal_symmetry, wavelength, options):
    """(Hklf5Set, Report) of the lines with the filters of `options` (reflections.Options: omit_s,
    omit_two_theta, omit_hkl, shel, hklf_scale, hklf_sigma_scale, hklf_matrix)."""
    report = Report(n_read=int((lines.batch > 0).sum()))
    report.hklf5 = True
    places = np.arange(len(lines.batch))        # the place in the file of each line of `lines`
    rejected_rows = []
    written = lines
    if options.hklf_matrix is not None:
        lines, places, rejected_rows = _apply_matrix(lines, options.hklf_matrix, options, report)
    lines, places, beyond_rows = _reject_beyond_limit(lines, places, crystal_symmetry, wavelength, options, report)
    rejected_rows = sorted(rejected_rows + beyond_rows)
    # the observations among the lines taken out one by one: `read` and `rejected` count them
    n_lines_rejected_observations = int((written.batch > 0).sum() - (lines.batch > 0).sum())
    batch = lines.batch
    n = len(batch)
    is_observation = batch > 0
    n_groups = int(is_observation.sum())
    if not n_groups:
        raise NoData("NO REFLECTION DATA")

    fo, sigma = _scaled(lines, options)

    centric = crystal_symmetry.space_group().is_centric()
    anomalous = not centric
    report.anomalous_flag = anomalous
    everything = miller.set(crystal_symmetry, flex.miller_index([tuple(int(v) for v in h) for h in lines.hkl]),
                            anomalous_flag=anomalous)
    d = np.asarray(everything.d_spacings().data().as_numpy_array())

    absent = np.asarray(everything.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    # the resolution limits, line by line (SHEL, then OMIT's 2-theta limit)
    outside_shel = np.zeros(n, dtype=bool)
    outside_omit = np.zeros(n, dtype=bool)
    if options.shel is not None:
        d_max, d_min = options.shel
        outside_shel = (d > d_max) | (d < d_min)
    if options.omit_two_theta < 180:
        d_lim = wavelength / (2 * math.sin(math.radians(options.omit_two_theta / 2)))
        outside_omit = (d < d_lim) & ~outside_shel
    outside = outside_shel | outside_omit
    report.n_outside_shel = int(outside_shel.sum())
    report.n_outside_omit_limit = int(outside_omit.sum())
    report.n_outside_resolution = report.n_outside_shel + report.n_outside_omit_limit
    inside = np.flatnonzero(~outside)
    if inside.size:
        report.index_range = tuple(int(v) for pair in zip(lines.hkl[inside].min(axis=0), lines.hkl[inside].max(axis=0))
                                   for v in pair)
        present = inside[~absent[inside]] if (~absent[inside]).any() else inside
        report.max_two_theta = 2 * math.degrees(math.asin(min(1.0, wavelength / (2 * d[present].min()))))
    resolution_rows = list(rejected_rows)
    for tag, mask in (("shel", outside_shel), ("omit", outside_omit)):
        for i in np.flatnonzero(mask)[:LIST_LIMIT]:
            resolution_rows.append((int(places[i]), tag, *(int(v) for v in lines.hkl[i]), float(np.float32(fo[i])),
                                    float(np.float32(sigma[i]))))
    report.resolution_rows = sorted(resolution_rows)

    # OMIT h k l names the index of a line as it is written (not its equivalents, not a representative)
    omitted_line = np.zeros(n, dtype=bool)
    matched = set()
    for written in options.omit_hkl:
        written = tuple(int(v) for v in written)
        hit = np.all(lines.hkl == written, axis=1)
        if hit.any():
            matched.add(written)
        omitted_line |= hit
    report.omit_hkl_not_found = [tuple(int(v) for v in h) for h in options.omit_hkl
                                 if tuple(int(v) for v in h) not in matched]

    # The lines in the order of the file, as SHELXL takes them (findings, `T-1a fix`, section 2).  A component line
    # that is outside the limits or omitted is left out alone.  An observation line closes a group of the component
    # lines before it (those that were not left out, which include the ones that groups dropped before it did not use):
    #  - outside the limits: the group is dropped, its component lines stay for the next observation;
    #  - every line of the group is systematically absent: dropped (counted in the line of the absent reflections when
    #    no group has been kept yet), its lines stay too;
    #  - the measurement of a group is its last line that is not absent (the observation, or the last component that
    #    is not absent: its index, Fo^2 and sigma are the measurement's own); OMIT h k l matches that line, and if it
    #    does the group is dropped and its other lines stay for the next observation.
    outside_l, absent_l, omitted_l = outside.tolist(), absent.tolist(), omitted_line.tolist()
    kept_rows, measurement_rows, members, label_in_group = [], [], [], []
    omitted_groups = []
    buffer = []
    first_kept_seen = False
    n_absent_before_first = 0
    violations = []
    observation_l = is_observation.tolist()
    for i in range(n):
        if not observation_l[i]:
            if not (outside_l[i] or omitted_l[i]):
                buffer.append(i)
            continue
        if outside_l[i]:
            continue
        group = buffer + [i]
        measurement = next((j for j in reversed(group) if not absent_l[j]), None)
        if measurement is None:
            if not first_kept_seen:
                n_absent_before_first += 1
                # the absent groups before the first one kept are the ones SHELXL lists, with I >= 3 sigma(I) of the
                # observation line (single precision, as for HKLF 4) among the violations of the absences
                value, error = np.float32(fo[i]), np.float32(sigma[i])
                if value >= np.float32(3) * error:
                    violations.append((i, *(int(v) for v in lines.hkl[i]), float(value), float(error)))
            continue
        if measurement == i and omitted_l[i]:
            omitted_groups.append(i)
            continue
        kept_rows.append(i)
        measurement_rows.append(measurement)
        label_in_group.append(-1 if measurement == i else buffer.index(measurement))
        members.append(buffer)
        buffer = []
        first_kept_seen = True
    trailing = np.array(buffer, dtype=np.int64)
    if not kept_rows:
        # SHEL, OMIT's limit, the absences and OMIT h k l took every group: SHELXL stops as for a file with no line
        raise NoData("NO REFLECTION DATA")
    report.n_omitted_hkl = len({tuple(h) for h in lines.hkl[omitted_groups]})
    report.n_omitted_measurements = len(omitted_groups)
    report.n_rejected_groups = n_groups - len(kept_rows) + n_lines_rejected_observations
    # the line `Systematically absent reflections rejected` counts the absent groups that come before the first group
    # that is kept (SHELXL's count: the absent groups after it are rejected but not counted; found with synthetic
    # data, the count of COD 2023283 is the absent line at the start of its file)
    report.n_systematic_absences = n_absent_before_first
    report.n_absence_violations = len(violations)
    report.violation_rows = [(int(places[row[0]]), *row[1:]) for row in violations]
    kept_rows = np.array(kept_rows, dtype=np.int64)
    measurement_rows = np.array(measurement_rows, dtype=np.int64)
    # name.cif: of the measurements that are refined
    if measurement_rows.size:
        report.min_two_theta = 2 * math.degrees(math.asin(min(1.0, wavelength / (2 * d[measurement_rows].max()))))
    counts = np.array([len(m) for m in members], dtype=np.int64)
    offsets = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
    component_rows = np.array([row for m in members for row in m], dtype=np.int64)
    values = fo[measurement_rows].copy()
    errors = sigma[measurement_rows].copy()
    s = options.omit_s
    if s > 0:
        raise NotImplementedError("OMIT with positive s (flagging weak data as unobserved)")
    limit = 0.5 * s * errors
    low = values < limit
    report.n_clipped = int(low.sum())
    values[low] = limit[low]
    report.n_merged = int(len(kept_rows))
    # R(sigma) leaves out the measurements whose observation line is absent (their groups stay, with a component that
    # is present)
    counted = ~absent[kept_rows]
    total = values[counted].sum()
    report.r_sigma = float(errors[counted].sum() / total) if total else None
    report.r_int = None
    report.inconsistent = []

    measurements = miller.array(
        miller.set(crystal_symmetry, flex.miller_index([tuple(int(v) for v in h) for h in lines.hkl[kept_rows]]),
                   anomalous_flag=anomalous),
        data=flex.double(values), sigmas=flex.double(errors)).set_observation_type_xray_intensity()
    labels = lines.hkl[measurement_rows].copy()
    data = Hklf5Set(
        fo_sq=measurements,
        scale_index=np.abs(batch[kept_rows]).astype(np.int64),
        offsets=offsets,
        component_hkl=lines.hkl[component_rows],
        component_scale_index=np.abs(batch[component_rows]).astype(np.int64),
        n_domains=lines.n_domains,
        measurement_lines=places[kept_rows], component_lines=places[component_rows], labels=labels,
        label_lines=places[measurement_rows],
        label_component=np.array(label_in_group, dtype=np.int64), trailing_hkl=lines.hkl[trailing])
    return data, report


def statistics_set(data, crystal_symmetry, component):
    """The set of the unique indices that `Reflection statistics` counts, as a miller.set of the
    asymmetric unit (Friedel opposites apart when the lattice has no centre, as MERG 0 leaves them): the
    lines with |batch| = `component` (the twin component of TWST k, k >= 1) or all the lines (`component` None: TWST 0, and
    the statistics of data without a BASF).  The lines of a component are the components of the groups and the observations
    of its batch, of either sign (T-2, docs/findings/hklf5-abin-twst.md)."""
    indices = data.class_indices(component)
    anomalous = data.fo_sq.anomalous_flag()
    lines = miller.set(crystal_symmetry, flex.miller_index([tuple(int(v) for v in h) for h in indices]),
                       anomalous_flag=anomalous)
    # `ignoring systematic absences`: the absent lines are not counted
    present = ~np.asarray(lines.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    unique = lines.select(flex.bool(present.tolist())).map_to_asu()
    rows = np.unique(np.array(list(unique.indices()), dtype=np.int64).reshape(-1, 3), axis=0)
    return miller.set(crystal_symmetry, flex.miller_index([tuple(int(v) for v in h) for h in rows]),
                      anomalous_flag=anomalous)


def n_f(data, crystal_symmetry, component):
    """The number of reflections that the standard uncertainties of an HKLF 5 least squares are divided by (the n_F of
    `Refinement.su_scale`): the unique indices of the lines that `Reflection statistics` counts (`statistics_set`: the lines of
    |batch| = `component`, all lines without; no systematic absence) with Friedel opposites taken as one
    (docs/findings/hklf5-abin-twst.md, `T-1a, second part`, and T-2 for the component)."""
    unique = statistics_set(data, crystal_symmetry, component).customized_copy(anomalous_flag=False).map_to_asu()
    return len(np.unique(np.array(list(unique.indices()), dtype=np.int64).reshape(-1, 3), axis=0))


def twst_lines(data, component):
    """The number of the lines that SHELXL's TWST `component` counts (the lines of |batch| = component): none stops the run
    (`reflections.TWST_STOP`)."""
    return len(data.class_indices(component))


def twst_not_verified(data, component):
    """The reason why TWST `component` is not accepted for HKLF 5 data of three or more domains, or None.  SHELXL's counts for
    the component 2 or more of such data follow the lines of the batch |k| of both signs when every observation has the batch 1
    (the groups are composites with components of the batches -2, -3, ...: COD 2023413 and the synthetic inputs, T-2), but not
    when the file has observations of the other batches (domains seen alone): it counts only a part of the lines of the
    component (a file of three domains with all the components and observations of the batch 3 at its end counts 20 of the 51
    classes that the observations add to the components of the batch -3), or none of them (COD 2023092, three domains: no
    reflections for TWST 2 and 3 with 545 components of the batch -2 and 1026 observations of the batch 2; a file with
    components of the batch -3 only and observations of the batch 2 at its end, from the 322nd group on).  A rule was not found
    (docs/findings/hklf5-abin-twst.md, T-2), so the component is refused for such files."""
    if component is not None and component >= 2 and data.n_domains >= 3 and np.any(data.scale_index != 1):
        return ("takanawa does not count TWST %d for HKLF 5 data of %d domains that have measurements of a batch other than 1: "
                "SHELXL's number of reflections is not verified for them" % (component, data.n_domains))
    return None
