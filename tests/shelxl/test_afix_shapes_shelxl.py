"""Circular AFIX fragments compared with SHELXL at convergence and L.S. 0."""
import math
import re
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import compare, shelxl
from takanawa.shelx import build, insfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts' / 'dev'))
import probe_afix_shapes_compare as probe
import probe_afix_shapes_h as h_probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('m,n,symbol,seed,distortion', [
    (5, 6, 'P -1', 31, .1),
    *[(m, n, symbol, seed, distortion)
      for m, n in [(5, 6), (5, 9), (6, 6), (6, 9)]
      for symbol, seed, distortion in [('P -1', 31, .1), ('P 1 21/c 1', 44, .2)]
      if (m, n, seed) != (5, 6, 31)],
    *[(m, n, symbol, seed, distortion)
      for m, n in [(5, 6), (5, 9), (6, 6), (6, 9)]
      for symbol, seed, distortion in [('P -1', 87, .08), ('P 1 21/c 1', 92, .24)]],
])
def test_circular_shapes(m, n, symbol, seed, distortion, tmp_path):
    text, hkl = probe.case(m, n, symbol, seed, distortion)
    result = compare.compare(text, hkl, tmp_path / 'refine', mem='2g')
    for program in ('shelxl', 'takanawa'):
        written = insfile.read((tmp_path / 'refine' / program / 'cmp.res').read_text())
        assert written.afix_groups[0].mn == (9 if n == 9 else 10 * m + n)
    path = tmp_path / 'zero'
    path.mkdir()
    zero = text.replace('L.S. 60', 'L.S. 0')
    (path / 'job.ins').write_text(zero)
    (path / 'job.hkl').write_text(hkl)
    shelxl.run(path, 'job', flags=('-t1',), mem='2g', timeout=60)
    reference = insfile.read((path / 'job.res').read_text())
    xs = build.build(zero).xray_structure
    for atom, sc in zip(reference.atoms[:m], xs.scatterers()[:m]):
        expected = xs.unit_cell().orthogonalize(tuple(c.written for c in atom.site))
        actual = xs.unit_cell().orthogonalize(sc.site)
        assert math.dist(expected, actual) < .001
    ours = tmp_path / 'zero_takanawa'
    ours.mkdir()
    (ours / 'job.ins').write_text(zero)
    (ours / 'job.hkl').write_text(hkl)
    job.run(ours / 'job')

    def profile(p):
        contents = p.read_text()
        part = contents.split(' Time profile in seconds', 1)[1]
        return [re.sub(r'^\s*\d+\.\d+:', '', line) for line in part.splitlines()
                if re.match(r'^\s*\d+\.\d+:', line)]

    assert profile(ours / 'job.lst') == profile(path / 'job.lst')
    failures = result.failures
    if (m, n, seed) == (5, 6, 31):
        known = [row for row in failures if row.item == 'wR2']
        assert len(known) == 1
        assert float(known[0].shelxl) == pytest.approx(.1364, abs=.000001)
        assert float(known[0].takanawa) == pytest.approx(.1365, abs=.00005)
        failures = [row for row in failures if row.item != 'wR2']
    assert not failures, compare.format_comparison(result)


@pytest.mark.parametrize('m', [5, 6])
def test_expandable_shape_explicit_distance(m, tmp_path):
    text, hkl = probe.case(m, 9, 'P 1 21/c 1', 92, .24, d=1.47)
    result = compare.compare(text, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    for program in ('shelxl', 'takanawa'):
        parsed = insfile.read((tmp_path / program / 'cmp.res').read_text())
        assert parsed.afix_groups[0].mn == 9
        assert parsed.afix_groups[0].d == pytest.approx(1.47)


@pytest.mark.parametrize('n', [6, 9])
def test_riding_h_after_fitted_ring(n, tmp_path):
    text, hkl = h_probe.make_case(False, n, 'P 1 21/c 1', 116)
    result = compare.compare(text, hkl, tmp_path / 'refine', mem='2g')
    assert not result.failures, compare.format_comparison(result)
    zero = text.replace('L.S. 60', 'L.S. 0')
    dirs = [tmp_path / name for name in ('shelxl_zero', 'takanawa_zero')]
    for path in dirs:
        path.mkdir()
        (path / 'job.ins').write_text(zero)
        (path / 'job.hkl').write_text(hkl)
    shelxl.run(dirs[0], 'job', flags=('-t1',), mem='2g', timeout=60)
    job.run(dirs[1] / 'job')
    reference, actual = [insfile.read((path / 'job.res').read_text()) for path in dirs]
    assert [g.mn for g in reference.afix_groups] == [g.mn for g in actual.afix_groups]
    uc = build.crystal_symmetry(reference).unit_cell()
    for a, b in zip(reference.atoms, actual.atoms):
        assert math.dist(uc.orthogonalize(tuple(c.written for c in a.site)),
                         uc.orthogonalize(tuple(c.written for c in b.site))) < .001


@pytest.mark.parametrize('n', [6, 9])
def test_riding_h_after_written_ring_can_be_refined_again(n, tmp_path):
    text, hkl = h_probe.make_case(False, n, 'P 1 21/c 1', 116)
    first = tmp_path / 'first'
    result = compare.compare(text, hkl, first, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    written = (first / 'takanawa' / 'cmp.res').read_text()
    parsed = insfile.read(written)
    assert parsed.afix_groups[0].mn == (9 if n == 9 else 66)
    assert any(c.written != 0 for c in parsed.atoms[6].site)
    result = compare.compare(written, hkl, tmp_path / 'second', mem='2g')
    assert not result.failures, compare.format_comparison(result)
