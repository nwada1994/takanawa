"""The Fourier data of a plain refinement are made once for one state of the structure (Refinement._fourier_data_at_scale): the
difference map, the .fcf and the R1 after merging take the same data."""

import numpy as np

from test_native_rows import refinement


def same(a, b):
    return all(np.array_equal(x, y) for x, y in ((a.indices, b.indices), (a.fo_sq, b.fo_sq), (a.sigma, b.sigma), (a.f0, b.f0)))


def test_the_data_of_one_state_are_made_once_and_those_of_the_next_are_made_again():
    r = refinement("2243923")
    r.run(2)
    r.evaluate()
    first = r.fourier_data()
    assert r.fourier_data() is first
    r1, n = r.r1_after_friedel_merging()
    assert (r1, n) == first.r1()
    # what was kept is what is made again
    ls, fo, xs, indices = r.ls, r.fourier_observations(), r.model.xray_structure, r.fourier_indices()
    assert same(first, r._fourier_data_made_at_scale(r.fcf_scale(), ls, fo, xs, indices))
    # another scale, or another structure (a cycle moves the atoms), gives other data
    assert r._fourier_data_at_scale(r.fcf_scale() * 1.01) is not first
    r.run(1)
    r.evaluate()
    after = r.fourier_data()
    assert after is not first and not same(after, first)
    assert same(after, r._fourier_data_made_at_scale(r.fcf_scale(), r.ls, r.fourier_observations(), r.model.xray_structure,
                                                     r.fourier_indices()))
