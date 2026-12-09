"""Adjustment-only inversion twin difference-map probe."""
from pathlib import Path
import os
import numpy as np
from takanawa import refine, fourier_data
from probe_twin_synth import case
from takanawa.dev import compare
from takanawa.shelx import policy

ins, hkl = case(79, .3)
ins = ins.replace('TWIN\n', 'FMAP 2\nPLAN 20\nTWIN\n')
policy._check_twin = lambda *args: None
variant = os.environ.get('TWIN_MAP_VARIANT', 'baseline')
if variant != 'baseline':
    original = refine.Refinement._fourier_data_at_scale
    def trial(self, scale):
        fo = self.ls.observations.fo_sq
        xs = self.model.xray_structure
        idx = fo.indices()
        full, zero = fourier_data.structure_factors(idx, fo.crystal_symmetry(), xs, held=self._held)
        mate, _ = fourier_data.structure_factors([tuple(-v for v in h) for h in idx], fo.crystal_symmetry(), xs, held=self._held)
        raw, opposite = np.abs(full)**2, np.abs(mate)**2
        frac = self.twin_components[0].value
        observed = np.asarray(fo.data(), dtype=float) / scale
        mixed = (1-frac)*raw + frac*opposite
        if variant == 'sigma':
            data = original(self, scale)
            data.sigma *= 1 - frac
            return data
        if variant == 'literature_fraction':
            corrected = observed * raw / mixed * (1-frac)
        elif variant == 'subtract':
            corrected = (observed - frac*opposite) / (1-frac)
        elif variant == 'residual':
            corrected = raw + observed - mixed
        else:
            raise ValueError(variant)
        # Preserve the observed merging weights while changing the corrected Fo².
        effective = np.divide(observed * raw, corrected, out=np.full_like(raw, np.inf), where=corrected != 0)
        return fourier_data.build(idx, fo.crystal_symmetry(), fo.data(), fo.sigmas(), effective, np.abs(zero), scale)
    refine.Refinement._fourier_data_at_scale = trial
result = compare.compare(ins, hkl, Path('out/inversion-twin/map-' + variant), mem='2g')
print(compare.format_comparison(result))
