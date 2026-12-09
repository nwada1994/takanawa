"""Converged SADI comparisons using the stored calibration inputs."""
import argparse
import json
from pathlib import Path
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # Installs strict parameter audit on the shared comparator.
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):

    CASES = [('groups', x) for x in ('m2','m3','m4','overlap','different_sigma','defs')]
    CASES += [(where, x) for where in ('balanced','balanced_nonpolar') for x in ('m6','overlap')]
    CASES += [('chain_weak', x) for x in ('riding','special','eqiv')]


    def main():
        ap = argparse.ArgumentParser()
        ap.add_argument('--cycles', type=int, default=80)
        ap.add_argument('--cases', nargs='*')
        ap.add_argument('--dense', action='store_true')
        ap.add_argument('--seed', type=int, default=143)
        args = ap.parse_args()
        out = Path('out/sadi/micro_dense_%d' % args.seed if args.dense else 'out/sadi/micro_final')
        out.mkdir(parents=True, exist_ok=True)
        results = []
        for directory, name in CASES:
            case = directory+'_'+name
            if args.cases and case not in args.cases:
                continue
            source = Path('out/sadi')/directory/name
            text = (source/'t.ins').read_text(encoding='latin-1')
            hkl = (source/'t.hkl').read_text(encoding='latin-1')
            if args.dense:
                text = text.replace('SADI .002 ', 'SADI .02 ').replace('SADI .004 ', 'SADI .04 ')
                hkl = p.data(p.shelxl.edited(text, drop=p.DROP), dmin=1.1, seed=args.seed)
            text = p.shelxl.edited(text, ls_cycles=args.cycles, drop={'DAMP'}, add=['DAMP .7 15'])
            results.append(final.run_case(out, case, text, hkl, reuse=True))
            (out/'results.json').write_text(json.dumps(results, indent=2)+'\n')

    if __name__ == '__main__':
        main()
