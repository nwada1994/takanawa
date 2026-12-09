"""Audit saved DFIX observations without launching SHELXL.

The six-micro-unit value bound is a first-cycle diagnostic tolerance, not
the product's convergence acceptance criterion. Preserve the two explicit
inconclusive derivative diagnostics in the report.
"""
import argparse
import json
from pathlib import Path
import re

import probe_restraints_survey as survey


def check(output):
    names = ('weights','dang','statistics','semantics','fvar','history','chain',
             'fvar-derivatives','heldout')
    rows = {name:json.loads((output/(name+'.json')).read_text()) for name in names}
    expected = dict(zip(names,(6,6,8,11,8,3,5,6,4)))
    verified = set()
    for name,items in rows.items():
        assert len(items)==expected[name],(name,len(items))
        for item in items:
            case = item['summary']['case']
            directory = output/case
            assert survey.reusable(directory,(directory/'t.ins').read_text(encoding='latin-1'),
                                   (directory/'t.hkl').read_text(encoding='latin-1'),()),case
            assert item['summary']['n_restraints']==item['summary']['res_count'],case
            verified.add(case)
    for key in ('weights','dang'):
        for row in rows[key]:
            lst = (output/row['summary']['case']/'t.lst').read_text(encoding='latin-1')
            counts = re.search(r'before cycle\s+1 for\s+(\d+) data and\s+\d+ /\s*(\d+) parameters',lst)
            assert tuple(map(int,counts.groups()))==(row['n'],row['p'])
            assert row['predictions']['Q/n']['max_error']<6e-6,row['case']
            assert row['su']['data_nf']['n']>0
            assert row['su']['data_nf']['max_relative_error']<.01,row['case']
    for row in rows['history']:
        assert len(row['predictions']['current'])==4
        assert max(x['max_error'] for x in row['predictions']['current'])<6e-6
    for row in rows['statistics']:
        ratio = row['predictions']['n']/row['summary']['goof']
        g,rg = row['summary']['goof'],row['summary']['restrained_goof']
        assert (g-.0005)*ratio<=rg+.0005 and (g+.0005)*ratio>=rg-.0005,row['case']
        assert row['count']==row['summary']['res_count']
    for row in rows['heldout']:
        g = row['summary']['goof']
        low,high = row['implied_goof_interval']
        assert low<=g+.0005 and high>=g-.0005,row['case']
        assert sum(row['counts'].values())==row['summary']['res_count']
    for row in rows['fvar-derivatives'][:2]:
        assert abs(row['fv_predicted']-row['fv_printed'])<5e-6
        assert abs(row['su_predicted']/row['su_printed']-1)<.01
    result = dict(verified_cases=len(verified),files=expected,
                  unresolved=['riding re-idealization finite difference differs from the riding Jacobian',
                              'crowded special-position first-cycle values exceed print rounding'])
    (output/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('out/dfix'))
    check(parser.parse_args().output)
