"""Observe BOND output for fixed, special-position and rigid-group examples."""
from pathlib import Path
import io
import sys
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path('scripts/dev').resolve()))
import probe_bond_table as graph
import probe_afix_shapes_compare as rigid

base = graph.cases()['base'].replace('L.S. 0', 'L.S. 8').replace('DELU\n', '').replace('SIMU .004 .008 2\n', '')
hkl = graph.survey.probe.hkl_text(graph.survey.micro(), d_min=1., seed=14)
cases = {
    'one_fixed': (base.replace('0.142857143 0.133333333 0.125000000',
                               '10.142857143 10.133333333 10.125000000'), hkl),
    'both_fixed': (base.replace('0.142857143 0.133333333 0.125000000',
                                '10.142857143 10.133333333 10.125000000')
                   .replace('0.246428571 0.133333333 0.125000000',
                            '10.246428571 10.133333333 10.125000000'), hkl),
    'special': (base.replace('0.142857143 0.133333333 0.125000000', '0 0 0')
                .replace('0.246428571 0.133333333 0.125000000', '0.10 0 0'), hkl),
}
text, rhkl = rigid.case(5, 6, 'P -1', 31, .1)
cases['rigid'] = (shelxl.edited(text, add=['BOND']), rhkl)
text, rhkl = rigid.case(5, 9, 'P -1', 31, .1)
cases['rigid_size'] = (shelxl.edited(text, add=['BOND']), rhkl)
cases['special_matched'] = (cases['special'][0], graph.survey.probe.hkl_text(cases['special'][0], d_min=1., seed=14))
for name, (text, data) in cases.items():
    for program in ('shelxl', 'takanawa'):
        root = Path('out/bond-listing/su') / name / program
        root.mkdir(parents=True, exist_ok=True)
        (root / 't.ins').write_text(text)
        (root / 't.hkl').write_text(data)
        if program == 'shelxl':
            proc = shelxl.run(root.resolve(), 't', flags=('-t1',), mem='2g', timeout=300)
            print(name, program, proc.returncode, proc.stdout[-200:], flush=True)
        else:
            stream = io.StringIO()
            rc = job.run(root / 't', threads=1, stream=stream)
            print(name, program, rc, stream.getvalue()[-400:], flush=True)
