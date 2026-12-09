"""Where the Fo > 4 sigma count of COD 1572657 differs: takanawa's merged Fo^2 and sigma
against shelxl's LIST 4 .fcf (out/i1-count/list4), reflection by reflection.

takanawa's values come from reflections.prepare (the merge that refine_files uses), in
double precision.  shelxl's LIST 4 .fcf writes Fo^2 and sigma(Fo^2) to two decimals, so
its margin Fo^2 - 2 sigma is good to about 0.015.  Each reflection is keyed by its
symmetry class (the largest (l, k, h), as shelxl writes it), so the two lists line up.

Prints a summary and a table of the reflections nearest the threshold.  Writes the full
table to out/i1-count/boundary/table.tsv.

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_boundary.py
"""

import sys
from pathlib import Path

import numpy as np

from takanawa import reflections
from takanawa.shelx import build, insfile

ROOT = Path(__file__).resolve().parents[2]
NAME = "1572657"
TAK_INS = ROOT / "out" / "i1-count" / "compare" / "takanawa" / (NAME + ".ins")
HKL = ROOT / "out" / "i1-count" / "compare" / "takanawa" / (NAME + ".hkl")
LIST4 = ROOT / "out" / "i1-count" / "list4" / (NAME + ".fcf")
OUT = ROOT / "out" / "i1-count" / "boundary"


def takanawa_merged(ins_text, hkl_text):
    """(raw, merged array, report, space group) exactly as refine_files builds them."""
    parsed = insfile.read(ins_text)
    model = build.build(ins_text)
    cs = build.crystal_symmetry(parsed)
    raw = reflections.read_hklf4(hkl_text, cs)
    merged, report = reflections.prepare(raw, model.wavelength,
                                         reflections.options_for(model))
    return raw, merged, report, cs.space_group()


def read_list4(path):
    """{(h, k, l): (Fc^2, Fo^2, sigma)} from a LIST 4 .fcf (two decimals)."""
    rows = {}
    for line in Path(path).read_text(encoding="latin-1").splitlines():
        parts = line.split()
        if len(parts) != 7 or parts[-1] != "o":
            continue
        try:
            hkl = tuple(int(v) for v in parts[:3])
            fc2, fo2, sig = (float(v) for v in parts[3:6])
        except ValueError:
            continue
        rows[hkl] = (fc2, fo2, sig)
    return rows


def main(argv):
    OUT.mkdir(parents=True, exist_ok=True)
    raw, merged, report, sg = takanawa_merged(TAK_INS.read_text(encoding="latin-1"),
                                              HKL.read_text(encoding="latin-1"))
    print("raw %d, merged %d, R(int) %s, anomalous %s" % (
        raw.size(), merged.size(), report.r_int, report.anomalous_flag))

    def key(h):
        return reflections.representative(tuple(int(v) for v in h), sg, friedel=True)

    # takanawa, merged: class -> (Fo^2, sigma)
    tk = {}
    for h, fo2, sig in zip(merged.indices(), merged.data(), merged.sigmas()):
        k = key(h)
        assert k not in tk, ("two merged reflections in one class", k)
        tk[k] = (float(fo2), float(sig))

    # raw measurements per class
    raw_by_key = {}
    for h, fo2, sig in zip(raw.indices(), raw.data(), raw.sigmas()):
        raw_by_key.setdefault(key(h), []).append((float(fo2), float(sig)))

    sh = read_list4(LIST4)
    sh_by_key = {}
    for hkl, value in sh.items():
        k = key(hkl)
        assert k not in sh_by_key, ("two LIST 4 rows in one class", hkl, k)
        sh_by_key[k] = (hkl, value)

    only_tk = set(tk) - set(sh_by_key)
    only_sh = set(sh_by_key) - set(tk)
    print("classes: takanawa %d, shelxl LIST 4 %d, only takanawa %d, only shelxl %d" % (
        len(tk), len(sh_by_key), len(only_tk), len(only_sh)))

    common = sorted(set(tk) & set(sh_by_key))
    tk_fo = np.array([tk[k][0] for k in common])
    tk_sig = np.array([tk[k][1] for k in common])
    sh_fo = np.array([sh_by_key[k][1][1] for k in common])
    sh_sig = np.array([sh_by_key[k][1][2] for k in common])
    d_fo = tk_fo - sh_fo
    d_sig = tk_sig - sh_sig
    print("Fo^2: max |takanawa - shelxl| %.6f, over 0.005 in %d" % (
        np.abs(d_fo).max(), int((np.abs(d_fo) > 0.005 + 1e-9).sum())))
    print("sigma: max |takanawa - shelxl| %.6f, over 0.005 in %d" % (
        np.abs(d_sig).max(), int((np.abs(d_sig) > 0.005 + 1e-9).sum())))

    m_t = tk_fo - 2 * tk_sig
    m_s = sh_fo - 2 * sh_sig
    gt_t = m_t > 1e-9 * np.abs(tk_fo)
    gt_s = m_s > 1e-9 * np.abs(sh_fo)
    print("Fo > 4 sigma by the rule of stats.py on these values: takanawa %d, shelxl (2 decimals) %d" % (
        int(gt_t.sum()), int(gt_s.sum())))
    print("classes where the two disagree: %d" % int((gt_t != gt_s).sum()))

    # table of the reflections near the threshold (takanawa's |margin| < 0.1)
    order = np.argsort(np.abs(m_t))
    lines = ["key\tshelxl_hkl\tn_raw\tfo2_t\tsig_t\tmargin_t\tfo2_s\tsig_s\tmargin_s\tgt_t\tgt_s\traw"]
    for i in order:
        if abs(m_t[i]) >= 0.1:
            break
        k = common[i]
        raws = raw_by_key.get(k, [])
        lines.append("%s\t%s\t%d\t%.6f\t%.6f\t%+.6f\t%.2f\t%.2f\t%+.4f\t%s\t%s\t%s" % (
            k, sh_by_key[k][0], len(raws), tk_fo[i], tk_sig[i], m_t[i],
            sh_fo[i], sh_sig[i], m_s[i], gt_t[i], gt_s[i],
            " ".join("(%.2f,%.2f)" % r for r in raws)))
    (OUT / "table.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:25]))

    # every class: the full table for later checks
    full = ["key\tshelxl_hkl\tn_raw\tfo2_t\tsig_t\tfo2_s\tsig_s\tgt_t\tgt_s"]
    for i, k in enumerate(common):
        full.append("%s\t%s\t%d\t%.6f\t%.6f\t%.2f\t%.2f\t%s\t%s" % (
            k, sh_by_key[k][0], len(raw_by_key.get(k, [])), tk_fo[i], tk_sig[i],
            sh_fo[i], sh_sig[i], gt_t[i], gt_s[i]))
    (OUT / "all.tsv").write_text("\n".join(full) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
