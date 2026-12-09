"""Bounded input audit; generated inputs and outputs stay in out/silent-audit.

Run with PYTHONPATH=src and the main checkout's Python. No product files change.
Each case runs synchronously. --shelxl uses the project's lock, -t1 and 2g.
Outputs are always regenerated: there is no cache or reuse of stale results.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

from takanawa import job, reflections
from takanawa.dev import shelxl
from takanawa.shelx import build, insfile, lexer, policy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/shelxl"))
import probe


# A vector is one slot unless its components are listed individually. Variadic
# names/free variables are one slot. OMIT has two distinct numeric forms.
ARGUMENTS = {
    "AFIX": "mn d sof U", "ANIS": "n names", "CELL": "wavelength a b c alpha beta gamma",
    "CGLS": "nls nrf nextra", "DAMP": "damp limse", "DANG": "d sigma pairs",
    "DELU": "s1 s2 names", "DFIX": "d sigma pairs", "DISP": "element fp fdp mu",
    "END": "", "EQIV": "code operation", "FEND": "", "FMAP": "code axis nl",
    "FRAG": "code a b c alpha beta gamma", "FVAR": "osf others",
    "GRID": "sl sa sd dl da dd", "HFIX": "mn U d names",
    "HKLF": "N s r11 r12 r13 r21 r22 r23 r31 r32 r33 sm m",
    "ISOR": "s st names", "L.S.": "nls nrf nextra", "LATT": "N",
    "LIST": "code multiplier", "MERG": "n", "OMIT": "s two_theta h k l",
    "PART": "n sof", "PLAN": "npeaks d1 d2", "REM": "text",
    "RESI": "class number alias", "RIGU": "s1 s2 names", "SADI": "sigma pairs",
    "SFAC": "elements", "SHEL": "lowres highres", "SIMU": "s st dmax names",
    "SIZE": "dx dy dz", "SYMM": "operation", "TEMP": "temperature", "TITL": "text",
    "UNIT": "contents", "WGHT": "a b c d e f", "ZERR": "Z sa sb sc salpha sbeta sgamma",
    **{kw: "output_arguments" for kw in policy.WARN},
}


def inventory():
    accepted = lexer.INSTRUCTIONS - policy.NOT_YET.keys() - policy.OUT_OF_SCOPE - {"ACTA"}
    assert accepted == ARGUMENTS.keys(), accepted ^ ARGUMENTS.keys()
    return {"commands": len(ARGUMENTS), "slots": sum(len(v.split()) for v in ARGUMENTS.values()),
            "arguments": ARGUMENTS}


def micro():
    lines = ["TITL silent input audit", "CELL .71073 14 15 16 90 90 90",
             "ZERR 2 .001 .001 .001 0 0 0", "LATT 1", "SFAC C O H",
             "DISP C 0 0 0", "DISP O 0 0 0", "DISP H 0 0 0",
             "UNIT 10 2 0", "L.S. 6", "WGHT .03 .5", "FVAR .8 .6"]
    sites = [(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18),
             (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)]
    for i, site in enumerate(sites):
        u = (.025 + i*.003, .035 + i*.002, .045 - i*.002,
             .002 + i*.001, .003 - i*.001, -.001 + i*.001)
        lines.append("%s%d %d %s 11 %s =\n %s" % (
            "C" if i < 5 else "O", i+1, 1 if i < 5 else 2,
            " ".join("%.9f" % (v/d) for v, d in zip(site, (14, 15, 16))),
            " ".join("%.6f" % v for v in u[:2]),
            " ".join("%.6f" % v for v in u[2:])))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def add(text, *lines):
    return text.replace("FVAR .8 .6\n", "\n".join(lines) + "\nFVAR .8 .6\n")


def cases():
    """At most three hypotheses per argument family; controls share a family."""
    base = micro()
    out = {"base": (base, None)}
    instructions = {
        "dfix": "DFIX 1.6 .02 C1 C2",
        "dang": "DANG 1.6 .02 C1 C2",
        "dfix_negative": "DFIX -1.0 .02 C1 C2",
        "dfix_fvar": "DFIX 21.5 .02 C1 C2",
        "dang_negative": "DANG -1.0 .02 C1 C2",
        "dang_fvar": "DANG 21.5 .02 C1 C2",
        "eqiv": "EQIV $1 1+X,Y,Z\nDFIX 1.6 .02 C1 C2_$1",
        "eqiv_undefined": "DFIX 1.6 .02 C1 C2_$1",
        "eqiv_duplicate": "EQIV $1 X,Y,Z\nEQIV $1 1+X,Y,Z\nDFIX 1.6 .02 C1 C2_$1",
        "eqiv_forward": "DFIX 1.6 .02 C1 C2_$1\nEQIV $1 X,Y,Z",
        "sadi_even": "SADI .02 C1 C2 C3 C4",
        "sadi_odd": "SADI .02 C1 C2 C3 C4 C5",
        "isor": "ISOR .1 .2",
        "isor_element": "ISOR .1 .2 $O",
        "isor_named": "ISOR .1 .2 O6",
        "isor_atom_sym": "EQIV $1 1+X,Y,Z\nISOR .1 .2 C1_$1",
        "isor_atom": "ISOR .1 .2 C1",
        "simu": "SIMU .04 .08",
        "simu_element": "SIMU .04 .08 $O",
        "simu_named": "SIMU .04 .08 O6",
        "delu": "DELU .01 .02",
        "delu_element": "DELU .01 .02 $O",
        "delu_named": "DELU .01 .02 O6",
        "rigu": "RIGU .004 .008",
        "rigu_element": "RIGU .004 .008 $O",
        "rigu_named": "RIGU .004 .008 O6",
        "isor_zero": "ISOR 0 .2",
        "simu_zero": "SIMU 0 .08",
        "delu_zero": "DELU 0 .02",
        "rigu_zero": "RIGU 0 .008",
        "range": "SADI .02 C1 > C4",
        "range_reverse": "SADI .02 C4 < C1",
        "range_chain": "SADI .02 C1 > C2 C4",
        "range_explicit": "SADI .02 C1 C2 C3 C4",
        "last": "SADI .02 C1 > LAST",
        "star": "DFIX_* 1.6 .02 C1 C2",
        "class_missing": "DFIX_X 1.6 .02 C1 XX",
        "list_extra": "LIST 4 99",
        "list": "LIST 4",
        "fmap_badword": "FMAP 2 garbage\nPLAN 3",
        "fmap": "FMAP 2\nPLAN 3",
        "fmap_extra": "FMAP 2 0 53 99\nPLAN 3",
        "plan_negative": "FMAP 2\nPLAN -3",
        "plan_d2": "FMAP 2\nPLAN 3 0 9",
        "plan_d1": "FMAP 2\nPLAN 3 2.3 3",
        "size": "SIZE .1 .2 .3",
        "isor_last": "ISOR .1 .2 C3 > LAST",
        "isor_range": "ISOR .1 .2 C1 > C4",
        "isor_reverse": "ISOR .1 .2 C4 < C1",
        "isor_chain": "ISOR .1 .2 C1 > C2 C4",
        "isor_explicit": "ISOR .1 .2 C1 C2 C3 C4",
        "delu_atom_sym": "EQIV $1 1+X,Y,Z\nDELU .01 .02 C1 C2_$1",
        "delu_atom": "DELU .01 .02 C1 C2",
    }
    for name, instruction in instructions.items():
        out[name] = (add(base, instruction), None)
    # Residue scope: named, no-name, class, wildcard, and explicit cross-residue range.
    res = base.replace("C1 1 ", "RESI X 1\nC1 1 ").replace("C3 1 ", "RESI X 2\nC3 1 ")
    for name, line in {
        "isor_residue": "ISOR_1 .1 .2", "isor_residue_named": "ISOR_1 .1 .2 C1 C2",
        "isor_class": "ISOR_X .1 .2", "isor_star": "ISOR_* .1 .2",
        "dfix_class_missing": "DFIX_X 1.6 C1 C2",
        "dfix_residue": "DFIX_1 1.6 C1 C2",
        "cross_range": "SADI .02 C1_1 > C4_2",
        "cross_explicit": "SADI .02 C1_1 C2_1 C3_2 C4_2",
    }.items():
        out[name] = (add(res, line), None)
    out["res_base"] = (res, None)
    out["isor_cross_range"] = (add(res, "ISOR .1 .2 C1_1 > C4_2"), None)
    out["isor_cross_explicit"] = (add(res, "ISOR .1 .2 C1_1 C2_1 C3_2 C4_2"), None)
    out["resi_alias_used"] = (add(res.replace("RESI X 1", "RESI X 1 3"),
        "DFIX_2 1.6 .02 C3 C1_+"), None)
    # Connectivity families: PART filtering and a translation across the cell.
    split = base.replace("C1 1 ", "PART 1\nC1 1 ").replace("C2 1 ", "PART 2\nC2 1 ").replace("C3 1 ", "PART 0\nC3 1 ")
    cross = base.replace("C1 1 0.142857143", "C1 1 0.98").replace("C2 1 0.246428571", "C2 1 0.08")
    for kw, values in (("DELU", ".01 .02"), ("RIGU", ".004 .008"), ("SIMU", ".04 .08")):
        for suffix, source in (("part", split), ("boundary", cross)):
            out[kw.lower() + "_" + suffix] = (add(source, kw + " " + values + " C1 C2"),
                probe.hkl_text(source, d_min=1.2, seed=17) if suffix == "boundary" else None)
    for name, atom in (("sym_res_first", "C2_1_$1"), ("sym_op_first", "C2_$1_1")):
        out[name] = (add(res, "EQIV $1 1+X,Y,Z", "DFIX_1 15 .02 C1 " + atom), None)
    for name, old, new in [
        ("hkl_scale", "HKLF 4", "HKLF 4 2"),
        ("hkl_identity", "HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1"),
        ("hkl_sm", "HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1 2"),
        ("omit_s", "WGHT .03 .5", "WGHT .03 .5\nOMIT -1 60"),
        ("shel", "WGHT .03 .5", "WGHT .03 .5\nSHEL 5 1.5"),
        ("merg3", "WGHT .03 .5", "WGHT .03 .5\nMERG 3"),
        ("wght_default", "WGHT .03 .5", "WGHT"),
        ("ls_negative", "L.S. 6", "L.S. -6"),
        ("ls_none", "L.S. 6", ""),
        ("cgls", "L.S. 6", "CGLS 6"),
        ("damp_zero", "L.S. 6", "L.S. 6\nDAMP 0 0"),
        ("fvar_negative", "FVAR .8 .6", "FVAR -.8 .6"),
        ("resi_alias", "RESI X 1", "RESI X 1 2"),
    ]:
        source = res if name == "resi_alias" else base
        out[name] = (source.replace(old, new), None)
    # Fixed-format and lexical controls; no SHELXL outputs are used as inputs.
    hkl = probe.hkl_text(base, d_min=1.2, seed=17)
    hlines = hkl.splitlines()
    out["hkl_terminator"] = (base, hkl + hlines[0] + "\n")
    out["hkl_batch"] = (base, "\n".join(s[:28] + "  -1" for s in hlines) + "\n")
    out["hkl_integer"] = (base, "\n".join(
        s[:12] + "%8d%8d" % (round(float(s[12:20])), round(float(s[20:28])))
        for s in hlines) + "\n")
    out["hkl_decimal_control"] = (base, "\n".join(
        s[:12] + "%8.2f%8.2f" % (round(float(s[12:20])), round(float(s[20:28])))
        for s in hlines) + "\n")
    out["continuation_blank"] = (base.replace("WGHT .03 .5", "WGHT .03 =\n\n .5"), None)
    out["lexical"] = (base.replace("WGHT .03 .5", "wGhT .03 = ! continued\n .5 ! weights\nREM audit\n\n"), None)
    out["numeric_d"] = (base.replace("FVAR .8 .6", "FVAR 8D-1 6d-1"), None)
    out["list_after_hklf"] = (base.replace("HKLF 4\nEND", "HKLF 4\nLIST 4\nEND"), None)
    out["list_after_end"] = (base.replace("END\n", "END\nLIST 4\n"), None)
    out["list6_extra"] = (add(base, "LIST 6 99"), None)
    noncentric = base.replace("LATT 1", "LATT -1").replace("UNIT 10 2 0", "UNIT 5 1 0").replace("DISP O 0 0 0", "DISP O 0 3 0")
    noncentric_hkl = probe.hkl_text(noncentric, d_min=1.2, seed=23)
    out["merg_noncentric2"] = (add(noncentric, "MERG 2"), noncentric_hkl)
    out["merg_noncentric3"] = (add(noncentric, "MERG 3"), noncentric_hkl)
    out["merg_noncentric3_long"] = (add(noncentric.replace("L.S. 6", "L.S. 30"), "MERG 3"), noncentric_hkl)
    for kw, values in (("DELU", ".01 .02"), ("RIGU", ".004 .008"), ("SIMU", ".04 .08")):
        out[kw.lower() + "_boundary_ls0"] = (add(cross.replace("L.S. 6", "L.S. 0"),
            kw + " " + values + " C1 C2"), probe.hkl_text(cross, d_min=1.2, seed=17))
    out["coded_half_valid"] = (base.replace("FVAR .8 .6", "FVAR .8 .6 1.1").replace(
        "11 0.025000", "-25 0.025000", 1).replace("L.S. 6", "L.S. 0"), None)
    for name, code in (("minus_one", "-11"), ("fixed_zero", "10"),
                       ("fv_zero", "20"), ("fv_minus_zero", "-20"),
                       ("half15", "15"), ("half25", "25")):
        out["coded_" + name] = (base.replace("11 0.025000", code + " 0.025000", 1), None)
    # Hydrogen routes use the existing public synthetic fixture, with matching data.
    hydrogen = probe.ins_text(ls_cycles=0)
    hydrogen_hkl = probe.hkl_text(hydrogen, d_min=1.2, seed=19)
    for name, old, new in (("h_base", "AFIX 137", "AFIX 137"),
                          ("h_n0", "AFIX 137", "AFIX 130"),
                          ("h_n1", "AFIX 137", "AFIX 131"),
                          ("h_n2", "AFIX 137", "AFIX 132"),
                          ("h_temp", "L.S. 0", "TEMP -100\nL.S. 0"),
                          ("h_distance", "AFIX 137", "AFIX 137 1.1"),
                          ("h_overrides", "AFIX 137", "AFIX 137 0 10.5 -1.2")):
        # Wrap the fixture's long atom lines before sending it to SHELXL.
        lines = []
        for line in hydrogen.replace(old, new).splitlines():
            words = line.split()
            if len(line) > 80:
                lines.extend([" ".join(words[:8]) + " =", " " + " ".join(words[8:])])
            else:
                lines.append(line)
        out[name] = ("\n".join(lines) + "\n", hydrogen_hkl)
    for kw in sorted(policy.WARN):
        out["warn_" + kw.lower()] = (add(base, kw), None)
    return out, hkl


def digest(text):
    return hashlib.sha256(text.encode("latin-1")).hexdigest()


def proxy_snapshot(text):
    parsed = insfile.read(text)
    verdict = policy.check(parsed)
    row = dict(errors=verdict.errors, warnings=verdict.warnings)
    if verdict.errors:
        return row
    model = build.build(text)
    row.update(unsupported=model.unsupported, notes=model.notes, proxies={})
    for attr in sorted(a for a in dir(model.restraints_manager) if a.endswith("_proxies")):
        proxies = getattr(model.restraints_manager, attr)
        if proxies is None:
            continue
        entries = []
        for p in proxies:
            entry = {}
            for key in ("i_seqs", "distance_ideal", "weight", "weights", "rt_mx_ji", "sym_ops"):
                if not hasattr(p, key):
                    continue
                value = getattr(p, key)
                if value is None:
                    entry[key] = None
                elif key in ("distance_ideal", "weight"):
                    entry[key] = value
                elif key == "rt_mx_ji":
                    entry[key] = None if value is None else str(value)
                else:
                    entry[key] = [str(v) if key == "sym_ops" else list(v) if isinstance(v, tuple) else v for v in value]
            entries.append(entry)
        row["proxies"][attr] = entries
    return row


REFLECTION_ROW = re.compile(r"\s*-?\d+\s+-?\d+\s+-?\d+\s")


def reflection_rows(text):
    """The rows of the reflection loop of a .fcf: the lines after the _refln_ tags that
    begin with three indices, as takanawa and shelxl write them (LIST 4 and LIST 6).

    A file with only the header, or with the tags and no row, has none. Blank lines and
    lines that begin with '#' are ignored wherever they fall, as CIF ignores them in a
    loop: they do not end the loop and they are not rows.

    Known limit, pinned by the tests: only the three indices are checked, so a line such
    as `1 0 0 garbage` counts as a row. fcf_state asks only whether there is any row.
    """
    lines = [line for line in text.split("\n") if line.strip() and not line.lstrip().startswith("#")]
    for i, line in enumerate(lines):
        if line.strip() == "_refln_index_h":
            j = i
            while j < len(lines) and lines[j].strip().startswith("_refln_"):
                j += 1
            rows = 0
            for data in lines[j:]:
                if not REFLECTION_ROW.match(data):
                    break
                rows += 1
            return rows
    return 0


def fcf_record(text):
    """What summarize keeps of one .fcf: whether it has any text, how many reflections it
    has, and its hash only when it has reflections.

    job.run leaves name.fcf empty when the FCF cannot be written, though the refinement is
    still reported, and a header-only file has no reflection. Neither is hashed.
    """
    record = dict(fcf_nonempty=bool(text.strip()), fcf_reflections=reflection_rows(text))
    if record["fcf_nonempty"] and record["fcf_reflections"]:
        record["fcf_sha256"] = digest(text)
    return record


def summarize(directory, stdout):
    res_path, lst_path = directory / "t.res", directory / "t.lst"
    res = res_path.read_text(encoding="latin-1") if res_path.exists() else ""
    lst = lst_path.read_text(encoding="latin-1") if lst_path.exists() else ""
    listing = shelxl.read_listing(lst)
    row = dict(res_nonempty=bool(res.strip()), errors=listing.errors,
               goof=listing.goof, wr2=listing.wr2, n_data=listing.n_all,
               n_restraints=listing.n_restraints,
               diagnostics=[s.strip() for s in stdout.splitlines() if "**" in s or "note:" in s])
    if res.strip():
        parsed = insfile.read(res)
        row["atoms"] = {a.label: [c.written for c in a.site + (a.sof,) + a.u] for a in parsed.atoms}
        row["fvar"] = parsed.fvar
        row["q_lines"] = [r.text for r in parsed.records if r.kind == lexer.AFTER_END and re.match(r"Q\d+\s", r.text)]
        row["res_count"] = re.findall(r"parameters refined using\s+(\d+) restraints", res)
    if (directory / "t.fcf").exists():
        row.update(fcf_record((directory / "t.fcf").read_text(encoding="latin-1")))
    return row


def run_case(output, name, text, hkl, run_shelxl):
    if any(len(line) > 80 for line in text.splitlines()):
        raise ValueError("Probe input exceeds SHELXL's 80-character line limit: " + name)
    directory = output / name
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "result.json").unlink(missing_ok=True)
    row = dict(case=name, ins_sha256=digest(text), hkl_sha256=digest(hkl))
    try:
        row["build"] = proxy_snapshot(text)
    except Exception as e:
        row["build_exception"] = "%s: %s" % (type(e).__name__, e)
    for engine in (("takanawa", "shelxl") if run_shelxl else ("takanawa",)):
        target = directory / engine
        target.mkdir(exist_ok=True)
        for path in target.glob("t.*"):
            path.unlink()
        (target / "t.ins").write_text(text, encoding="latin-1")
        (target / "t.hkl").write_text(hkl, encoding="latin-1")
        if engine == "takanawa":
            stream = io.StringIO()
            returncode = job.run(str(target / "t"), threads=1, stream=stream)
            stdout = stream.getvalue()
        else:
            result = shelxl.run(target.resolve(), "t", flags=("-t1",), mem="2g", timeout=180)
            stdout, returncode = result.stdout + result.stderr, result.returncode
        (target / "stdout.txt").write_text(stdout)
        if returncode != 0:
            raise RuntimeError("%s launcher failed: %s" % (engine, stdout))
        row[engine] = summarize(target, stdout)
        row[engine]["returncode"] = returncode
        row[engine]["finished"] = "Total elapsed time:" in stdout
        # Explicitly keep rejected inputs separate from completed refinements.
        row[engine]["outcome"] = "refinement" if row[engine]["res_nonempty"] and row[engine]["goof"] is not None else "rejected_or_incomplete"
        if not row[engine]["finished"]:
            raise RuntimeError("%s output incomplete in %s" % (engine, target))
    (directory / "result.json").write_text(json.dumps(row, indent=2) + "\n")
    print(json.dumps({"case": name, **{e: {k: row[e].get(k) for k in ("outcome", "n_restraints", "res_count", "goof", "diagnostics")} for e in ("takanawa", "shelxl") if e in row}}), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*")
    parser.add_argument("--shelxl", action="store_true")
    parser.add_argument("--inventory", action="store_true")
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--output", type=Path, default=ROOT / "out/silent-audit")
    args = parser.parse_args()
    if args.inventory:
        print(json.dumps(inventory(), indent=2))
        return
    definitions, hkl = cases()
    if args.report:
        report(args.output, definitions, hkl)
        return
    names = args.names or list(definitions)
    unknown = set(names) - definitions.keys()
    if unknown:
        parser.error("unknown cases: %s" % sorted(unknown))
    args.output.mkdir(parents=True, exist_ok=True)
    rows = [run_case(args.output, name, definitions[name][0], definitions[name][1] or hkl, args.shelxl) for name in names]
    (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")


def compare_pair(rows, a, b):
    """Compare the takanawa results of two cases, or say why they cannot be compared.

    A pair with a missing or stale case is reported as not comparable rather than
    skipped, so a gap in the saved results cannot pass as a difference of zero.
    """
    missing = [name for name in (a, b) if name not in rows]
    if missing:
        return dict(pair=[a, b], comparable=False,
                    reasons=["missing or stale result: " + ", ".join(missing)])
    return dict(pair=[a, b], **compare_rows(rows[a]["takanawa"], rows[b]["takanawa"]))


def reread_legacy_fcf(row, directory):
    """Give a takanawa result saved before fcf_reflections was recorded the FCF record that
    summarize writes now, read from the t.fcf kept beside it.

    Such a result cannot tell a blank or header-only FCF from a usable one. An older
    result hashed its FCF whatever the file held, and an intermediate one hashed any FCF
    that was not blank. Both are read again here. Without the file, the saved hash cannot
    be judged, and the result is marked unjudged.
    """
    if "fcf_reflections" in row:
        return
    path = directory / "t.fcf"
    if path.exists():
        row.pop("fcf_sha256", None)
        row.update(fcf_record(path.read_text(encoding="latin-1")))
    elif "fcf_sha256" in row:
        row["fcf_unjudged"] = True


def fcf_state(row):
    """'missing', 'unjudged', 'empty', 'no reflections' or 'present' for the FCF of one
    takanawa result.

    A result saved before fcf_nonempty was recorded hashed its empty FCF, so the hash
    of the empty text counts as empty too.
    """
    if row.get("fcf_unjudged"):
        return "unjudged"
    if row.get("fcf_nonempty") is False or row.get("fcf_sha256") == digest(""):
        return "empty"
    if row.get("fcf_reflections") == 0:
        return "no reflections"
    return "present" if "fcf_sha256" in row else "missing"


def compare_rows(first, second):
    """Compare two takanawa results of one pair, or list why they are not comparable.

    Each side must finish a refinement with atoms and an FCF that has reflections, and
    both must list the same atoms with arrays of the same lengths. Otherwise the maximum
    over the common atoms could be 0 for a rejected input, and two missing, empty or
    header-only FCFs would compare equal (None == None, or the hash of the empty text).
    """
    reasons = []
    for side, row in (("first", first), ("second", second)):
        if not row.get("finished") or row.get("outcome") != "refinement":
            reasons.append("%s side is %s, not a finished refinement" % (side, row.get("outcome")))
        if not row.get("atoms"):
            reasons.append("%s side has no atoms" % side)
        state = fcf_state(row)
        if state == "missing":
            reasons.append("%s side has no FCF" % side)
        elif state == "unjudged":
            reasons.append("%s side: legacy row without fcf file; re-run summarize" % side)
        elif state == "empty":
            reasons.append("empty fcf on %s side" % side)
        elif state == "no reflections":
            reasons.append("fcf without reflections on %s side" % side)
    x, y = first.get("atoms", {}), second.get("atoms", {})
    if x and y:
        if set(x) != set(y):
            reasons.append("atom sets differ: %s and %s" % (sorted(x), sorted(y)))
        for k in sorted(set(x) & set(y)):
            if not x[k] or len(x[k]) != len(y[k]):
                reasons.append("array lengths differ for %s: %d and %d" % (k, len(x[k]), len(y[k])))
    if reasons:
        return dict(comparable=False, reasons=reasons)
    differences = [abs(v - w) for k in sorted(x) for v, w in zip(x[k], y[k])]
    return dict(comparable=True, max_atom_value_difference=max(differences),
                fcf_equal=first["fcf_sha256"] == second["fcf_sha256"])


def report(output, definitions, hkl):
    """Read only outputs whose recorded inputs match the current definitions."""
    rows, stale, missing = {}, [], []
    for name, (text, data) in definitions.items():
        path = output / name / "result.json"
        if not path.exists():
            missing.append(name)
            continue
        row = json.loads(path.read_text())
        if row["ins_sha256"] != digest(text) or row["hkl_sha256"] != digest(data or hkl):
            stale.append(name)
            continue
        reread_legacy_fcf(row["takanawa"], output / name / "takanawa")
        rows[name] = row
    pairs = [("isor_element", "isor_named"), ("isor_residue", "isor_residue_named"),
             ("dfix", "eqiv_undefined"), ("dfix", "eqiv_duplicate"),
             ("sadi_even", "sadi_odd"), ("base", "dfix_negative"),
             ("delu_atom", "delu_part"), ("delu_atom", "delu_atom_sym"),
             ("isor_cross_range", "isor_cross_explicit"),
             ("list", "list_extra"), ("base", "list_after_hklf")]
    comparisons = [compare_pair(rows, a, b) for a, b in pairs]
    summary = dict(inventory=inventory(), n_cases=len(rows),
                   shelxl_cases=sum("shelxl" in r for r in rows.values()),
                   missing=missing, stale=stale, comparisons=comparisons,
                   outcomes={n: {e: {k: row[e].get(k) for k in ("outcome", "diagnostics", "n_restraints", "res_count", "goof")}
                                 for e in ("takanawa", "shelxl") if e in row} for n, row in rows.items()})
    (output / "audit-report.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k not in ("inventory", "outcomes")}, indent=2))


if __name__ == "__main__":
    main()
