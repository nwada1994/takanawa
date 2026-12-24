"""The probe files of probe_memory.py side by side: the largest resident memory (MiB) in each stage of a run.

    python scripts/dev/summarize_memory.py NAME=probe.json [NAME=probe.json ...]

One column for each file; one row for each stage, with the cycles and the final calculation of the su apart.  The number is the
highest that the process was (the high-water mark, on Linux: exact, see probe_memory.py) in a stage of that name.
"""
import json
import sys

ROWS = [
    ("read the reflections", "read_hklf4"),
    ("the model (build)", "build@refine_files"),
    ("Refinement.__init__ (the first normal-equations object)", "Refinement.__init__"),
    ("Refinement.evaluate (before the cycles)", "Refinement.evaluate"),
    ("a cycle: the rows, the product (normal_sums)", "normal_sums@run"),
    ("a cycle: the reduced matrix (reduced_equations)", "reduced_equations@run"),
    ("a cycle: the Cholesky factor (factorise)", "factorise@run"),
    ("a cycle: the inverse (Factor.inverse)", "Factor.inverse@run"),
    ("a cycle: the tables (_make_cycle_tables)", "Refinement._make_cycle_tables@run"),
    ("the whole of the cycles (Refinement.run)", "Refinement.run"),
    ("the difference Fourier (_difference_map)", "_difference_map"),
    ("the .fcf (_fcf_document, fcf.write)", "_fcf_document"),
    ("the final matrix: the rows, the product (normal_sums)", "normal_sums@final"),
    ("the final matrix: reduced_equations", "reduced_equations@final"),
    ("the final matrix: factorise", "factorise@final"),
    ("the final matrix: Factor.inverse", "Factor.inverse@final"),
    ("the final calculation (_final)", "_final"),
]


def peak_of(stages, key):
    label, _, where = key.partition("@")
    best = 0
    for e in stages:
        if "peak" not in e or e["label"] != label:
            continue
        inside_final = "_final" in e["path"].split("/")
        inside_run = "Refinement.run" in e["path"].split("/")
        if where == "final" and not inside_final or where == "run" and not inside_run:
            continue
        if where == "refine_files" and e["path"] != "refine_files/" + label:
            continue
        best = max(best, e["peak"])
    return best


def main():
    files = [arg.partition("=")[::2] for arg in sys.argv[1:]]
    runs = [(name, json.load(open(path))) for name, path in files]
    print("%-62s" % "stage (MiB, the highest the process was in it)" + "".join("%12s" % name for name, _ in runs))
    for title, key in ROWS:
        print("%-62s" % title + "".join("%12.0f" % (peak_of(r["stages"], key) / 2 ** 20) for _, r in runs))
    print("%-62s" % "the highest of the whole run" + "".join(
        "%12.0f" % (max(e["peak"] for e in r["stages"] if "peak" in e and e["depth"] == 0) / 2 ** 20) for _, r in runs))
    print("%-62s" % "the wall time of the run (s, with the probe)" + "".join("%12.0f" % r["wall"] for _, r in runs))


if __name__ == "__main__":
    main()
