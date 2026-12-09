"""Compare saved restraint observations with public classes and simple formulas.

This script runs no SHELXL. Run survey cases first. The recorded comparisons
are scalar definitions, not proof of correct gradients or convergence.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import re

import probe_restraints_survey as survey
import numpy as np
from cctbx import adp_restraints, geometry_restraints
from cctbx.array_family import flex
from takanawa.shelx import build


def table(text, which=0):
    blocks = text.split(" Disagreeable restraints before cycle")[1:]
    if not blocks:
        return []
    block = blocks[which].split(" Summary of restraints applied")[0]
    rows = []
    for line in block.splitlines():
        fields = line.split()
        try:
            at = next(i for i,v in enumerate(fields) if v[0].isalpha())
            values = list(map(float,fields[:at]))
        except (StopIteration, ValueError):
            continue
        if len(values) in (2,4):
            rows.append(dict(kind=fields[at],labels=fields[at+1:],
                             error=values[-2],sigma=values[-1],values=values))
    return rows


def summary(text):
    blocks = text.split(" Summary of restraints applied in cycle")[1:]
    result = []
    for block in blocks:
        names = re.search(r"\n\s+(ANTIBUMP[^\n]+)",block).group(1).split()
        n = list(map(int,re.search(r"\n\s+Number([^\n]+)",block).group(1).split()))
        sig = list(map(float,re.search(r"\n\s+rms sigma([^\n]+)",block).group(1).split()))
        dev = list(map(float,re.search(r"\n\s+rms deviation([^\n]+)",block).group(1).split()))
        result.append({k:dict(n=a,sigma=b,rms=c) for k,a,b,c in zip(names,n,sig,dev) if a})
    return result


def volume(points):
    return float(np.linalg.det(np.asarray(points[1:])-points[0]))


def definitions(directory):
    xs = build.build(survey.micro()).xray_structure
    sites = np.array(xs.sites_cart())
    uc = xs.unit_cell()
    u = list(xs.scatterers().extract_u_cart(uc))
    labels = list(xs.scatterers().extract_labels())
    def indices(names):
        return [labels.index(v) for v in names]
    def distance(a,b):
        return float(np.linalg.norm(sites[a]-sites[b]))
    checks = []
    for name in ("dfix","dang","chiv","chiv_target","delu","simu","isor","rigu","same","bump","sump","flat4","flat5","sadi3","sadi4"):
        text = (directory/name/"t.lst").read_text(encoding="latin-1")
        rows = table(text)
        comparisons = []
        for row in rows:
            kind,names = row["kind"],row["labels"]
            calc = None
            if kind in ("DFIX","DANG","BUMP"):
                a,b = indices(names)
                calc = distance(a,b)-row["values"][1]
            elif kind == "CHIV":
                points = sites[indices(names)]
                obj = geometry_restraints.chirality(tuple(map(tuple,points)),row["values"][1],False,1.)
                calc = obj.volume_model-row["values"][1]
            elif kind == "DELU":
                a,b = indices(names)
                obj = adp_restraints.rigid_bond((tuple(sites[a]),tuple(sites[b])),(u[a],u[b]),1.)
                calc = obj.delta_z()
            elif kind == "SIMU":
                component = {"U11":0,"U22":1,"U33":2,"U12":3,"U13":4,"U23":5}[names[0]]
                a,b = indices(names[1:])
                obj = adp_restraints.adp_similarity((u[a],u[b]),1.)
                calc = list(obj.deltas())[component]
            elif kind == "ISOR":
                component = {"U11":0,"U22":1,"U33":2,"U12":3,"U13":4,"U23":5}[names[0]]
                a = indices(names[1:])[0]
                obj = adp_restraints.isotropic_adp(u[a],1.)
                calc = -list(obj.deltas())[component]
            elif kind == "RIGU":
                a,b = indices(names[1:])
                obj = adp_restraints.rigu((tuple(sites[a]),tuple(sites[b])),(u[a],u[b]),1/.004**2)
                if names[0] == "zz":
                    calc = obj.delta_33()
                else:
                    # The transverse axes differ; do not compare signed components.
                    continue
                row["cctbx_sigma"] = obj.weight**-.5
            elif kind == "SUMP":
                calc = .6+.3-1
            elif kind == "SAME/SADI" and name == "same":
                a,b,c,d = indices(names)
                calc = distance(c,d)-distance(a,b)
            elif kind == "FLAT" and name == "flat4":
                calc = -volume(sites[indices(names)])
            if calc is not None:
                comparisons.append(dict(**row,calculated=calc,difference=calc-row["error"]))
        extra = {}
        if name.startswith("sadi"):
            m = int(name[-1])
            distances = [distance(a,b) for a,b in [(0,1),(1,2),(2,3),(2,4)][:m]]
            pairs = [a-b for a,b in itertools.combinations(distances,2)]
            extra = dict(pair_count=len(pairs),rms=float(np.sqrt(np.mean(np.array(pairs)**2))),
                         sum_z2=float(np.sum(np.array(pairs)**2)/.02**2))
        if name == "flat5":
            anchored = [volume(sites[[0,1,2,j]]) for j in (3,4)]
            sequential = [volume(sites[list(range(j,j+4))]) for j in (0,1)]
            extra = dict(anchor_rms=float(np.sqrt(np.mean(np.array(anchored)**2))),
                         sequential_rms=float(np.sqrt(np.mean(np.array(sequential)**2))),
                         least_squares_plane_rms=geometry_restraints.planarity(flex.vec3_double(sites[:5]),flex.double(5,1.)).rms_deltas())
        checks.append(dict(case=name,rows=comparisons,summary=summary(text),extra=extra))
    return checks


def goof_checks(directory):
    result = []
    for name,z2 in (("dfix",(.15/.02)**2),("chiv",(.011/.1)**2),("sadi3",None),("bump",None)):
        text = (directory/name/"t.lst").read_text(encoding="latin-1")
        if name == "sadi3":
            d = [np.linalg.norm(survey.SITES[a]-survey.SITES[b]) for a,b in ((0,1),(1,2),(2,3))]
            z2 = sum((a-b)**2/.02**2 for a,b in itertools.combinations(d,2))
        elif name == "bump":
            z2 = sum((r["error"]/r["sigma"])**2 for r in table(text))
        counts = re.search(r"before cycle\s+1 for\s+(\d+) data and\s+\d+ /\s+(\d+) parameters",text)
        n,p = map(int,counts.groups())
        matches = re.findall(r"GooF = S =\s+([.\d]+);\s+Restrained GooF =\s+([.\d]+) for\s+(\d+) restraints",text)
        for cycle,(g,rg,nr) in enumerate(matches,1):
            g,rg,nr = float(g),float(rg),int(nr)
            raw = np.sqrt((g*g*(n-p)+z2)/(n+nr-p))
            scaled = g*np.sqrt(((n-p)+(n-p)/n*z2)/(n+nr-p))
            result.append(dict(case=name,cycle=cycle,z2=z2,goof=g,restrained_goof=rg,
                               unscaled_prediction=float(raw),goof_scaled_prediction=float(scaled)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=survey.ROOT/"out/restraints/framework")
    args = parser.parse_args()
    result = dict(definitions=definitions(args.input),goof=goof_checks(args.input))
    (args.input/"definitions.json").write_text(json.dumps(result,indent=2)+"\n")
    for row in result["definitions"]:
        print(row["case"],"max_error",max((abs(r["difference"]) for r in row["rows"]),default=None),row["extra"])
    for row in result["goof"]:
        print(json.dumps(row))


if __name__ == "__main__":
    main()
