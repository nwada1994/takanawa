"""Freeze DELU/RIGU predictions before running unseen 8--12 atom inputs."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import random

import delu_pair_order as rule

OUT = Path("out/restraint-order/heldout")
SNAPSHOT = OUT / "predictions.json"


def polygon(n, side=1.38, center=(8,8,8)):
    radius = side / (2*math.sin(math.pi/n))
    return [(center[0]+radius*math.cos(2*math.pi*i/n),
             center[1]+radius*math.sin(2*math.pi*i/n), center[2]) for i in range(n)]


def fused(extra=False):
    sites = polygon(6)
    a,b = sites[:2]
    middle = tuple((x+y)/2 for x,y in zip(a,b))
    vector = (middle[0]-8,middle[1]-8,0)
    norm = math.sqrt(sum(x*x for x in vector))
    normal = tuple(x/norm for x in vector)
    def mirror(point):
        distance = sum((m-x)*n for m,x,n in zip(middle,point,normal))
        return tuple(x+2*distance*n for x,n in zip(point,normal))
    sites += [mirror(p) for p in sites[2:6]]
    if extra:
        tip = (8-2*1.38,8,8)
        sites += [tip,mirror(tip)]
    return sites


def branch(extra=False):
    directions = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
    sites = [(8,8,8)]
    for radius in (1.38,2.76):
        sites += [tuple(8+radius*x/math.sqrt(3) for x in d) for d in directions]
    if extra:
        sites += [tuple(8+4.14*x/math.sqrt(3) for x in d) for d in directions[:3]]
    return sites


def definitions():
    return {
        "fused10": fused(), "fused12": fused(True),
        "branch9": branch(), "branch12": branch(True),
        "components10": [(3+1.38*i,4,4) for i in range(5)] + polygon(5,center=(24,24,24)),
        "components12": [(6,6,6),(7.38,6,6),(6.69,7.195,6),(6.69,4.805,6)] + polygon(8,center=(24,24,24)),
        "ring8": polygon(8),
    }


def make_cases():
    for shape_index,(shape,sites) in enumerate(definitions().items()):
        for variant in range(4):
            rng = random.Random(90613+shape_index*317+variant*43)
            for attempt in range(5000):
                xyz = [tuple(v+rng.uniform(-.017,.017) for v in site) for site in sites]
                distances = [math.dist(a,b) for i,a in enumerate(xyz) for b in xyz[i+1:]]
                if (all(abs(d-2.0) > .12 for d in distances)
                        and len({round(d,3) for d in distances}) == len(distances)):
                    break
            else:
                raise RuntimeError(f"no untied safe geometry for {shape}")
            order = list(range(1,len(xyz)+1))
            if variant in (1,3): rng.shuffle(order)
            if variant == 2: order.reverse()
            selected = list(order)
            if variant == 3: selected = [a for a in selected if a not in (2,len(xyz)-1)]
            nb = {a: sorted((b for b in order if b != a and math.dist(xyz[a-1],xyz[b-1]) < 2.0),
                            key=lambda b: math.dist(xyz[a-1],xyz[b-1])) for a in order}
            lines = [f"TITL untouched order holdout {shape} {variant}",
                     "CELL .71073 40 40 40 90 90 90", "ZERR 1 .001 .001 .001 0 0 0",
                     "LATT -1", "SFAC C", "DISP C 0 0 0", f"UNIT {len(order)}",
                     "L.S. 0", "WGHT .03 .5", "FVAR .8", "MORE 3", "BOND", "CONF"]
            names = " " + " ".join(f"C{a}" for a in selected) if variant == 3 else ""
            lines += ["DELU .01 .02"+names, "RIGU .004 .008"+names]
            for a in order:
                x,y,z = (v/40 for v in xyz[a-1])
                u = .02+.0041*a
                lines += [f"C{a} 1 {x:.10f} {y:.10f} {z:.10f} 11 {u:.6f} {u+.01:.6f} =",
                          f" {u+.02:.6f} .002 .003 -.001"]
            ins = "\n".join(lines+["HKLF 4","END",""])
            pred = rule.delu_pair_order(order,nb,selected)
            yield f"{shape}_{variant}",ins,dict(order=order,nb=nb,selected=selected,pairs=pred)


def rule_hash():
    return hashlib.sha256(Path(rule.__file__).read_bytes()).hexdigest()


def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    data = {}
    for name,ins,pred in make_cases():
        path = OUT / name
        path.mkdir(exist_ok=True)
        if (path / "complete.json").exists():
            raise ValueError(f"holdout already observed: {name}")
        (path / "t.ins").write_text(ins)
        data[name] = dict(**pred,ins_sha256=hashlib.sha256(ins.encode()).hexdigest())
    snapshot = dict(rule_sha256=rule_hash(),prepared_at_utc=datetime.now(timezone.utc).isoformat(),cases=data)
    if SNAPSHOT.exists():
        raise ValueError("prediction snapshot already exists")
    SNAPSHOT.write_text(json.dumps(snapshot,indent=2)+"\n")
    print("Frozen",len(data),"predictions",rule_hash(),flush=True)


def run():
    import probe_restraints_survey as survey
    snapshot = json.loads(SNAPSHOT.read_text())
    if snapshot["rule_sha256"] != rule_hash():
        raise ValueError("rule changed after prediction freeze")
    hkl = Path("out/restraint-order/untied/chain_0/t.hkl").read_text()
    for name,obs in snapshot["cases"].items():
        ins = (OUT/name/"t.ins").read_text()
        if hashlib.sha256(ins.encode()).hexdigest() != obs["ins_sha256"]:
            raise ValueError(f"holdout input changed: {name}")
        survey.run_one(OUT,name,ins,hkl,reuse=True)
    return verify()


def verify():
    snapshot = json.loads(SNAPSHOT.read_text())
    if snapshot["rule_sha256"] != rule_hash():
        raise ValueError("rule changed after prediction freeze")
    failures = groups = 0
    for name,pred in snapshot["cases"].items():
        order,nb,obs = rule.read_case(OUT/name)
        failures_here = []
        if hashlib.sha256((OUT/name/"t.ins").read_bytes()).hexdigest() != pred["ins_sha256"]:
            failures_here.append("input hash")
        if order != pred["order"] or nb != {int(k):v for k,v in pred["nb"].items()}:
            failures_here.append("predicted connectivity")
        for kind,o in obs.items():
            if [list(p) for p in o["rows"]] != pred["pairs"]:
                failures_here.append(kind+" frozen pairs")
            if o["selected"] != set(pred["selected"]):
                failures_here.append(kind+" selection")
        _,g,errors = rule.validate(OUT/name)
        groups += g
        failures_here += errors
        failures += bool(failures_here)
        print(name,"FAIL "+repr(failures_here) if failures_here else "PASS",flush=True)
    print("Frozen holdout",len(snapshot["cases"]),"inputs",groups,"DELU/RIGU groups",failures,"failures",flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("action", choices=("prepare","run","verify"))
    args = parser.parse_args()
    if args.action == "prepare":
        prepare()
    else:
        raise SystemExit(run() if args.action == "run" else verify())
