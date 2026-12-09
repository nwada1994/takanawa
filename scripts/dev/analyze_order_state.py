"""Compare explicit pair-generation and sorting families with observations."""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
from pathlib import Path

from probe_order_state import read

ROOTS = [Path("out/restraint-order/auto-p1"),
         Path("out/restraint-order/untied"),
         Path(str(Path.home()) + "/claude/takanawa/out/delu-table/order"),
         Path("out/restraint-order/state")]


def cases(roots=ROOTS):
    result = []
    for root in roots:
        for path in sorted(root.iterdir()):
            if (path / "complete.json").exists():
                case = read(path)
                case["name"] = root.name + "/" + case["name"]
                result.append(case)
    return result


def unique(seq, keep="first"):
    if keep == "last":
        return list(reversed(unique(reversed(seq))))
    seen = set()
    result = []
    for p in seq:
        if p not in seen:
            seen.add(p)
            result.append(p)
    return result


def generate(case, directed="both", pos="before", local_unique=True):
    order, nb, selected = (case[k] for k in ("order", "nb", "selected"))
    rank = {a: i for i, a in enumerate(order)}
    result = []
    for i in order:
        if i not in selected:
            continue
        row = []
        for n in nb[i]:
            if n not in selected:
                continue
            seq = [n] if pos == "before" else []
            for m in nb[n]:
                if m == i:
                    if pos == "self":
                        seq.append(n)
                else:
                    seq.append(m)
            if pos == "after":
                seq.append(n)
            for j in seq:
                if j not in selected:
                    continue
                if directed == "higher" and rank[j] < rank[i]:
                    continue
                row.append((i,j) if rank[i] < rank[j] else (j,i))
        result += unique(row) if local_unique else row
    return result


def shell(seq, key, gaps):
    a = list(seq)
    for gap in gaps:
        for i in range(gap, len(a)):
            x = a[i]
            j = i
            while j >= gap and key(a[j-gap]) > key(x):
                a[j] = a[j-gap]
                j -= gap
            a[j] = x
    return a


def gap_sequence(n, family):
    if family == "halving":
        seq = []
        while n > 1:
            n //= 2
            seq.append(n)
        return seq
    if family == "knuth":
        gaps = [1]
        while gaps[-1] < n:
            gaps.append(3*gaps[-1]+1)
    elif family == "hibbard":
        gaps = [2**k-1 for k in range(1,n.bit_length()+1)]
    elif family == "powers2":
        gaps = [2**k for k in range(n.bit_length())]
    elif family == "ciura":
        gaps = [1,4,10,23,57,132,301,701,1750]
    elif family == "odd_halving":
        gaps = [1]
        g = n//2
        while g > 1:
            gaps.append(g if g%2 else g+1)
            g //= 2
    else:
        raise ValueError(family)
    return sorted({g for g in gaps if g < n}, reverse=True)


def sort_pairs(seq, rank, family):
    key = lambda p: rank[p[0]]
    if family == "stable":
        return sorted(seq, key=key)
    if family.startswith("shell_"):
        return shell(seq, key, gap_sequence(len(seq), family[6:]))
    a = list(seq)
    if family == "partition_min":
        start = 0
        for value in sorted({key(x) for x in a}):
            index,right = start,len(a)-1
            while index <= right:
                if key(a[index]) == value:
                    index += 1
                else:
                    a[index],a[right] = a[right],a[index]
                    right -= 1
            start = index
    elif family.startswith("select"):
        for i in range(len(a)-1):
            k = i
            for j in range(i+1,len(a)):
                if key(a[j]) < key(a[k]) or (family == "select_last" and key(a[j]) == key(a[k])):
                    k = j
            a[i], a[k] = a[k], a[i]
    elif family == "exchange":
        for i in range(len(a)-1):
            for j in range(i+1,len(a)):
                if key(a[j]) < key(a[i]):
                    a[i],a[j] = a[j],a[i]
    elif family == "heap":
        def down(i,n):
            while 2*i+1 < n:
                j = 2*i+1
                if j+1 < n and key(a[j]) < key(a[j+1]):
                    j += 1
                if key(a[i]) >= key(a[j]):
                    break
                a[i],a[j] = a[j],a[i]
                i = j
        for i in range(len(a)//2-1,-1,-1):
            down(i,len(a))
        for end in range(len(a)-1,0,-1):
            a[0],a[end] = a[end],a[0]
            down(0,end)
    elif family.startswith("quick3"):
        def quick3(lo,hi):
            if lo >= hi: return
            pivot_index = lo if family.endswith("first") else hi if family.endswith("last") else (lo+hi)//2
            pivot = key(a[pivot_index])
            left,index,right = lo,lo,hi
            while index <= right:
                value = key(a[index])
                if value < pivot:
                    a[left],a[index] = a[index],a[left]
                    left += 1; index += 1
                elif value > pivot:
                    a[index],a[right] = a[right],a[index]
                    right -= 1
                else:
                    index += 1
            quick3(lo,left-1); quick3(right+1,hi)
        quick3(0,len(a)-1)
    elif family.startswith("quick"):
        def quick(lo,hi):
            if lo >= hi:
                return
            if family == "quick_lomuto":
                pivot = key(a[hi]); k = lo
                for j in range(lo,hi):
                    if key(a[j]) <= pivot:
                        a[k],a[j] = a[j],a[k]; k += 1
                a[k],a[hi] = a[hi],a[k]
                quick(lo,k-1); quick(k+1,hi)
            else:
                i,j = lo,hi
                pivot = key(a[(lo+hi)//2])
                while i <= j:
                    while key(a[i]) < pivot: i += 1
                    while key(a[j]) > pivot: j -= 1
                    if i <= j:
                        a[i],a[j] = a[j],a[i]; i += 1; j -= 1
                quick(lo,j); quick(i,hi)
        quick(0,len(a)-1)
    else:
        raise ValueError(family)
    return a


def score(data, predictor):
    exact = groups = total = first = 0
    misses = []
    for c in data:
        pred = predictor(c)
        expected = c["delu"]
        exact += pred == expected
        atoms = list(dict.fromkeys(a for a,b in expected))
        for index,i in enumerate(atoms):
            got = [p for p in pred if p[0] == i]
            obs = [p for p in expected if p[0] == i]
            ok = got == obs
            groups += ok; total += 1
            if index == 0:
                first += ok
            if not ok:
                misses.append((c["name"],i,got,obs))
    return dict(inputs=exact, count=len(data), groups=groups, total=total,
                first=first, misses=misses)


def main():
    data = [c for c in cases() if c["delu"]]
    families = ["stable", "select_first", "select_last", "exchange", "heap",
                "quick_hoare", "quick_lomuto", "quick3_first", "quick3_mid", "quick3_last",
                "partition_min"]
    families += ["shell_"+f for f in ("halving","knuth","hibbard","powers2","ciura","odd_halving")]
    for family in families:
        best = None
        for directed,pos,local,pre,post in itertools.product(
                ("both","higher"), ("before","self","after"), (True,False),
                ("none","first","last"), ("first","last")):
            def predict(c):
                rank = {a:i for i,a in enumerate(c["order"])}
                seq = generate(c,directed,pos,local)
                if pre != "none":
                    seq = unique(seq,pre)
                return unique(sort_pairs(seq,rank,family),post)
            result = score(data,predict)
            params = (directed,pos,local,pre,post)
            if best is None or (result["groups"],result["inputs"]) > (best[0]["groups"],best[0]["inputs"]):
                best = result,params
        result,params = best
        print(family,params,{k:v for k,v in result.items() if k != "misses"},
              "example",result["misses"][:2],flush=True)


if __name__ == "__main__":
    main()
