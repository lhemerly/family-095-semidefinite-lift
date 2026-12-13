"""Standalone exact arithmetic for the Family 095 certificate."""
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import json

def need(condition, message="invalid evidence"):
    if not condition:
        raise ValueError(message)

def read(path):
    def checked(pairs):
        data = dict(pairs)
        need(len(data) == len(pairs), "duplicate key")
        return data
    return json.loads(Path(path).read_bytes(), object_pairs_hook=checked)

def save(path, data):
    Path(path).write_bytes((json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode())

def tr(rows):
    return [list(column) for column in zip(*rows, strict=True)]

def mm(left, right):
    columns = tr(right)
    return [[sum(a*b for a,b in zip(row,col,strict=True)) for col in columns] for row in left]

def eye(n):
    return [[int(row == col) for col in range(n)] for row in range(n)]

def rank(rows):
    # Sparse row reduction in the rational field.
    seen = {}
    for row in rows:
        work = {k:Fraction(v) for k,v in row.items() if v}
        while work:
            j = max(work)
            if j not in seen:
                seen[j] = work
                break
            scale = work[j] / seen[j][j]
            for col,val in seen[j].items():
                work[col] = work.get(col,0) - scale*val
                if work[col] == 0:
                    del work[col]
    return len(seen)

def basis(rows):
    # Choose primitive integral representatives in input order.
    out = []
    for row in rows:
        v = list(map(Fraction,row))
        for j,b in out:
            if v[j]:
                s = v[j] / b[j]
                v = [a-s*x for a,x in zip(v,b,strict=True)]
        if any(v):
            j = next(i for i,x in enumerate(v) if x)
            den = lcm(*(x.denominator for x in v))
            u = [int(x*den) for x in v]
            common = gcd(*u)*(1 if u[j]>0 else -1)
            out.append((j,[x//common for x in u]))
    return out

def equal(n, expected, terms, multiplier):
    # Expand sparse rank-one forms and compare every ordered coefficient.
    found = {}
    for a,b,c in terms:
        need(len(a)==len(b)==len(c)==n)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y:
                        for k,z in enumerate(c):
                            if z:
                                key = (i,j,k)
                                found[key] = found.get(key,0)+x*y*z
    need({k:v for k,v in found.items() if v} ==
         {k:multiplier*v for k,v in expected.items() if v}, "wrong coefficient")
