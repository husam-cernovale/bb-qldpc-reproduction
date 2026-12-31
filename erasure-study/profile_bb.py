"""Exact known-location erasures on four fixed quantum memories. Standard library."""
from collections import Counter
from math import comb
from fractions import Fraction
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / 'core'))
from bb.model import EXAMPLES, Example, construct, parameters, transpose, basis, reduce_row, sites, syndrome

CASES = ((EXAMPLES[0],6), (EXAMPLES[1],10),
         (Example(9,6,EXAMPLES[0].a,EXAMPLES[0].b),10), (EXAMPLES[2],12))


def census(ex, axis, d):
    hx, hz = construct(ex)
    same, opposite = (hx,hz) if axis == 'X' else (hz,hx)
    piv = basis(same)
    cols = transpose(opposite,2*ex.size)
    # A support containing both origins contributes two incidences.
    roots = []
    def walk(v, syn, used, weight):
        if syn == 0:
            if reduce_row(v,piv):
                if weight < d:
                    raise ValueError("claimed distance too high")
                roots.append(v)
            return
        if syn.bit_count() > 3*(d-weight):
            return
        candidates = opposite[(syn & -syn).bit_length()-1] & ~used
        while candidates:
            q = candidates & -candidates
            candidates ^= q
            used |= q
            walk(v|q, syn^cols[q.bit_length()-1], used, weight+1)
    for q in (0,ex.size):
        walk(1<<q,cols[q],1<<q,1)
    if not roots:
        raise ValueError("no logical witness")
    all_words = set()
    for v in roots:
        for a in range(ex.ell):
            for b in range(ex.m):
                w = sum(1 << ((q//ex.size)*ex.size + ((q//ex.m+a)%ex.ell)*ex.m +
                              ((q+b)%ex.m)) for q in sites(v))
                all_words.add(w)
    for w in all_words:
        if w.bit_count()!=d or syndrome(opposite,w) or not reduce_row(w,piv):
            raise ArithmeticError("invalid translated support")
    if len(all_words)*d != len(roots)*ex.size:
        raise ArithmeticError("origin incidence check failed")
    return all_words


def histogram(words,s,w):
    h = Counter((v & ((1<<s)-1)).bit_count() for v in words)
    return [h[i] for i in range(w+1)]


def analyze(ex,d):
    p = parameters(ex)
    s = ex.size
    x, z = (census(ex,t,d) for t in 'XZ')
    h, g = histogram(x,s,d), histogram(z,s,d)
    if h != g[::-1]:
        raise ArithmeticError("block reflection failure")
    union = x | z
    layers = {}
    for w in (d,d+1):
        if w==d:
            words = union
        else:
            words = {v | (1<<q) for v in union for q in range(2*s) if not (v>>q)&1}
        counts = histogram(words,s,w)
        risks = [str(Fraction(c,comb(s,i)*comb(s,w-i))) for i,c in enumerate(counts)]
        layers[str(w)] = dict(counts=counts, risks=risks, total=len(words),
                              uniform=str(Fraction(len(words),comb(2*s,w))))
    out = dict(n=2*s, k=p['k'], d=d, X=h, Z=g, both=len(x&z), layers=layers)
    return out, dict(X=sorted(map(sites,x)),Z=sorted(map(sites,z)))


if __name__=="__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(exist_ok=False)
    reports=[]
    for ex,d in CASES:
        result, words = analyze(ex,d)
        reports.append(result)
        (dest / f"supports-{2*ex.size}.json").write_text(json.dumps(words,separators=(',',':'))+'\n')
        print(result['n'],result['X'],result['Z'],result['both'],flush=True)
        for w,row in result['layers'].items():
            print(w,row['counts'],row['total'],flush=True)
    (dest/'results.json').write_text(json.dumps(reports,indent=2)+'\n')
