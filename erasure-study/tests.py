"""Relation to restricted-rank erasure test and regression checks."""
from pathlib import Path
import json
import random
import unittest

from profile_bb import CASES, construct, basis, comb, Fraction

BASE = Path(__file__).resolve().parent / "results"


def fits_logical(v, same, opposite):
    kernel_dimension = v.bit_count() - len(basis(r & v for r in opposite))
    stabilizers_inside = len(basis(same)) - len(basis(r & ~v for r in same))
    return kernel_dimension > stabilizers_inside


def mask(word):
    return sum(1 << q for q in word)


class Tests(unittest.TestCase):
    def test_restricted_ranks(self):
        rng = random.Random(418)
        for ex,d in CASES:
            n = 2*ex.size
            x,z = construct(ex)
            archive = json.loads((BASE/f"supports-{n}.json").read_text())
            both = set()
            for axis, same, other in (('X',x,z),('Z',z,x)):
                for word in archive[axis]:
                    v = mask(word)
                    self.assertTrue(fits_logical(v,same,other))
                    both.add(v)
            for w in (d-1,d,d+1):
                for _ in range(25):
                    v = mask(rng.sample(range(n),w))
                    by_rank = fits_logical(v,x,z) or fits_logical(v,z,x)
                    self.assertEqual(by_rank,any(v & b == b for b in both))

    def test_regression(self):
        report = json.loads((BASE/"results.json").read_text())
        for r,(n,m,t) in zip(report,((72,156,12),(90,1116,0),(108,108,0),(144,3756,12)), strict=True):
            d=r['d']
            self.assertEqual((r['n'],r['both']),(n,t))
            for w,count in ((d,m),(d+1,m*(n-d))):
                a=r['layers'][str(w)]
                self.assertEqual(sum(a['counts']),count)
                self.assertEqual(a['counts'],a['counts'][::-1])
                self.assertEqual(Fraction(a['uniform']),Fraction(count,comb(n,w)))

    def test_block_only_108(self):
        # Lower bound 12 follows from the absence of 10 and 11 in the census.
        ex,_=CASES[2]
        x,z=construct(ex)
        for left,right,word in [
            (x,z,[0,3,12,15,18,21,30,33,36,39,48,51]),
            (x,z,[54,56,57,59,72,74,75,77,90,92,93,95]),
            (z,x,[0,2,3,5,18,20,21,23,36,38,39,41]),
            (z,x,[54,57,66,69,72,75,84,87,90,93,102,105])]:
            self.assertEqual(len(set(word)),12)
            self.assertEqual(len({q//54 for q in word}),1)
            self.assertTrue(fits_logical(mask(word),left,right))
        r=json.loads((BASE/"results.json").read_text())[2]
        for w in (10,11):
            c = r["layers"][str(w)]["counts"]
            self.assertEqual((c[0],c[-1]),(0,0))


if __name__=='__main__':
    unittest.main(verbosity=2)
