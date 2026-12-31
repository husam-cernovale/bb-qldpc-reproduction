"""Run with python3 -m unittest discover -s tests -v."""
import unittest
from itertools import combinations, product
from pathlib import Path

from bb.anchored import search
from bb.halves import enumerate_small, multiplicity
from bb.model import (EXAMPLES, Example, basis, block, construct, failures,
                      parameters, reduce_row, sites, syndrome, transpose, validate)
from reproduce import render, reproduce

REFERENCE = Path(__file__).resolve().parents[1] / "results" / "reference.json"


def oracle(n, same, opposite):
    """All stabilizer sums and all bit strings. No Gaussian elimination or buckets."""
    stabilizers = set()
    for coeffs in product((0, 1), repeat=len(same)):
        v = 0
        for include, row in zip(coeffs, same):
            if include:
                v ^= row
        stabilizers.add(v)
    undetected = {v for v in range(1, 1 << n)
                  if all(bin(v & row).count("1") % 2 == 0 for row in opposite)}
    return undetected & stabilizers, undetected - stabilizers


def masks(lists):
    return {sum(2**q for q in indices) for indices in lists}


class Matrices(unittest.TestCase):
    def test_shift_orientation_and_wrap(self):
        for ex in EXAMPLES:
            x = block(ex, ((1, 0),))
            y = block(ex, ((0, 1),))
            self.assertEqual(x[-ex.m], 1)
            self.assertEqual(y[ex.m - 1], 1)
            self.assertEqual(x[0], 1 << ex.m)
            self.assertEqual(y[0], 2)
            self.assertEqual(block(ex, ((ex.ell, 0), (0, ex.m))), (0,) * ex.size)

    def test_known_rows(self):
        known = [([1, 2, 18, 39, 42, 48], [3, 24, 30, 40, 41, 54]),
                 ([1, 2, 27, 45, 51, 66], [0, 24, 39, 46, 47, 63]),
                 ([1, 2, 18, 75, 78, 84], [3, 60, 66, 76, 77, 126])]
        for ex, pair in zip(EXAMPLES, known, strict=True):
            self.assertEqual(tuple(sites(r[0]) for r in construct(ex)), pair)

    def test_dimensions_and_binary_checks(self):
        expected = [(72, 30, 30, 12, 6, 1296), (90, 41, 41, 8, 4, 2025),
                    (144, 66, 66, 12, 6, 5184)]
        for ex, target in zip(EXAMPLES, expected, strict=True):
            p = parameters(ex)
            self.assertEqual(tuple(p[k] for k in ("n", "rank_X", "rank_Z", "k",
                                                "common_nullity", "row_pairs")), target)
            self.assertEqual(p["parity_failures"], 0)
            for h in construct(ex):
                self.assertEqual({v.bit_count() for v in h}, {6})
                self.assertEqual({v.bit_count() for v in transpose(h, p["n"])}, {3})

    def test_mutation_rejected(self):
        for ex in EXAMPLES:
            hx, hz = construct(ex)
            modified = (hx[0] ^ 1,) + hx[1:]
            self.assertEqual(failures(modified, hz), 3)
            with self.assertRaisesRegex(ValueError, "noncommuting"):
                validate(2 * ex.size, modified, hz)

    def test_gf2_span_dependent_rows(self):
        pivots = basis((3, 5, 6, 0, 3))
        self.assertEqual(len(pivots), 2)
        self.assertEqual({v for v in range(8) if not reduce_row(v, pivots)}, {0, 3, 5, 6})

    def test_bad_width(self):
        for bad in (-1, 8):
            with self.assertRaises(ValueError):
                validate(3, (bad,), ())


class ExhaustiveControls(unittest.TestCase):
    def test_eight_directions_against_all_masks(self):
        rep = (0b011, 0b110)
        steane = (0b1010101, 0b1100110, 0b1111000)
        cases = [(3, (), rep, (3, 1)), (3, rep, (), (1, 3)),
                 (4, (15,), (15,), (2, 2)), (7, steane, steane, (3, 3))]
        for n, hx, hz, expected in cases:
            for axis, same, opposite, d in (("X", hx, hz, expected[0]),
                                             ("Z", hz, hx, expected[1])):
                with self.subTest(n=n, direction=axis, d=d):
                    trivial, logical = oracle(n, same, opposite)
                    result = enumerate_small(n, same, opposite)
                    self.assertEqual(min(map(int.bit_count, logical)), d)
                    self.assertEqual(result["distance"], d)
                    self.assertEqual(masks(result["stabilizers"]),
                                     {v for v in trivial if v.bit_count() <= 6})
                    self.assertEqual(masks(result["logicals"]),
                                     {v for v in logical if v.bit_count() <= 6})
                    halves = [v for v in range(1 << n) if v.bit_count() <= 3]
                    kernel = trivial | logical
                    overlaps = sum(1 for u, v in combinations(halves, 2)
                                   if u & v and (u ^ v) in kernel)
                    self.assertEqual(result["overlapping_pairs"], overlaps)
                    if n == 3:
                        self.assertEqual(overlaps, 0 if d == 3 else 15)

    def test_multiplicity_with_overlapping_halves(self):
        self.assertEqual(multiplicity(72, 6, 3), 10)
        self.assertEqual(multiplicity(3, 1, 3), 4)
        self.assertEqual(multiplicity(7, 7, 3), 0)
        with self.assertRaises(ValueError):
            multiplicity(72, 0, 3)

    def test_no_false_equality_at_cap(self):
        for axis in "XZ":
            limited = search(EXAMPLES[0], axis, 5)
            self.assertIsNone(limited["distance"])
            self.assertIsNone(limited["witness"])
            self.assertEqual(limited["lower_bound"], 6)
        self.assertIsNone(enumerate_small(3, (), (3, 6), radius=1)["distance"])

    def test_periodic_search_against_all_masks(self):
        # Two 12-site examples, including a trivial logical space.
        a = ((0, 0), (0, 1), (0, 2))
        for b in (a, ((0, 0), (1, 0), (0, 1))):
            ex = Example(2, 3, a, b)
            hx, hz = construct(ex)
            for axis, same, opposite in (("X", hx, hz), ("Z", hz, hx)):
                _, logical = oracle(12, same, opposite)
                answer = search(ex, axis, 12)
                self.assertEqual(answer["distance"], min(map(int.bit_count, logical), default=None))
                if logical:
                    self.assertTrue(masks([answer["witness"]]) <= logical)


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = reproduce()

    def test_reference_bytes(self):
        self.assertEqual(render(self.records), REFERENCE.read_bytes())

    def test_six_distances_and_witnesses(self):
        for ex, record, d in zip(EXAMPLES, self.records, (6, 10, 12), strict=True):
            hx, hz = construct(ex)
            self.assertEqual(record["d"], d)
            for axis, same, opposite in (("X", hx, hz), ("Z", hz, hx)):
                entry = record[axis]
                self.assertEqual(entry["distance"], d)
                word = entry["witness"]
                self.assertEqual(len(set(word)), d)
                self.assertTrue(all(0 <= q < record["n"] for q in word))
                v = sum(1 << q for q in word)
                self.assertEqual(syndrome(opposite, v), 0)
                self.assertTrue(reduce_row(v, basis(same)))

    def test_page_two_counts_and_check_exclusion(self):
        for axis, rows in zip("XZ", construct(EXAMPLES[0])):
            r = self.records[0][axis]["enumeration"]
            self.assertEqual((r["halves"], r["groups"], r["pairs"]), (62269, 61165, 1200))
            self.assertEqual(r["overlapping_pairs"], 0)
            self.assertEqual(r["by_weight"], [0, 0, 0, 0, 0, 120])
            self.assertEqual(r["multiplicities"], [10])
            self.assertEqual((r["stabilizer_count"], r["logical_count"]), (36, 84))
            self.assertEqual(masks(r["stabilizers"]), set(rows))
            self.assertFalse(masks(r["logicals"]) & set(rows))

    def test_published_pair_and_all_one_bit_changes(self):
        x, z = [3, 6, 12, 15, 18, 24], [0, 1, 4, 5, 18, 20]
        self.assertEqual(set(x) & set(z), {18})
        hx, hz = construct(EXAMPLES[0])
        for axis, witness, opposite in (("X", x, hz), ("Z", z, hx)):
            self.assertIn(witness, self.records[0][axis]["enumeration"]["logicals"])
            v = sum(1 << q for q in witness)
            self.assertEqual(syndrome(opposite, v), 0)
            for q in range(72):
                self.assertEqual(syndrome(opposite, v ^ (1 << q)).bit_count(), 3)
