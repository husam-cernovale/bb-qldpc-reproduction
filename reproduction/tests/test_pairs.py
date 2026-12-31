import unittest

from bb.model import EXAMPLES, basis, construct, reduce_row, syndrome
from check_pairs import PAIRS, check


class Certificates(unittest.TestCase):
    def test_pairs_against_binary_model(self):
        for ex, pair, expected in zip(EXAMPLES, PAIRS, ([18], [0, 9, 18, 27, 36], [0]), strict=True):
            self.assertEqual(pair[:4], (ex.ell, ex.m, ex.a, ex.b))
            self.assertEqual(check(*pair), expected)
            hx, hz = construct(ex)
            for word, same, opposite in ((pair[5], hx, hz), (pair[6], hz, hx)):
                mask = sum(1 << q for q in word)
                self.assertEqual(syndrome(opposite, mask), 0)
                self.assertTrue(reduce_row(mask, basis(same)))

    def test_every_single_site_replacement(self):
        for pair in PAIRS:
            for side in (5, 6):
                word = pair[side]
                for i in range(len(word)):
                    for q in range(2 * pair[0] * pair[1]):
                        if q in word:
                            continue
                        altered = list(pair)
                        altered[side] = word[:i] + (q,) + word[i+1:]
                        with self.assertRaisesRegex(ValueError, 'nonzero opposite syndrome'):
                            check(*altered)

    def test_invalid_site_types_and_bounds(self):
        for q in (-1, 72, True, 1.0):
            with self.assertRaisesRegex(ValueError, 'invalid site'):
                check(*PAIRS[0][:5], (q,) + PAIRS[0][5][1:], PAIRS[0][6])

    def test_duplicate_site(self):
        with self.assertRaisesRegex(ValueError, 'wrong support size'):
            check(*PAIRS[0][:5], (6, 6, 12, 15, 18, 24), PAIRS[0][6])

    def test_commuting_pair_with_zero_syndromes(self):
        # First Z check is a stabilizer. Both syndromes vanish but parity is even.
        with self.assertRaisesRegex(ValueError, 'does not anticommute'):
            check(*PAIRS[0][:6], (3, 24, 30, 40, 41, 54))
