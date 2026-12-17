from functools import reduce
from itertools import combinations
from operator import xor
from random import Random
import unittest

from symplectic_cliques import find_maximal, pairing, reference_clique, transvection


def scalar(d, x, y):
    return sum(
        ((x >> i) & 1) * ((y >> (i + d)) & 1) +
        ((y >> i) & 1) * ((x >> (i + d)) & 1)
        for i in range(d)
    ) % 2


class SymplecticCliqueTests(unittest.TestCase):
    def test_reference_size_distinctness_and_xor(self):
        for d in range(13):
            xs = reference_clique(d)
            self.assertEqual(len(set(xs)), 2 * d + 1)
            self.assertFalse(reduce(xor, xs, 0))
            self.assertTrue(all(scalar(d, a, b) for a, b in combinations(xs, 2)))

    def test_pairing_against_independent_scalar(self):
        r = Random(197)
        for _ in range(1000):
            d = r.randrange(1, 19)
            x, y = r.getrandbits(2 * d), r.getrandbits(2 * d)
            self.assertEqual(pairing(d, x, y), scalar(d, x, y))

    def test_transvection_preservation_and_involution(self):
        r = Random(4673)
        for _ in range(500):
            d = r.randrange(1, 13)
            pivot, a, b = [r.getrandbits(2 * d) for _ in range(3)]
            aa, bb = transvection(d, pivot, a), transvection(d, pivot, b)
            self.assertEqual(scalar(d, aa, bb), scalar(d, a, b))
            self.assertEqual(transvection(d, pivot, aa), a)

    def test_exhaustive_dimension_one(self):
        for size in range(5):
            for available in combinations(range(4), size):
                expected = (1, 2, 3) if {1, 2, 3} <= set(available) else None
                self.assertEqual(find_maximal(1, available), expected)

    def test_dimension_two_against_brute_force(self):
        r = Random(298)
        for _ in range(120):
            candidates = r.sample(range(16), r.randrange(17))
            found = find_maximal(2, candidates)
            direct = next((A for A in combinations(sorted(candidates), 5)
                           if all(scalar(2, a, b) for a, b in combinations(A, 2))), None)
            self.assertEqual(found, direct)

    def test_sparse_large_constructive_instances(self):
        r = Random(28)
        for d in range(3, 13):
            family = reference_clique(d)
            for _ in range(4 * d):
                pivot = r.getrandbits(2 * d)
                family = tuple(transvection(d, pivot, a) for a in family)
            bag = list(family) + [r.getrandbits(2 * d) for _ in range(6)]
            r.shuffle(bag)
            result = find_maximal(d, iter(bag))
            self.assertIsNotNone(result)
            self.assertTrue(set(result) <= set(bag))
            self.assertTrue(all(scalar(d, a, b) for a, b in combinations(result, 2)))

    def test_degenerate_and_bad_inputs(self):
        self.assertIsNone(find_maximal(0, []))
        self.assertEqual(find_maximal(0, [0, 0]), (0,))
        self.assertEqual(find_maximal(1, [2, 1, 1, 0, 3]), (1, 2, 3))
        for invalid in (-1, 4, True, 1.5):
            with self.assertRaises(ValueError):
                find_maximal(1, [invalid])
        with self.assertRaises(ValueError):
            reference_clique(-1)


if __name__ == "__main__":
    unittest.main()
