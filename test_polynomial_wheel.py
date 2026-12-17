import random
import unittest
from math import gcd, prod
from polynomial_wheel import solve


def eval_at(family, x):
    return prod(sum(c*x**i for i, c in enumerate(p)) for p in family)


class Cases(unittest.TestCase):
    def test_obstructed_product(self):
        self.assertEqual(solve([[0, 1], [1, 1]], 24).obstruction, 2)
        self.assertEqual(solve([[0, 0]], 81).obstruction, 81)

    def test_empty(self):
        self.assertEqual(solve([], 100).residue, 0)
        self.assertEqual(solve([[0]], 1).residue, 0)

    def test_large_unfactored(self):
        m = 2**500 * 3**500 * 5**500
        w = solve([[2, 1]], m)
        self.assertEqual(w.parts, ((3**500 * 5**500, 0), (2**500, 1)))
        self.assertEqual(gcd(w.residue + 2, m), 1)

    def test_invalid(self):
        for m in (0, -1):
            with self.assertRaises(ValueError):
                solve([[1]], m)
        with self.assertRaises(ValueError):
            solve([[]], 15)
        for coeffs, m in (([[1.0]], 5), ([[True]], 10), ([[1]], 2.0)):
            with self.assertRaises(TypeError):
                solve(coeffs, m)

    def test_independent_exhaustion(self):
        rng = random.Random(7401)
        for _ in range(1600):
            m = rng.randint(1, 150)
            fs = [[rng.randint(-30, 30) for _ in range(rng.randrange(1, 6))]
                  for _ in range(rng.randrange(1, 5))]
            vals = [eval_at(fs, x) for x in range(m)]
            w = solve((iter(f) for f in fs), m)
            self.assertEqual(w.obstruction, gcd(m, *vals))
            self.assertEqual(w.residue is not None, any(gcd(v, m)==1 for v in vals))
            if w.residue is not None:
                self.assertTrue(0 <= w.residue < m)
                self.assertEqual(gcd(vals[w.residue], m), 1)
                self.assertEqual(prod(u for u, _ in w.parts), m)
                acc = 1
                for u, x in w.parts:
                    self.assertEqual(gcd(u, acc), 1)
                    self.assertEqual(w.residue % u, x % u)
                    self.assertEqual(gcd(eval_at(fs, x), u), 1)
                    for j in range(x):
                        self.assertGreater(gcd(eval_at(fs, j), u), 1)
                    acc *= u


if __name__ == "__main__":
    unittest.main()
