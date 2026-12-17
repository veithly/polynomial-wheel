"""Exact, factorization-free unit search for integer polynomials."""
from dataclasses import dataclass
from math import gcd
from typing import Optional, Tuple


@dataclass(frozen=True)
class Wheel:
    modulus: int
    residue: Optional[int]
    obstruction: int
    # Pair (m_i, x_i): use x_i modulo this coprime part of the modulus.
    parts: Tuple[Tuple[int, int], ...]


def _product(polys, x, m):
    result = 1
    for coeffs in polys:
        t = 0
        for c in reversed(coeffs):
            t = (t * x + c) % m
        result = (result * t) % m
    return result


def _saturate(m, d):
    """Return the largest divisor of m supported on prime divisors of d."""
    a = gcd(m, d)
    while True:
        b = gcd(m, a * a)
        if a == b:
            return a
        a = b


def solve(polynomials, modulus):
    """Find an entire residue class of simultaneous units, or prove none exists.

    Input coefficients are in ascending order. The empty family has product 1.
    On failure obstruction is gcd(modulus, F(Z)) for the product F.
    Successful parts are ordered by their smallest good nonnegative input.
    """
    if type(modulus) is not int:
        raise TypeError("modulus must be an integer")
    if modulus <= 0:
        raise ValueError("modulus must be positive")
    polys = tuple(tuple(poly) for poly in polynomials)
    if any(not poly for poly in polys):
        raise ValueError("use [0] for the zero polynomial")
    if any(type(c) is not int for poly in polys for c in poly):
        raise TypeError("coefficients must be integers")
    if modulus == 1:
        return Wheel(1, 0, 1, ())
    bound = sum(len(poly) - 1 for poly in polys)
    r, acc, pending, fixed = 0, 1, modulus, modulus
    parts = []
    for t in range(bound + 1):
        value = _product(polys, t, modulus)
        fixed = gcd(fixed, value)
        bad = _saturate(pending, value)
        good = pending // bad
        if good > 1:
            parts.append((good, t))
            r += acc * (((t - r) * pow(acc, -1, good)) % good)
            acc *= good
        pending = bad
        if pending == 1:
            return Wheel(modulus, r, 1, tuple(parts))
    if fixed == 1:
        raise ArithmeticError("inconsistent support partition")
    return Wheel(modulus, None, fixed, ())
