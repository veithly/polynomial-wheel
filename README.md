# polynomial-wheel

Find an integer x where **every** polynomial in a finite family is coprime
to a positive modulus, or return a common divisor proving impossibility.
Works with composite moduli and prime powers. No factorization, random
sampling, coefficient expansion, or scanning all residues. Python 3.9+,
standard library only. MIT.

Coefficients are integers, constant term first. A successful residue gives
a whole progression, not necessarily the least working residue.

```pycon
>>> from polynomial_wheel import solve
>>> w = solve([[2, 1]], 12)
>>> w
Wheel(modulus=12, residue=9, obstruction=1, parts=((3, 0), (4, 1)))
>>> solve([[0, 1], [1, 1]], 12)
Wheel(modulus=12, residue=None, obstruction=2, parts=())

```

Let F be the product and D the sum of the input degree bounds. The gcd of
m and F(0), ..., F(D) equals the gcd of m and all integer values of F:
the (D+1)-st finite difference vanishes, and both endpoint coefficients
are units ±1. Thus the recurrence propagates divisibility in both directions.
If this gcd exceeds one, a common obstruction divides every product.

For each sample t, split the still unassigned modulus h. Start with
a = gcd(h,F(t)); replace a by gcd(h,a²) until stable. Each positive prime
valuation doubles up to its exponent in h. Hence a and h/a are coprime,
and h/a is exactly the collection of remaining prime powers for which t
works. Merge x = t modulo h/a by CRT and continue with a. When the fixed
gcd is one all prime powers must have been assigned. This needs at most
D+1 sample evaluations, each using modular Horner evaluation and
O(1 + log log(m+1)) gcd operations for saturation.

Run `python -m unittest -q` and `python -m doctest README.md` from this
directory. Tests include 1,600 independent full residue scans, an extreme
prime-power modulus, zero polynomials, and malformed inputs.
