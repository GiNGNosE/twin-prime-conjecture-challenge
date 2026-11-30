#!/usr/bin/env python3
"""Divisibility of the Taylor coefficients of the lemniscate sine at primes 3 mod 4.

sl is the inverse of t -> int_0^t du / sqrt(1 - u^4);  sl'' = -2 sl^3,  sl(0) = 0, sl'(0) = 1.
A_a = sl^(a)(0)  (integers; A_a = 0 unless a = 1 mod 4).

Statement quoted in the outline of the Lean proof of RH (its Theorem 6.2):
    for every prime p = 3 (mod 4) and every a,   p^floor(a p / (p^2 - 1))  divides  A_a.
This script recomputes the A_a from the differential equation and checks the
statement, then compares  sum_p floor(a p/(p^2-1)) log p  with  log|A_a|
(the single-integer Chebyshev-type inequality, which loses a factor of about 2).

usage: python3 lemniscate_divisibility.py [amax]
"""
import sys
from fractions import Fraction
from math import factorial, log


def main():
    amax = int(sys.argv[1]) if len(sys.argv) > 1 else 2001
    n = amax + 1
    s = [Fraction(0)] * (n + 2)          # s[a] = A_a / a!
    s[1] = Fraction(1)
    sq = [Fraction(0)] * (n + 2)         # coefficients of sl^2
    cu = [Fraction(0)] * (n + 2)         # coefficients of sl^3
    nz = [1]                             # indices with s != 0
    for a in range(0, n):
        # sq[a], cu[a] only need s[i] with i <= a - 1 (s[0] = 0), all already known
        if a % 4 == 2:
            sq[a] = sum(s[i] * s[a - i] for i in nz if 0 < a - i)
        if a % 4 == 3:
            cu[a] = sum(sq[a - i] * s[i] for i in nz if a - i >= 2)
        if a + 2 <= n and (a + 2) % 4 == 1:
            s[a + 2] = -2 * cu[a] / ((a + 2) * (a + 1))
            if s[a + 2]:
                nz.append(a + 2)
    A = {}
    for a in range(1, amax + 1, 4):
        v = s[a] * factorial(a)
        assert v.denominator == 1
        A[a] = v.numerator
    print("first values:", [A[a] for a in (1, 5, 9, 13)])

    primes3 = [p for p in range(3, amax + 1, 4) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2))]

    def vp(m, p):
        m = abs(m)
        v = 0
        while m % p == 0:
            m //= p
            v += 1
        return v

    checked = viol = attained = 0
    for a in A:
        for p in primes3:
            e = (a * p) // (p * p - 1)
            if e == 0:
                continue
            checked += 1
            v = vp(A[a], p)
            viol += v < e
            attained += v == e
    print(f"pairs (a <= {amax}, p = 3 mod 4) with positive predicted exponent: {checked}; "
          f"violations: {viol}; bound attained exactly: {attained} ({100 * attained / checked:.1f}%)")

    a = max(A)
    tot = log(abs(A[a]))
    inert = sum(vp(A[a], p) * log(p) for p in primes3)
    pred = sum(((a * p) // (p * p - 1)) * log(p) for p in primes3)
    print(f"a = {a}: log|A_a| = {tot:.0f}, digits = {int(tot / log(10)) + 1}, "
          f"from primes 3 mod 4 (< {amax}): {inert:.0f} (predicted exponents give {pred:.0f}), share = {inert / tot:.3f}")
    mert = sum(log(p) / p for p in primes3)
    print(f"sum over p = 3 mod 4, p <= {amax} of log p / p = {mert:.3f};  "
          f"single-integer bound log|A_a| / a = {tot / a:.3f};  ratio = {tot / a / mert:.2f}")
    split = [p for p in range(5, 600, 4) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2)) and A[a] % p == 0]
    print(f"primes 1 mod 4 below 600 dividing A_{a}: {split}")


if __name__ == "__main__":
    main()
