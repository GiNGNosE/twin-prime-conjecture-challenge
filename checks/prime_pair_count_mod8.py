#!/usr/bin/env python3
"""An exact identity that sees prime pairs without a parity obstruction - but only modulo 8.

For n >= 2:  2^(omega(n) + omega(n+2)) = 4 exactly when n and n+2 are both prime powers, and is
divisible by 8 otherwise.  Hence, with W(x) = sum_{1 <= n <= x} 2^(omega(n) + omega(n+2)),

    W(x) = 2 + 4 * #{2 <= n <= x : n and n+2 both prime powers}   (mod 8).

2^omega = mu^2 * 1 is a divisor sum, so W(x) is a correlation of divisor sums ("Type I" data).
The identity is exact, so it is not subject to the parity obstruction; the price is that W(x)
must be known exactly (error < 4), while its analytic evaluation has an error of a power of x.
The script checks the identity and prints the size of W(x) for comparison.

usage: python3 prime_pair_count_mod8.py [X]
"""
import sys
import numpy as np


def main():
    X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 6
    n = X + 3
    om = np.zeros(n, dtype=np.int64)
    for p in range(2, n):
        if om[p] == 0:
            om[p::p] += 1
    w = (1 << (om[1:X + 1] + om[3:X + 3])).astype(np.int64)
    W = np.cumsum(w)
    pp = (om[1:X + 1] == 1) & (om[3:X + 3] == 1)
    pp[0] = False
    C = np.cumsum(pp)
    bad = int(np.count_nonzero((W - 2 - 4 * C) % 8))
    print(f"x from 1 to {X}: identity W(x) = 2 + 4 C(x) (mod 8) fails at {bad} values of x")
    print("        x          W(x)    C(x) = pairs of prime powers (n, n+2)    W(x) mod 8    (2 + 4 C(x)) mod 8")
    x = 10
    while x <= X:
        print(f"{x:9d}  {W[x - 1]:12d}  {C[x - 1]:10d}                             {W[x - 1] % 8:6d}        {(2 + 4 * C[x - 1]) % 8:6d}")
        x *= 10


main()
