#!/usr/bin/env python3
"""Two quick tests from the third ideas round (docs/58).  Both questions are answered NO.

Usage: python3 ideas_round3.py      (about 30 s)

For a set A of integers let N_k = #{n in A: f(n) = k}, f = omega or Omega.
Test 1.  Is the polynomial sum_k N_k w^k real-rooted?  (A = integers up to N, or p+2, p-1 for primes p <= N.)
Test 2.  Is the sequence N_k log-concave in k, i.e. N_k^2 >= N_{k-1} N_{k+1}?  (A = p+b, many b and heights.)
"""
import numpy as np


def sieve(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def main():
    N = 2 * 10 ** 7
    M = N + 3000
    is_p = sieve(M)
    om = np.zeros(M + 1, dtype=np.int8)
    bo = np.zeros(M + 1, dtype=np.int8)
    rem = np.arange(M + 1, dtype=np.int64)
    for q in np.nonzero(is_p[:int(M ** 0.5) + 1])[0]:
        q = int(q)
        om[q::q] += 1
        pk = q
        while pk <= M:
            bo[pk::pk] += 1
            rem[pk::pk] //= q
            pk *= q
    big = rem > 1
    om[big] += 1
    bo[big] += 1

    print("Test 1.  Real roots of sum_k N_k w^k")
    for x in (10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7):
        n = np.arange(2, x + 1)
        pr = np.nonzero(is_p[:x + 1])[0]
        pr = pr[pr > 2]
        for name, vals in (("integers, Omega", bo[n]), ("integers, omega", om[n]), ("Omega(p+2)", bo[pr + 2]),
                           ("omega(p+2)", om[pr + 2]), ("Omega(p-1)", bo[pr - 1])):
            c = np.bincount(vals)
            k0 = int(np.nonzero(c)[0][0])
            r = np.roots(c[k0:][::-1].astype(float))
            real = int(sum(abs(z.imag) < 1e-9 * max(1.0, abs(z)) for z in r))
            print(f"  x = {x:8d}  {name:16s} degree {len(r):2d}, real roots {real:2d}")

    print("\nTest 2.  Log-concavity of N_k for p+b, p <= x")
    tests = viol = 0
    viol_big = 0
    for x in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, 2 * 10 ** 7):
        pr = np.nonzero(is_p[:x + 1])[0]
        pr = pr[pr > 3]
        for b in (2, 4, 6, 30, 210, 2310, -1, 1, 3, 15, 105):
            for arr in (om, bo):
                c = [int(v) for v in np.bincount(arr[pr + b])]
                ks = [k for k in range(len(c)) if c[k] > 0]
                for k in range(ks[0] + 1, ks[-1]):
                    tests += 1
                    if c[k] * c[k] < c[k - 1] * c[k + 1]:
                        viol += 1
                        viol_big += min(c[k - 1], c[k], c[k + 1]) >= 1000
    print(f"  {tests} triples tested, {viol} violations, of which {viol_big} with all three counts >= 1000")


if __name__ == "__main__":
    main()
