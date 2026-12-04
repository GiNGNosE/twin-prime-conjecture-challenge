#!/usr/bin/env python3
"""Goldbach-type Moebius sums  S(N) = sum_{p<N} mu(N-p)   (docs/39, candidate 1).

Usage: python3 goldbach_mobius_check.py [NMAX]      (default 10000001; about 1 s)

For several N <= NMAX it prints
  pi      number of primes p < N
  sqf     number of p < N with N-p squarefree
  sqf/pi  against c(N) = prod_{q prime, q not dividing N} (1 - 1/(q(q-1)))
  plus, minus   number of p < N with mu(N-p) = +1, -1
  S/sqf   (plus - minus)/sqf

This is a sanity check of the statement and of the constant c(N), not evidence
for the asymptotic: the relevant scale is log log N.
"""
import sys

import numpy as np


def mobius_and_primes(n):
    """mu[0..n] and the boolean prime table, by a sieve over q <= sqrt(n)."""
    mu = np.ones(n + 1, dtype=np.int8)
    rem = np.arange(n + 1, dtype=np.int64)  # cofactor left after small primes
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 2):
        if not is_p[q]:
            continue
        is_p[q * q::q] = False
        mu[q::q] *= -1
        mu[q * q::q * q] = 0
        pk = q
        while pk <= n:
            rem[pk::pk] //= q
            pk *= q
    mu[rem > 1] *= -1  # one prime factor above sqrt(n) is left
    mu[0] = 0
    return mu, is_p


def c_of(N, small_primes):
    c = 1.0
    for q in small_primes:
        if N % q:
            c *= 1.0 - 1.0 / (q * (q - 1.0))
    return c


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_001
    mu, is_p = mobius_and_primes(nmax)
    # independent check of the sieve on a short range by trial division
    for n in range(1, 2000):
        m, k, sq, d = n, 0, False, 2
        while d * d <= m:
            if m % d == 0:
                m //= d
                k += 1
                if m % d == 0:
                    sq = True
                    break
            d += 1
        if not sq and m > 1:
            k += 1
        assert mu[n] == (0 if sq else (-1) ** k), n
    primes = np.nonzero(is_p)[0]
    small = [int(q) for q in primes[primes < 1_000_000]]
    cands = [100, 10 ** 4, 30030, 10 ** 5, 510510, 10 ** 6, 10 ** 6 + 1,
             9699690, 10 ** 7, 10 ** 7 + 1]
    print(f"{'N':>10} {'pi':>8} {'sqf':>8} {'sqf/pi':>7} {'c(N)':>7} "
          f"{'plus':>8} {'minus':>8} {'S/sqf':>8}")
    for N in cands:
        if N > nmax:
            continue
        p = primes[primes < N]
        v = mu[N - p]
        plus = int((v == 1).sum())
        minus = int((v == -1).sum())
        sqf = plus + minus
        print(f"{N:>10} {len(p):>8} {sqf:>8} {sqf / len(p):>7.4f} "
              f"{c_of(N, small):>7.4f} {plus:>8} {minus:>8} "
              f"{(plus - minus) / sqf:>+8.4f}")


if __name__ == "__main__":
    main()
