#!/usr/bin/env python3
"""Prime Dirichlet polynomials at high frequency: what GRH adds to one lemma of the marks method (docs/27 section 2).

P_N(t) = sum_{N < p <= 2N} p^(-1+it).
The manuscript "Prime Predecessors with an Even Number of Prime Factors" proves |P_N(t)| << (log x)^(-A)
for x^tau <= N <= x^eta and (log x)^B <= |t| <= x^2 from a zero-free strip.
Under RH,  |P_N(t)| << N^(-1/2) log^2(N(|t|+2))  for every N, so the prime may be much shorter than a power of x.
The script evaluates |P_N(t)| with multiprecision phases and compares with N^(-1/2) and with the trivial size 1/log N.

usage: python3 prime_polynomial_high_frequency.py
"""
import mpmath as mp


def primes_between(a, b):
    sieve = bytearray([1]) * (b + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, int(b ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    return [p for p in range(a + 1, b + 1) if sieve[p]]


def main():
    mp.mp.dps = 90
    print("      N        t      |P_N(t)|     sqrt(N)*|P_N(t)|    trivial size 1/log N    exp((log t)^(2/3))")
    for N in (10 ** 3, 10 ** 4, 10 ** 5):
        ps = primes_between(N, 2 * N)
        logs = [mp.log(p) for p in ps]
        for e in (6, 12, 30, 60):
            t = mp.mpf(10) ** e + mp.mpf(1) / 3
            s = mp.mpc(0)
            for p, lp in zip(ps, logs):
                s += mp.expj(t * lp) / p
            a = float(abs(s))
            print(f"  {N:7d}   1e{e:<3d}   {a:10.3e}     {a * N ** 0.5:10.3f}          {1 / float(mp.log(N)):8.4f}"
                  f"            {float(mp.exp(mp.log(t) ** (mp.mpf(2) / 3))):10.3g}")


main()
