#!/usr/bin/env python3
"""Checks for docs/35: certificates built from the prime p for the number p + 2, and the ladder of thin classes.

  T1  Class polynomial.  D = 1 - 4n, H_D = Hilbert class polynomial of discriminant D.
      (a) H_D has a root modulo every prime factor of n        <=>  n is prime.
      (b) for 3 not dividing n + 2:
          H_D has a root modulo every prime factor of n + 2    <=>  n + 2 is prime.
      (c) for twin primes (p, p + 2), p > 5:  3 is inert and 5 is not split in Q(sqrt(1 - 4p)).
  T2  Points of order p.  For N = p + 2 (p prime), count the triples (a, x0, y0) mod N such that the point
      (x0, y0) on y^2 = x^3 + a x + b (b fixed by the point, discriminant a unit) has order p modulo every
      prime factor of N.  Claim: 0 if N is composite, (N - 1)(p - 1) H(4N - 9) / 2 if N is prime
      (H = Hurwitz class number).
  T3  Fermat-type congruence.  For even m: if m - 1, m + 1 are both prime then 2^(m+1) = 3m + 5 mod (m^2 - 1).
      Count the solutions, the twin primes, and list the exceptions.
  T4  Ladder.  Class k: all prime factors of p + 2 lie in a set of primes of density 2^-k
      (the primes r with chi(r) = -1 for the first k of the characters chi_-4, chi_8, chi_5, chi_-7;
      k=1: 3 mod 4, k=2: 3 mod 8, k=3: 3 or 27 mod 40, k=4: those with r = 3, 5, 6 mod 7), and p = 1 mod 4.
      Then Omega(p + 2) is odd.  (chi_-3 cannot be used: it would force 3 | p.)  Table of the members by Omega, and the share of primes.
      For k = 1: number of members of the form (multiplier) x (prime) for small multipliers.
  T5  Shift identity:  pi_2(x) = sum over d of mu(d) P_x(2d),  P_x(q) = #{p < p' <= x : q | p' - p}.
  T6  On squarefree N with an odd number of prime factors:
      Lambda(N) = 2 * sum over d | N, d < sqrt N of mu(d) log(sqrt N / d)      (a divisor sum of level 1/2).
      Checked on squarefree N = p + 2.  With an even number of prime factors the right side is not 0
      (2 log of the smaller prime for two prime factors; either sign for four or more).

usage: python3 certificates_and_ladder.py [N1] [M3] [X4]     (defaults 1200, 4000000, 20000000; about 20 s)
needs numpy, cypari
"""
import sys
from math import gcd, log
import numpy as np
from cypari import pari

pari.allocatemem(1000000000)


def prime_sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def prime_factors(n):
    return [int(r) for r in pari.factor(n)[0]]


def has_root_mod_all(H, n):
    return all(len(pari.polrootsmod(H, r)) > 0 for r in prime_factors(n))


# ---------------------------------------------------------------- T1
def t1(n1):
    bad_a = bad_b = bad_c = 0
    na = nb = nc = 0
    for n in range(3, n1 + 1):
        D = 1 - 4 * n
        H = pari.polclass(D)
        ra = has_root_mod_all(H, n)
        na += 1
        if ra != bool(pari.isprime(n)):
            bad_a += 1
        N = n + 2
        if N % 3:
            nb += 1
            if has_root_mod_all(H, N) != bool(pari.isprime(N)):
                bad_b += 1
        if n > 5 and pari.isprime(n) and pari.isprime(N):
            nc += 1
            if not (int(pari.kronecker(D, 3)) == -1 and int(pari.kronecker(D, 5)) in (-1, 0)):
                bad_c += 1
    print(f"T1  n <= {n1}:  (a) {na} cases, {bad_a} failures;  (b) {nb} cases, {bad_b} failures;"
          f"  (c) {nc} twin pairs, {bad_c} failures")
    assert bad_a == bad_b == bad_c == 0


# ---------------------------------------------------------------- T2
def ec_add(P, Q, a, N):
    """Affine addition modulo N.  Returns a point, 'O', or None if the answer is O modulo only part of N."""
    if P == 'O':
        return Q
    if Q == 'O':
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % N == 0:
            return 'O'
        if y1 != y2:
            return None
        num, den = (3 * x1 * x1 + a) % N, (2 * y1) % N
    else:
        num, den = (y2 - y1) % N, (x2 - x1) % N
    if gcd(den, N) != 1:
        return None
    lam = num * pow(den, -1, N) % N
    x3 = (lam * lam - x1 - x2) % N
    return (x3, (lam * (x1 - x3) - y1) % N)


def ec_mul(k, P, a, N):
    R = 'O'
    for bit in bin(k)[2:]:
        R = ec_add(R, R, a, N)
        if R is None:
            return None
        if bit == '1':
            R = ec_add(R, P, a, N)
            if R is None:
                return None
    return R


def t2(pmax=47):
    print("T2  N = p + 2 | prime? | triples with a point of order p | predicted")
    for p in range(11, pmax + 1):
        if not pari.isprime(p):
            continue
        N = p + 2
        count = 0
        for a in range(N):
            for x0 in range(N):
                for y0 in range(N):
                    b = (y0 * y0 - x0 * x0 * x0 - a * x0) % N
                    if gcd(4 * a * a * a + 27 * b * b, N) != 1:
                        continue
                    if ec_mul(p, (x0, y0), a, N) == 'O':
                        count += 1
        if pari.isprime(N):
            pred = (N - 1) * (p - 1) * pari.qfbhclassno(4 * N - 9) / 2
        else:
            pred = 0
        print(f"    {N:3d} | {'yes' if pari.isprime(N) else 'no ':3s} | {count:8d} | {pred}")
        assert count == pred


# ---------------------------------------------------------------- T3
def t3(mmax):
    isp = prime_sieve(mmax + 2)
    sol = twins = 0
    exc = []
    for m in range(4, mmax + 1, 2):
        ok = pow(2, m + 1, m * m - 1) == (3 * m + 5) % (m * m - 1)
        tw = isp[m - 1] and isp[m + 1]
        if tw:
            twins += 1
            assert ok
        if ok:
            sol += 1
            if not tw:
                exc.append(m)
    print(f"T3  even m <= {mmax}: solutions {sol}, twin pairs {twins}, exceptions {len(exc)}")
    print("    exceptions (m - 1, m + 1):", ", ".join(f"({m - 1}, {m + 1})" for m in exc[:12]),
          "..." if len(exc) > 12 else "")


# ---------------------------------------------------------------- T4
def t4(x):
    n = x + 2
    isp = prime_sieve(n)
    primes = np.nonzero(isp)[0]
    bad = np.zeros(n + 1, dtype=np.uint8)      # bit k-1 set: some prime factor outside class k
    om = np.zeros(n + 1, dtype=np.int8)        # Omega
    c1 = primes % 4 == 3
    c2 = primes % 8 == 3
    c3 = c2 & np.isin(primes % 40, (3, 27))
    c4 = c3 & np.isin(primes % 7, (3, 5, 6))
    mask = ((~c1) * 1 + (~c2) * 2 + (~c3) * 4 + (~c4) * 8).astype(np.uint8)
    cut = n // 3
    for r, mk in zip(primes.tolist(), mask.tolist()):
        if r > cut:
            break
        bad[r::r] |= mk
        q = r
        while q <= n:
            om[q::q] += 1
            q *= r
    big = primes > cut
    bad[primes[big]] |= mask[big]
    om[primes[big]] += 1
    p = primes[(primes % 4 == 1) & (primes <= x)]
    N = p + 2
    L = log(x)
    print(f"T4  x = {x}, p = 1 mod 4, N = p + 2.  Columns: members, Omega = 1, 3, 5, >= 7, share of primes, "
          f"(log x)^(-2^-k)")
    for k in range(1, 5):
        sel = (bad[N] >> (k - 1)) & 1 == 0
        o = om[N[sel]]
        assert np.all(o % 2 == 1)
        c1, c3, c5, c7 = (int(np.sum(o == 1)), int(np.sum(o == 3)), int(np.sum(o == 5)), int(np.sum(o >= 7)))
        tot = len(o)
        print(f"    k = {k}: {tot:7d} | {c1:6d} | {c3:6d} | {c5:6d} | {c7:6d} | {c1 / tot:.3f} | {L ** (-2.0 ** -k):.3f}")
    # k = 1: members of the form (multiplier) x (prime t = 3 mod 4), t larger than the primes of the multiplier
    t = primes[primes % 4 == 3]
    T1 = int(np.sum(isp[t[t > 3] - 2]))
    print(f"    k = 1, multiplier 1 (twin primes, N = 3 mod 4): {T1}")
    out = []
    for mult in (9, 21, 33, 49, 57, 77, 93, 129):
        big_r = max(prime_factors(mult))
        tt = t[(t > big_r) & (t <= n // mult)]
        cnt = int(np.sum(isp[mult * tt - 2]))
        out.append(f"{mult}: {cnt} ({cnt / T1:.3f})")
    print("    multiplier: count (ratio to multiplier 1):  " + ",  ".join(out))
    # sieve identity: members of class 1 with all prime factors > x^(1/3) are primes
    sel = (bad[N] & 1) == 0
    z = int(round(x ** (1 / 3))) + 1
    rough = np.ones(n + 1, dtype=bool)
    for r in primes[primes <= z].tolist():
        rough[r::r] = False
        rough[r] = False
    surv = N[sel & rough[N]]
    assert np.all(isp[surv])
    print(f"    class 1 members with no prime factor <= {z}: {len(surv)}, all prime: True")


# ---------------------------------------------------------------- T5
def t5(x=10000):
    isp = prime_sieve(x)
    pr = np.nonzero(isp)[0]
    mu = np.ones(x + 1, dtype=np.int64)
    for r in pr.tolist():
        mu[r::r] *= -1
        mu[r * r::r * r] = 0
    total = 0
    for d in range(1, x // 2 + 1):
        if mu[d] == 0:
            continue
        c = np.bincount(pr % (2 * d))
        total += int(mu[d]) * int(np.sum(c * (c - 1) // 2))
    pi2 = int(np.sum(isp[pr[pr + 2 <= x] + 2]))
    print(f"T5  x = {x}: sum of mu(d) P_x(2d) = {total}, twin pairs = {pi2}")
    assert total == pi2


# ---------------------------------------------------------------- T6
def t6(x=300000):
    isp = prime_sieve(x + 2)
    n_odd = n_even = n_neg = 0
    worst = 0.0
    sum_w_class = sum_log_twin = sum_w_even = 0.0
    for p in np.nonzero(isp)[0].tolist():
        if p % 4 != 1 or p > x:
            continue
        N = p + 2
        f = pari.factor(N)
        rs = [int(r) for r in f[0]]
        if any(int(e) > 1 for e in f[1]):
            continue
        divs = [(1, 1)]
        for r in rs:
            divs += [(d * r, -m) for d, m in divs]
        w = 2 * sum(m * log(N ** 0.5 / d) for d, m in divs if d * d < N)
        if len(rs) % 2 == 1:
            lam = log(N) if len(rs) == 1 else 0.0
            worst = max(worst, abs(w - lam))
            if all(r % 4 == 3 for r in rs):
                n_odd += 1
                sum_w_class += w
                sum_log_twin += lam
        else:
            n_even += 1
            sum_w_even += w
            if len(rs) == 2:
                assert abs(w - 2 * log(min(rs))) < 1e-9
            n_neg += w < 0
    print(f"T6  x = {x}: squarefree N = p + 2 with omega odd: max |W - Lambda| = {worst:.1e};"
          f"  class 1: {n_odd} members, sum W = {sum_w_class:.3f}, sum of log N over twin primes = {sum_log_twin:.3f};"
          f"  omega even: {n_even} cases ({n_neg} with W < 0), sum W = {sum_w_even:.1f}")
    assert worst < 1e-9


if __name__ == "__main__":
    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
    m3 = int(sys.argv[2]) if len(sys.argv) > 2 else 4000000
    x4 = int(sys.argv[3]) if len(sys.argv) > 3 else 20000000
    t1(n1)
    t2()
    t3(m3)
    t4(x4)
    t5()
    t6()
