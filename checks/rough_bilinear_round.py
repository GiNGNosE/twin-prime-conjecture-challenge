#!/usr/bin/env python3
"""Checks for docs/36: sums over pairs without small prime factors.

  T1  Ledger of Lambda_2 over shifted primes.  For primes p <= x and N = p + 2:
        P   = sum of log^2 N           over prime N,
        E_q = sum of 2 log q1 log q2   over N = q1 q2 (q1 < q2 primes), grouped by the size of q1.
      Model values (Hardy-Littlewood): P ~ S x, and for each q1:
        2 log q1 * S * (q1 - 1)/(q1 - 2) * (li(x) - li(q1^2)) / q1,      S = 1.3203236...
      Reported: the masses, their ratios to the model, and the share rho(y) of the E-mass with q1 < y.
  T2  Bipartite graph  m -- n  when m n - 2 is prime, for m, n in [T, 2T) without prime factors below 17 and
      congruent to 1 mod 3 (so that 3 does not divide m n - 2).
        * edge density by the parities of Omega(m), Omega(n) and the correlation of the edges with
          lambda(m) lambda(n)  (a parity conspiracy would make this correlation +1 or -1; local factors at the
          prime factors of m, n, a few per cent, are not removed);
        * number of 4-cycles (m, m', n, n' distinct) divided by the value for a graph without structure,
          M(M-1)N(N-1) delta^4.  Local model: prod over primes l >= 5 of (1 + 1/(l-2)^3) = 1.048.
          A conspiracy "edges only where lambda(m) lambda(n) = +1" would double the ratio.

usage: python3 rough_bilinear_round.py [X1] [T2]      (defaults 20000000, 4000; about 2 s)
needs numpy, scipy, cypari
"""
import sys
from math import log
import numpy as np
from scipy.special import expi
from cypari import pari

S_TWIN = 1.3203236316937391


def li(t):
    return float(expi(log(t)))


def prime_sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def t1(x):
    n = x + 2
    isp = prime_sieve(n)
    primes = np.nonzero(isp)[0]
    spf = np.zeros(n + 1, dtype=np.int32)
    for r in primes[primes * primes <= n].tolist():
        seg = spf[r * r::r]
        seg[seg == 0] = r
    p = primes[(primes > 2) & (primes <= x)]
    N = p + 2
    lg = np.log(N.astype(np.float64))
    P = float(np.sum(lg[isp[N]] ** 2))
    q1 = spf[N]
    comp = q1 > 0
    q2 = np.where(comp, N // np.maximum(q1, 1), 0)
    e2 = comp & isp[q2] & (q2 != q1)
    mass = 2 * np.log(q1[e2].astype(np.float64)) * np.log(q2[e2].astype(np.float64))
    q1e = q1[e2]
    rt = int(n ** 0.5) + 1
    edges = [e for e in (3, 30, 300, 3000) if e < rt] + [rt]
    print(f"T1  x = {x}:  P = {P:.4e}, model S x = {S_TWIN * x:.4e}, ratio {P / (S_TWIN * x):.4f}")
    tot_e = tot_m = 0.0
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        got = float(np.sum(mass[(q1e >= lo) & (q1e < hi)]))
        model = 0.0
        for q in primes[(primes >= lo) & (primes < hi)].tolist():
            if q * q < x:
                model += 2 * log(q) * S_TWIN * (q - 1) / (q - 2) * (li(x) - li(q * q)) / q
        rows.append((lo, hi, got, model))
        tot_e += got
        tot_m += model
    for lo, hi, got, model in rows:
        print(f"    E with {lo:4d} <= q1 < {hi:4d}: {got:.4e}, model {model:.4e}, ratio {got / model:.4f},"
              f" share of E {got / tot_e:.3f}")
    print(f"    E total {tot_e:.4e} (model {tot_m:.4e}),  P + E = {P + tot_e:.4e},  2 S x = {2 * S_TWIN * x:.4e},"
          f"  (P + E) / (2 S x) = {(P + tot_e) / (2 * S_TWIN * x):.4f}")
    for y in (e for e in (30, 300, 3000) if e < rt):
        f = float(np.sum(mass[q1e < y]))
        print(f"    y = {y:4d}: rho = F / E = {f / tot_e:.3f}  (2 log y / log x = {2 * log(y) / log(x):.3f})")


def t2(T):
    isp = prime_sieve(4 * T * T)
    small = [2, 3, 5, 7, 11, 13]
    cand = [m for m in range(T, 2 * T) if m % 3 == 1 and all(m % r for r in small)]
    lam = np.array([(-1) ** int(pari.bigomega(m)) for m in cand])
    v = np.array(cand, dtype=np.int64)
    F = isp[np.outer(v, v) - 2].astype(np.int64)
    M = len(v)
    dens = F.mean()
    print(f"T2  T = {T}: {M} rough numbers in [T, 2T) = 1 mod 3 ({int(np.sum(lam == -1))} with Omega odd),"
          f" edge density {dens:.4f}")
    for a, la in ((-1, 'odd '), (1, 'even')):
        for b, lb in ((-1, 'odd '), (1, 'even')):
            sub = F[np.ix_(lam == a, lam == b)]
            print(f"    Omega(m) {la}, Omega(n) {lb}: density {sub.mean():.4f}  ({sub.size} pairs)")
    corr = float(np.sum(F * np.outer(lam, lam)) / np.sum(F))
    # the same after removing the difference in the number of vertices of each parity
    w = lam - lam.mean()
    corr0 = float(np.sum(F * np.outer(w, w)) / np.sum(F))
    print(f"    sum of lambda(m) lambda(n) over edges / number of edges = {corr:+.4f};"
          f" with centred lambda: {corr0:+.4f}  (noise about {(2 / np.sum(F)) ** 0.5:.4f}; the matrix is symmetric)")
    G = F @ F.T
    off = G - np.diag(np.diag(G))
    c4 = int(np.sum(off * (off - 1)))
    base = M * (M - 1) * M * (M - 1) * dens ** 4
    pred = 1.0
    for l in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        pred *= 1 + 1 / (l - 2) ** 3
    print(f"    4-cycles / (M(M-1))^2 delta^4 = {c4 / base:.4f}   (local model {pred:.4f}; doubled under a conspiracy)")


if __name__ == "__main__":
    x1 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000000
    T = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
    t1(x1)
    t2(T)
