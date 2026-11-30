#!/usr/bin/env python3
"""Numerical check of the algebra in docs/28 (prime pairs on average over short shifts, under GRH).

Notation as in docs/28:
  Lambda_Q(n) = sum_{q<=Q} mu(q)/phi(q) c_q(n),   rho = Lambda - Lambda_Q   (n <= X),
  r(h)    = sum_{n<=X-h} Lambda(n) Lambda(n+h),
  main(h) = sum Lambda_Q(n) Lambda_Q(n+h),  cross(h) = sum [Lambda_Q(n) rho(n+h) + rho(n) Lambda_Q(n+h)],
  rr(h)   = sum rho(n) rho(n+h) = int_0^1 |P(alpha)|^2 e(-h alpha) d alpha,   P(alpha) = sum rho(n) e(n alpha).
Checks:
  (1) r = main + cross + rr  (identity);
  (2) |main(h) - floor(X-h) S_Q(h)| <= Q^4/2   (Lemma 14);   |S(h) - S_Q(h)| against 3^omega(h)/Q (Lemma 15);
  (3) size of cross(h)                           (Lemma 16; uses GRH in the proof);
  (4) M = sup over windows W of length 1/H of int_W |P|^2, against X L^2 / Q        (Lemmas 9-12; GRH);
      max over arcs of int_{|beta|<=1/(qQ)} |R_{q,a}|^2, against X L^2 / Q          (Lemma 9; GRH);
  (5) sum_{h<=H} rr(h)^2 <= 14 H M ||P||_2^2                                         (Lemma 13, no hypothesis);
  (6) sum_{h<=H} |r(h) - S(h) X|^2 against H^(1/2) X^2 L^3, and the number of exceptional shifts.

usage: python3 prime_pairs_average_proof_check.py [X] [H]
"""
import sys
from math import gcd, log, pi

import numpy as np


def main():
    X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 200000
    H = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    Q = int(H ** 0.5)
    L = log(X)
    # von Mangoldt
    lam = np.zeros(X + 1)
    sieve = np.ones(X + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, X + 1):
        if sieve[p]:
            sieve[2 * p::p] = False
            q = p
            while q <= X:
                lam[q] = log(p)
                q *= p
    # mu, phi up to max(Q, H)
    K = max(Q, H) + 1
    mu = np.ones(K, dtype=int)
    phi = np.arange(K)
    small = [p for p in range(2, K) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    for p in small:
        mu[p::p] *= -1
        mu[p * p::p * p] = 0
        phi[p::p] -= phi[p::p] // p

    def ramanujan(q, n):                       # c_q(n) for an array n
        out = np.zeros(len(n))
        for d in range(1, q + 1):
            if q % d == 0 and mu[q // d] != 0:
                out += mu[q // d] * d * (n % d == 0)
        return out

    n = np.arange(X + 1)
    lamQ = np.zeros(X + 1)
    for q in range(1, Q + 1):
        if mu[q] != 0:
            lamQ += mu[q] / phi[q] * ramanujan(q, n)
    lam[0] = lamQ[0] = 0.0
    rho = lam - lamQ

    def SQ(h, Qmax):
        return sum(mu[q] ** 2 * ramanujan(q, np.array([h]))[0] / phi[q] ** 2 for q in range(1, Qmax + 1) if mu[q] != 0)

    def S(h):                                   # full singular series
        if h % 2:
            return 0.0
        s = 2 * 0.6601618158468696
        for p in small:
            if p > 2 and h % p == 0:
                s *= (p - 1) / (p - 2)
        return s

    def omega(h):
        return sum(1 for p in small if h % p == 0)

    hs = np.arange(1, H + 1)
    r = np.array([lam[1:X + 1 - h] @ lam[1 + h:X + 1] for h in hs])
    mainv = np.array([lamQ[1:X + 1 - h] @ lamQ[1 + h:X + 1] for h in hs])
    cross = np.array([lamQ[1:X + 1 - h] @ rho[1 + h:X + 1] + rho[1:X + 1 - h] @ lamQ[1 + h:X + 1] for h in hs])
    rr = np.array([rho[1:X + 1 - h] @ rho[1 + h:X + 1] for h in hs])
    print(f"X = {X}, H = {H}, Q = {Q}, L = log X = {L:.3f}")
    print(f"(1) identity r = main + cross + rr:  max residual {np.max(np.abs(r - mainv - cross - rr)):.2e}  (r is of size {r.max():.3e})")
    SQv = np.array([SQ(h, Q) for h in hs])
    Sv = np.array([S(h) for h in hs])
    d2 = np.abs(mainv - (X - hs) * SQv)
    print(f"(2) |main - (X-h) S_Q(h)|: max {d2.max():.1f}   (bound Q^4/2 = {Q ** 4 / 2:.0f})")
    ratio = np.abs(Sv - SQv) * Q / np.array([3.0 ** omega(h) for h in hs])
    print(f"    |S(h) - S_Q(h)| * Q / 3^omega(h): max {ratio.max():.3f}")
    print(f"(3) |cross(h)|: max {np.abs(cross).max():.1f}   (Q^(3/2) X^(1/2) L^2 = {Q ** 1.5 * X ** 0.5 * L * L:.0f};  X = {X})")
    # Fourier side
    N = 1 << int(np.ceil(np.log2(8 * X)))
    Pf = np.fft.fft(rho[1:], N)                # P(-j/N) up to a phase; only |P|^2 is used
    A = np.abs(Pf) ** 2 / N                    # Riemann weights
    norm2 = float(rho[1:] @ rho[1:])
    print(f"    ||P||_2^2 = {norm2:.4e}  (Riemann sum on the grid: {A.sum():.4e});  X L = {X * L:.4e}")
    w = N // H                                  # samples in a window of length 1/H
    c = np.concatenate([[0.0], np.cumsum(np.concatenate([A, A[:w]]))])
    M = float(np.max(c[w:w + N] - c[:N]))
    print(f"(4) M = sup_W int_W |P|^2 = {M:.4e};   X L^2 / Q = {X * L * L / Q:.4e};   ratio {M * Q / (X * L * L):.4f}")
    Sf = np.fft.fft(lam[1:], N)                # S(-j/N) e(-j/N)-phase; consistent with the model below
    j = np.arange(N)
    worst = 0.0
    for q in range(1, Q + 1):
        for a in range(1, q + 1):
            if gcd(a, q) != 1:
                continue
            # FFT gives sum_{n=1}^{X} Lambda(n) e(-(n-1) j/N); the model in the same convention is
            # mu(q)/phi(q) * e(-a/q) * sum_{m=0}^{X-1} e(-m (j/N + a/q))
            theta = j / N + a / q
            th = theta - np.round(theta)
            half = int(N / (q * Q))
            j0 = int(round(((-a / q) % 1.0) * N)) % N
            idx = (j0 + np.arange(-half, half + 1)) % N
            t = th[idx]
            with np.errstate(divide="ignore", invalid="ignore"):
                T = np.where(np.abs(t) < 1e-15, X, np.exp(-1j * pi * t * (X - 1)) * np.sin(pi * t * X) / np.sin(pi * t))
            Rv = Sf[idx] - mu[q] / phi[q] * np.exp(-2j * pi * a / q) * T     # e(-a/q): phase of the FFT convention
            val = float(np.sum(np.abs(Rv) ** 2) / N)
            worst = max(worst, val)
    print(f"    max over arcs (q <= Q) of int_(|beta| <= 1/(qQ)) |R_(q,a)|^2 = {worst:.4e};   ratio to X L^2 / Q: {worst * Q / (X * L * L):.4f}")
    lhs = float(rr @ rr)
    print(f"(5) sum_(h<=H) rr(h)^2 = {lhs:.4e}  <=  14 H M ||P||^2 = {14 * H * M * norm2:.4e}   (ratio {lhs / (14 * H * M * norm2):.5f})")
    tot = float(np.sum((r - Sv * X) ** 2))
    print(f"(6) sum_(h<=H) |r(h) - S(h) X|^2 = {tot:.4e};   H^(1/2) X^2 L^3 = {H ** 0.5 * X * X * L ** 3:.4e};   ratio {tot / (H ** 0.5 * X * X * L ** 3):.6f}")
    ev = hs[(hs % 2 == 0) & (r < Sv * X / 2)]
    print(f"    even h <= H with r(h) < S(h) X / 2: {len(ev)};   max |r(h) - S(h) X| / X = {np.max(np.abs(r - Sv * X)) / X:.4f}")
    print(f"    rms of rr(h)/X = {np.sqrt(np.mean(rr ** 2)) / X:.4f};  predicted order L^(3/2)/H^(1/4) = {L ** 1.5 / H ** 0.25:.2f}")


main()
