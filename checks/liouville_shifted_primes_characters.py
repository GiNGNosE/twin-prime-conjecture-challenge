#!/usr/bin/env python3
"""Dependence of S_b = sum_{p <= X} lambda(p+b) on quadratic characters of the shift b (docs/57).

Usage: python3 liouville_shifted_primes_characters.py      (about 40 s, about 6 GB of memory)

Prediction (heuristic; see docs/57).  For odd squarefree q let chi_q = (./q) be the Jacobi symbol.
The model "u - b is prime with probability (1/log) prod_p 1[p nmid u-b]/(1-1/p)", expanded in
characters, gives for the mean of S_b at the square-root scale
    E[S_b] ~ (li(sqrt X)/2) * sum over odd squarefree q coprime to b of
             (mu(q)/phi(q)) * chi_q(b) * H_{b,q}(1/2) / L(1/2, chi_q),
    H_{b,q}(s) = prod_{p | b} (p/(p-1)) (1 + chi_q(p) p^{-s})
                 * prod_{p nmid bq} ( p(p-2)/(p-1)^2 - chi_q(p) p^{1-s}/(p-1)^2 ),
with L(s, chi_1) = zeta(s) for q = 1 (that term is the one of docs/56).  Averaged over b in a
class {chi_q(b) = +1} or {chi_q(b) = -1} with fixed parity, the factors at the other primes
average to 1, so the predicted difference between the two classes is
    2 * (li(sqrt X)/2) * (mu(q)/phi(q)) * f_2 / L(1/2, chi_q),
    f_2 = 2 (1 + chi_q(2)/sqrt 2) for even b,   f_2 = -chi_q(2) sqrt 2 for odd b.

Part 1.  L(1/2, chi_q), and sum_{n <= X} lambda(n) chi_q(n) / sqrt X against its predicted mean
         prod_{p | q}(1 - 1/p) / L(1/2, chi_q)  (the bias of lambda in residue classes).
Part 2.  Measured and predicted differences of the class means of S_b, b < 10^6.
Part 3.  Control: the same class means for mu instead of lambda (no pole at s = 1/2).
Part 4.  Sums of two primes: sum over odd primes q < 10^6 of S_q.

Numerical observations and heuristics only.  Nothing here is proved.
"""
import math

import numpy as np

X = 1 << 24
NMAX = 1 << 25


def sieve(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def li(x, n=400000):
    t = np.linspace(2.0, x, n)
    y = 1.0 / np.log(t)
    return float(((y[1:] + y[:-1]) / 2 * np.diff(t)).sum()) + 1.04516


def correlate(indicator, f):
    P = np.zeros(2 * NMAX)
    P[:X + 1] = indicator[:X + 1]
    F = np.zeros(2 * NMAX)
    F[:NMAX + 1] = f
    c = np.fft.irfft(np.conj(np.fft.rfft(P)) * np.fft.rfft(F), n=2 * NMAX)
    return np.rint(c[:X]).astype(np.int64)


def main():
    is_p = sieve(NMAX)
    par = np.zeros(NMAX + 1, dtype=np.int8)
    sqf = np.ones(NMAX + 1, dtype=np.int8)
    rem = np.arange(NMAX + 1, dtype=np.int64)
    for q in np.nonzero(is_p[:int(NMAX ** 0.5) + 1])[0]:
        q = int(q)
        sqf[q * q::q * q] = 0
        pk = q
        while pk <= NMAX:
            par[pk::pk] ^= 1
            rem[pk::pk] //= q
            pk *= q
    par[rem > 1] ^= 1
    lam = 1.0 - 2.0 * par
    lam[0] = 0
    mu = lam * sqf
    piX = int(is_p[:X + 1].sum())
    sig = math.sqrt(piX)
    S = correlate(is_p, lam)
    Smu = correlate(is_p, mu)
    B = 10 ** 6
    b = np.arange(1, B)
    s = S[1:B].astype(float)
    sm = Smu[1:B].astype(float)
    LI2 = li(math.sqrt(X)) / 2
    print(f"X = 2^24, pi(X) = {piX}, sqrt(pi(X)) = {sig:.1f}, li(sqrt X)/2 = {LI2:.1f}")

    qs = (3, 5, 7, 11, 13, 15, 17, 19, 21, 23)
    Lh, chis, mph = {}, {}, {}
    n = np.arange(1, 4000001)
    print("\nPart 1.  q, L(1/2,chi_q), sum_{n<=X} lambda(n) chi_q(n)/sqrt X, predicted mean prod(1-1/p)/L(1/2,chi_q)")
    for q in qs:
        chi = np.array([jacobi(a, q) for a in range(q)], dtype=float)
        chis[q] = chi
        Lh[q] = float((chi[n % q] / np.sqrt(n) * (1 - n / n[-1]) ** 2).sum())   # smoothed partial sum
        m, ph, f, t, p = 1, 1, 1.0, q, 3
        while t > 1:
            if t % p == 0:
                m, ph, f, t = -m, ph * (p - 1), f * (1 - 1 / p), t // p
            else:
                p += 2
        mph[q] = m / ph
        act = float((lam[1:X + 1] * chi[np.arange(1, X + 1) % q]).sum()) / math.sqrt(X)
        print(f"  {q:3d} {Lh[q]:8.4f} {act:8.3f} {f / Lh[q]:8.3f}")

    print("\nPart 2.  mean of S_b over {chi_q(b) = +1} minus mean over {chi_q(b) = -1}, b < 10^6")
    print(f"         (standard error about {2 * sig / math.sqrt(B / 4):.0f})")
    print("    q   even b: measured predicted    odd b: measured predicted")
    for q in qs:
        cb = chis[q][b % q]
        row = []
        for parity, f2 in ((0, 2 * (1 + chis[q][2 % q] / math.sqrt(2))), (1, -chis[q][2 % q] * math.sqrt(2))):
            m1 = (b % 2 == parity) & (cb == 1)
            m2 = (b % 2 == parity) & (cb == -1)
            row.append((s[m1].mean() - s[m2].mean(), 2 * LI2 * mph[q] * f2 / Lh[q]))
        print(f"  {q:3d} {row[0][0]:16.1f} {row[0][1]:9.1f} {row[1][0]:18.1f} {row[1][1]:9.1f}")

    print("\nPart 3.  Control with mu: class means of sum_{p<=X} mu(p+b)   [lambda in brackets]")
    for name, sel in (("even b", b % 2 == 0), ("odd b", b % 2 == 1), ("6 | b", b % 6 == 0), ("30 | b", b % 30 == 0),
                      ("2310 | b", b % 2310 == 0), ("b odd, b = 1 mod 3", (b % 2 == 1) & (b % 3 == 1)),
                      ("b odd, b = 2 mod 3", (b % 2 == 1) & (b % 3 == 2))):
        print(f"  {name:20s} mu: {sm[sel].mean():9.1f}   [lambda: {s[sel].mean():9.1f}]   (standard error {sig / math.sqrt(sel.sum()):.1f})")

    pr = np.nonzero(is_p[:B])[0]
    pr = pr[pr > 2]
    T = int(S[pr].sum())
    print(f"\nPart 4.  sum over odd primes q < 10^6 and primes p <= X of lambda(p+q) = {T} ({len(pr)} shifts)")
    print(f"  mean per shift {T / len(pr):.1f};  {T / math.sqrt(len(pr) * piX):.1f} standard deviations if the shifts were independent;")
    print(f"  fraction of pairs (p, q) with Omega(p+q) even = {0.5 + T / (2 * len(pr) * piX):.6f}")


if __name__ == "__main__":
    main()
