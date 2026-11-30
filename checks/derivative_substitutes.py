#!/usr/bin/env python3
"""Integer analogues of "the derivative is constant on a coset" (docs/29).

T1  Jacobi symbol of the arithmetic derivative.  For odd squarefree m = p_1...p_k, m' = sum m/p_i.
    Claim: (m'/m) = (-1)^(k3 (k3-1)/2),  k3 = #{i : p_i = 3 mod 4}.   (No factor mu(m) appears.)
T2  A factorization-free realization: with e = lcm(p-1 : p | m),  -sum_{k=1}^{m-1} k^e = m'  (mod m).
T3  One prime: the family m = n + g^p.  With delta_p(n) = (n - n^p)/p:
    if p | m then m/p = delta_p(n) (mod p); in particular p^2 | m only if delta_p(n) = 0 (mod p).
    Several primes: m = n + g^M with M = 3*5*7.
T4  All primes at once would need a set B with every pairwise difference powerful
    (p | s - s'  =>  p^2 | s - s').  Largest such set found inside [0, X] containing 0.

usage: python3 derivative_substitutes.py [X_T1] [X_T4]
"""
import sys
from math import gcd, isqrt
from random import Random


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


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


def main():
    X1 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 200000
    X4 = int(float(sys.argv[2])) if len(sys.argv) > 2 else 2000000

    # T1
    checked = bad = with_mu = 0
    for m in range(3, X1, 2):
        f = factor(m)
        if any(e > 1 for e in f.values()):
            continue
        k3 = sum(1 for p in f if p % 4 == 3)
        md = sum(m // p for p in f)
        j = jacobi(md, m)
        checked += 1
        bad += j != (-1) ** (k3 * (k3 - 1) // 2)
        with_mu += j == (-1) ** len(f)
    print(f"T1  odd squarefree m < {X1}: {checked} checked, (m'/m) != (-1)^C(k3,2): {bad};  "
          f"(m'/m) = mu(m) in {100 * with_mu / checked:.1f}% of cases")

    # T2
    checked = bad = 0
    for m in range(15, 3000, 2):
        f = factor(m)
        if any(e > 1 for e in f.values()) or len(f) < 2:
            continue
        e = 1
        for p in f:
            e = e * (p - 1) // gcd(e, p - 1)
        s = sum(pow(k, e, m) for k in range(1, m)) % m
        md = sum(m // p for p in f) % m
        checked += 1
        bad += (-s) % m != md
    print(f"T2  odd squarefree composite m < 3000, e = lcm(p-1): {checked} checked, -sum k^e != m' (mod m): {bad}")

    # T3
    rng = Random(7)
    checked = bad = sq = sq_expected = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for _ in range(60):
            n = rng.randrange(2, 10 ** 6)
            if n % p == 0:
                continue
            dn = ((n - pow(n, p)) // p) % p
            for g in range(1, 3 * p + 1):
                m = n + g ** p
                if m % p == 0:
                    checked += 1
                    bad += (m // p) % p != dn
                    sq += m % (p * p) == 0
                    sq_expected += dn == 0
    print(f"T3  m = n + g^p, p <= 31: {checked} cases with p | m, cofactor != delta_p(n) (mod p): {bad};  "
          f"p^2 | m in {sq} cases, all with delta_p(n) = 0: {sq == sq_expected}")
    M = 105
    checked = bad = 0
    for _ in range(200):
        n = rng.randrange(2, 10 ** 6)
        for g in range(1, 40):
            m = n + g ** M
            for p in (3, 5, 7):
                if n % p and m % p == 0:
                    checked += 1
                    bad += (m // p) % p != ((n - pow(n, p)) // p) % p
    print(f"    m = n + g^105 (p = 3, 5, 7 together): {checked} cases with p | m, mismatches: {bad}")

    # T4
    powerful = [False] * (X4 + 1)
    powerful[1] = True
    b = 1
    while b * b * b <= X4:
        a = 1
        while a * a * b * b * b <= X4:
            powerful[a * a * b * b * b] = True
            a += 1
        b += 1
    P = [k for k in range(1, X4 + 1) if powerful[k]]
    print(f"T4  powerful numbers up to {X4}: {len(P)}")
    # cliques containing 0: vertices are powerful numbers; edge if the difference is powerful
    idx = {v: i for i, v in enumerate(P)}
    adj = [set() for _ in P]
    Pset = set(P)
    for i, u in enumerate(P):
        for v in P[i + 1:]:
            if (v - u) in Pset:
                adj[i].add(idx[v])
                adj[idx[v]].add(i)
    best = []

    def expand(R, C):
        nonlocal best
        if len(R) > len(best):
            best = R[:]
        if len(R) + len(C) <= len(best):
            return
        for v in sorted(C, key=lambda t: -len(adj[t] & C))[:]:
            if len(R) + len(C) <= len(best):
                return
            expand(R + [v], C & adj[v])
            C = C - {v}

    expand([], set(range(len(P))))
    print(f"    largest set in [0, {X4}] containing 0 with all pairwise differences powerful: "
          f"size {len(best) + 1}: {[0] + sorted(P[i] for i in best)}")


main()
