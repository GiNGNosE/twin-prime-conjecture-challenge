#!/usr/bin/env python3
"""Checks of components of the minor-arc argument in the OpenAI manuscript
"The Poisson-Dirichlet law for prime predecessors" (Sections 3 and 4), docs/55.

Usage: python3 oai_structure_checks.py     (about 1 s)

Part 1 (Lemma 3.3, "Root residues"): the elementary Kloosterman bound.
    K_m(h,k) = sum over units y mod m of e((h y + k y^{-1})/m).
    (a) sum_{h,k} |K_m(h,k)|^4 = m^2 T_m, T_m = number of unit quadruples with equal sums
        and equal sums of inverses;
    (b) T_m <= 2 m^2 tau_3(m);
    (c) |K_m(h,k)|^4 * phi(m/g) <= m^2 T_m with g = gcd(h,k,m).
Part 2 (Section 4.1): the primewise identity.  For one prime with p+1 lines, visits 0..N,
    hit indicators H_j(l), damping eta_j and a set A of active visits, the factor
        (1/(p+1)) sum_l prod_{j in A} H_j(l) prod_{j not in A} (1 - eta_j H_j(l))
    equals the sum over lifespans: baseline b' plus ghost pairs when A is empty; when A is
    not empty, the common line, the damping between min A and max A, and at most one ghost
    extension at each end.
Part 3 (Section 4.6): the identity for distinct performed births,
        1[distinct] = sum over collections C of disjoint nonsingleton blocks of
                      prod (-1)^(|C|-1) (|C|-1)! * 1[all addresses in C performed, equal values],
    and the count of collections of rank r, weighted by |coefficient|, against Q^(2r).
Part 4 (Section 4.4): the lattice box.  For the lattice {(h + l*alpha, l/Y)} with
    ||l*alpha|| > Y^(-0.7) for 1 <= l <= Y^0.2, the shortest vector has length in
    [Y^(-0.8), 2 Y^(-0.5)], and the reduced basis gives a box with sides in [Y^0.1, Y^0.9].
Part 5 (Section 4.4): weighted Schur constants for the ghost operation: with q, rho^2 > sqrt(q)
    and V in [0.6, 0.8], a single v_0 makes both parentheses at most one.

These check individual identities and inequalities used in the manuscript.  They do not
verify the manuscript.
"""
import itertools
import math
import random
from math import gcd

import numpy as np


def tau3(m):
    return sum(1 for a in range(1, m + 1) if m % a == 0
               for b in range(1, m // a + 1) if (m // a) % b == 0)


def phi(m):
    return sum(1 for a in range(1, m + 1) if gcd(a, m) == 1)


def part1():
    print("Part 1. Kloosterman fourth moment and the elementary bound")
    worst_b, worst_c = 0.0, 0.0
    for m in list(range(2, 41)) + [45, 48, 60, 64, 72]:
        units = [y for y in range(1, m + 1) if gcd(y, m) == 1]
        inv = {y: pow(y, -1, m) for y in units}
        # T_m by counting pairs with the same (sum, sum of inverses)
        cnt = {}
        for y1 in units:
            for y2 in units:
                key = ((y1 + y2) % m, (inv[y1] + inv[y2]) % m)
                cnt[key] = cnt.get(key, 0) + 1
        T = sum(v * v for v in cnt.values())
        y = np.array(units)
        yi = np.array([inv[u] for u in units])
        h = np.arange(m)
        E1 = np.exp(2j * np.pi * np.outer(h, y) / m)       # e(h y / m)
        E2 = np.exp(2j * np.pi * np.outer(h, yi) / m)      # e(k y^-1 / m)
        with np.errstate(all="ignore"):                    # spurious BLAS warnings on some platforms
            K = E1 @ E2.T                                  # K[h,k]
        assert np.isfinite(K).all()
        fourth = float((np.abs(K) ** 4).sum())
        assert abs(fourth - m * m * T) < 1e-6 * m * m * T + 1e-6, (m, fourth, m * m * T)
        worst_b = max(worst_b, T / (2 * m * m * tau3(m)))
        for hh in range(m):
            for kk in range(m):
                g = gcd(gcd(hh, kk), m)
                worst_c = max(worst_c, abs(K[hh, kk]) ** 4 * phi(m // g) / (m * m * T))
    print(f"  (a) sum |K|^4 = m^2 T_m for all m tested")
    print(f"  (b) max of T_m / (2 m^2 tau_3(m)) = {worst_b:.4f}  (must be <= 1)")
    print(f"  (c) max of |K_m(h,k)|^4 phi(m/g) / (m^2 T_m) = {worst_c:.4f}  (must be <= 1)")


def part2(trials=4000):
    print("Part 2. Primewise identity (lifespan expansion)")
    rng = random.Random(1)
    worst = 0.0
    for _ in range(trials):
        N = rng.randint(1, 7)
        nl = rng.randint(2, 5)                     # number of lines, p + 1
        line = [rng.randrange(nl) for _ in range(N + 1)]
        eta = [rng.uniform(0.1, 0.9) for _ in range(N + 1)]
        A = [j for j in range(N + 1) if rng.random() < 0.3]
        H = lambda j, l: 1.0 if line[j] == l else 0.0
        lhs = 0.0
        for l in range(nl):
            t = 1.0
            for j in range(N + 1):
                t *= H(j, l) if j in A else (1 - eta[j] * H(j, l))
            lhs += t
        lhs /= nl
        if not A:
            rhs = 1 - sum(eta) / nl
            for a in range(N + 1):
                for c in range(a + 1, N + 1):
                    if line[a] == line[c]:
                        t = eta[a] * eta[c]
                        for j in range(a + 1, c):
                            t *= 1 - eta[j] * H(j, line[a])
                        rhs += t / nl
        else:
            if len({line[j] for j in A}) > 1:
                rhs = 0.0
            else:
                l = line[A[0]]
                a, c = min(A), max(A)
                mid = 1.0
                for j in range(a + 1, c):
                    if j not in A:
                        mid *= 1 - eta[j] * H(j, l)
                pre = 1.0                           # no ghost, or one ghost at h < a
                for h in range(a):
                    t = eta[h] * H(h, l)
                    for j in range(h + 1, a):
                        t *= 1 - eta[j] * H(j, l)
                    pre -= t
                suf = 1.0
                for h in range(c + 1, N + 1):
                    t = eta[h] * H(h, l)
                    for j in range(c + 1, h):
                        t *= 1 - eta[j] * H(j, l)
                    suf -= t
                rhs = mid * pre * suf / nl
        worst = max(worst, abs(lhs - rhs))
    print(f"  {trials} random configurations, max |lhs - rhs| = {worst:.2e}")


def set_partitions_blocks(elems):
    """All collections of disjoint nonsingleton subsets of elems."""
    if not elems:
        yield []
        return
    first, rest = elems[0], elems[1:]
    for coll in set_partitions_blocks(rest):          # first is in no block
        yield coll
    for size in range(1, len(rest) + 1):               # first is in a block with `size` others
        for others in itertools.combinations(rest, size):
            remaining = [e for e in rest if e not in others]
            for coll in set_partitions_blocks(remaining):
                yield [(first,) + others] + coll


def part3():
    print("Part 3. Identity for distinct performed births")
    rng = random.Random(2)
    bad = 0
    n = 6
    colls = list(set_partitions_blocks(list(range(n))))
    for _ in range(300):
        val = [rng.randrange(3) for _ in range(n)]
        perf = [rng.random() < 0.75 for _ in range(n)]
        pv = [val[i] for i in range(n) if perf[i]]
        lhs = 1 if len(set(pv)) == len(pv) else 0
        rhs = 0
        for coll in colls:
            t = 1
            for C in coll:
                if all(perf[i] for i in C) and len({val[i] for i in C}) == 1:
                    t *= (-1) ** (len(C) - 1) * math.factorial(len(C) - 1)
                else:
                    t = 0
                    break
            rhs += t
        bad += lhs != rhs
    print(f"  n = {n} addresses, {len(colls)} collections, 300 random value/flag assignments: mismatches = {bad}")
    for Q in (5, 6, 7):
        mass = {}
        for coll in set_partitions_blocks(list(range(Q))):
            r = sum(len(C) - 1 for C in coll)
            mass[r] = mass.get(r, 0) + math.prod(math.factorial(len(C) - 1) for C in coll)
        ok = all(mass[r] <= Q ** (2 * r) for r in mass)
        print(f"  Q = {Q}: coefficient mass by rank {dict(sorted(mass.items()))}; all <= Q^(2r): {ok}")


def reduce_basis(b1, b2):
    while True:
        if b1 @ b1 > b2 @ b2:
            b1, b2 = b2, b1
        m = round(float(b1 @ b2) / float(b1 @ b1))
        if m == 0:
            return b1, b2
        b2 = b2 - m * b1


def part4(trials=2000):
    print("Part 4. Lattice box from the first good-state test")
    rng = random.Random(3)
    Y = 1.0e8
    kept = 0
    lo, hi, amin, amax = 9.0, 0.0, 9e99, 0.0
    for trial in range(trials):
        if trial % 2 == 0:
            alpha = rng.random()
        else:                                        # adversarial: alpha close to a rational with small denominator
            l0 = rng.randint(1, int(Y ** 0.2))
            a0 = rng.randrange(l0 + 1)
            alpha = a0 / l0 + rng.choice([0.5, 0.99, 1.01, 2.0, 30.0]) * Y ** -0.7 / l0
        l = np.arange(1, int(Y ** 0.2) + 1)
        frac = np.abs(l * alpha - np.round(l * alpha))
        if frac.min() <= Y ** -0.7:
            continue
        kept += 1
        b1, b2 = reduce_basis(np.array([1.0, 0.0]), np.array([alpha, 1.0 / Y]))
        lam = math.sqrt(float(b1 @ b1))
        lo, hi = min(lo, lam * Y ** 0.8), max(hi, lam * Y ** 0.5)
        A1, B1 = 1.0 / lam, Y * lam                  # sides of the coordinate box, up to constants
        amin, amax = min(amin, min(A1, B1)), max(amax, max(A1, B1))
    print(f"  Y = 1e8, {kept} of {trials} values of alpha (half random, half near rationals with denominator <= Y^0.2) pass the test")
    print(f"  min of lambda * Y^0.8 = {lo:.3f} (must be >= 1);  max of lambda * Y^0.5 = {hi:.3f} (bounded, <= (4/3)^(1/4) = 1.075)")
    print(f"  box sides: min = Y^{math.log(amin) / math.log(Y):.3f}, max = Y^{math.log(amax) / math.log(Y):.3f}  (within [Y^0.1, Y^0.9])")


def part5():
    print("Part 5. Schur weight for the ghost operation")
    for q in (0.25, 0.5, 0.81):
        rho = (math.sqrt(q)) ** 0.5 * 1.02 if (math.sqrt(q)) ** 0.5 * 1.02 < 1 else 0.999
        assert rho * rho > math.sqrt(q) and rho < 1
        need = 0.0
        for qj in (q, math.sqrt(q)):
            eta = 1 - qj
            for V in (0.6, 0.8):
                # qj/rho^2 + eta*c/(rho*v0) <= 1  for c in {1, V}
                for c in (1.0, V):
                    need = max(need, eta * c / (rho * (1 - qj / rho ** 2)))
        print(f"  q = {q}: rho = {rho:.4f}, any v_0 >= {need:.2f} makes both parentheses <= 1")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
