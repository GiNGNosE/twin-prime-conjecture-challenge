#!/usr/bin/env python3
"""Numerical checks of three ingredients of Lu-Wang-Wu, Proposition 4.2 (docs/42).

Usage: python3 lww_structure_checks.py        (about 10 s)

Part 1.  Lemma A.1 (counting primitive vectors with a matrix congruence).
    For coprime u in [U,2U], v in [V,2V], let g = [[u,c],[v,d]] in SL_2(Z) with
    0 <= c < u.  Counts of (u,v) with c/u in I3 and g = g0 (mod S) are compared
    with  U*V*|I3| / (zeta(2)*|SL_2(Z/S)|).

Part 2.  The matrix behind the minor-arc estimate (their Section 4.6).
    T_{A,B}(xi) = (e(xi*h*k))_{|h|<=A,|k|<=B}.  Checks
      (a) the determinant matrix (e(xi*det(k,k')))_{k,k' in box} has norm
          ||T_{A,B}(xi)|| * ||T_{B,A}(xi)||   (tensor product structure);
      (b) ||T_{A,B}(xi)||^2 <= sum_{|j|<=2A} min(2B+1, 1/(2||j*xi||))  (Gram/Schur).

Part 3.  Size of n(xi) = ||det matrix|| / Y, Y = A*B, on and off the major arcs.

Part 4.  The parity conjugacy of their Section 4.4: for odd coordinates,
    det(TP,TQ) = -det(P,Q)/2 with T = [[1,0],[1/2,-1/2]].

These confirm the stated identities and inequalities at small size.  They do
not check the combinatorial part of the proof (repeated primes, Sections 4.5,
4.7, 4.8) or the major arcs (Section 5).
"""
import math
from math import gcd

import numpy as np


def part1():
    U = V = 1500
    I3 = (0.2, 0.5)
    for S, n_sl in ((3, 24), (15, 2880)):
        counts = {}
        total = 0
        for u in range(U, 2 * U + 1):
            for v in range(V, 2 * V + 1):
                if gcd(u, v) != 1:
                    continue
                c = (-pow(v, -1, u)) % u          # u*d - v*c = 1, 0 <= c < u
                if not (I3[0] <= c / u < I3[1]):
                    continue
                d = (1 + v * c) // u
                total += 1
                key = (u % S, c % S, v % S, d % S)
                counts[key] = counts.get(key, 0) + 1
        expect = (U + 1) * (V + 1) * (I3[1] - I3[0]) / (math.pi ** 2 / 6) / n_sl
        vals = np.array(list(counts.values()), dtype=float)
        print(f"Part 1: S={S}: classes seen {len(counts)} of {n_sl}; "
              f"expected per class {expect:.1f}; min {vals.min():.0f}, "
              f"max {vals.max():.0f}, mean {vals.mean():.1f}, "
              f"rms deviation {vals.std():.1f} (sqrt(expected) = {math.sqrt(expect):.1f})")


def t_matrix(A, B, xi):
    h = np.arange(-A, A + 1)[:, None]
    k = np.arange(-B, B + 1)[None, :]
    return np.exp(2j * np.pi * xi * h * k)


def dist(x):
    return abs(x - round(x))


def part2():
    A, B = 5, 7
    pts = [(a, b) for a in range(-A, A + 1) for b in range(-B, B + 1)]
    for xi in (0.1234, 1 / 3 + 0.01, 0.37):
        M = np.array([[np.exp(2j * np.pi * xi * (k[0] * kp[1] - k[1] * kp[0]))
                       for kp in pts] for k in pts])
        n_direct = np.linalg.norm(M, 2)
        n_tensor = np.linalg.norm(t_matrix(A, B, xi), 2) * np.linalg.norm(t_matrix(B, A, xi), 2)
        nt2 = np.linalg.norm(t_matrix(A, B, xi), 2) ** 2
        schur = sum(min(2 * B + 1, 1 / (2 * dist(j * xi))) if dist(j * xi) > 0 else 2 * B + 1
                    for j in range(-2 * A, 2 * A + 1))
        print(f"Part 2: xi={xi:.4f}: direct norm {n_direct:.4f}, tensor product {n_tensor:.4f}; "
              f"||T||^2 = {nt2:.2f} <= Schur bound {schur:.2f}: {nt2 <= schur + 1e-9}")


def part3():
    A, B = 40, 60
    Y = A * B

    def n(xi):
        return np.linalg.norm(t_matrix(A, B, xi), 2) * np.linalg.norm(t_matrix(B, A, xi), 2) / Y

    print(f"Part 3: A={A}, B={B}, Y={Y}; n(xi) = norm of the determinant matrix / Y")
    for c, d in ((0, 1), (1, 2), (1, 3), (1, 4), (1, 5), (2, 5), (1, 7), (1, 10)):
        print(f"   xi = {c}/{d}: n = {n(c / d):.4f}   (4/d = {4 / d:.4f})")
    q0, width = 10, 10.0 / Y
    grid = np.linspace(0, 0.5, 2001)
    minor, vals = [], []
    for xi in grid:
        near = any(abs(xi - c / d) <= width for d in range(1, q0 + 1) for c in range(0, d + 1))
        if not near:
            minor.append(xi)
            vals.append(n(xi))
    vals = np.array(vals)
    print(f"   minor arcs (farther than {width:.4f} from every c/d, d <= {q0}): "
          f"{len(vals)} grid points, max n = {vals.max():.4f} at xi = {minor[int(vals.argmax())]:.5f}, "
          f"median {np.median(vals):.4f}")


def part4():
    rng = np.random.default_rng(1)
    ok = True
    for _ in range(1000):
        p1, p2, q1, q2 = (2 * rng.integers(1, 10 ** 6, size=4) + 1).tolist()
        det = p1 * q2 - p2 * q1
        tp, tq = (p1, (p1 - p2) // 2), (q1, (q1 - q2) // 2)
        ok &= (2 * (tp[0] * tq[1] - tp[1] * tq[0]) == -det)
    print("Part 4: det(TP,TQ) = -det(P,Q)/2 for 1000 random odd vectors:", ok)


if __name__ == "__main__":
    part4()
    part2()
    part3()
    part1()
