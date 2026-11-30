#!/usr/bin/env python3
"""mu over F_3[T] in terms of the three "digits" in U = T^3.

Write f = f0(U) + T f1(U) + T^2 f2(U).  Then f' = f1(U) - T f2(U), and (derived
in docs/21 sec. 8), up to a sign that depends only on degrees and leading
coefficients:
  (i)  f2 = 0 :   mu(f) = +- chi( Res_U(f0, f1) )
  (ii) f2 != 0, gcd(f1, f2) = 1:   mu(f) = +- chi( Res_U(f2, f1) ) * chi( Res_U(f0 f2 - f1^2, f1^3 - U f2^3) )
       (sign constant once degrees and leading coefficients of f0, f2,
        f0 f2 - f1^2 and f1^3 - U f2^3 are fixed)
(iii) On S_d = { f monic, deg f = d = 3k+1, f2 = 0 }  (|S_d| = 3^(2k+1)) the
      two-point sum  sum mu(f) mu(f+1)  is a sum of complete character sums
      mod f1; perfect-square f1 give a positive term of size ~ |S_d|^(3/4).

usage: python3 ff_digit_formula.py [kmax]
"""
import itertools
import sys
from collections import defaultdict

from ff_coset_character import CHI, P, add, deg, deriv, mul, res, trim


def polys(maxdeg):
    """all polynomials of degree <= maxdeg (including 0)"""
    for c in itertools.product(range(P), repeat=maxdeg + 1):
        yield trim(c)


def monic(k):
    for c in itertools.product(range(P), repeat=k):
        yield tuple(c) + (1,)


def compose(f0, f1, f2):
    n = 3 * (max(len(f0), len(f1), len(f2))) + 3
    out = [0] * n
    for i, c in enumerate(f0):
        out[3 * i] = c
    for i, c in enumerate(f1):
        out[3 * i + 1] = c
    for i, c in enumerate(f2):
        out[3 * i + 2] = c
    return trim(out)


def mu_pellet(f):
    d = deg(f)
    fp = deriv(f)
    if not fp:
        return 0
    return (-1) ** d * CHI[(-1) ** (d * (d - 1) // 2) * res(f, fp) % P]


def neg(a):
    return trim([-x for x in a])


def lc(a):
    return a[-1] if a else 0


def main():
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5

    # (i) and (ii): sign is constant on classes of (degrees, leading coefficients)
    for label, with_f2 in (("(i)  f2 = 0 ", False), ("(ii) f2 != 0, gcd(f1,f2)=1", True)):
        classes = defaultdict(set)
        count = 0
        for k in (1, 2):
            for f1 in monic(k):
                for f0 in polys(k):
                    f2s = [p for p in polys(k - 1) if p] if with_f2 else [()]
                    for f2 in f2s:
                        f = compose(f0, f1, f2)
                        m = mu_pellet(f)
                        if with_f2:
                            q1 = add(mul(f0, f2), neg(mul(f1, f1)))
                            n = add(mul(f1, mul(f1, f1)), neg(mul((0, 1), mul(f2, mul(f2, f2)))))
                            v = CHI[res(f2, f1)] * CHI[res(q1, n)] if q1 and n else 0
                            if not q1 or res(f2, f1) == 0:   # formula needs gcd(f1, f2) = 1
                                continue
                        else:
                            v = CHI[res(f0, f1)] if f0 else 0
                        count += 1
                        key = (k, deg(f0), lc(f0), deg(f2), lc(f2))
                        if with_f2:  # resultant sign conventions also see these
                            key += (deg(q1), lc(q1), deg(n), lc(n))
                        classes[key].add((m, v) if v == 0 or m == 0 else m * v)
        bad = sum(1 for s in classes.values()
                  if len({x for x in s if not isinstance(x, tuple)}) > 1
                  or any(isinstance(x, tuple) and x != (0, 0) for x in s))
        print(f"{label}: {count} polynomials, {len(classes)} classes, inconsistent classes = {bad}")

    # (iii) two-point sum on S_d
    print("\n(iii)  k    d      |S_d|   sum mu(f)mu(f+1)   /|S_d|   /|S_d|^(3/4)   square-f1 part   rest")
    one = (1,)
    for k in range(1, kmax + 1):
        total = sq = 0
        squares = {mul(h, h) for j in range(0, k // 2 + 1) if 2 * j == k for h in monic(j)}
        for f1 in monic(k):
            part = 0
            for f0 in polys(k):
                a = CHI[res(f0, f1)] if f0 else 0
                g = add(f0, one)
                b = CHI[res(g, f1)] if g else 0
                part += a * b
            total += part
            if f1 in squares:
                sq += part
        size = P ** (2 * k + 1)
        print(f"      {k:2d} {3 * k + 1:4d} {size:10d} {total:18d} {total / size:8.4f} "
              f"{total / size ** 0.75:14.3f} {sq:16d} {total - sq:6d}")
    # direct check of (iii) against Pellet for small k
    for k in (1, 2, 3):
        direct = sum(mu_pellet(compose(f0, f1, ())) * mu_pellet(add(compose(f0, f1, ()), one))
                     for f1 in monic(k) for f0 in polys(k))
        print(f"      direct (Pellet) check k={k}: {direct}")


if __name__ == "__main__":
    main()
