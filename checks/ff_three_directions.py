#!/usr/bin/env python3
"""F_3[T]: the Moebius function along the three B-lines through f (B = F_3[T^3]).

(V1) directions 1, T, T^2:  with  y = f',  x = f - T f',  h = f + T f',
       mu(f + s)     = const * chi(Res(f + s,     y))
       mu(f + T s)   = const * chi(Res(f + T s,   x))
       mu(f + T^2 s) = const * chi(Res(f + T^2 s, h))        (s in B; f(0) != 0 for T, T^2)
     and y, x, h do not change along the respective line.
(V2) discriminant form.  f = a(U) + T b(U) + T^2 e(U), U = T^3, D = b^2 - a e:
       e(T^3) * f = (f')^2 - D(T^3)      and
       mu(f) = +- chi(Res_U(b, e)) * chi(Res_U(b^3 - U e^3, D))   (gcd(b,e) = 1)
(V3) two-point sums on cosets r + B_{<=K} as a function of deg r':
     when deg r' < 2(K+1) the sum is in the Polya-Vinogradov range.

usage: python3 ff_three_directions.py [seed]
"""
import itertools
import math
import random
import sys
from collections import defaultdict

from ff_coset_character import CHI, P, add, deg, deriv, mul, res, trim
from ff_digit_formula import compose, mu_pellet, neg, polys

T1 = (0, 1)
T2 = (0, 0, 1)


def lift(s):
    """s(U) -> s(T^3)"""
    return compose(s, (), ())


def rand_poly(d, monic=True):
    c = [random.randrange(P) for _ in range(d)] + [1 if monic else random.randrange(1, P)]
    return trim(c)


def main():
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 3)

    # (V1)
    bad = tested = 0
    for _ in range(150):
        f = rand_poly(random.choice([9, 10, 11, 12]))
        fp = deriv(f)
        if not fp:
            continue
        mods = {"1": ((1,), fp), "T": (T1, add(f, neg(mul(T1, fp)))), "T^2": (T2, add(f, mul(T1, fp)))}
        for name, (m, w) in mods.items():
            if not w or (name != "1" and f[0] == 0):   # needs gcd(f, M) = 1
                continue
            ratios = set()
            ok = True
            for s in polys(2):
                g = add(f, mul(m, lift(s)))
                gp = deriv(g)
                inv = {"1": gp, "T": add(g, neg(mul(T1, gp))), "T^2": add(g, mul(T1, gp))}[name]
                ok &= inv == w
                mu, ch = mu_pellet(g), CHI[res(g, w)]
                if (mu == 0) != (ch == 0):
                    ok = False
                elif mu:
                    ratios.add(mu * ch)
            tested += 1
            bad += (not ok) or len(ratios) > 1
    print(f"(V1) lines tested = {tested} (27 points each), lines where the character description fails = {bad}")

    # (V2)
    classes = defaultdict(set)
    ident_bad = cnt = 0
    for k in (1, 2):
        for a in polys(k):
            for b in polys(k):
                for e in polys(k):
                    if not e or not b:
                        continue
                    f = compose(a, b, e)
                    fp = deriv(f)
                    D = add(mul(b, b), neg(mul(a, e)))
                    lhs = mul(lift(e), f)
                    rhs = add(mul(fp, fp), neg(lift(D)))
                    ident_bad += lhs != rhs
                    if res(b, e) == 0 or not D:
                        continue
                    n = add(mul(b, mul(b, b)), neg(mul((0, 1), mul(e, mul(e, e)))))
                    v = CHI[res(b, e)] * CHI[res(n, D)]
                    m = mu_pellet(f)
                    cnt += 1
                    key = (deg(a), a[-1] if a else 0, deg(b), b[-1], deg(e), e[-1], deg(D), D[-1])
                    classes[key].add(m * v if (m and v) else (m, v))
    bad = sum(1 for s in classes.values()
              if len({x for x in s if not isinstance(x, tuple)}) > 1
              or any(isinstance(x, tuple) and x != (0, 0) for x in s))
    print(f"(V2) identity e f = f'^2 - D fails in {ident_bad} cases; "
          f"discriminant form: {cnt} polynomials, {len(classes)} classes, inconsistent = {bad}")

    # (V3)
    K = 4
    H = P ** (K + 1)
    one = (1,)
    print(f"(V3) cosets r + B_(<={K}), |H| = {H}; PV range when deg r' < {2 * (K + 1)}")
    print("     deg r'  cosets  rms|S2|/|H|  max|S2|/|H|   sqrt(3^deg r')/|H|")
    for m in (3, 4, 6, 7, 9, 10, 12):
        vals = []
        for _ in range(60):
            if m % 3 == 0:
                r1, r2 = rand_poly(m // 3, monic=False), (rand_poly(m // 3 - 1, monic=False) if m >= 3 else ())
            else:
                r2, r1 = rand_poly((m - 1) // 3, monic=False), rand_poly((m - 1) // 3, monic=False)
            r = compose((), r1, r2)
            rp = deriv(r)
            assert deg(rp) == m
            S2 = 0
            for a in polys(K):
                f = add(r, lift(a))
                d = deg(f)
                sg = (-1) ** (d * (d - 1) // 2)
                S2 += CHI[sg * res(f, rp) % P] * CHI[sg * res(add(f, one), rp) % P]
            vals.append(abs(S2) / H)
        rms = math.sqrt(sum(v * v for v in vals) / len(vals))
        print(f"     {m:6d} {len(vals):7d} {rms:12.4f} {max(vals):12.4f} {3 ** (m / 2) / H:20.4f}")


if __name__ == "__main__":
    main()
