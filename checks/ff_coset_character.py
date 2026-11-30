#!/usr/bin/env python3
"""Function-field mechanism (Sawin-Shusterman) in the smallest case, F_3[T].

Checks, by brute force:
 (1) Pellet's formula  mu(f) = (-1)^deg(f) * chi(Disc f)  for all monic f of
     degree <= DMAX over F_3  (chi = quadratic character of F_3).
 (2) On a coset  r + {a + b T^3 (+ c T^6)}  the derivative is constant (= r'),
     and  mu(r+s) = c_r * psi(r+s)  where psi(g) = chi(Res(g, r')) depends only
     on g mod r' and is multiplicative in g, i.e. a quadratic character mod r'.
Prints one coset as a table.

usage: python3 ff_coset_character.py [DMAX] [seed]
Polynomials are tuples of coefficients, lowest degree first.
"""
import itertools
import random
import sys

P = 3
CHI = {0: 0, 1: 1, 2: -1}


def trim(a):
    a = list(a)
    while a and a[-1] % P == 0:
        a.pop()
    return tuple(x % P for x in a)


def deg(a):
    return len(a) - 1


def add(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def mul(a, b):
    if not a or not b:
        return ()
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return trim(c)


def divmod_(a, b):
    a = list(a)
    inv = pow(b[-1], P - 2, P)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % P
        k = len(a) - len(b)
        q[k] = c
        for i, y in enumerate(b):
            a[i + k] = (a[i + k] - c * y) % P
        while a and a[-1] == 0:
            a.pop()
    return trim(q), tuple(a)


def deriv(a):
    return trim([i * a[i] for i in range(1, len(a))])


def res(f, g):
    """Resultant over F_3 by the Euclidean algorithm."""
    if not f or not g:
        return 0
    if deg(g) == 0:
        return pow(g[0], deg(f), P)
    if deg(f) == 0:
        return pow(f[0], deg(g), P)
    _, r = divmod_(f, g)
    if not r:
        return 0
    sign = -1 if (deg(f) * deg(g)) % 2 else 1
    return sign * pow(g[-1], deg(f) - deg(r), P) * res(g, r) % P


def monics(d):
    for low in itertools.product(range(P), repeat=d):
        yield tuple(low) + (1,)


def irreducibles(dmax):
    out = []
    for d in range(1, dmax + 1):
        for f in monics(d):
            if all(divmod_(f, g)[1] for g in out if 2 * deg(g) <= d):
                out.append(f)
    return out


def factor(f, irr):
    fac = []
    for g in irr:
        if 2 * deg(g) > deg(f):
            break
        while True:
            q, r = divmod_(f, g)
            if r:
                break
            fac.append(g)
            f = q
    if deg(f) > 0:
        fac.append(f)
    return fac


def mobius(f, irr):
    fac = factor(f, irr)
    return 0 if len(set(fac)) < len(fac) else (-1) ** len(fac)


def pellet(f):
    d = deg(f)
    disc = (-1) ** (d * (d - 1) // 2) * res(f, deriv(f)) % P
    return (-1) ** d * CHI[disc]


def show(f):
    terms = []
    for i in range(deg(f), -1, -1):
        c = f[i]
        if c == 0:
            continue
        mono = "1" if i == 0 else ("T" if i == 1 else f"T^{i}")
        terms.append(mono if c == 1 or i == 0 and c == 1 else (f"{c}" if i == 0 else f"{c}{mono}"))
    return " + ".join(terms) if terms else "0"


def main():
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    irr = irreducibles(dmax // 2 + 1)

    bad = total = 0
    for d in range(1, dmax + 1):
        for f in monics(d):
            total += 1
            bad += mobius(f, irr) != pellet(f)
    print(f"(1) Pellet: {total} monic polynomials of degree <= {dmax}, mismatches = {bad}")

    # (2) cosets r + s, s in span{1, T^3, T^6} with deg s < deg r
    cosets = fails = 0
    example = None
    for d in range(4, dmax + 1):
        svars = [k for k in (0, 3, 6) if k < d]
        for _ in range(200):
            r = tuple(random.randrange(P) for _ in range(d)) + (1,)
            rp = deriv(r)
            if deg(rp) < 1:
                continue
            vals = []
            for cs in itertools.product(range(P), repeat=len(svars)):
                s = [0] * d
                for k, c in zip(svars, cs):
                    s[k] = c
                f = add(r, trim(s))
                assert deriv(f) == rp
                vals.append((f, mobius(f, irr), CHI[res(f, rp)]))
            nz = [(m, c) for _, m, c in vals if c != 0]
            ratios = {m * c for m, c in nz}
            ok = len(ratios) <= 1 and all((m == 0) == (c == 0) for _, m, c in vals)
            cosets += 1
            fails += not ok
            if example is None and d == 5 and len(nz) >= 7 and len({m for m, _ in nz}) == 2:
                example = (r, rp, vals, ratios.pop())
    print(f"(2) cosets tested = {cosets}, cosets where mu != const * chi(Res(., r')) : {fails}")

    r, rp, vals, c = example
    print(f"\nexample: r = {show(r)},  r' = {show(rp)},  constant c_r = {c:+d}")
    print(f"{'f = r + a + b T^3':34s} {'factors':>8s} {'mu(f)':>6s} {'chi(Res(f,r\'))':>15s}")
    for f, m, ch in vals:
        print(f"{show(f):34s} {len(factor(f, irr)):8d} {m:+6d} {ch:+15d}")


if __name__ == "__main__":
    main()
