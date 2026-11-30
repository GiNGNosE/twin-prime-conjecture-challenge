#!/usr/bin/env python3
"""lambda(n) lambda(n+2) as the root number of an elliptic curve (needs cypari).

(A) Frey-type curve  E_n : y^2 = x (x - n) (x + 2),  n odd.
    Odd bad primes are exactly the primes dividing n(n+2), all multiplicative.
    Derived:  w(E_n) = -w_2 * prod_{p|n} (-(2/p)) * prod_{p|n+2} (-(-2/p)),
    so  T(n) := w(E_n) * (-1)^(omega(n)+omega(n+2)) * (2/rad n) * (-2/rad(n+2))
    should depend only on n modulo a power of 2.
(B) One-point version  E'_n : y^2 = x^3 - 27 D x - 54 D^2,  D = 1 - 1728 n,
    gcd(n,6)=1, n and D squarefree:
    U(n) := w(E'_n) * mu(n) * (-1/n)  should depend only on n mod 2^a 3^b.
(C) Independent of local root numbers: read the sign off the modular form,
    w = g(1/y) / (y^2 g(y)),  g(y) = sum_m a_m exp(-2 pi m y / sqrt(N)).

usage: python3 root_number_twin.py [X]
"""
import math
import sys
from collections import defaultdict

from cypari import pari


def rad(n):
    return int(pari.factorback(pari.factor(abs(n))[0])) if abs(n) > 1 else 1


def classes(values, mods):
    """smallest modulus in mods on which the value is constant per class"""
    for q in mods:
        seen = defaultdict(set)
        for n, v in values:
            seen[n % q].add(v)
        if all(len(s) == 1 for s in seen.values()):
            return q, {k: next(iter(s)) for k, s in sorted(seen.items())}
    return None, None


def main():
    X = int(sys.argv[1]) if len(sys.argv) > 1 else 20000

    # (A)
    vals = []
    for n in range(3, X, 2):
        E = pari.ellinit([0, 2 - n, 0, -2 * n, 0])
        w = int(pari.ellrootno(E))
        t = w * (-1) ** int(pari.omega(n) + pari.omega(n + 2))
        t *= int(pari.kronecker(2, rad(n))) * int(pari.kronecker(-2, rad(n + 2)))
        vals.append((n, t))
    q, table = classes(vals, [2, 4, 8, 16, 32, 64, 128])
    print(f"(A) odd n < {X}: {len(vals)} curves; T(n) is a function of n mod {q}: {table}")

    # (B)
    vals = []
    for n in range(5, X, 2):
        D = 1 - 1728 * n
        if n % 3 == 0 or not pari.issquarefree(n) or not pari.issquarefree(D):
            continue
        E = pari.ellinit([-27 * D, -54 * D * D])
        w = int(pari.ellrootno(E))
        vals.append((n, w * int(pari.moebius(n)) * int(pari.kronecker(-1, n))))
    mods = [2 ** a * 3 ** b for a in range(0, 7) for b in range(0, 4)]
    q, table = classes(vals, sorted(mods))
    print(f"(B) {len(vals)} curves; U(n) is a function of n mod {q}: {table}")

    # (C) sign from the q-expansion, no local root numbers used
    print("(C)   n   conductor   theta-ratio   lambda*lambda via (A)")
    y = 1.25
    for n in [101, 105, 107, 131, 137, 143, 165, 191, 195, 209]:
        E = pari.ellinit([0, 2 - n, 0, -2 * n, 0])
        N = int(pari.ellglobalred(E)[0])
        B = int(6.0 * y * math.sqrt(N)) + 10
        an = [int(a) for a in pari.ellan(E, B)]
        g = lambda yy: sum(a * math.exp(-2 * math.pi * m * yy / math.sqrt(N))
                           for m, a in enumerate(an, start=1))
        ratio = g(1 / y) / (y * y * g(y))
        ll = (-1) ** int(pari.bigomega(n) + pari.bigomega(n + 2))
        print(f"    {n:4d} {N:10d}   {ratio:+.6f}      lambda(n)lambda(n+2) = {ll:+d}")


if __name__ == "__main__":
    main()
