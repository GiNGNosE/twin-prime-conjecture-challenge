#!/usr/bin/env python3
"""Characteristic 2 probe (F_2[T]): how does mu move inside a derivative coset?

In characteristic 2 every derivative is a square, f' = g^2, and f + f' t^2 has the
same derivative as f.  For squarefree f this script tabulates
      phi_f(t) = mu(f + f' t^2) * mu(f),      deg(f' t^2) < deg f,
as a Boolean function of the coefficients of t and reports
  - how often phi_f is additive (phi(t1+t2) = phi(t1) phi(t2) for all t1, t2),
  - the algebraic degree (degree of the algebraic normal form) of phi_f.
If mu depended only on s mod g on the coset r + s^2, phi_f would be identically 1.

Polynomials over F_2 are Python ints (bit i = coefficient of T^i).
usage: python3 ff_char2_probe.py [samples] [seed] [deg_f max_deg_derivative coefficients_of_t]
"""
import random
import sys
from collections import Counter


def deg(a):
    return a.bit_length() - 1


def mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def mod(a, m):
    dm = deg(m)
    while a and deg(a) >= dm:
        a ^= m << (deg(a) - dm)
    return a


def gcd(a, b):
    while b:
        a, b = b, mod(a, b)
    return a


def deriv(a):
    r, i = 0, 1
    while a >> i:
        if (a >> i) & 1 and i & 1:
            r |= 1 << (i - 1)
        i += 1
    return r


def mobius(f):
    d = deg(f)
    if d <= 0:
        return 1
    fp = deriv(f)
    if fp == 0 or gcd(f, fp) != 1:
        return 0
    # Berlekamp: number of irreducible factors = d - rank(Q - I), Q = Frobenius matrix
    rows = []
    x2 = mod(0b100, f) if d > 2 else mod(0b100, f)
    cur = 1
    for i in range(d):
        rows.append(cur ^ (1 << i))
        cur = mod(mul(cur, x2), f)
    rank = 0
    for bit in range(d):
        piv = next((r for r in rows if (r >> bit) & 1), None)
        if piv is None:
            continue
        rank += 1
        rows = [r ^ piv if (r >> bit) & 1 else r for r in rows if r is not piv]
    return -1 if (d - rank) & 1 else 1


def anf_degree(table, nvars):
    """algebraic degree of a Boolean function given as a truth table (list of 0/1)"""
    a = list(table)
    for i in range(nvars):
        for x in range(1 << nvars):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return max((bin(x).count("1") for x in range(1 << nvars) if a[x]), default=-1)


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
    # sanity: mu on a few known polynomials
    assert mobius(0b111) == -1 and mobius(0b110) == 1 and mobius(0b101) == 0
    assert mobius(0b1011) == -1 and mobius(0b1101) == -1 and mobius(0b10011) == -1

    # deg f, max deg f', number of coefficients of t (need 2*(nv-1) + m < d)
    d, m, nv = (int(v) for v in sys.argv[3:6]) if len(sys.argv) > 5 else (22, 8, 6)
    assert 2 * (nv - 1) + m < d
    additive = total = 0
    degs = Counter()
    identically_one = 0
    for _ in range(samples):
        while True:
            even = sum(random.getrandbits(1) << (2 * i) for i in range(d // 2)) | (1 << d)
            low = random.getrandbits(m + 2)
            f = even ^ low
            fp = deriv(f)
            if fp and deg(fp) <= m and mobius(f) != 0:
                break
        mu0 = mobius(f)
        table = []
        for t in range(1 << nv):
            g = f ^ mul(fp, mul(t, t))
            assert deriv(g) == fp and deg(g) == d
            table.append(0 if mobius(g) == mu0 else 1)
        total += 1
        add = all(table[a ^ b] == table[a] ^ table[b] for a in range(1 << nv) for b in range(a))
        additive += add
        identically_one += not any(table)
        degs[anf_degree(table, nv)] += 1
    print(f"deg f = {d}, deg f' <= {m}, t has {nv} free coefficients, {total} polynomials f")
    print(f"phi_f identically 1 : {identically_one}")
    print(f"phi_f additive      : {additive}")
    print("algebraic degree of phi_f (degree: count):", dict(sorted(degs.items())))


if __name__ == "__main__":
    main()
