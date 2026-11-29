"""Pairs (n, n+2) with all prime factors <= 7 (S-unit equation x - y = 2): search up to 10^18."""
import itertools
LIM = 10**18
S = set()
def gen(v, ps):
    S.add(v)
    for i, p in enumerate(ps):
        if v * p <= LIM: gen(v * p, ps[i:])
gen(1, [2, 3, 5, 7])
pairs = sorted(n for n in S if n + 2 in S)
print("7-smooth numbers up to 10^18:", len(S), "; pairs (n, n+2):", len(pairs), "; odd pairs:", [(n, n + 2) for n in pairs if n % 2], "; largest pair:", (pairs[-1], pairs[-1] + 2))
