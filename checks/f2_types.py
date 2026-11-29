"""Round 13, experiment 1b.  Which rough pairs take part in multiplicative relations, by type?
P = prime member, C = composite member.  A pair is 'free' if it has a prime factor shared with no other pair (then no relation contains it)."""
import numpy as np, math, time
exec(open("f2_rank.py").read().split("t0 = time.time()")[0])
def analyse(X, z):
    spf = spf_sieve(X + 2)
    rows = []; types = []
    for n in range(3, X + 1, 2):
        if spf[n] > z and spf[n + 2] > z:
            rows.append(odd_primes(n, spf) ^ odd_primes(n + 2, spf))
            types.append(("P" if spf[n] == n else "C") + ("P" if spf[n + 2] == n + 2 else "C"))
    cnt = {}
    for r in rows:
        for p in r: cnt[p] = cnt.get(p, 0) + 1
    # iterative removal of rows with a private prime
    rows2 = [set(r) for r in rows]; alive = [True] * len(rows2)
    where = {}
    for i, r in enumerate(rows2):
        for p in r: where.setdefault(p, []).append(i)
    stack = [p for p, c in cnt.items() if c == 1]
    while stack:
        p = stack.pop()
        if cnt.get(p, 0) != 1: continue
        i = next(j for j in where[p] if alive[j])
        alive[i] = False
        for q in rows2[i]:
            cnt[q] -= 1
            if cnt[q] == 1: stack.append(q)
    nr, rk, core = kernel_dim(rows)
    tot = {}; incore = {}
    for i, t in enumerate(types):
        t = "PC" if t in ("PC", "CP") else t
        tot[t] = tot.get(t, 0) + 1
        if alive[i]: incore[t] = incore.get(t, 0) + 1
    print("X=%d, z=%d (z = X^%.2f): pairs %d, independent relations %d" % (X, z, math.log(z) / math.log(X), nr, nr - rk))
    for t in ("PP", "PC", "CC"):
        print("     type %s: %6d pairs, of which %5d can occur in a relation" % (t, tot.get(t, 0), incore.get(t, 0)))
t0 = time.time()
analyse(200_000, 61); analyse(2_000_000, 127); analyse(2_000_000, 31)
print("time %.0fs" % (time.time() - t0))
