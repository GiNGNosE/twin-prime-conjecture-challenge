"""Round 13, experiment 1.  Are there multiplicative relations among the twin-parity signs on rough pairs?
c(n) = lambda(n) lambda(n+2) = lambda(n(n+2)).  A set I of pairs with prod_{n in I} n(n+2) a perfect square forces prod_{n in I} c(n) = +1.
Such sets are the kernel (over F_2) of the matrix: rows = pairs, columns = primes dividing n(n+2) to an odd power.
kernel dimension = (#pairs) - rank = number of independent relations.  If it is 0, every pattern of signs on these pairs is
realised by some completely multiplicative function, so multiplicativity alone says nothing."""
import numpy as np, sys, time, math
def spf_sieve(N):
    spf = np.zeros(N + 1, dtype=np.int32)
    for p in range(2, int(N ** 0.5) + 1):
        if spf[p] == 0:
            seg = spf[p * p::p]; seg[seg == 0] = p
    idx = np.arange(N + 1, dtype=np.int32); spf[spf == 0] = idx[spf == 0]; spf[0] = 0; spf[1] = 1
    return spf
def odd_primes(m, spf):
    out = set()
    while m > 1:
        p = int(spf[m]); m //= p
        if p in out: out.remove(p)
        else: out.add(p)
    return out
def kernel_dim(rows):
    """rows: list of sets of primes.  Returns (#rows, rank)."""
    rows = [set(r) for r in rows]
    nrows = len(rows)
    cnt = {}
    for r in rows:
        for p in r: cnt[p] = cnt.get(p, 0) + 1
    where = {}
    for i, r in enumerate(rows):
        for p in r: where.setdefault(p, []).append(i)
    alive = [True] * nrows
    rank = 0
    stack = [p for p, c in cnt.items() if c == 1]
    while stack:
        p = stack.pop()
        if cnt.get(p, 0) != 1: continue
        i = next(j for j in where[p] if alive[j] and p in rows[j])
        alive[i] = False; rank += 1          # a row with a private prime is independent of the rest
        for q in rows[i]:
            cnt[q] -= 1
            if cnt[q] == 1: stack.append(q)
    core = [rows[i] for i in range(nrows) if alive[i]]
    core = [r for r in core]
    zero = sum(1 for r in core if not r)
    core = [r for r in core if r]
    cols = {}
    for r in core:
        for p in r: cols.setdefault(p, len(cols))
    piv = {}
    for r in core:
        v = 0
        for p in r: v |= 1 << cols[p]
        while v:
            low = v & -v
            if low in piv: v ^= piv[low]
            else: piv[low] = v; rank += 1; break
    return nrows, rank, len(core)
t0 = time.time()
for X, zs in ((200_000, (1, 3, 5, 7, 11, 13, 17, 23, 31, 47)),):
    spf = spf_sieve(X + 2)
    print("X = %d" % X)
    for z in zs:
        rows = []
        for n in range(3, X + 1, 2):
            if spf[n] > z and spf[n + 2] > z:
                rows.append(odd_primes(n, spf) ^ odd_primes(n + 2, spf))
        nr, rk, core = kernel_dim(rows)
        print("   pairs (n, n+2) with no prime factor <= %3d: %7d ; rank %7d ; independent relations %6d (%.1f%% of the pairs) ; core after removing private primes: %d rows   [%.0fs]"
              % (z, nr, rk, nr - rk, 100 * (nr - rk) / max(nr, 1), core, time.time() - t0), flush=True)
