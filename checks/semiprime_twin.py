"""Toy picture of statement D (docs/14): N = p'*P' (two primes) and N - 2 = s*q
(q prime, s = one prime from each of K small 'bands').  The one-sided estimate
says: the large prime P' may be replaced by 'no prime factor up to W' times the
local density of primes.  Both sides are simply counted here (bookkeeping only,
not a test of the conditional proof)."""
import numpy as np, sys
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2 * 10**8
G1, G2 = [3, 5], [7, 11, 13]
PW = [17, 19, 23, 29, 31, 37, 41, 43, 47]      # the second prime factor p' of N
W = 47
ss = sorted(a * b for a in G1 for b in G2)
M = X // min(min(ss), PW[0]) + 1
sieve = np.ones(M + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(M**0.5) + 1):
    if sieve[i]: sieve[i*i::i] = False
rough = np.ones(M + 1, dtype=bool); rough[:2] = False
for i in range(2, W + 1):
    if sieve[i]: rough[i::i] = False
primes = np.nonzero(sieve & rough)[0]; roughs = np.nonzero(rough)[0]
edges = [W + 1.0]
while edges[-1] <= M: edges.append(edges[-1] * 1.25)
edges = np.array(edges)
kappa_cell = np.histogram(primes, edges)[0] / np.maximum(np.histogram(roughs, edges)[0], 1)
kap = kappa_cell[np.searchsorted(edges, roughs, side="right") - 1]

def build(cofs, ms, w):
    zs, ws = [], []
    for c in cofs:
        k = np.searchsorted(ms, X // c, side="right")
        zs.append(c * ms[:k].astype(np.int64)); ws.append(w[:k])
    z = np.concatenate(zs); ww = np.concatenate(ws); o = np.argsort(z)
    return z[o], ww[o]

S, wS = build(ss, primes, np.ones(len(primes)))            # s*q
EP, wEP = build(PW, primes, np.ones(len(primes)))          # p'*P'
ER, wER = build(PW, roughs, kap)                           # p'*m, weighted by the density of primes

def corr(zn, wn, zu):
    i = np.searchsorted(zu, zn - 2); i[i >= len(zu)] = len(zu) - 1
    hit = zu[i] == zn - 2
    return float(wn[hit].sum()), int(hit.sum())

a, na = corr(EP, wEP, S); b, nb = corr(ER, wER, S)
print(f"X = {X:.0e}; numbers s*q: {len(S)}; numbers p'*P': {len(EP)}; numbers p'*m (m {W}-rough): {len(ER)}")
print(f"pairs N = p'*P', N-2 = s*q:                 {na}")
print(f"with P' replaced by the proxy:              {b:.1f}  (from {nb} pairs)   ratio {b/a:.4f}")
print(f"statistical noise of the first count: about {1/np.sqrt(na):.4f}")
i = np.searchsorted(S, EP - 2); i[i >= len(S)] = len(S) - 1
ex = EP[S[i] == EP - 2][-3:]
def fac(n):
    f = []; d = 3
    while d * d <= n:
        while n % d == 0: f.append(d); n //= d
        d += 2
    if n > 1: f.append(n)
    return "*".join(map(str, f))
for z in ex: print(f"  N = {z} = {fac(int(z))},   N-2 = {fac(int(z)-2)}")
