"""Toy picture of the 'two-sided almost twin prime' statement (docs/13, section 2).

z = s*p*q and z+2 = s'*p'*q' with
  s, s'  = one prime from each of two small 'groups'  (marks)
  p, p'  = a prime from a middle window               (the 'long prime')
  q, q'  = a large prime
The statement derived from the manuscripts says: in such two-point counts the
large prime q may be replaced by 'q has no prime factor up to W', multiplied by
the local density of primes among such numbers (a 'proxy').  Here both sides
are simply counted, so this checks the bookkeeping of the main term only; it
is not a test of the conditional proof.
"""
import numpy as np, itertools, sys

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2 * 10**8
G1, G2 = [3, 5], [7, 11, 13]
PW = [17, 19, 23, 29, 31, 37, 41, 43, 47]
W = 47
cs = sorted(a * b * p for a in G1 for b in G2 for p in PW)
M = X // cs[0] + 1

sieve = np.ones(M + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(M**0.5) + 1):
    if sieve[i]: sieve[i*i::i] = False
rough = np.ones(M + 1, dtype=bool); rough[:2] = False
for i in range(2, W + 1):
    if sieve[i]: rough[i::i] = False          # no prime factor <= W
primes = np.nonzero(sieve & rough)[0]          # primes > W
roughs = np.nonzero(rough)[0]                  # W-rough integers > 1

# density of primes among W-rough numbers on logarithmic cells of ratio 1.25
edges = [W + 1.0]
while edges[-1] <= M: edges.append(edges[-1] * 1.25)
edges = np.array(edges)
cp = np.histogram(primes, edges)[0]; cr = np.histogram(roughs, edges)[0]
kappa_cell = cp / np.maximum(cr, 1)

def build(ms, weights):
    zs, ws = [], []
    for c in cs:
        k = np.searchsorted(ms, X // c, side="right")
        zs.append(c * ms[:k].astype(np.int64)); ws.append(weights[:k])
    z = np.concatenate(zs); w = np.concatenate(ws)
    o = np.argsort(z); return z[o], w[o]

kap = kappa_cell[np.searchsorted(edges, roughs, side="right") - 1]
zP, wP = build(primes, np.ones(len(primes)))
zR, wR = build(roughs, kap)

def corr(za, wa, zb, wb):
    i = np.searchsorted(zb, za + 2); i[i >= len(zb)] = len(zb) - 1
    hit = zb[i] == za + 2
    return float((wa[hit] * wb[i[hit]]).sum()), int(hit.sum())

PP, nPP = corr(zP, wP, zP, wP)
RP, nRP = corr(zR, wR, zP, wP)
PR, nPR = corr(zP, wP, zR, wR)
RR, nRR = corr(zR, wR, zR, wR)
print(f"X = {X:.0e}, cofactors c from {cs[0]} to {cs[-1]} ({len(cs)} values)")
print(f"numbers z = c*q (q prime):      {len(zP)}")
print(f"numbers z = c*m (m {W}-rough):  {len(zR)}")
print(f"pairs (prime, prime):           {nPP}")
print(f"proxy on the first side:        {RP:.1f}  (from {nRP} pairs)   ratio {RP/PP:.4f}")
print(f"proxy on the second side:       {PR:.1f}  (from {nPR} pairs)   ratio {PR/PP:.4f}")
print(f"proxy on both sides:            {RR:.1f}  (from {nRR} pairs)   ratio {RR/PP:.4f}")
print(f"statistical noise of the first count: about {1/np.sqrt(nPP):.3f}")
# a few explicit examples
i = np.searchsorted(zP, zP + 2); i[i >= len(zP)] = len(zP) - 1
ex = zP[zP[i] == zP + 2][-3:]
def fac(n):
    f = []; d = 3
    while d * d <= n:
        while n % d == 0: f.append(d); n //= d
        d += 2
    if n > 1: f.append(n)
    return "*".join(map(str, f))
for z in ex: print(f"  {z} = {fac(int(z))},   {z+2} = {fac(int(z)+2)}")
