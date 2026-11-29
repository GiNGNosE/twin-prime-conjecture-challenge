"""Main term of statement B in the toy setting of almost_twin.py (docs/14):
predicted number of pairs z = c*q, z+2 = c'*q' (q, q' primes > 47, z <= X),
from the usual local densities, compared with the direct count 5965 (X = 2e8).

For coprime odd c, c':   #{q} ~ (1/c') * 2*C2 * prod_{l | c c'} (l-1)/(l-2) * integral dt / (log t * log(c t / c')),
C2 = prod_{l>2} (1 - 1/(l-1)^2)."""
import numpy as np, math, sys
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2 * 10**8
G1, G2 = [3, 5], [7, 11, 13]
PW = [17, 19, 23, 29, 31, 37, 41, 43, 47]
cs = sorted((a * b * p, (a, b, p)) for a in G1 for b in G2 for p in PW)
C2 = 1.0
sv = np.ones(10**6 + 1, dtype=bool); sv[:2] = False
for i in range(2, 1001):
    if sv[i]: sv[i*i::i] = False
for l in np.nonzero(sv)[0][1:]:
    C2 *= 1 - 1 / (l - 1.0) ** 2
def integral(c, cp):
    lo = max(48.0, (48.0 * cp - 2) / c); hi = X / c
    if hi <= lo: return 0.0
    u = np.linspace(math.log(lo), math.log(hi), 4001)       # t = e^u, dt = t du
    t = np.exp(u); f = t / (u * np.log((c * t + 2) / cp))
    return float(((f[1:] + f[:-1]) / 2 * np.diff(u)).sum())
tot = 0.0
for c, fc in cs:
    for cp, fp in cs:
        if math.gcd(c, cp) > 1: continue
        loc = 1.0
        for l in set(fc) | set(fp): loc *= (l - 1) / (l - 2)
        tot += 2 * C2 * loc * integral(c, cp) / cp
print(f"twin prime constant C2 = {C2:.7f}")
print(f"predicted number of pairs up to X = {X:.0e}: {tot:.1f}")
