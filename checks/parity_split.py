"""Round 13, experiment 2.  Parity bookkeeping in the one-sided form  T = S1 + S2  (D = sqrt x).
 S2 = S2_even + S2_odd by the parity of Omega(p+2) (composite p+2).  Exact identities:
     S2_even = -(S1 + Z)/2,      T = (S1 - Z)/2 + S2_odd,
 where Z = sum_p log p * lambda(p+2) * L_small(p+2) = sum_{d<=D} mu(d) sum_{p = -2 (d)} log p * lambda(p+2) * log((p+2)/d).
 Also: positive and negative parts of each piece, and the size of lambda(p+2) in progressions (what a 'fake world' would have to respect)."""
import numpy as np, math, time
t0 = time.time()
x = 10_000_000; N = x + 3
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        seg = spf[p * p::p]; seg[seg == 0] = p
idx = np.arange(N + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]; spf[0] = 0; spf[1] = 1
cur = idx.copy(); Om = np.zeros(N + 1, dtype=np.int8); mu = np.ones(N + 1, dtype=np.int8); last = np.zeros(N + 1, dtype=np.int32)
while True:
    m = cur > 1
    if not m.any(): break
    p = spf[cur[m]]
    mu[m] = np.where(p == last[m], 0, -mu[m]); last[m] = p
    cur[m] //= p; Om[m] += 1
mu[0] = 0
isp = (Om == 1)
logs = np.log(np.maximum(np.arange(N + 1), 1).astype(np.float64))
D = int(math.isqrt(x))
Ls = np.zeros(N + 1)
for d in range(1, D + 1):
    if mu[d]: Ls[d::d] += mu[d] * (logs[d::d] - logs[d])
Lam = np.where(isp, logs, 0.0)
lp = Lam[2:x + 1]                       # log p at n = p
Om2 = Om[4:x + 3]; Ls2 = Ls[4:x + 3]; pr2 = isp[4:x + 3]
lam2 = np.where(Om2 % 2 == 0, 1.0, -1.0)
T = float(np.dot(lp, Lam[4:x + 3])); S1 = float(np.dot(lp, Ls2))
Ll2 = np.where(pr2, 0.0, -Ls2)
S2e = float(np.dot(lp * (Om2 % 2 == 0), Ll2)); S2o = float(np.dot(lp * ((Om2 % 2 == 1) & ~pr2), Ll2))
Z = float(np.dot(lp, lam2 * Ls2))
print("x = 10^7:  T/x = %.4f  S1/x = %.4f  S2_even/x = %+.4f  S2_odd/x = %+.4f  Z/x = %+.4f" % (T / x, S1 / x, S2e / x, S2o / x, Z / x))
print("   check  S2_even = -(S1+Z)/2: %+.4f ;  T = (S1-Z)/2 + S2_odd: %.4f" % (-(S1 + Z) / 2 / x, ((S1 - Z) / 2 + S2o) / x))
print("pieces by Omega(p+2): net, positive part, negative part (units of x)")
for k in (2, 3, 4, 5, 6, 7, 8):
    sel = (Om2 == k) if k < 8 else (Om2 >= 8)
    v = lp * sel * Ll2
    print("   Omega %s: %+.4f  (+%.4f, -%.4f)" % (k if k < 8 else ">=8", v.sum() / x, v[v > 0].sum() / x, -v[v < 0].sum() / x))
v = lp * Ll2
print("   all: positive %.4f, negative %.4f ; ratio of total absolute mass to S1: %.2f" % (v[v > 0].sum() / x, -v[v < 0].sum() / x, np.abs(v).sum() / S1))
# lambda(p+2) in progressions p = -2 mod d
pr = np.nonzero(isp[:x + 1])[0]
lamp = np.where(Om[pr + 2] % 2 == 0, 1, -1).astype(np.int64)
zs = []
for d in range(1, 2001, 2):
    sel = (pr + 2) % d == 0
    c = int(sel.sum())
    if c >= 200: zs.append(lamp[sel].sum() / math.sqrt(c))
zs = np.array(zs)
print("lambda(p+2) over primes p = -2 mod d, odd d < 2000 with at least 200 primes (%d moduli): sum/sqrt(count) has mean %+.2f, rms %.2f, max |.| %.2f" % (len(zs), zs.mean(), zs.std(), np.abs(zs).max()))
print("time %.0fs" % (time.time() - t0))
