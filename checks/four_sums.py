"""Round 13, experiment 3.  Rough pairs with z > x^(1/3): every rough number is a prime (P) or a product of two primes (E).
 a = indicator of z-rough numbers, b = a * lambda.  Then  1_P = (a - b)/2  and
     #twin primes = (AA - AB - BA + BB)/4,   AA = sum a(n)a(n+2), AB = sum a(n)b(n+2), BA = sum b(n)a(n+2), BB = sum b(n)b(n+2).
 Also: (1) mean of lambda over z-rough numbers against  -rho(u-1) x/log x  (rho = Dickman, u = log x/log z);
       (2) Liouville form of the one-sided identity:  T = -Z - Zgt (up to prime squares), where
           Z   = sum_{d<=D, d squarefree} sum_e lambda(e) log e Lambda(de-2),
           Zgt = sum_{e<D} lambda(e) log e sum_{d>D, d squarefree} Lambda(de-2)      (D = sqrt x; Zgt is a Type I sum)."""
import numpy as np, math, time
t0 = time.time()
x = 10_000_000; N = x + 3
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        seg = spf[p * p::p]; seg[seg == 0] = p
idx = np.arange(N + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]; spf[0] = 0; spf[1] = 1
cur = idx.copy(); Om = np.zeros(N + 1, dtype=np.int8); sqf = np.ones(N + 1, dtype=bool); last = np.zeros(N + 1, dtype=np.int32)
while True:
    m = cur > 1
    if not m.any(): break
    p = spf[cur[m]]
    sqf[m] &= (p != last[m]); last[m] = p
    cur[m] //= p; Om[m] += 1
sqf[0] = False
lam = np.where(Om % 2 == 0, 1, -1).astype(np.int64)
isp = (Om == 1)
logs = np.log(np.maximum(np.arange(N + 1), 1).astype(np.float64))

print("(A) four sums over z-rough pairs (n, n+2), n <= x = 10^7")
for z in (220, 400, 1000):
    a = (spf > z); a[:2] = False
    a0 = a[1:x + 1]; a2 = a[3:x + 3]; l0 = lam[1:x + 1]; l2 = lam[3:x + 3]
    pair = a0 & a2
    AA = int(pair.sum()); AB = int(l2[pair].sum()); BA = int(l0[pair].sum()); BB = int((l0[pair] * l2[pair]).sum())
    PP = int((pair & isp[1:x + 1] & isp[3:x + 3]).sum())
    PE = int((pair & isp[1:x + 1] & ~isp[3:x + 3]).sum()); EP = int((pair & ~isp[1:x + 1] & isp[3:x + 3]).sum()); EE = AA - PP - PE - EP
    print("   z = %4d (x^%.2f): AA = %d, AB = %d, BA = %d, BB = %d ; (AA-AB-BA+BB)/4 = %d, twin primes = %d ; PP %.1f%%, PE+EP %.1f%%, EE %.1f%% ; BB/AA = %+.3f"
          % (z, math.log(z) / math.log(x), AA, AB, BA, BB, (AA - AB - BA + BB) // 4, PP, 100 * PP / AA, 100 * (PE + EP) / AA, 100 * EE / AA, BB / AA))

print("(B) sum of lambda over z-rough n <= x, in units of x/log x, against -rho(u-1)")
def rho(v):                      # Dickman, exact for v <= 2, numerical beyond
    if v <= 1: return 1.0
    if v <= 2: return 1 - math.log(v)
    h = 1e-3; ts = [1 + i * h for i in range(int(round((v - 1) / h)) + 1)]
    vals = {}
    r = 1.0; out = []
    grid = np.arange(0, v + h / 2, h); R = np.ones(len(grid))
    for i, t in enumerate(grid):
        if t <= 1: R[i] = 1.0
        else: R[i] = R[i - 1] - h * R[i - int(round(1 / h))] / t
    return float(R[-1])
for u in (2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
    z = x ** (1 / u)
    a = (spf > z); a[:2] = False
    s = int(lam[2:x + 1][a[2:x + 1]].sum()); c = int(a[2:x + 1].sum())
    print("   u = %.1f (z = %7.1f): rough numbers %7d, sum of lambda %8d = %+.3f x/log x ; -rho(u-1) = %+.3f ; ratio to count %+.4f"
          % (u, z, c, s, s * math.log(x) / x, -rho(u - 1), s / c))

print("(C) Liouville form of the one-sided identity, D = sqrt x")
D = int(math.isqrt(x))
Lam = np.where(isp, logs, 0.0)
w = Lam[2:x + 1]                 # Lambda(n-2) for n = 4..x+2 (primes only; prime powers ignored)
Gs = np.zeros(N + 1); Gl = np.zeros(N + 1)
ll = lam * logs
for d in range(1, D + 1):        # d <= D squarefree, e = n/d
    if sqf[d]:
        Gs[d::d] += ll[1:N // d + 1]
for e in range(2, D + 1):        # e < D... d = n/e > D squarefree
    lo = D + 1; hi = N // e
    if hi >= lo:
        Gl[e * lo:e * hi + 1:e] += ll[e] * sqf[lo:hi + 1]
T = float(np.dot(w, Lam[4:x + 3])); Z = float(np.dot(w, Gs[4:x + 3])); Zgt = float(np.dot(w, Gl[4:x + 3]))
print("   T/x = %.4f, Z/x = %+.4f, Zgt/x = %+.4f, -(Z+Zgt)/x = %.4f" % (T / x, Z / x, Zgt / x, -(Z + Zgt) / x))
print("time %.0fs" % (time.time() - t0))
