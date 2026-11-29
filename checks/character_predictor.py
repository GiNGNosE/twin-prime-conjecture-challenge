"""Round 10, test B: 'suppose a simple function predicts the primes with high purity'.
The known realisation is a real Dirichlet character chi that imitates the Moebius function: chi(p) = -1 for (almost) all primes.
Then  Lam_chi := chi * log = Lam + (rho - delta) * Lam >= Lam   with rho = 1 * chi >= 0,
i.e. a divisor sum with a periodic weight that is an upper bound for Lambda and equals it when few primes have chi(p) = +1.
(Heath-Brown 1983: if such 'exceptional' characters exist infinitely often, there are infinitely many twin primes.)
We measure the purity   sum Lam / sum Lam_chi   and   sum Lam(n)Lam(n+2) / sum Lam_chi(n)Lam_chi(n+2)   for
  (i) the best real characters that actually exist (e.g. d = -163), (ii) ordinary characters, (iii) hypothetical multiplicative
  functions with chi(p) = +1 only on a small random fraction delta of the primes."""
import numpy as np, math, sys, time
X = 1_000_000
isp = np.ones(X + 3, dtype=bool); isp[:2] = False
for i in range(2, int((X + 3) ** 0.5) + 1):
    if isp[i]: isp[i * i::i] = False
primes = np.nonzero(isp)[0]
Lam = np.zeros(X + 3)
for p in primes:
    p = int(p); pk = p
    while pk < X + 3:
        Lam[pk] = math.log(p); pk *= p
logs = np.log(np.arange(1, X + 3, dtype=np.float64))

def kron_prime(d, p):
    if p == 2:
        return 0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1)
    r = d % p
    if r == 0: return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1

def chi_from_primes(vals):
    """completely multiplicative function on 1..X+2 with given values at primes (array aligned with `primes`)"""
    chi = np.ones(X + 3, dtype=np.int8); chi[0] = 0
    for p, v in zip(primes, vals):
        p = int(p)
        if v == 1: continue
        pk = p
        while pk < X + 3:
            if v == 0: chi[pk::pk] = 0; break
            chi[pk::pk] *= -1; pk *= p
    return chi

def lam_chi(chi):
    out = np.zeros(X + 3)
    N = X + 2
    for d in range(1, N + 1):
        c = chi[d]
        if c:
            m = N // d
            if c == 1: out[d:d * m + 1:d] += logs[:m]
            else: out[d:d * m + 1:d] -= logs[:m]
    return out

mu2 = np.ones(X + 3, dtype=np.int8)
for q in range(2, int((X + 3) ** 0.5) + 1): mu2[q * q::q * q] = 0

def report(name, chi, extra=""):
    L = lam_chi(chi * mu2)        # squarefree version: Lam' = (mu^2 chi) * log = Lam + (rho' - delta) * Lam,  rho'(a) = prod_{p|a} (1 + chi(p))
    assert (L >= Lam - 1e-6).all()
    row = []
    for Y in (10**3, 10**4, 10**5, 10**6):
        p1 = Lam[1:Y + 1].sum() / L[1:Y + 1].sum()
        p2 = (Lam[1:Y + 1] * Lam[3:Y + 3]).sum() / (L[1:Y + 1] * L[3:Y + 3]).sum()
        row.append("%.3f/%.3f" % (p1, p2))
    print("%-34s %s   %s" % (name, "   ".join(row), extra), flush=True)

print("purity single / twin, for n <= 10^3, 10^4, 10^5, 10^6")
t0 = time.time()
for d in (-163, -77683, -1333963, -2404147, -114148483, -67, -167, -4):
    vals = [kron_prime(d, int(p)) for p in primes]
    chi = chi_from_primes(vals)
    run = next(int(p) for p, v in zip(primes, vals) if v != -1)
    split = sum(1 / int(p) for p, v in zip(primes, vals) if v == 1 and p <= 1000)
    frac = sum(1 for p, v in zip(primes, vals) if v == 1) / len(primes)
    report("real character d=%d" % d, chi, "first prime with chi != -1: %d ; share of primes < 10^6 with chi(p)=+1: %.3f ; sum_{p<=1000, chi(p)=+1} 1/p = %.3f" % (run, frac, split))
rng = np.random.default_rng(7)
for delta in (0.5, 0.2, 0.05, 0.01, 0.002):
    for rep in range(2):
        vals = np.where(rng.random(len(primes)) < delta, 1, -1)
        chi = chi_from_primes(vals)
        sp = [int(p) for p, v in zip(primes, vals) if v == 1][:4]
        report("hypothetical, chi(p)=+1 for %.1f%%" % (100 * delta), chi, "smallest primes with +1: %s" % sp)
print("time %.0fs" % (time.time() - t0))
