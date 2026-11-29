"""Round 15, experiment B.  The model in which the parity barrier is broken (Kontorovich, 'A pseudo-twin primes theorem', arXiv:math/0507569):
 S = { floor(iL(n)) : n >= 1 },  iL = inverse of Li.  S has the same density 1/log m as the primes but no arithmetic structure.
 Theorem there: #{p <= x prime, p in S} ~ x / log^2 x  (constant 1, no singular series).
 Here: (1) count check; (2) what distinguishes S from the true 'partner set' {m : m+2 prime}:
       correlation with additive characters e(a m / q) (arithmetic structure) and with smooth phases e(h Li(m))."""
import numpy as np, math
from scipy.special import expi
x = 10_000_000
m = np.arange(2, x + 2, dtype=np.float64)
Li = expi(np.log(m)) - expi(math.log(2.0))
inS = np.floor(Li[1:]) > np.floor(Li[:-1])          # an integer n with Li(m) < n <= Li(m+1)   (m = 2..x)
mm = np.arange(2, x + 1)
sieve = np.ones(x + 4, dtype=bool); sieve[:2] = False
for p in range(2, int((x + 4) ** 0.5) + 1):
    if sieve[p]: sieve[p * p::p] = False
isp = sieve[2:x + 1]; partner = sieve[4:x + 3]      # partner[m] : m+2 prime
print("(1) x = 10^7: |S| = %d, primes = %d ; primes in S = %d ; integral of dt/log^2 t = %.0f ; twin primes p <= x: %d (= %.3f times the integral)"
      % (inS.sum(), isp.sum(), (inS & isp).sum(), np.sum(1 / np.log(mm.astype(np.float64)) ** 2), (isp & partner).sum(),
         (isp & partner).sum() / np.sum(1 / np.log(mm.astype(np.float64)) ** 2)))
print("(2) normalised correlations |sum_{m in set} e(...)| / |set|")
print("    additive characters e(a m / q), largest over a != 0:")
for q in (3, 4, 5, 7, 8, 9, 11):
    row = []
    for name, st in (("S", inS), ("{m: m+2 prime}", partner)):
        idx = mm[st]
        v = max(abs(np.exp(2j * math.pi * a * (idx % q) / q).sum()) for a in range(1, q)) / len(idx)
        row.append("%s: %.4f" % (name, v))
    print("       q = %2d: %s   (1/phi(q) = %.4f for squarefree q)" % (q, " ; ".join(row), 1 / sum(1 for a in range(1, q + 1) if math.gcd(a, q) == 1)))
print("    smooth phases e(h Li(m+1)):")
for h in (1, 2, 3):
    row = []
    for name, st in (("S", inS), ("{m: m+2 prime}", partner)):
        ph = np.exp(2j * math.pi * h * Li[1:][st])
        row.append("%s: %.4f" % (name, abs(ph.sum()) / st.sum()))
    print("       h = %d: %s" % (h, " ; ".join(row)))
print("    noise level 1/sqrt(|set|): S %.4f, partner %.4f" % (1 / math.sqrt(inS.sum()), 1 / math.sqrt(partner.sum())))
