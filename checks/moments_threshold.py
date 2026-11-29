"""Round 14, experiment 2c.  Where does the deviation between physical windows [X, 2X) and the residue model start?
 Same operator, but with primes <= 47 (15 primes).  If the threshold is about (largest prime)^2, the deviation seen for primes <= 97
 at X = 2000 should now appear only for X well below 47^2 = 2209.  All traces exact."""
import numpy as np, math
src = open("moments_small_vs_haar.py").read().split('print("primes:"')[0].replace("range(2, 98)", "range(2, 48)")
exec(src)
print("primes:", len(P), "max", PM, " sum 1/p = %.3f" % sum(1 / p for p in P))
for X, nh in ((200, 400), (500, 300), (1000, 150), (2000, 80), (4000, 40)):
    phys = moments({p: X % p for p in P}, X, X, None)
    hs = np.array([moments({p: int(rng.integers(0, p)) for p in P}, 0, X, None) for _ in range(nh)])
    mu = hs.mean(0); sd = hs.std(0)
    print("X = %5d: ratio physical/residue-model: " % X + " ".join("%.3f" % (phys[k] / mu[k]) for k in range(K))
          + " | in std units: " + " ".join("%+.1f" % ((phys[k] - mu[k]) / sd[k]) for k in range(K)))
