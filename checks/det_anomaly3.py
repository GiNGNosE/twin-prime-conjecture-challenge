"""Round 12, experiment 4e.  Is the anomalous sequence a wave n^{it} with |t| beyond the range of the first scan?
Second differences of the phase remove the dependence on fine alignment:  y_n = s(n+2) conj(s(n+1))^2 s(n)  ~  exp(i t D2(n)),
D2(n) = log(n+2) - 2 log(n+1) + log(n) ~ -1/n^2.   Scan t, then refine with the exact correlation."""
import numpy as np, math
T = 1500
seqs = np.load("anomaly.npy")
n = np.arange(T, 2 * T).astype(np.float64); ln = np.log(n)
D2 = np.log(n[:-2] + 2) - 2 * np.log(n[:-2] + 1) + np.log(n[:-2])
ts = np.arange(-4e8, 4e8, 2e4)
for nm, s in zip(["alpha", "beta"], [seqs[0], seqs[1]]):
    y = s[2:] * np.conj(s[1:-1]) ** 2 * s[:-2]
    best = (0, 0)
    for i in range(0, len(ts), 4000):
        tt = ts[i:i + 4000]
        c = np.abs(np.exp(-1j * tt[:, None] * D2[None, :]) @ y) / len(y)
        k = int(c.argmax())
        if c[k] > best[0]: best = (float(c[k]), float(tt[k]))
    print("%s: second-difference coherence %.3f at t ~ %.3e (= %.1f T^2)   [a random sequence gives about %.3f]" % (nm, best[0], best[1], best[1] / T / T, 2.5 / math.sqrt(T)))
    # refine: exact correlation on a fine grid around the coarse value
    tc = best[1]; top = (0, 0)
    for lo in np.arange(tc - 2e4, tc + 2e4, 400.0):
        tt = np.arange(lo, lo + 400.0, 0.2)
        c = np.abs(np.exp(-1j * tt[:, None] * ln[None, :]) @ s) / T
        k = int(c.argmax())
        if c[k] > top[0]: top = (float(c[k]), float(tt[k]))
    print("   exact correlation with a single wave after refinement: %.3f at t = %.1f (= %.2f T^2)" % (top[0], top[1], top[1] / T / T))
