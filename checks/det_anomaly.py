"""Round 12, experiment 4c.  Reproduce and analyse the sequence with |F|/N = 0.796 and small correlation with every single wave."""
import numpy as np, math, sys, time
src = open("det_form_worst.py").read().split("n = np.arange(T, 2 * T).astype(np.float64)")[0]
exec(src.replace('T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500', 'T = 1500'))
n = np.arange(T, 2 * T).astype(np.float64); ni = np.arange(T, 2 * T)
isp = np.ones(2 * T, dtype=bool); isp[:2] = False
for i in range(2, int((2 * T) ** 0.5) + 1):
    if isp[i]: isp[i * i::i] = False
primes = np.nonzero(isp)[0]
def cmult():
    f = np.ones(2 * T, dtype=complex)
    for p in primes:
        v = np.exp(2j * math.pi * rng.random()); pk = int(p)
        while pk < 2 * T: f[pk::pk] *= v; pk *= int(p)
    return f[T:2 * T]
rng.random(20 * T); rng.random(len(primes) * 17)          # fast-forward the generator to the start that gave 0.796
f = cmult()
v, seqs = ascend(f.copy(), f.copy(), f.copy(), f.copy(), rounds=200)
print("reproduced value |F|/N = %.3f" % v)
np.save("anomaly.npy", np.array(seqs))
names = ["alpha", "beta", "gamma", "delta"]
for nm, s in zip(names, seqs):
    c, tt = best_wave(s)
    print("  %s: best single-wave correlation %.3f at t=%.0f" % (nm, c, tt))
al, be, ga, de = seqs
# 1. is each sequence a wave on sub-ranges (piecewise wave)?  local frequency from phase increments of consecutive n
for nm, s in zip(names, seqs):
    inc = np.angle(s[1:] * np.conj(s[:-1]))                 # ~ t/n mod 2pi if s = n^{it}
    # coherence of increments within blocks of 100 consecutive n
    coh = [abs(np.exp(1j * inc[i:i + 100]).mean()) for i in range(0, T - 100, 100)]
    print("  %s: coherence of consecutive phase increments in blocks of 100: min %.2f, mean %.2f  (random phases: ~0.09)" % (nm, min(coh), float(np.mean(coh))))
# 2. dependence on residues: is s(n) * conj(wave) a function of n mod q?
for nm, s in zip(names, seqs):
    best = (0, 0)
    for q in range(2, 61):
        m = sum(abs(s[ni % q == r].sum()) for r in range(q)) / T
        if m > best[0]: best = (m, q)
    print("  %s: best 'function of n mod q' score %.3f at q=%d (1.0 = exactly a function of the residue; random ~0.15)" % (nm, best[0], best[1]))
# 3. products: is al(a) de(d) a function of the product ad ?  compare pairs with equal product
P = (ni[:, None] * ni[None, :]).ravel(); W = (al[:, None] * de[None, :]).ravel()
order = np.argsort(P, kind="stable"); Ps = P[order]; Ws = W[order]
same = Ps[1:] == Ps[:-1]
print("  alpha(a) delta(d) on pairs with equal product ad: mean of W1*conj(W2) = %.3f over %d coincidences" % (abs((Ws[1:][same] * np.conj(Ws[:-1][same])).mean()), int(same.sum())))
