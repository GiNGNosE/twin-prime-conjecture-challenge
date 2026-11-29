"""Round 12, experiment 4f.  Re-check the local maxima reached from random phases (|F|/N ~ 0.15) with the second-difference test,
which detects waves n^{it} for |t| far beyond the first scan (here up to 2000 T^2)."""
import numpy as np, math, sys, time
src = open("det_form_worst.py").read().split("n = np.arange(T, 2 * T).astype(np.float64)")[0]
exec(src.replace('T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500', 'T = 1500'))
n = np.arange(T, 2 * T).astype(np.float64)
D2 = np.log(n[:-2] + 2) - 2 * np.log(n[:-2] + 1) + np.log(n[:-2])
ts = np.arange(-4.5e9, 4.5e9, 2.5e4)
def d2_best(s):
    y = s[2:] * np.conj(s[1:-1]) ** 2 * s[:-2]
    best = 0.0
    for i in range(0, len(ts), 4000):
        tt = ts[i:i + 4000]
        best = max(best, float((np.abs(np.exp(-1j * tt[:, None] * D2[None, :]) @ y) / len(y)).max()))
    return best
ref = np.exp(1j * 5e9 * 0.3 * np.log(n)) * np.exp(1j * 0.3 * rng.standard_normal(T))
print("control: wave with t = 1.5e9 and phase noise 0.3: second-difference coherence %.3f" % d2_best(ref))
print("control: random phases: %.3f" % d2_best(np.exp(2j * math.pi * rng.random(T))))
for s in range(3):
    v, seqs = ascend(*[np.exp(2j * math.pi * rng.random(T)) for _ in range(4)], rounds=200)
    print("ascent from random phases: |F|/N = %.3f ; second-difference coherence of alpha, beta: %.3f, %.3f" % (v, d2_best(seqs[0]), d2_best(seqs[1])), flush=True)
print("time %.0fs" % (time.time() - t0))
