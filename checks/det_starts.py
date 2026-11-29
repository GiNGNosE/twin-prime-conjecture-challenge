"""Round 12, experiment 4b.  Which starting points lead the coordinate ascent to a wave, and which get stuck at the noise level?"""
import numpy as np, math, sys, time
src = open("det_form_worst.py").read().split("n = np.arange(T, 2 * T).astype(np.float64)")[0]
exec(src.replace('T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500', 'T = 1500'))
n = np.arange(T, 2 * T).astype(np.float64)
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
def rnd(): return np.exp(2j * math.pi * rng.random(T))
def report(name, mk, reps=4, rounds=200):
    out = []
    for _ in range(reps):
        s = mk()
        v, seqs = ascend(*[x.copy() for x in s], rounds=rounds)
        c, tt = best_wave(seqs[0]); out.append("%.3f (wave corr %.2f, t=%.0f)" % (v, c, tt))
    print("%-58s %s" % (name, " | ".join(out)), flush=True)
report("four independent random phase sequences", lambda: [rnd() for _ in range(4)])
report("one random phase sequence used in all four places", lambda: [rnd()] * 4)
report("four independent random completely multiplicative", lambda: [cmult() for _ in range(4)])
report("one random completely multiplicative in all four places", lambda: [cmult()] * 4)
f0 = None
def pair_start():
    a = rnd(); b = rnd(); return [a, b, b, a]          # al = de, be = ga
report("al = de and be = ga, two independent random sequences", pair_start)
print("time %.0fs" % (time.time() - t0))
