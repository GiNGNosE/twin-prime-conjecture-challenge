"""Round 12, experiment 4d.  Exact (unbinned) wave correlations of the anomalous sequences near the t found by the coarse scan,
and the two-parameter wave family  al = de = n^{i t1},  be = ga = n^{i t2}."""
import numpy as np, math
T = 1500
seqs = np.load("anomaly.npy")
n = np.arange(T, 2 * T).astype(np.float64); ln = np.log(n)
def exact_peak(s, tc, half=200.0, step=0.02):
    ts = np.arange(tc - half, tc + half, step)
    best = (0, 0)
    for i in range(0, len(ts), 2000):
        tt = ts[i:i + 2000]
        c = np.abs(np.exp(-1j * tt[:, None] * ln[None, :]) @ s) / T
        k = int(c.argmax())
        if c[k] > best[0]: best = (float(c[k]), float(tt[k]))
    return best
for nm, s in zip(["alpha", "beta", "gamma", "delta"], seqs):
    c, tt = exact_peak(s, 16485235.0)
    print("%s: exact best correlation with n^{it} near the coarse-scan value: %.3f at t = %.2f (= %.3f T^2)" % (nm, c, tt, tt / T / T))
# two-parameter family, evaluated on the solution set
r = np.arange(T, 2 * T, dtype=np.int64)
PN = (r[:, None] * r[None, :]).ravel(); order = np.argsort(PN, kind="stable"); PNs = PN[order]
QN = PN - 2
lo = np.searchsorted(PNs, QN, "left"); hi = np.searchsorted(PNs, QN, "right"); cnt = hi - lo
nsol = np.repeat(QN, cnt).astype(np.float64)        # n = bc for every solution
N4 = len(nsol)
print("solutions: %d ; n = bc ranges over [%.2f, %.2f] T^2, median %.2f T^2" % (N4, nsol.min() / T / T, nsol.max() / T / T, np.median(nsol) / T / T))
print("|F|/N for al=de=n^{i t1}, be=ga=n^{i t2}:  t1/T^2, best detuning t1-t2, value with detuning, value with t2=t1")
for mult in (0.5, 2, 5, 7.33, 10, 20, 40, 100):
    t1 = mult * T * T
    base = t1 * np.log1p(2 / nsol)
    dts = np.linspace(0, 4 * mult, 801)
    vals = np.array([abs(np.exp(1j * (base + dt * np.log(nsol))).sum()) / N4 for dt in dts])
    k = int(vals.argmax())
    print("   %7.2f   %7.2f   %.3f   %.3f" % (mult, dts[k], vals[k], abs(np.exp(1j * base).sum()) / N4))
