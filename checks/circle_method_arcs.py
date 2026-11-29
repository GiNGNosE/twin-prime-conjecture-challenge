"""Round 9, test E: twin primes as a sum over 'waves'.  S(a/N) = sum_n Lambda(n) e(an/N);
   sum_n Lambda(n)Lambda(n+2) = (1/N) sum_a |S(a/N)|^2 e(2a/N).
Split the frequencies into major arcs (near fractions b/q with small q) and the rest."""
import numpy as np, math
N = 1 << 22
isp = np.ones(N, dtype=bool); isp[:2] = False
for i in range(2, int(N ** 0.5) + 1):
    if isp[i]: isp[i * i::i] = False
Lam = np.zeros(N); 
pr = np.nonzero(isp)[0]
Lam[pr] = np.log(pr)
for p in pr[pr < N ** 0.5]:
    pk = int(p) * int(p)
    while pk < N:
        Lam[pk] = math.log(p); pk *= int(p)
Lam[N - 2:] = 0
true = float(np.dot(Lam[:-2], Lam[2:]))
F = np.fft.fft(Lam)
P = np.abs(F) ** 2 / N
a = np.arange(N)
phase = np.cos(2 * math.pi * 2 * a / N)
tot = float((P * phase).sum())
C2 = 0.6601618158
print("N=2^22: sum Lambda(n)Lambda(n+2) = %.0f = %.4f N   (Hardy-Littlewood 2*C2 = %.4f);  Fourier side gives %.4f N" % (true, true / N, 2 * C2, tot / N))
print("total 'energy' sum |S|^2/N = sum Lambda^2 = %.3f N" % (P.sum() / N))
for Q, W in ((10, 200), (30, 200), (100, 200), (100, 20), (300, 20)):
    major = np.zeros(N, dtype=bool)
    for q in range(1, Q + 1):
        for b in range(q):
            if math.gcd(b, q) == 1:
                c = int(round(b * N / q))
                lo, hi = c - W, c + W + 1
                idx = np.arange(lo, hi) % N
                major[idx] = True
    mj = float((P * phase)[major].sum()); mn = float((P * phase)[~major].sum())
    print("Q=%3d width +-%d bins: major arcs = %.3f%% of frequencies; contribution major %.4f N, minor %+.4f N; energy major %.3f N, minor %.3f N (minor energy / answer = %.1f)"
          % (Q, W, 100 * major.mean(), mj / N, mn / N, P[major].sum() / N, P[~major].sum() / N, P[~major].sum() / true))
