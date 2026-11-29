"""Round 5, part V: numerical checks of intermediate claims in the September 2026 manuscripts.
V1 retention fraction inequality   V2 Efron-Stein fraction identity
V3 'one small mark' identity       V4 integer bilinear estimate
V5 determinant reductions (2u+1 version and u-2 version), parity of the shift
"""
import sys, math, itertools, random
from math import comb
import numpy as np

sec = sys.argv[1:] or list("12345")


def ff(x, k):  # falling factorial
    r = 1
    for i in range(k):
        r *= (x - i)
    return r


if "1" in sec:
    print("== V1: (j)_m (M-j)_l / (M)_{m+l} <= 2 (j/M)^m (1-j/M)^l <= 2 l^l m^-l  for M >= (m+l)(m+l-1)")
    worst1 = 0.0; worst2 = 0.0; n = 0
    for l in range(1, 5):
        for m in range(1, 13):
            M0 = (m + l) * (m + l - 1)
            for M in list(range(max(M0, m + l), M0 + 40)) + [10 * M0 + 7, 100 * M0 + 3]:
                for j in range(0, M + 1):
                    lhs = ff(j, m) * ff(M - j, l) / ff(M, m + l)
                    mid = 2 * (j / M) ** m * (1 - j / M) ** l
                    rhs = 2 * l ** l * m ** (-l)
                    n += 1
                    if mid > 0:
                        worst1 = max(worst1, lhs / mid)
                    elif lhs > 0:
                        worst1 = float("inf")
                    worst2 = max(worst2, mid / rhs)
    print(f"   cases {n}:  max lhs/mid = {worst1:.4f} (claim <= 1),  max mid/rhs = {worst2:.4f} (claim <= 1)")
    # the same check just below the threshold M >= (m+l)(m+l-1), to see that the condition matters
    bad = 0; tot = 0
    for l in range(1, 4):
        for m in range(2, 9):
            M = m + l + 1
            for j in range(0, M + 1):
                lhs = ff(j, m) * ff(M - j, l) / ff(M, m + l)
                mid = 2 * (j / M) ** m * (1 - j / M) ** l
                tot += 1
                if lhs > mid * (1 + 1e-12):
                    bad += 1
    print(f"   with M = m+l+1 (below threshold): first inequality fails in {bad} of {tot} cases")

if "2" in sec:
    print("== V2: share of j-subsets of [M] containing m fixed slots and avoiding l fixed slots")
    ok = True
    for M in range(3, 16):
        for m in range(1, 4):
            for l in range(1, 4):
                if m + l > M:
                    continue
                probes = set(range(m)); last = set(range(M - l, M))
                for j in range(0, M + 1):
                    cnt = 0
                    for S in itertools.combinations(range(M), j):
                        s = set(S)
                        if probes <= s and not (s & last):
                            cnt += 1
                    a = cnt / comb(M, j)
                    b = ff(j, m) * ff(M - j, l) / ff(M, m + l)
                    if abs(a - b) > 1e-12:
                        ok = False
    print("   identity  C(M-m-l, j-m)/C(M, j) = (j)_m (M-j)_l / (M)_{m+l}  holds in all cases:", ok)
    # consequence: for a symmetric function, the part that depends on all probes after averaging
    # out the last l slots carries at most theta_m of the squared norm (per group)
    for l in (1, 2):
        for m in (2, 4, 8, 16, 32):
            M = (m + l) * (m + l - 1) + 5
            mx = max(ff(j, m) * ff(M - j, l) / ff(M, m + l) for j in range(M + 1))
            print(f"   l={l} m={m:2d} M={M:5d}:  max_j retention = {mx:.5f}   bound 2 l^l m^-l = {2 * l ** l * m ** (-l):.5f}")

if "3" in sec:
    print("== V3: W_t(w) = sum_{p_s | w, p_s in group} (1/V) W_{t-e}(w/p_s)  (w squarefree in group primes)")
    # toy groups of primes
    groups = [[3, 5, 7, 11], [13, 17, 19, 23, 29], [31, 37, 41, 43, 47]]
    V = [sum(1.0 / p for p in g) for g in groups]
    q = 0.5
    allp = [p for g in groups for p in g]

    def om(n):
        return [sum(1 for p in g if n % p == 0) for g in groups]

    def W(n, t):
        o = om(n)
        r = q ** (sum(o) - sum(t))
        for g in range(len(groups)):
            r *= ff(o[g], t[g]) / V[g] ** t[g]
        return r

    random.seed(1)
    worst = 0.0; n_ok = 0
    for _ in range(4000):
        k = random.randint(3, 9)
        ps = random.sample(allp, k)
        w = 1
        for p in ps:
            w *= p
        w *= random.choice([1, 2, 53, 59, 2 * 61])
        t = [random.randint(0, 2) for _ in groups]
        for gs in range(len(groups)):
            if t[gs] == 0:
                continue
            lhs = W(w, t)
            te = list(t); te[gs] -= 1
            rhs = sum(W(w // p, te) / V[gs] for p in groups[gs] if w % p == 0)
            worst = max(worst, abs(lhs - rhs) / (abs(lhs) + 1e-300) if lhs != 0 else abs(rhs))
            n_ok += 1
    print(f"   {n_ok} random checks, max relative deviation {worst:.2e}")

if "4" in sec:
    print("== V4: |sum a_n b_t e(alpha n t)| <= C ||a|| ||b|| [U + (1+V/r)(U + r log 2r)]^(1/2)")
    rng = np.random.default_rng(7)
    worst = 0.0
    rows = []
    for (U, Vv) in [(200, 200), (400, 100), (100, 800), (1000, 1000)]:
        n = np.arange(U, 2 * U); t = np.arange(Vv, 2 * Vv)
        for r in [1, 2, 3, 7, 30, 101, 400, 2000]:
            for trial in range(6):
                u = rng.integers(1, r + 1)
                while math.gcd(int(u), r) != 1:
                    u = rng.integers(1, r + 1)
                beta = (rng.random() * 2 - 1) / r ** 2
                alpha = u / r + beta
                # adversarial-ish coefficients: random phases, and the conjugate-phase choice for b
                a = np.exp(2j * np.pi * rng.random(U))
                Mx = np.exp(2j * np.pi * alpha * np.outer(n, t))
                v = a @ Mx
                b = np.conj(v) / (np.abs(v) + 1e-300)     # maximises the sum for this a
                val = abs(v @ b)
                bound = np.linalg.norm(a) * np.linalg.norm(b) * math.sqrt(U + (1 + Vv / r) * (U + r * math.log(2 * r)))
                worst = max(worst, val / bound)
                # also the true operator norm (largest singular value)
            s = np.linalg.svd(Mx, compute_uv=False)[0]
            bound0 = math.sqrt(U + (1 + Vv / r) * (U + r * math.log(2 * r)))
            rows.append((U, Vv, r, s / bound0, s / math.sqrt(U * Vv)))
    print(f"   max ratio (adversarial b) = {worst:.3f}")
    print("   operator norm / bound, and operator norm / trivial sqrt(UV):")
    for row in rows:
        print("    U=%5d V=%5d r=%5d   %.3f   %.3f" % row)

if "5" in sec:
    print("== V5: reduction of Type II sums to small shifts")
    # (a) original: m n = 2 e h + 1.  pairs with the same (e, n):  m'-m = 2 e k, h'-h = k n, m h' - m' h = k
    # (b) p+2 version: m n = e h - 2 (e, h odd).  m'-m = e k, h'-h = k n, m h' - m' h = -2k
    import collections
    for name, rel in (("2u+1 = mn", lambda e, h: 2 * e * h + 1), ("u-2 = mn", lambda e, h: e * h - 2)):
        cnt = 0; bad = 0; kodd = 0; shifts = collections.Counter()
        for e in range(3, 80, 2):
            buckets = collections.defaultdict(list)
            for h in range(3, 4000, 2):
                N = rel(e, h)
                # all factorisations N = m n with n in a fixed dyadic window
                nn = 1
                d = 1
                while d * d <= N:
                    if N % d == 0:
                        for n_ in {d, N // d}:
                            if 30 <= n_ < 60:
                                buckets[n_].append((N // n_, h))
                    d += 1
            for n_, lst in buckets.items():
                for i in range(len(lst)):
                    m, h = lst[i]
                    for j in range(i + 1, len(lst)):
                        m2, h2 = lst[j]
                        cnt += 1
                        dm = m2 - m; dh = h2 - h
                        if name.startswith("2u"):
                            if dm % (2 * e) or dh % n_:
                                bad += 1; continue
                            k = dm // (2 * e)
                            if dh != k * n_ or m * h2 - m2 * h != k:
                                bad += 1
                            shift = k
                        else:
                            if dm % e or dh % n_:
                                bad += 1; continue
                            k = dm // e
                            if dh != k * n_ or m * h2 - m2 * h != -2 * k:
                                bad += 1
                            shift = 2 * k
                        if k % 2:
                            kodd += 1
                        shifts[abs(shift) % 4] += 1
        print(f"   {name}: pairs {cnt}, identity failures {bad}, odd k {kodd}, |shift| mod 4 distribution {dict(shifts)}")
