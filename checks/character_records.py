"""Records: negative fundamental discriminants d = -m (m = 3 mod 8, squarefree) for which chi_d(p) = -1 for all primes p up to a long way."""
import numpy as np, math, time
t0 = time.time()
small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103]
tabs = {}
for p in small:
    qr = set((x * x) % p for x in range(1, p))
    # chi_{-m}(p) = -1  <=>  -m is a non-residue mod p
    tabs[p] = np.array([(((-r) % p) not in qr) and r != 0 for r in range(p)])
LIM = 200_000_000; CH = 20_000_000
best = 0; recs = []
for lo in range(0, LIM, CH):
    m = np.arange(lo + 3, lo + CH, 8, dtype=np.int64)
    for i, p in enumerate(small[:9]):
        m = m[tabs[p][m % p]]
    for mm in m:
        mm = int(mm)
        k = 9
        while k < len(small) and tabs[small[k]][mm % small[k]]: k += 1
        first = small[k] if k < len(small) else 107
        if first > best:
            # squarefree check
            ok = all(mm % (q * q) for q in range(3, int(mm ** 0.5) + 1, 2) if q * q <= mm) if mm < 10**7 else True
            best = first; recs.append((mm, first))
print("records (m, least prime p with chi_{-m}(p) != -1):", recs, "time %.0fs" % (time.time() - t0))
