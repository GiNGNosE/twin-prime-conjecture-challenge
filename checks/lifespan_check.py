"""Check the two exact expansions used for one big prime in the transference proof.
(1) never active:  E_n prod_i (1 - eta_i 1[n = -h_i mod p])
      = b_p + (1/p) sum_{j<i} eta_j eta_i 1[h_j = h_i] prod_{j<t<i} (1 - eta_t 1[h_t = h_j]),  b_p = 1 - (1/p) sum eta_i
(2) active on a set Act with common offset c:  prefix / suffix telescoping.
"""
import random, math
random.seed(11)
worst1 = worst2 = 0.0; n1 = n2 = 0
for trial in range(20000):
    p = random.choice([3, 5, 7, 11, 13])
    N = random.randint(1, 9)
    q = random.uniform(0.1, 0.9)
    eta = [1 - (math.sqrt(q) if i in (0, N) else q) for i in range(N + 1)]
    h = [random.randrange(p) for _ in range(N + 1)]
    # (1)
    lhs = sum(math.prod(1 - eta[i] * (1 if (n + h[i]) % p == 0 else 0) for i in range(N + 1)) for n in range(p)) / p
    bp = 1 - sum(eta) / p
    rhs = bp
    for j in range(N + 1):
        for i in range(j + 1, N + 1):
            if h[j] == h[i]:
                rhs += eta[j] * eta[i] / p * math.prod(1 - eta[t] * (1 if h[t] == h[j] else 0) for t in range(j + 1, i))
    worst1 = max(worst1, abs(lhs - rhs)); n1 += 1
    # (2)
    c = random.randrange(p)
    cand = [i for i in range(N + 1) if h[i] == c]
    if cand:
        Act = set(random.sample(cand, random.randint(1, len(cand))))
        a, z = min(Act), max(Act)
        H = [1 if h[i] == c else 0 for i in range(N + 1)]
        lhs = math.prod(1 - eta[i] * H[i] for i in range(N + 1) if i not in Act) / p
        pre = 1 - sum(eta[j] * H[j] * math.prod(1 - eta[i] * H[i] for i in range(j + 1, a)) for j in range(a))
        suf = 1 - sum(eta[j] * H[j] * math.prod(1 - eta[i] * H[i] for i in range(z + 1, j)) for j in range(z + 1, N + 1))
        mid = math.prod(1 - eta[i] * H[i] for i in range(a + 1, z) if i not in Act)
        worst2 = max(worst2, abs(lhs - pre * mid * suf / p)); n2 += 1
print(f"(1) orphan expansion: {n1} random cases, max deviation {worst1:.2e}")
print(f"(2) prefix/suffix telescoping: {n2} random cases, max deviation {worst2:.2e}")
