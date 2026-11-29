"""Brute-force check of the 'exact memory identity' (Lemma lem:memory-identity of the transference section)
in a toy: one big group of a few small primes, raw pattern only (K = 1, zeta = 0), shift k = 1.

LHS: independent-residue path expression  E_y sum_{lists} V^-M (A_0 ... A_{N-1} 1)(y, list)
     with A_i = Sym o (raw pattern, orientation sigma_i, phase e(theta sigma_i k D), q-damping at both ends) o Sym.
RHS: (prod_p b_p) * <1_empty, G_0 E_0 G_1 ... E_{N-1} G_N 1_empty> with the global distinct-birth rule,
     G_i = ghost operation, E_i = edge operation with store / promotion, as defined in the manuscript.
"""
import itertools, math, cmath, sys
from collections import defaultdict
from functools import lru_cache


def e(t):
    return cmath.exp(2j * math.pi * t)


def run(primes, J, l, N, q, rho, theta, k=1, c=0):
    M = J + l
    V = sum(1 / p for p in primes)
    P = math.prod(primes)
    sig = [1 if i % 2 == 0 else -1 for i in range(N)]
    qi = [math.sqrt(q) if i in (0, N) else q for i in range(N + 1)]
    eta = [1 - x for x in qi]
    b = {p: 1 - sum(eta) / p for p in primes}
    assert all(v > 0 for v in b.values())
    mut = {p: 1 / (V * p * b[p]) for p in primes}
    mu0 = {p: 1 / (V * p) for p in primes}
    t_uns = l + c
    frees = list(itertools.product(primes, repeat=c))
    perms = list(itertools.permutations(range(M)))
    npm = len(perms)

    def omega(y):
        return sum(1 for p in primes if y % p == 0)

    # ---------------- LHS: physical residue model ----------------
    @lru_cache(None)
    def F(i, y, L):
        if i == N:
            return 1.0
        tot = 0j
        for pi in perms:
            Lp = tuple(L[j] for j in pi)
            shared = Lp[c:J]
            for fr in frees:
                if any(f in L for f in fr):
                    continue
                wf = 1.0
                for f in fr:
                    wf *= mu0[f]
                D = math.prod(shared) * math.prod(fr)
                y2 = (y + sig[i] * k * D) % P
                cand = [p for p in primes if y2 % p == 0 and p not in shared and p not in fr]
                if len(cand) < t_uns:
                    continue
                ph = e(theta * sig[i] * k * D)
                damp = q ** ((omega(y) - M) / 2) * q ** ((omega(y2) - M) / 2)
                for R in itertools.permutations(cand, t_uns):
                    T = R[:c] + shared + R[c:]
                    for pj in perms:
                        L2 = tuple(T[j] for j in pj)
                        tot += wf * V ** (-t_uns) * damp * ph * F(i + 1, y2, L2) / npm ** 2
        return tot

    lhs = 0j
    for y in range(P):
        div = [p for p in primes if y % p == 0]
        for L in itertools.permutations(div, M):
            lhs += V ** (-M) * F(0, y, L) / P

    # ---------------- RHS: memory model with distinct births ----------------
    dist = defaultdict(complex)
    for L in itertools.permutations(primes, M):
        w = 1.0
        for p in L:
            w *= mut[p]
        dist[(L, (), frozenset(L))] += w

    def step_G(dist, i):
        new = defaultdict(complex)
        for (L, mem, born), w in dist.items():
            zeros = [idx for idx, (p, r) in enumerate(mem) if r == 0]
            unborn = [p for p in primes if p not in born]
            for a in range(len(zeros) + 1):
                for A in itertools.combinations(zeros, a):
                    c1 = (-eta[i] / rho) ** a * (qi[i] / rho ** 2) ** (len(zeros) - a)
                    mem1 = [x for idx, x in enumerate(mem) if idx not in A]
                    for bs in range(len(unborn) + 1):
                        for Bs in itertools.combinations(unborn, bs):
                            c2 = 1.0
                            for p in Bs:
                                c2 *= (-eta[i] * V * mut[p] / rho)
                            mem2 = tuple(sorted(mem1 + [(p, 0) for p in Bs]))
                            new[(L, mem2, born | frozenset(Bs))] += w * c1 * c2
        return new

    def step_E(dist, i):
        new = defaultdict(complex)
        s = sig[i]
        for (L, mem, born), w in dist.items():
            nz_old = sum(1 for (p, r) in mem if r == 0)
            unborn = [p for p in primes if p not in born]
            for pi in perms:
                Lp = tuple(L[j] for j in pi)
                shared = Lp[c:J]
                uns = Lp[:c] + Lp[J:]
                for fr in frees:
                    if any(f in L for f in fr):
                        continue
                    wf = 1.0
                    for f in fr:
                        wf *= mu0[f]
                    D = math.prod(shared) * math.prod(fr)
                    Delta = s * k * D
                    base = w * wf * e(theta * Delta) * rho ** nz_old / npm
                    old = [(p, (r + Delta) % p) for (p, r) in mem]
                    elig = [idx for idx, (p, r) in enumerate(old) if r == 0 and D % p != 0]
                    for mask in itertools.product([0, 1], repeat=t_uns):
                        stored = [uns[j] for j in range(t_uns) if mask[j]]
                        if any(D % p == 0 for p in stored):
                            continue
                        newst = [(p, Delta % p) for p in stored]
                        for assign in itertools.product(['f'] + elig, repeat=t_uns):
                            prom = [a for a in assign if a != 'f']
                            if len(set(prom)) != len(prom):
                                continue
                            coef = base * V ** (-len(prom))
                            rem_old = [x for idx, x in enumerate(old) if idx not in prom]
                            nfresh = t_uns - len(prom)
                            memn = rem_old + newst
                            nz = sum(1 for (p, r) in memn if r == 0)
                            memt = tuple(sorted(memn))
                            for fresh in itertools.permutations([p for p in unborn if p not in fr], nfresh):
                                cc = coef * rho ** nz
                                for p in fresh:
                                    cc *= mut[p]
                                fi = iter(fresh)
                                Tu = [next(fi) if a == 'f' else old[a][0] for a in assign]
                                T = Tu[:c] + list(shared) + Tu[c:]
                                bornn = born | frozenset(fresh)
                                for pj in perms:
                                    L2 = tuple(T[j] for j in pj)
                                    new[(L2, memt, bornn)] += cc / npm
        return new

    for i in range(N + 1):
        dist = step_G(dist, i)
        if i < N:
            dist = step_E(dist, i)
    rhs = sum(w for (L, mem, born), w in dist.items() if len(mem) == 0)
    rhs *= math.prod(b.values())
    return lhs, rhs


if __name__ == "__main__":
    cases = [
        ((3, 5, 7), 1, 1, 1, 0.5, 0.9, 0.137),
        ((3, 5, 7), 1, 1, 2, 0.5, 0.9, 0.137),
        ((3, 5, 7), 1, 1, 3, 0.5, 0.9, 0.137),
        ((5, 7, 11), 1, 1, 4, 0.3, 0.8, 0.4142),
        ((5, 7, 11), 1, 1, 4, 0.3, 0.95, 0.4142),
        ((3, 5, 7), 1, 1, 5, 0.7, 0.95, 0.4142),
        ((5, 7, 11), 1, 1, 3, 0.6, 0.9, 0.2718),
        ((3, 5, 7, 11), 2, 1, 2, 0.5, 0.9, 0.0531),
        ((3, 5, 7, 11), 2, 1, 3, 0.4, 0.85, 0.3333),
        ((3, 5, 7, 11), 1, 2, 2, 0.5, 0.9, 0.0531),
        ((3, 5, 7, 11), 1, 2, 3, 0.5, 0.9, 0.7071),
        ((3, 5, 7, 11, 13), 2, 2, 2, 0.5, 0.9, 0.2357),
    ]
    for (primes, J, l, N, q, rho, theta) in cases:
        lhs, rhs = run(primes, J, l, N, q, rho, theta)
        print(f"primes={primes} J={J} l={l} N={N} q={q} rho={rho}: LHS={lhs:.12f}  RHS={rhs:.12f}  |diff|={abs(lhs - rhs):.2e}")
    # patterns with one freed slot (free auxiliary label, with the ban)
    for args in [((3, 5, 7, 11, 13), 1, 1, 3, 0.6, 0.9, 0.615),
                 ((3, 5, 7, 11, 13), 1, 1, 4, 0.7, 0.9, 0.1234),
                 ((3, 5, 7, 11, 13), 1, 2, 3, 0.6, 0.9, 0.7071)]:
        c = 1 if args[2] == 1 else 0
        lhs, rhs = run(*args, c=c)
        print(f"primes={args[0]} J={args[1]} l={args[2]} N={args[3]} freed={c}: LHS={lhs:.12f}  RHS={rhs:.12f}  |diff|={abs(lhs - rhs):.2e}")
