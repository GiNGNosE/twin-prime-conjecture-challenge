#!/usr/bin/env python3
"""docs/38 の検算。

    python3 beyond_ceiling_round.py [X1] [D2] [E2]

既定は X1 = 30000000、D2 = 150、E2 = 30000（合わせて 10 秒程度、メモリ 1 GB 弱）。

T1  条件 A（歩みに現れる素数の積 S が x 以下）の外での、歩みの個数。
    印を [30, 120) の素数（続けて [100, 200) の素数）とし、前向きの鎖
        p_1 | n,  p_2 | n + p_1,  p_3 | n + p_1 + p_2, ...   （素数は全て相異なる）
    の個数を n <= X1 で数え、剰余が独立な場合の値 X1 * sum prod 1/p_i と比べる。
    長さ k >= 4 では S > X1（[100, 200) でも同じ）。
T2  行列 M[e, d] = lambda(de + 2) * 1[de + 2 は z 未満の素因数を持たない]
    （d は [D2, 2 D2) の奇数、e は [E2, 2 E2) の奇数）の最大特異値を、
    符号を外した行列、同じ台に乱数の符号を置いた行列と比べる。
    任意の係数つきの双線形の和 sum a_d b_e f(de + 2) の評価は、この値が小さいことと同じ。
"""
import math
import sys

import numpy as np


def sieve(n):
    isp = np.ones(n + 1, dtype=bool)
    isp[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    return isp


# ---------------------------------------------------------------- T1
def t1(x, lo=100, hi=200, kmax=7):
    marks = [int(p) for p in np.nonzero(sieve(hi))[0] if p >= lo]
    m = len(marks)
    top = x + kmax * hi + 1
    nslot = 1
    while lo ** (nslot + 1) <= top:
        nslot += 1
    slots = np.zeros((nslot, top), dtype=np.uint8)      # [lo, hi) の素因数の番号（1 始まり）
    for i, p in enumerate(marks, start=1):
        idx = np.arange(p, top, p)
        for s in range(nslot):
            free = slots[s, idx] == 0
            slots[s, idx[free]] = i
            idx = idx[~free]
            if len(idx) == 0:
                break
        assert len(idx) == 0
    parr = np.array([0] + marks, dtype=np.int64)

    # 予想値：相異なる素数の順序つきの組についての prod 1/p の和 = k! * e_k(1/p)
    poly = np.zeros(kmax + 1)
    poly[0] = 1.0
    for p in marks:
        poly[1:] = poly[1:] + poly[:-1] / p
    pred = [x * math.factorial(k) * poly[k] for k in range(kmax + 1)]

    # 長さ 1 の鎖
    pos_list, mask_list = [], []
    for s in range(nslot):
        j = slots[s, 1:x + 1]
        nz = np.nonzero(j)[0]
        jj = j[nz].astype(np.int64)
        pos_list.append(nz.astype(np.int64) + 1 + parr[jj])
        mask_list.append(np.left_shift(np.int64(1), jj))
    pos = np.concatenate(pos_list)
    mask = np.concatenate(mask_list)
    print("T1  n <= %d、印は [%d, %d) の素数 %d 個、sum 1/p = %.4f" % (x, lo, hi, m, poly[1]))
    print("    長さ k | 素数の積の大きさ | 実際の個数 | 独立な場合の値 | 比    | 統計的なゆらぎ")
    out = []
    for k in range(1, kmax + 1):
        cnt = len(pos)
        scale = (0.5 * (lo + hi)) ** k
        print("    %6d | %14.1e | %10d | %14.1f | %.4f | %.4f %s" % (
            k, scale, cnt, pred[k], cnt / pred[k], 1 / math.sqrt(max(cnt, 1)),
            "（積 > X）" if scale > x else ""))
        out.append((k, cnt, pred[k]))
        if k == kmax or cnt == 0:
            break
        new_pos, new_mask = [], []
        for s in range(nslot):
            j = slots[s, pos].astype(np.int64)
            bit = np.left_shift(np.int64(1), j)
            sel = (j != 0) & ((mask & bit) == 0)
            new_pos.append(pos[sel] + parr[j[sel]])
            new_mask.append(mask[sel] | bit[sel])
        pos = np.concatenate(new_pos)
        mask = np.concatenate(new_mask)
    return out


# ---------------------------------------------------------------- T2
def t2(d0, e0, zs=(11, 30, 100, 262), trials=5, seed=7):
    nmax = (2 * d0) * (2 * e0) + 2
    isp = sieve(nmax)
    primes = np.nonzero(isp)[0]
    lam = np.ones(nmax + 1, dtype=np.int8)
    for p in primes:
        p = int(p)
        q = p
        while q <= nmax:
            lam[q::q] *= -1
            q *= p
    spf = np.zeros(nmax + 1, dtype=np.int32)
    for p in primes[primes <= int(nmax ** 0.5) + 1]:
        p = int(p)
        seg = spf[p * p::p]
        seg[seg == 0] = p
    spf[spf == 0] = np.arange(nmax + 1, dtype=np.int32)[spf == 0]
    d = np.arange(d0 | 1, 2 * d0, 2, dtype=np.int64)
    e = np.arange(e0 | 1, 2 * e0, 2, dtype=np.int64)
    val = e[:, None] * d[None, :] + 2
    lam_m = lam[val].astype(np.float64)
    spf_m = spf[val]
    rng = np.random.default_rng(seed)

    def top(mat):
        return math.sqrt(float(np.linalg.eigvalsh(mat.T @ mat)[-1]))

    print("T2  d は [%d, %d) の奇数 %d 個、e は [%d, %d) の奇数 %d 個、de + 2 <= %d" % (
        d0, 2 * d0, len(d), e0, 2 * e0, len(e), nmax))
    print("    z     | 密度   | 符号の平均 | 最大特異値: 符号なし | lambda つき（平均を引く） | 乱数の符号 | lambda ÷ 乱数")
    for z in zs:
        supp = (spf_m >= z).astype(np.float64)
        mat = lam_m * supp
        mean = float(mat.sum() / supp.sum())
        centred = mat - mean * supp
        s_abs = top(supp)
        s_lam = top(centred)
        s_rnd = 0.0
        for _ in range(trials):
            sg = rng.choice([-1.0, 1.0], size=supp.shape)
            s_rnd += top(sg * supp)
        s_rnd /= trials
        print("    %5d | %.4f | %+10.4f | %20.1f | %24.1f | %10.1f | %.3f" % (
            z, float(supp.mean()), mean, s_abs, s_lam, s_rnd, s_lam / s_rnd))


def main():
    x1 = int(sys.argv[1]) if len(sys.argv) > 1 else 30000000
    d2 = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    e2 = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
    t1(x1, 30, 120, 10)
    t1(x1, 100, 200, 7)
    t2(d2, e2)


if __name__ == "__main__":
    main()
