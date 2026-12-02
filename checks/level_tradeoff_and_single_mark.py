#!/usr/bin/env python3
"""docs/37 の検算。

    python3 level_tradeoff_and_single_mark.py [X2] [X3]

既定は X2 = 20000000、X3 = 100000000（合わせて 20 秒程度、メモリ 1 GB 弱）。

T1  恒等式  Lambda(N) = w_Y(N) + w^Y(N)、 w_Y(N) = mu(r) * w_Y(s)
    （s は N の Y 未満の素因数の部分、r は残り）を N <= 300000 で確かめる。
T2  裾  Phi(Y) = (1/x) * sum_{p<=x} log p * w_Y(p+2)  を、鋭い切り方と滑らかな切り方で計算する。
    符号つきの和、絶対値の和（質量）、印 1 個の項（N = q*r、q < Y、r は Y 未満の素因数なし）。
T3  印 1 個の族で、芯 h ごとの個数 nu(h) = #{a : a*h - 2 が素数} の分散と、
    対の個数の平均が模型からどれだけずれているか（docs/37 の (★)）を測る。
T4  裾の重みの絶対値の和（質量）が Y とともにどう増えるかを、乱数の模型で見る
    （奇素数 p が N を割る確率を 1/(p-1) とし、50 以上は log log p を一様に取る）。
    T2 の実測（Y = 100、10000）と照合できる。模型なので証明ではない。
"""
import math
import sys

import numpy as np

S_TWIN = 1.3203236316937391


def sieve(n):
    isp = np.ones(n + 1, dtype=bool)
    isp[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    return isp


def spf_sieve(n):
    spf = np.zeros(n + 1, dtype=np.int32)
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == 0:
            seg = spf[i * i::i]
            seg[seg == 0] = i
    idx = np.nonzero(spf == 0)[0]
    spf[idx] = idx
    return spf


def mobius(n, primes):
    mu = np.ones(n + 1, dtype=np.int8)
    for p in primes:
        if p > n:
            break
        mu[p::p] *= -1
        if p * p <= n:
            mu[p * p::p * p] = 0
    mu[0] = 0
    return mu


def chi(u):
    """滑らかな切り方: u <= 1/2 で 1、u >= 1 で 0。"""
    if u <= 0.5:
        return 1.0
    if u >= 1.0:
        return 0.0
    return math.cos(math.pi * (u - 0.5)) ** 2


# ---------------------------------------------------------------- T1
def t1(nmax=300000, ys=(7, 50, 600)):
    spf = spf_sieve(nmax)
    worst = 0.0
    count = 0
    for n in range(2, nmax + 1):
        fac = []
        m = n
        while m > 1:
            p = int(spf[m])
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            fac.append((p, e))
        lam = math.log(fac[0][0]) if len(fac) == 1 else 0.0
        # mu(N/k) != 0 となる k = N / (相異なる素因数の積)
        ps = [p for p, _ in fac]
        divs = [(n, 1)]
        for p in ps:
            divs += [(k // p, -sg) for k, sg in divs]
        for y in ys:
            lo = sum(sg * math.log(k) for k, sg in divs if k < y)
            hi = sum(sg * math.log(k) for k, sg in divs if k >= y)
            worst = max(worst, abs(lo + hi - lam))
            # s, r への分解
            s = 1
            mu_r = 1
            sfac = []
            for p, e in fac:
                if p < y:
                    s *= p ** e
                    sfac.append(p)
                else:
                    mu_r = 0 if e > 1 else -mu_r
            sdivs = [(s, 1)]
            for p in sfac:
                sdivs += [(k // p, -sg) for k, sg in sdivs]
            ws = sum(sg * math.log(k) for k, sg in sdivs if k < y)
            worst = max(worst, abs(lo - mu_r * ws))
            count += 1
    print("T1  N <= %d、Y = %s：%d 通り、恒等式 2 本の最大誤差 %.1e" % (nmax, list(ys), count, worst))
    assert worst < 1e-9


# ---------------------------------------------------------------- T2
def t2(x, ys=(10, 30, 100, 300, 1000, 3000, 10000)):
    isp = sieve(x)
    primes = np.nonzero(isp)[0]
    mu = mobius(x // 3 + 2, primes)
    muf = mu.astype(np.float32)
    p = primes[(primes >= 3) & (primes <= x - 2)]
    n2 = p + 2
    logp = np.log(p.astype(np.float64))

    # 全体の和 T = sum log p * Lambda(p+2)
    tw = isp[n2]
    t_total = float(np.sum(logp[tw] * np.log(n2[tw].astype(np.float64))))
    for q in primes[primes <= int(x ** 0.5) + 1]:
        q = int(q)
        v = q * q
        while v <= x:
            if v - 2 >= 3 and isp[v - 2]:
                t_total += math.log(v - 2) * math.log(q)
            v *= q
    print("T2  x = %d、T/x = %.4f、S = %.4f" % (x, t_total / x, S_TWIN))

    # 鋭い切り方：k を小さい順に足し、区切りで集計
    arr = np.zeros(x + 1, dtype=np.float32)
    sharp = {}
    ymax = max(ys)
    todo = sorted(ys)
    for k in range(3, ymax + 1, 2):
        while todo and k >= todo[0]:
            v = arr[n2].astype(np.float64)
            sharp[todo[0]] = (float(np.sum(logp * v)) / x, float(np.sum(logp * np.abs(v))) / x)
            todo.pop(0)
        if k >= ymax:
            break
        ln = x // k
        arr[k::k] += np.float32(math.log(k)) * muf[1:ln + 1]
    for y in todo:
        v = arr[n2].astype(np.float64)
        sharp[y] = (float(np.sum(logp * v)) / x, float(np.sum(logp * np.abs(v))) / x)

    # 滑らかな切り方
    smooth = {}
    for y in ys:
        arr[:] = 0
        ly = math.log(y)
        for k in range(3, y, 2):
            c = math.log(k) * chi(math.log(k) / ly)
            if c == 0.0:
                continue
            ln = x // k
            arr[k::k] += np.float32(c) * muf[1:ln + 1]
        v = arr[n2].astype(np.float64)
        smooth[y] = (float(np.sum(logp * v)) / x, float(np.sum(logp * np.abs(v))) / x)
    del arr

    # 印 1 個の項： N = q * r、q < Y は素数、r > 1 は Y 未満の素因数を持たない
    spf = spf_sieve(x)
    q = spf[n2].astype(np.int64)
    r = n2 // q
    spf_r = spf[r].astype(np.int64)
    mu_r = np.where(r <= x // 3 + 1, mu[np.minimum(r, x // 3 + 1)], 0).astype(np.float64)
    r_prime = isp[r]
    logq = np.log(q.astype(np.float64))
    single = {}
    for y in ys:
        sel = (q < y) & (r > 1) & (spf_r >= y)
        w = logp[sel] * logq[sel] * mu_r[sel]
        tot = float(np.sum(w)) / x
        mass = float(np.sum(np.abs(w))) / x
        pr = float(np.sum(np.abs(w[r_prime[sel]]))) / x
        single[y] = (tot, mass, pr)

    # 水準の側の主項： (1/x) * sum_{d <= x/Y, d 奇数} mu(d)/phi(d) * int_{dY}^{x} log(t/d) dt
    dmax = x // min(ys)
    phi = np.arange(dmax + 1, dtype=np.float64)
    for pp in primes[primes <= dmax]:
        pp = int(pp)
        phi[pp::pp] *= (pp - 1.0) / pp
    dd = np.arange(1, dmax + 1, 2)
    coef = mu[dd] / phi[dd]
    model = {}
    for y in ys:
        sel = dd <= x // y
        dv = dd[sel].astype(np.float64)
        integ = x * (np.log(x / dv) - 1.0) - dv * y * (math.log(y) - 1.0)
        model[y] = float(np.sum(coef[sel] * integ)) / x

    print("    切り口 Y | 鋭い: 裾 Phi   質量  | 滑らか: 裾     質量  | 印1個: 和     質量   うち芯が素数 | (T-鋭い裾)/x  水準の側の主項")
    for y in ys:
        print("    %8d | %+9.4f %7.3f | %+9.4f %7.3f | %+8.4f %7.3f %7.3f     | %8.4f      %8.4f" % (
            y, sharp[y][0], sharp[y][1], smooth[y][0], smooth[y][1],
            single[y][0], single[y][1], single[y][2], t_total / x - sharp[y][0], model[y]))
    return isp


# ---------------------------------------------------------------- T3
def t3(isp, x, y0):
    primes_small = np.nonzero(isp[:2 * y0])[0]
    marks = primes_small[primes_small >= y0].astype(np.int64)
    m = len(marks)
    hmax = x // (2 * y0)
    h = np.arange(3, hmax + 1, 2, dtype=np.int64)
    idx = h[:, None] * marks[None, :] - 2
    hit = isp[idx].astype(np.float64)
    nu = hit.sum(axis=1)

    # 1 個の模型： P(a*h - 2 が素数) = S * prod_{p | a*h, p > 2} (p-1)/(p-2) / log(a*h)
    nmax = max(hmax, 2 * y0)
    g = np.ones(nmax + 1, dtype=np.float64)
    for pp in np.nonzero(isp[:nmax + 1])[0]:
        pp = int(pp)
        if pp > 2:
            g[pp::pp] *= (pp - 1.0) / (pp - 2.0)
    fa = (marks - 1.0) / (marks - 2.0)
    fac = np.where(h[:, None] % marks[None, :] == 0, 1.0, fa[None, :])
    inv_log = 1.0 / np.log((h[:, None] * marks[None, :]).astype(np.float64))
    e_a = S_TWIN * g[h][:, None] * fac * inv_log
    e = e_a.sum(axis=1)
    c = nu.sum() / e.sum()
    e *= c
    d = nu - e

    # 対の模型（a, b を固定して h を動かす）：
    #   #{h 奇数 : a*h-2, b*h-2 がともに素数} ~ C(a,b) * sum_h 1/(log(ah) log(bh))
    #   C(a,b) = 2 * S * prod_{p | a*b*(a-b), p > 2} (p-1)/(p-2)
    diff = np.abs(marks[:, None] - marks[None, :])
    cab = 2.0 * S_TWIN * fa[:, None] * fa[None, :] * g[diff]
    pred = cab * (inv_log.T @ inv_log) * c * c
    obs = hit.T @ hit
    off = ~np.eye(m, dtype=bool)
    off_obs = float(obs[off].sum())
    off_pred = float(pred[off].sum())
    r_off = off_obs / off_pred - 1.0
    noise = math.sqrt(float(np.sum(4 * e ** 3 + 2 * e ** 2))) / off_pred

    e2 = float(np.sum(e * e))
    v_rel = float(np.sum(d * d)) / e2
    hp = isp[h]
    n_hp = int(hp.sum())
    x_f = float(nu[hp].sum() / e[hp].sum())
    thr = float(e[hp].sum()) ** 2 / (n_hp * e2)
    cs = math.sqrt(v_rel / thr)
    print("T3  x = %d、印 = [%d, %d) の素数 %d 個、芯 h は奇数 %d 個（うち素数 %d 個）、較正 c = %.4f" % (
        x, y0, 2 * y0, m, len(h), n_hp, c))
    print("    nu の平均 = %.2f、1/log x = %.4f" % (float(e.mean()), 1 / math.log(x)))
    print("    (★) 対の個数の平均 ÷ ハーディ・リトルウッドの予想値 − 1 = %+.5f（統計的なゆらぎ %.5f）" % (r_off, noise))
    print("    相対分散 V = %.5f、しきい値 A = %.5f、コーシーの不等式からの上界 |x_F − 1| <= %.3f" % (v_rel, thr, cs))
    print("    素数の芯だけで数えた x_F = %.4f" % x_f)


# ---------------------------------------------------------------- T4
def t4(nsamp=60000, exps=(2, 4, 8, 16, 32, 64, 128), seed=12345):
    rng = np.random.default_rng(seed)
    small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    ll50 = math.log(math.log(50.0))
    print("T4  乱数の模型（%d 標本）： 質量 = log Y * E|sum_{k|N} mu(k) P(log k / log Y)|" % nsamp)
    for e10 in exps:
        logy = e10 * math.log(10.0)
        lly = math.log(logy)
        acc = np.zeros(4)
        for _ in range(nsamp):
            us = [math.log(p) / logy for p in small if math.log(p) < logy and rng.random() < 1.0 / (p - 1)]
            k = rng.poisson(lly - ll50)
            if k:
                us += list(np.exp(ll50 + (lly - ll50) * rng.random(k)) / logy)
            sums = np.zeros(1)
            sg = np.ones(1)
            for u in us:
                sums = np.concatenate((sums, sums + u))
                sg = np.concatenate((sg, -sg))
            sharp = float(np.sum(sg * np.where(sums < 1.0, sums, 0.0)))
            cut = np.where(sums <= 0.5, 1.0, np.where(sums >= 1.0, 0.0,
                           np.cos(np.pi * (np.clip(sums, 0.5, 1.0) - 0.5)) ** 2))
            smooth = float(np.sum(sg * sums * cut))
            acc += (abs(sharp), sharp * sharp, abs(smooth), smooth * smooth)
        acc /= nsamp
        es = math.sqrt(max(acc[1] - acc[0] ** 2, 0.0) / nsamp)
        em = math.sqrt(max(acc[3] - acc[2] ** 2, 0.0) / nsamp)
        print("    Y = 1e%-3d  鋭い: %7.3f +- %.3f（log Y で割ると %.3f）   滑らか: %6.3f +- %.3f" % (
            e10, logy * acc[0], logy * es, acc[0], logy * acc[2], logy * em))


def main():
    x2 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000000
    x3 = int(sys.argv[2]) if len(sys.argv) > 2 else 100000000
    t1()
    t2(x2)
    isp = sieve(x3)
    t3(isp, x3, 256)
    t3(isp, x3, 4096)
    del isp
    t4()


if __name__ == "__main__":
    main()
