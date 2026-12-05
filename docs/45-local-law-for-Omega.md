# 45. $\Omega(p+2)=k$ となる素数の個数の漸近式：条件つきの定理（2026-12-05）

出どころの印：[文献] 論文の本文で確認、[導出] こちらで書いた証明、[検算] 数値で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号と補題は docs/43 と同じです（(H)、(T)、補題 P、補題 BVc、帯、「覆われている」「きれい」、$\mathfrak S(u)$、$Q(E)$＝素因数が全て $E$ に属する正の整数の集合、$E(x)=\sum_{p\le x,\,p\in E}1/p$）。$\Omega$ は重複を込めた素因数の個数。検算は `checks/exact_k_shifted_primes.py`。

**結論**

1. **docs/43 の定理 C の $\Omega$ 版が、同じ仮定 (H) の下で出ました**（1 節）。$\varepsilon\log_2x\le k\le(3-\delta)\log_2x$ で一様に
$$\#\{p\le x:\ \Omega(p+2)=k\}\ \sim\ \lambda_2^{\Omega}\Bigl(\frac{k-1}{\log_2x}\Bigr)\frac{x}{\log^2x}\cdot\frac{(\log_2x)^{k-1}}{(k-1)!},\qquad\lambda_2^{\Omega}(z)=\frac{2C_2}{\Gamma(1+z)}\,2^{-z}\prod_{p>2}\frac{p(p-2)+z}{(p-2)(p-z)}\Bigl(1-\frac1p\Bigr)^{z}.$$
2. 新しく要ったのは、「覆われていない数」についての、$\Omega$ を固定した上界です（補題 U、2 節）。Ford（2021）の定理 1 を、$p+2$ の「平方因子の部分」ごとに使って導きました。無条件です。
3. 範囲の上端が $3\log_2x$ なのは、$p+2$ が奇数で、最小の素因数が 3 以上だからです。$k$ がこれを超えると 3 のべきで割れる数が支配的になり、式の形が変わります。
4. $\Omega(p+2)=1$ は「$p+2$ が素数」と同じです。$\lambda_2^\Omega(0)=2C_2$ なので、上の式を形だけ $k=1$ まで延ばすと、双子素数の Hardy–Littlewood 予想そのものになります。定理が届くのは $k\asymp\log_2x$ だけです。
5. **系として、$z^{\omega(p+2)}$ と $z^{\Omega(p+2)}$ の平均の漸近式が全ての $z>0$（$\Omega$ では $0<z<3$）で出ます**（5 節）。整数 $k\ge2$ の $\tau_k(p+h)$ については、同じ型の結果が Hu–Lü–Wang–Wu（2026 年 11 月、査読前）に無条件の定理として既にあります。こちらの模型が与える定数は彼らの定数と一致しました。この論文は docs/39 の調査で見落としていました。
6. **依存**：(H)（未検証。docs/42、docs/44）。Ford 2021 の定理 1 と系 2（原文で確認）。上界の篩（素数 $q$ と $aq+b$ が同時に素数になる個数の上界。Ford が引用している Halberstam–Richert の系 2.4.1）、Selberg–Delange の方法、docs/43 の補題 BVc [記憶]。

## 1. 主張

**定理 C$_\Omega$**（(H) の下で）[導出]。$\varepsilon,\delta>0$ を固定する。$x\to\infty$ のとき、$\varepsilon\log_2x\le k\le(3-\delta)\log_2x$ について一様に
$$\sum_{x<p\le2x}\log p\cdot1_{\Omega(p+2)=k}=(1+o(1))\sum_{\substack{x<u\le2x\\ u\ \text{奇数},\ \Omega(u)=k}}\mathfrak S(u).$$

**系**。同じ範囲で一様に、結論 1 の式。

**注意（同時の形）**。$j\ge0$ を固定すると、$\varepsilon\log_2x\le k\le C\log_2x$ で一様に
$$\sum_{x<p\le2x}\log p\cdot1_{\omega(p+2)=k,\ \Omega(p+2)=k+j}=(1+o(1))\sum_{u\ \text{奇数}}1_{\omega(u)=k,\ \Omega(u)=k+j}\,\mathfrak S(u).$$
これは docs/43 の証明のままで出ます（覆われていない数は $\omega$ についての Ford の上界で抑えれば足り、右辺は $j$ を固定すると $\omega(u)=k$ の和と同じ大きさ）[導出]。

## 2. 覆われていない数の上界 [文献＋導出]

奇数 $n$ の**平方因子の部分**を $s(n)=\prod_{q^e\,\|\,n,\ e\ge2}q^e$ とする。$n=s(n)\,m$、$m$ は平方因子を持たず $s(n)$ と互いに素で、$\Omega(n)=\Omega(s(n))+\omega(m)$。

小さい例：$n=3^2\cdot5\cdot7^3\cdot11$ なら $s(n)=3^2\cdot7^3$、$m=55$、$\Omega(n)=5+2=7$。

**補題 U**（無条件）。$\delta>0$。$c_0$ を Ford の定理 1 の $O(1)$ に当たる絶対定数とする。素数の集合 $E$ と、$k-1\le(3-\delta)(E(x)+c_0)$ を満たす $k\ge1$ について一様に

(a) $\displaystyle\#\{p\le x:\ p+2\in Q(E),\ \Omega(p+2)=k\}\ll_\delta\pi(x)\,\frac{(E(x)+c_0)^{k-1}}{(k-1)!\,\log x}+x\exp\bigl(-\tfrac12\sqrt{\log x}\bigr)$,

(b) $\displaystyle\sum_{\substack{u\le x,\ u\ \text{奇数}\\ u\in Q(E),\ \Omega(u)=k}}\mathfrak S(u)\ll_\delta x\,\frac{(E(x)+c_0)^{k-1}}{(k-1)!\,\log x}+x^{7/8}$.

**使う定理**（[Ford 2021](https://doi.org/10.1007/s10986-021-09523-y) の定理 1）[文献：原文で確認]。$S$ を正の整数の集合、$s$ を $S$ の全ての元を割る整数、$x\ge s^2$ とする。乗法的な $g\ge0$ が $g(p^v)\le A/p^v$ を満たし、$B\ge\exp(-\sqrt{\log x})$、$\lambda>0$ について、全ての $1\le r\le x/s$ で
$$\#\{\text{素数}\ q\le x/(rs):\ qrs\in S\}\le\frac{Bx\,g(r)}{\log^\lambda(2x/(rs))}$$
が成り立つなら、全ての $k$ で一様に $\#\{n\le x,\ n\in S:\ \omega(n/s)=k\}\ll_{\lambda,A}Bx\,\dfrac{(G(x)+O_A(1))^{k-1}}{(k-1)!\log^\lambda x}$、$G(x)=\sum_{p\le x}g(p)$。

**(a) の証明**。$T=\exp(\sqrt{\log x})$ と置く。

- 平方因子の部分 $s_0=s(p+2)$ が $T$ 以下の場合。$S=\{p+2:\ s_0\mid p+2,\ (p+2)/s_0\in Q(E)\}$、$s=s_0$、$\lambda=2$、$g(r)=1_{r\in Q(E)}/\varphi(r)$ と取る。$r\in Q(E)$ のとき、条件の左辺は「$q$ と $qrs_0-2$ が共に素数である $q\le x/(rs_0)$ の個数」以下で、上界の篩から $\ll\dfrac{rs_0}{\varphi(rs_0)}\cdot\dfrac{x}{rs_0\log^2(2x/(rs_0))}\le\dfrac{x}{\varphi(s_0)\varphi(r)\log^2(2x/(rs_0))}$。したがって $B\asymp1/\varphi(s_0)\ge1/T$ で定理 1 が使えます。$s(p+2)=s_0$ かつ $\Omega(p+2)=k$ なら $\omega((p+2)/s_0)=k-\Omega(s_0)$ なので
$$\#\{p\le x:\ s(p+2)=s_0,\ p+2\in Q(E),\ \Omega(p+2)=k\}\ll\frac{x}{\varphi(s_0)\log^2x}\cdot\frac{(E(x)+c_0)^{k-1-\Omega(s_0)}}{(k-1-\Omega(s_0))!}.$$
（$k=\Omega(s_0)$ のときは $p+2=s_0$ で、$s_0$ ごとに高々 1 個。合計 $\ll\sqrt x$。）
- $\vartheta=\dfrac{k-1}{E(x)+c_0}\le3-\delta$ と置くと $\dfrac{(E+c_0)^{k-1-j}}{(k-1-j)!}\le\vartheta^{\,j}\dfrac{(E+c_0)^{k-1}}{(k-1)!}$。$s_0$ について足すと
$$\sum_{s_0}\frac{\vartheta^{\Omega(s_0)}}{\varphi(s_0)}\le\prod_{q>2}\Bigl(1+\frac{q}{q-1}\sum_{j\ge2}\Bigl(\frac{\vartheta}{q}\Bigr)^{j}\Bigr)\ll_\delta1.$$
収束は $\vartheta<3$ と同値です（$q=3$ の因子）。
- $s_0>T$ の場合。$s_0\mid p+2$ となる $p\le x$ は $x/s_0+1$ 個以下。平方因子の部分になり得る数（全ての素因数が 2 回以上現れる数）は $y$ 以下に $\ll\sqrt y$ 個なので、合計 $\ll xT^{-1/2}+\sqrt x$。∎

**(b) の証明**。$\mathfrak S(u)=2C_2\sum_{e\mid u}\theta(e)$（$e$ は奇数で平方因子なし、$\theta(e)=\prod_{q\mid e}\frac1{q-2}$）と展開する。$s_0=s(u)$、$e'=\prod_{q\mid e,\ q\nmid s_0}q$、$s=s_0e'$ と置くと、$u/s$ は平方因子を持たず $s$ と互いに素で、$\omega(u/s)=k-\Omega(s_0)-\omega(e')$。$e$ のうち $s_0$ の素因数からなる部分についての和は $\prod_{q\mid s_0}\frac{q-1}{q-2}$。$s\le\sqrt x$ では Ford の系 2 を $u/s\le x/s$ に使い、(a) と同じく $\vartheta$ のべきで比べる。局所因子は $q\mid e'$ で $\dfrac{\vartheta}{q(q-2)}$、$q^i\,\|\,s_0$ で $\dfrac{q-1}{q-2}\Bigl(\dfrac{\vartheta}{q}\Bigr)^i$ で、$\vartheta<3$ なら積は収束する。$s>\sqrt x$ の分は自明な評価で $\ll x^{7/8}$。∎

## 3. 定理 C$_\Omega$ の証明 [導出]

docs/43 の 5 節と同じ手順で、違いは 3 点です。

1. **分割**。$\gamma_T(h)=1_{\Omega(h)=k-K}\prod_{i\in T}\frac1{\omega_i(h)+1}\binom{|\mathrm{hits}(h)\cup T|}{K}^{-1}$。$u$ がきれいで $a\in\mathcal A_T$ が $u$ を割るとき $\Omega(u)=\Omega(u/a)+K$ なので、$\sum_TG_T(u)=1_{\Omega(u)=k}\cdot1_{u\ \text{は覆われている}}$。
2. **Bombieri–Vinogradov 型の評価**。$u$ をちょうど 1 回割る大きい素数を外すと $\Omega$ は 1 減るので、補題 BVc が同じ形で使える。
3. **覆われていない数**。$T'$ を $N-K+1$ 個の帯の集合、$E_{T'}$ をそれらの帯に入らない素数の集合とすると $E_{T'}(x)=\log_2x-D+o(1)$、$D=(N-K+1)\log2$。$k\le(3-\delta)\log_2x$ なら、$x$ が大きいとき補題 U の条件 $k-1\le(3-\delta/2)(E_{T'}(x)+c_0)$ が成り立つ。$k-1\ge\varepsilon\log_2x$ のとき $(E_{T'}(x)+c_0)^{k-1}\le(\log_2x)^{k-1}e^{-\varepsilon(D-c_0)}$ なので、素数の側も模型の側も
$$\ll_{\delta}\binom N{K-1}2^{-\varepsilon(N-K+1)}\cdot\frac{x\,(\log_2x)^{k-1}}{(k-1)!\,\log x}.$$

主項の下界：奇数で平方因子を持たない $u$ に限ると $\Omega=\omega$ なので、$\sum_{u\ \text{奇数},\ \Omega(u)=k}\mathfrak S(u)\gg x(\log_2x)^{k-1}/((k-1)!\log x)$（docs/43 の 5 節 (vi) と同じ）。この大きさは $k\le3\log_2x$ で $xL^{-1.3}$ 以上なので、(H) の $A$ は 2 より大きく取れば足ります。

あとは docs/43 と同じく、$N$ を固定して $x\to\infty$ とし、その後 $N\to\infty$ とします。∎

## 4. 閉じた形 [記憶＋導出]

$$\sum_{u\ \text{奇数}}z^{\Omega(u)}\mathfrak S(u)u^{-s}=2C_2\prod_{p>2}\Bigl(1+\frac{p-1}{p-2}\cdot\frac{zp^{-s}}{1-zp^{-s}}\Bigr)\qquad(|z|<3).$$
$s=1$ での因子は $1+\dfrac{(p-1)z}{(p-2)(p-z)}=\dfrac{p(p-2)+z}{(p-2)(p-z)}$。$\zeta(s)^z$ で割った残りの $s=1$ での値を $\Gamma(1+z)$ で割ったものが $\lambda_2^\Omega(z)$ です。Selberg–Delange の方法 [記憶] から、$1\le k\le(3-\delta)\log_2x$ で一様に
$$\sum_{u\le x,\ u\ \text{奇数},\ \Omega(u)=k}\mathfrak S(u)=\frac{x}{\log x}\cdot\frac{(\log_2x)^{k-1}}{(k-1)!}\Bigl\{\lambda_2^\Omega\Bigl(\frac{k-1}{\log_2x}\Bigr)+O_\delta\Bigl(\frac{k}{(\log_2x)^2}\Bigr)\Bigr\}.$$

確認 [導出＋検算]：$\lambda_2^\Omega(0)=2C_2=1.320324$。$z=1$ では因子が $\frac{p-1}{p-2}$ になり、$\omega$ の場合と同じ計算で $\lambda_2^\Omega(1)=1$（数値でも $1.000000$）。$\lambda_2^\Omega(2)=0.53518$（$\omega$ の場合の $\lambda_2(2)=0.25$ より大きい。平方で割れる数の分）。

## 5. 系：$z^{\omega(p+2)}$ と $z^{\Omega(p+2)}$ の平均（$z>0$）[導出]

**系 M**（(H) の下で）。$z>0$ を固定すると
$$\sum_{p\le x}z^{\omega(p+2)}\sim z\,\lambda_2(z)\cdot x(\log x)^{z-2}.$$
$0<z<3$ を固定すると
$$\sum_{p\le x}z^{\Omega(p+2)}\sim z\,\lambda_2^{\Omega}(z)\cdot x(\log x)^{z-2}.$$
$\lambda_2$ は docs/43、$\lambda_2^\Omega$ は 4 節のものです（$z\lambda_2(z)$ は Dirichlet 級数の $s=1$ での値を $\Gamma(z)$ で割ったもの）。

証明。$P_k$、$M_k$ を docs/43 の定理 C の両辺とする。$\sum_kz^kP_k=(1+o(1))\sum_kz^kM_k$ を示せば、右辺に Selberg–Delange の方法 [記憶] を使って結論が出る。

- 中心の範囲 $\varepsilon\log_2x\le k\le C\log_2x$ では、定理 C が各 $k$ で相対誤差 $o(1)$ を一様に与える。項が全て正なので、$z^k$ を掛けて足しても相対誤差は $o(1)$。
- 範囲の外では、Ford の系 1 と系 2 から $P_k,M_k\ll x(\log_2x+c)^{k-1}/((k-1)!\log x)$。$y=\log_2x$ として、$\sum_kz^ky^{k-1}/(k-1)!$ の $k>Cy$ の部分は $C>e^2z$ なら $\ll L^{-C}$、$k<\varepsilon y$ の部分は $\ll L^{\varepsilon\log(ez/\varepsilon)}$。全体は $L^{z}$ の大きさなので、$C$ を大きく、$\varepsilon$ を小さく取れば、範囲の外の割合はいくらでも小さい。
- $\Omega$ の場合。中心の範囲は定理 C$_\Omega$。上の裾 $k>(3-\delta)\log_2x$ は、補題 U の証明の分解（平方因子の部分 $s_0$ ごとに Ford の定理 1）を $z^k$ を掛けて足す。$z<c<3-\delta$ を取り、$k-\Omega(s_0)>c\log_2x$ の部分は上と同じ Poisson 型の裾、$\Omega(s_0)>(3-\delta-c)\log_2x$ の部分は、$1<w<3/z$ について $\sum_{s_0}(zw)^{\Omega(s_0)}/\varphi(s_0)<\infty$ であることから $L$ の負のべきの節約が出る。模型の側も同様。∎

**既知の結果との関係** [文献＋導出]。

- $z=1$ は素数定理です。$\omega$ で $z=2$ のとき系 M は $\sum_{p\le x}2^{\omega(p+2)}\sim x/2$ で、これは $2^{\omega(n)}=\sum_{d\mid n}\mu^2(d)$ と Bombieri–Vinogradov の定理から無条件に出る古典的な型です [記憶]。定数 $2\lambda_2(2)=\tfrac12$ と合います。
- 整数 $k\ge2$ と $0$ でない $h$ について、[Hu, Lü, Wang & Wu 2026](https://doi.org/10.48550/arXiv.2611.12756) が
$$\sum_{x<n\le2x}\Lambda(n)\,\tau_k(n+h)\sim C_{k,h}\,x(\log x)^{k-1},\qquad C_{k,h}=\frac1{(k-1)!}\prod_{p\mid h}\Bigl(1-\frac1p\Bigr)^{k-1}\prod_{p\nmid h}\frac{1-\frac1p\bigl(1-\frac1p\bigr)^{k-1}}{1-\frac1p}$$
を無条件の定理として発表しています（高次の Titchmarsh の約数問題。査読前。取得ツールの要約で確認）。$\tau_k$ と $k^{\omega}$ は素数べきでの値が違うだけで、同じ型の結果です。方法は OpenAI の原稿の第 2 種の評価の拡張とのことで、LWW と同じ系統です。
- **定数の照合** [導出＋検算]。こちらの模型（奇数 $u$ を重み $\mathfrak S(u)$ で数える）で $\tau_k$ の和を計算すると、$s=1$ での局所因子は $p>2$ で
$$\frac{p(p-2)}{(p-1)^2}\Bigl(1-\frac1p\Bigr)^{k}\Bigl[1+\frac{p-1}{p-2}\Bigl(\Bigl(1-\frac1p\Bigr)^{-k}-1\Bigr)\Bigr]=\frac{p}{p-1}\Bigl[1-\frac1p\Bigl(1-\frac1p\Bigr)^{k-1}\Bigr],$$
$p=2$ で $2\cdot2^{-k}=2^{-(k-1)}$ となり、$C_{k,2}$ と一致します。数値でも $k=2,3,4,5$ で $0.64786539,\ 0.19364140,\ 0.03677306,\ 0.00507665$ と、公表された式の値 $0.64786544,\ 0.19364141,\ 0.03677306,\ 0.00507665$ が合いました（素数を $10^6$ で打ち切った積）。docs/40 の命題 B（第 1 種の和の主項が $\sum_uG(u)\mathfrak S(u)$ になること）の、独立な結果との整合の確認になります。
- したがって、系 M に新しい部分があるとすれば、整数でない $z$（特に $0<z<1$）と $\Omega$ の場合です。$0<z<1$ は「素因数が少ない数ほど重い」重みで、$z\to0$ が双子素数です。同じ系統では、$p=u^2+v^2+1$ の形の素数の漸近式も発表されています（[Jiang, Lau & Lü 2026](https://doi.org/10.48550/arXiv.2611.12467) (not read in full)、表題のみ確認）。この分野は今まさに動いていて、系 M や局所的な漸近式が既にどこかにある、または近く出る可能性は高いと見ます [見立て]。

小さい数での様子 [検算]。$10^7<p\le2\cdot10^7$ での $\sum\log p\cdot z^{\omega(p+2)}$ と模型の比は、$z=0.25,\ 0.5,\ 2,\ 3,\ 5$ で $0.9987,\ 0.9993,\ 1.0001,\ 0.9995,\ 0.9982$。$\Omega$ では $z=0.25,\ 0.5,\ 2$ で $0.9986,\ 0.9993,\ 0.9967$。定数 $z\lambda_2(z)$ は $z=0.25,\ 0.5,\ 2,\ 3,\ 5$ で $0.36244,\ 0.70088,\ 0.50000,\ 0.10132,\ 0.00096$、$z\lambda_2^\Omega(z)$ は $z=0.25,\ 0.5,\ 2$ で $0.33452,\ 0.63372,\ 1.07035$。

## 6. 検算

`python3 checks/exact_k_shifted_primes.py`（約 5 秒）[検算]。定理の両辺の比較で、(H) の証拠ではありません。$x=10^7$（$\log_2x\approx2.8$、$3\log_2x\approx8.4$）。「主項」は 4 節の閉じた形を $1.5x$ で評価したものです。

| $k$ | 左辺（素数の側） | 右辺（模型） | 比 | 閉じた形の主項 | 模型$/$主項 |
|---:|---:|---:|---:|---:|---:|
| 1 | 799023.4 | 800153.1 | 0.9986 | 799055.1 | 1.0014 |
| 2 | 2356730.6 | 2364127.8 | 0.9969 | 2234870.4 | 1.0578 |
| 3 | 2963968.7 | 2951946.3 | 1.0041 | 2772799.3 | 1.0646 |
| 4 | 2152109.6 | 2156974.4 | 0.9977 | 2134349.9 | 1.0106 |
| 5 | 1092710.7 | 1090466.9 | 1.0021 | 1188118.6 | 0.9178 |
| 6 | 429373.6 | 429694.4 | 0.9993 | 528788.6 | 0.8126 |
| 7 | 145587.6 | 144715.6 | 1.0060 | 206267.4 | 0.7016 |
| 8 | 43935.4 | 44256.7 | 0.9927 | 81038.0 | 0.5461 |
| 9 | 12647.5 | 12831.1 | 0.9857 | — | — |

両辺はよく合います。$k=1$ の行は双子素数の個数（$\log p$ の重みつき）と Hardy–Littlewood の予測の比較そのものです。閉じた形は、この高さではまだ粗い近似です。

## 7. 位置づけと未確認の点

- (H) に依存します（docs/44 の現状：読んだ範囲に誤りなし、検証は未完）。
- 補題 U は無条件で、Ford の定理 1 の使い方として自然なものです。既に文献にある可能性があります [見立て：確認していない]。
- 近い既存の結果は 5 節に書きました（Hu–Lü–Wang–Wu の $\tau_k$ の結果）。個数の漸近式（局所的な形）そのものは、2026-12-05 の検索では見つかっていません。
- **追記（2026-12-06）**：検索をやり直しました（docs/46）。個数の漸近式は見つかっていません。ただし、分割（上の 3 節の 1）は Lichtman（arXiv:2611.28392）の分割の変形で、新しい道具ではありません。
- 記憶による入力：上界の篩の形、Selberg–Delange の一様な範囲（奇数に限ると極が $z=3$ に移ること）。
- 範囲：固定した $k$ と $k>(3-\delta)\log_2x$ には届きません。
- **一般のずれ $h$**。Hu–Lü–Wang–Wu の補題 4.1 は、一般の $h\ne0$ について同じ型の第 2 種の評価を主張しています：$\sum\alpha_m\beta_nF(mn+h)W_q(mn+h)\ll MNL^{-A}$。$F$ は絶対値 1 以下で、印の素数を掛けても値が変わらない任意の関数、$\alpha$ は「素数の指示関数から篩の模型を引いたもの」、$\beta$ は粗い数に台を持つ任意の有界な列です（取得ツールの要約で確認。証明は OpenAI の原稿の定理に変更点を示す形）。こちらの定理（docs/40、43、45）も $p+2$ を $p+h$ に替えて成り立つはずですが、確かめていません [見立て]。
- 定数は実用的でなく（$K>4800$）、漸近的な主張です。

## 8. 次

1. (H) の検証の残り（docs/44 の 7 節の表）。Hu–Lü–Wang–Wu の原稿の第 2 種の評価（彼らの補題 4.1）が (H) の代わりに使えるかを確かめる。
2. ここまでの条件つきの定理（docs/40、43、45）を 1 つの原稿にまとめるかどうかの判断。
