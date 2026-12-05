# 43. $\omega(p+2)=k$ となる素数の個数の漸近式と、分布の全変動距離：条件つきの定理（2026-12-05）

出どころの印：[文献] 論文の本文で確認、[導出] こちらで書いた証明、[検算] 数値で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号は docs/40 と同じです：$L=\log x$、$\log_2x=\log\log x$、$C_2=0.6601\ldots$、$\mathfrak S(u)=2C_2\prod_{q\mid u,\,q>2}\frac{q-1}{q-2}$、LWW は Lü–Wang–Wu（arXiv:2610.20242v2）、(H) は LWW の命題 4.2 と命題 5.3、(T) は docs/40 §3.4 の等式、命題 B は docs/40 §3.3。検算は `checks/exact_k_shifted_primes.py`。

**結論**

1. **条件つきで、個数の漸近式が出ました**（1 節）。(H) が正しければ、$\varepsilon\log_2x\le k\le C\log_2x$ の範囲で一様に
$$\#\{p\le x:\ \omega(p+2)=k\}\ \sim\ \lambda_2\Bigl(\frac{k-1}{\log_2x}\Bigr)\,\frac{x}{\log^2x}\cdot\frac{(\log_2x)^{k-1}}{(k-1)!},\qquad \lambda_2(z)=\frac{2C_2}{\Gamma(1+z)}\,2^{-z}\prod_{p>2}\Bigl(1+\frac{z}{p-2}\Bigr)\Bigl(1-\frac1p\Bigr)^{z}.$$
整数についての Sathe–Selberg の公式の、ずらした素数での対応物です。$\lambda_2(0)=2C_2$ なので、この式を $k=1$ まで延ばしたものが双子素数の Hardy–Littlewood 予想です。定理が届くのは中心の範囲だけで、$k=1$ には届きません。
2. docs/40 の定理 A（下界）は、中心の範囲ではこの漸近式に置き換わります。docs/42 §5 で要るとした「帯の指数についての一様性」は**要りません**。
3. 道具は「$K$ 個組についての分割」です（2 節）。**訂正（2026-12-06）：これを「新しい道具」と書いていましたが、新しくありません。** 同じ型の分割は Lichtman（arXiv:2611.28392、2026-11-20）にあります：帯に素因数を持つかどうかで整数を「典型的」と「例外的」に分け、典型的な数の指示関数を互いに交わらない型の指示関数の和に等式で書き（式 (4.3)）、各帯から素数を 1 個ずつ取り出すのに Ramaré の恒等式（補題 6.1、重み $\prod_i\frac1{\omega_i+1}$）を使います。こちらの補題 P は、その「帯の数が有界で、当たった帯の $K$ 個組を全て同じ重みで使う」版です（docs/46）。LWW は重み $W$ を 2 乗平均で外すので速さが $(\log_2x)^{-1/2}$ どまりですが、$N$ 個の帯から $K$ 個を選ぶ全ての組について $p+2$ 側の関数を作り分けると、「$K$ 個以上の帯に素因数を持つ数」の指示関数が**等式として**再現できます。残る「帯に素因数をほとんど持たない数」は、Ford（2021）の無条件の上界で抑えます。
4. Bombieri–Vinogradov 型の入力も、大きい素因数を 1 個外した余因子の関数についての古典的な形に替えました（3 節）。docs/41 で使った Granville–Shao の定理と $z^\Omega$ の Siegel–Walfisz の条件は、この道では要りません。
5. **同じ分割から、分布全体についての主張も出ます**（定理 D、7 節）。素数 $p$ についての $(\omega(p+2),\Omega(p+2))$ の同時分布と、奇数 $u$ を重み $\mathfrak S(u)$ で数えた $(\omega(u),\Omega(u))$ の同時分布の全変動距離が 0 に収束します。docs/41 の定理 B（$m$ を法とする等分布）はこの系になり、そこで使った Granville–Shao の定理、補題 S（概略しか書いていなかった）、Halász 型の補題、LWW の命題 2.3 が不要になります。
6. **依存**：(H)（未検証。docs/42）。Ford 2021 の系 2・系 3（原文で確認）。大きな篩による双線形の Bombieri–Vinogradov 型の評価と Selberg–Delange の方法（記憶）。

## 1. 主張

**定理 C**（(H) の下で）[導出]。$0<\varepsilon<C$ を固定する。$x\to\infty$ のとき、$\varepsilon\log_2x\le k\le C\log_2x$ について一様に
$$\sum_{x<p\le2x}\log p\cdot1_{\omega(p+2)=k}=(1+o(1))\sum_{\substack{x<u\le2x\\ u\ \text{奇数},\ \omega(u)=k}}\mathfrak S(u).\tag{C}$$

**系**（閉じた形）。同じ範囲で一様に、結論 1 の式。（右辺の和に Selberg–Delange の方法を使う。6 節。）

言葉にすると：$p+2$ の素因数の個数がちょうど $k$ である素数の割合は、奇数 $u$ を重み $\mathfrak S(u)$ で数えたときに $\omega(u)=k$ となる割合と、漸近的に等しい。

小さい数での様子 [検算]。$10^7<p\le2\cdot10^7$ で、(C) の左辺と右辺の比は $k=1,\dots,5$ で $0.9990,\ 0.9968,\ 1.0036,\ 0.9984,\ 1.0026$（9 節）。

**定理 D**（(H) の下で）[導出]。$x\to\infty$ のとき
$$\sup_{|g|\le1}\ \Bigl|\sum_{x<p\le2x}\log p\ g\bigl(\omega(p+2),\Omega(p+2)\bigr)-\sum_{\substack{x<u\le2x\\ u\ \text{奇数}}}g\bigl(\omega(u),\Omega(u)\bigr)\,\mathfrak S(u)\Bigr|=o(x).\tag{D}$$
上限は、$|g|\le1$ である全ての関数 $g:\mathbb N^2\to\mathbb C$ についてとる。

言葉にすると：素数 $p$ を選んだときの $(\omega(p+2),\Omega(p+2))$ の分布と、奇数 $u$ を重み $\mathfrak S(u)$ で選んだときの $(\omega(u),\Omega(u))$ の分布の全変動距離が 0 に収束する。速さは出ません。

**系 2**（docs/41 の定理 B の別証明）。(H) の下で、$|z|\le1$、$z\ne1$ のとき $\sum_{p\le x}z^{\omega(p+2)}=o(\pi(x))$、$\sum_{p\le x}z^{\Omega(p+2)}=o(\pi(x))$。したがって $\omega(p+2)$ と $\Omega(p+2)$ は任意の $m$ を法として等分布する。

証明。(D) で $g(a,b)=z^a$ または $z^b$ と取る。模型の側は Selberg–Delange の方法で $\ll x(\log x)^{\mathrm{Re}\,z-1}=o(x)$ [記憶]。∎

定理 D は定理 C を含みません（定理 C は各 $k$ での相対誤差の主張で、端に近い $k$ では $M_k$ が $x$ よりずっと小さい）。逆に、定理 C から $\omega$ だけについての (D) は出ます（中心の範囲の外は Ford の系 1 で $o(x)$）。

## 2. $K$ 個組についての分割 [導出]

$A=A(C)$ を十分大きく取り、$K$ を (H) が $A$ に対して要求する個数とする。$N\ge K$ と指数 $\tfrac1{10}<a_1<\dots<a_N<\tfrac15$ を固定し、帯 $\mathcal P_1,\dots,\mathcal P_N$ を作る。

- $\mathrm{hits}(u)=\{i\le N:\ u\ \text{は}\ \mathcal P_i\ \text{の素因数を持つ}\}$。$|\mathrm{hits}(u)|\ge K$ のとき $u$ は**覆われている**と言う。
- $u$ がどの印の素数の 2 乗でも割れないとき、$u$ は**きれい**と言う。きれいでない $u\le3x$ は $\ll x\exp(-L^{0.1})$ 個。
- $K$ 元の部分集合 $T\subseteq\{1,\dots,N\}$ について $\mathcal A_T=\{\prod_{i\in T}p_i:\ p_i\in\mathcal P_i\}$。

**補題 P**。$h\in\mathbb N$ について
$$\gamma_T(h)=1_{\omega(h)=k-K}\ \prod_{i\in T}\frac1{\omega_i(h)+1}\ \binom{|\mathrm{hits}(h)\cup T|}{K}^{-1},\qquad G_T(u)=\sum_{a\in\mathcal A_T,\ a\mid u}\gamma_T(u/a)$$
と置く。$u$ がきれいなら
$$G_T(u)=\frac{1_{\omega(u)=k}\ 1_{T\subseteq\mathrm{hits}(u)}}{\binom{|\mathrm{hits}(u)|}{K}},\qquad\sum_{|T|=K}G_T(u)=1_{\omega(u)=k}\cdot1_{u\ \text{は覆われている}}.$$

証明。$u$ がきれいで $a\in\mathcal A_T$ が $u$ を割るとき、$h=u/a$ は $a$ と互いに素で、$\omega(h)=\omega(u)-K$、$\omega_i(u)=\omega_i(h)+1$（$i\in T$）、$\mathrm{hits}(u)=\mathrm{hits}(h)\cup T$。$u$ を割る $a\in\mathcal A_T$ は $\prod_{i\in T}\omega_i(u)$ 個（$T\not\subseteq\mathrm{hits}(u)$ なら 0 個）。これで第 1 式。$T\subseteq\mathrm{hits}(u)$ となる $K$ 元集合は $\binom{|\mathrm{hits}(u)|}{K}$ 個なので第 2 式。∎

$|\gamma_T|\le1$ で、各 $T$ は固定した指数を持つ $K$ 個の帯の組なので、(H) がそのまま使えます（docs/40 §3.2。そこで使うのは $|\gamma|\le1$ だけ）。

小さい例 [導出]。帯を 3 つ、$K=2$ とし、$u$ が帯 1 に 1 個、帯 3 に 2 個の印を持つとします。$\mathrm{hits}(u)=\{1,3\}$ で、$T=\{1,3\}$ だけが寄与し、$u$ を割る $a$ は $1\cdot2=2$ 個、それぞれの重みが $\frac1{1\cdot2}\cdot\binom22^{-1}=\frac12$ なので合計 1 です。

## 3. 余因子の関数についての Bombieri–Vinogradov 型の評価 [記憶＋導出]

$w_0=\exp(L^{0.3})$ とし、$w_0$ より大きい素数を「大きい素数」と呼ぶ（印はどれも $w_0$ より小さい）。

**補題 BVc**。$|\Psi|\le1$ を任意の関数とし、$F(u)=\sum_{\ell\mid u,\ \ell\ \text{は大きい素数}}\Psi(u/\ell)$ と置く。任意の $A$ に対して $B$ があって
$$\sum_{q\le x^{1/2}L^{-B}}\ \max_{(a,q)=1}\ \max_{y\le x}\Bigl|\sum_{\substack{u\le y\\ u\equiv a\ (q)}}F(u)-\frac1{\varphi(q)}\sum_{\substack{u\le y\\ (u,q)=1}}F(u)\Bigr|\ll_AxL^{-A}.$$

証明の筋。$u=h\ell$ と書く。

- $h\le L^{D}$ の部分：$h$ ごとに、素数についての Bombieri–Vinogradov の定理（長さ $y/h$）。
- $h>L^{D}$ の部分：$h$ と $\ell$ をそれぞれ比 $1+L^{-A_2}$ の区間に分ける。双曲線 $h\ell=y$ をまたぐ箱は $u\in(y(1-3L^{-A_2}),y]$ に入るので自明に評価できる。内側の箱では、$\alpha_h=\Psi(h)$ と $\beta_\ell=1_{\ell\ \text{素数}}$ の双線形形式に、指標に直して大きな篩の不等式を使う。導手 $L^{A'}$ 以下の指標には、短い区間の素数についての Siegel–Walfisz の定理（$\log\ell\ge L^{0.3}$ なので誤差 $\exp(-cL^{0.15})$ が $\log x$ の任意のべきに勝つ）。導手が大きい指標には大きな篩で $\|\alpha\|\|\beta\|\,L\,(R+M^{1/2}+N'^{1/2}+(MN')^{1/2}/R)$、両方の変数が $L^{D'}$ 以上なら足りる。Iwaniec–Kowalski の定理 17.4 の型です [記憶]。∎

$F(u)=\Theta\bigl(\omega(u),(\omega_i(u))_{i\le N}\bigr)\cdot1_{u\ \text{はきれい}}$ の形の有界な関数は、大きい素因数を持ち、その 2 乗で割れない $u$ の上で、$\Psi(h)=\Theta(\omega(h)+1,(\omega_i(h)))1_{h\ \text{はきれい}}/(\omega_{\rm 大}(h)+1)$ による上の形に一致します（大きい素数 $\ell\nmid h$ を外すと $\omega$ が 1 減り、印の個数は変わらない）。例外の $u$（大きい素数の 2 乗で割れる、または大きい素因数を持たない）は、等差数列ごとに数えても合計 $\ll xL^{-A}$ です [導出：前者は $\sum_q\sum_{\ell>w_0}(x/(q\ell^2)+1)$、後者は $u=u_1u_2$、$u_1\in[x^{0.45},x^{0.45}w_0]$ と分けて Rankin の方法]。

したがって $G_T^\flat:=G_T\cdot1_{\text{きれい}}$ は docs/40 の仮定 BV($G$) を満たします。

## 4. 覆われていない数 [文献＋導出]

$u$ が覆われていないなら、$N-K+1$ 個の帯の集合 $T'$ があって、$u$ はそれらの帯の素因数を持ちません。$E_{T'}$ を「$T'$ の帯に入らない素数」の集合とすると $E_{T'}(x)=\sum_{p\le x,\ p\in E_{T'}}1/p=\log_2x-(N-K+1)\log2+O(1)$。

[Ford 2021](https://doi.org/10.1007/s10986-021-09523-y) の系 3（$a=2$）[文献：原文で確認]：全ての素数の集合 $E$ と全ての $k$ について一様に
$$\#\{p\le x:\ p+2\ \text{の素因数は全て}\ E\ \text{に属し}\ \omega(p+2)=k\}\ll\pi(x)\,\frac{(E(x)+O(1))^{k-1}}{(k-1)!\,\log x}.$$
系 2 は整数についての同じ形の上界です。

$k-1\ge\varepsilon\log_2x$ のとき $(\log_2x-D)^{k-1}\le(\log_2x)^{k-1}e^{-\varepsilon D}$（$D=(N-K+1)\log2-O(1)$）なので、$T'$ について足して
$$\#\{x<p\le2x:\ \omega(p+2)=k,\ p+2\ \text{は覆われていない}\}\ \ll_C\ \binom{N}{K-1}2^{-\varepsilon(N-K+1)}\cdot\pi(x)\frac{(\log_2x)^{k-1}}{(k-1)!\log x}.\tag{4.1}$$
模型の側（奇数 $u$ に重み $\mathfrak S(u)$）も同じ形です [導出]：$\mathfrak S(u)=2C_2\sum_{e\mid u}\theta(e)$（$\theta(e)=\prod_{p\mid e}\frac1{p-2}$、$e$ は奇数で平方因子なし）と展開し、$u$ の $e$ の部分を外して系 2 を使うと、$\omega$ が $\omega(e)$ だけ減る分の損は $(2C)^{\omega(e)}$ 以下で、$\sum_e\theta(e)(2C)^{\omega(e)}\prod_{p\mid e}\frac1{p-1}<\infty$。

$N\to\infty$ で $\binom N{K-1}2^{-\varepsilon(N-K+1)}\to0$ です。

## 5. 定理 C の証明 [導出]

$P_k(x)$ を (C) の左辺、$M_k(x)$ を右辺の和とする。

(i) きれいでない $p+2$ の寄与は $\ll xL\exp(-L^{0.1})$。

(ii) 補題 P より $P_k(x)=\sum_T\sum_{x<p\le2x}\log p\,G_T^\flat(p+2)+(\text{覆われていない分})+(\text{(i)})$。

(iii) 各 $T$ について、(H)（第 2 種の和）、補題 BVc と命題 B（第 1 種の和）から (T)：
$$\sum_{x<p\le2x}\log p\ G_T^\flat(p+2)=\sum_{u\ \text{奇数}}G_T^\flat(u)\,\mathfrak S(u)+O_A(xL^{-A}).$$
（$G_T$ と $G_T^\flat$ の差は、第 1 種の和でも素数の上の和でも、きれいでない $u$ の分で、$\ll xL^{K+3}\exp(-L^{0.1})$。）

(iv) $T$ について足し、補題 P をもう一度使うと
$$P_k(x)=M_k(x)-\!\!\sum_{\substack{u\ \text{奇数},\ \omega(u)=k\\ \text{覆われていない}}}\!\!\mathfrak S(u)+(\text{素数の側の覆われていない分})+O_N(xL^{-A}).$$

(v) 4 節より、覆われていない分は両側とも $\ll_C\binom N{K-1}2^{-\varepsilon(N-K+1)}\,x(\log_2x)^{k-1}/((k-1)!\log x)$。

(vi) $M_k(x)\gg_Cx(\log_2x)^{k-1}/((k-1)!\log x)$（$\mathfrak S\ge2C_2$ と、docs/40 §5 の数え上げを印なしで使う：$u=s\ell$、$s$ は $k-1$ 個の奇素数の積、$\ell$ は素数）。$k\le C\log_2x$ ではこれは $xL^{-1-C\log C}$ より大きいので、$A=A(C)$ を大きく取れば $O_N(xL^{-A})$ は無視できます。

したがって、各 $N$ について
$$\limsup_{x\to\infty}\ \sup_{\varepsilon\log_2x\le k\le C\log_2x}\Bigl|\frac{P_k(x)}{M_k(x)}-1\Bigr|\ \ll_{C,K}\ \binom N{K-1}2^{-\varepsilon(N-K+1)}.$$
$N\to\infty$ として (C)。∎

指数は各 $N$ について固定してから $x\to\infty$ とするので、(H) の指数についての一様性は使いません。

## 6. 閉じた形 [記憶＋導出]

$$\sum_{u\ \text{奇数}}z^{\omega(u)}\mathfrak S(u)u^{-s}=2C_2\prod_{p>2}\Bigl(1+z\,\frac{p-1}{p-2}\cdot\frac{p^{-s}}{1-p^{-s}}\Bigr)=\zeta(s)^{z}\,B(s;z),\qquad B(1;z)=2C_2\,2^{-z}\prod_{p>2}\Bigl(1+\frac z{p-2}\Bigr)\Bigl(1-\frac1p\Bigr)^{z}.$$
Selberg–Delange の方法（Tenenbaum の教科書 II.6 の定理の型）[記憶] から、$1\le k\le C\log_2x$ で一様に
$$\sum_{u\le x,\ u\ \text{奇数},\ \omega(u)=k}\mathfrak S(u)=\frac{x}{\log x}\cdot\frac{(\log_2x)^{k-1}}{(k-1)!}\Bigl\{\lambda_2\Bigl(\frac{k-1}{\log_2x}\Bigr)+O\Bigl(\frac{k}{(\log_2x)^2}\Bigr)\Bigr\},\qquad\lambda_2(z)=\frac{B(1;z)}{\Gamma(1+z)}.$$
(C) を 2 進の区間で足し、$\log p$ を部分和で外すと系が出ます。

確認 [導出＋検算]：$\lambda_2(0)=2C_2=1.320324$。$\lambda_2(1)=C_2\prod_{p>2}\frac{(p-1)^2}{p(p-2)}=1$（全ての $k$ について足すと $\pi(x)$ になることと合う）。数値でも $\lambda_2(1)=1.000000$、$\lambda_2(2)=0.25$。

## 7. 定理 D の証明 [導出]

$A>1$ を 1 つ固定し、$K$ を (H) がこの $A$ に対して要求する個数、$N\ge K$ とする。$|g|\le1$ に対して
$$\gamma_T(h)=g\bigl(\omega(h)+K,\ \Omega(h)+K\bigr)\prod_{i\in T}\frac1{\omega_i(h)+1}\binom{|\mathrm{hits}(h)\cup T|}{K}^{-1}$$
と置く。補題 P と同じ計算で、きれいな $u$ について $\sum_TG_T(u)=g(\omega(u),\Omega(u))\cdot1_{u\ \text{は覆われている}}$（$a$ は平方因子を持たず $h$ と互いに素なので $\Omega(u)=\Omega(h)+K$）。

$G_T^\flat$ は $\omega(u)$、$\Omega(u)$、$(\omega_i(u))$ の有界な関数と「きれい」の指示関数の積です。$u$ をちょうど 1 回割る大きい素数を外すと $\omega$ と $\Omega$ が 1 ずつ減るので、補題 BVc が 3 節と同じ形で使えます。したがって各 $T$ について (T) が成り立ち、誤差 $O_N(xL^{-A})$ は $g$ について一様です（(H) からの評価は $|\gamma|\le1$ だけ、補題 BVc は $|\Psi|\le1$ だけを使う）。

覆われていない数。Ford の系 3 を $k$ について足すと（$\sum_{k\ge1}\frac{(E+c)^{k-1}}{(k-1)!}=e^{E+c}$）
$$\#\{p\le2x:\ p+2\ \text{は}\ T'\ \text{の帯の素因数を持たない}\}\ll\pi(x)\,\frac{e^{E_{T'}(x)}}{\log x}\ll\pi(x)\,2^{-(N-K+1)}.$$
模型の側も、4 節と同じ展開と系 2 で同じ形です。$T'$ について足すと、両側とも $\ll\binom N{K-1}2^{-(N-K+1)}x$。

以上から
$$\limsup_{x\to\infty}\ \frac1x\sup_{|g|\le1}\Bigl|\sum_{x<p\le2x}\log p\ g(\cdots)-\sum_ug(\cdots)\mathfrak S(u)\Bigr|\ \ll_K\ \binom N{K-1}2^{-(N-K+1)}.$$
$N\to\infty$ として (D)。∎

注意。

- ここでは $k$ を固定しないので、Ford の局所的な上界でなくても、上界の篩（$p+2$ が与えられた素数で割れないような素数の個数の上界）で足ります。
- 同じ証明は、次の 2 つを満たす有界な関数 $\Phi$ に通ります：$a\in\mathcal A_T$、$(a,h)=1$ のとき $\Phi(ah)$ が $h$ と $T$ だけで決まること、$\Phi\cdot1_{\text{きれい}}$ が BV 型の評価を満たすこと。$g(\omega,\Omega)$ はその例です。

## 8. 位置づけと未確認の点

- **依存**：(H) に全面的に依存します。docs/42 のとおり、命題 4.2 の証明は中心の評価といくつかの部品を確かめただけで、全体は未検証です。
- **記憶による入力**：補題 BVc の双線形の評価（大きな篩）、Selberg–Delange の定理の形。どちらも標準的ですが、主張を文献で 1 行ずつ確認してはいません。
- **新しい部分（2026-12-06 に訂正）**：補題 P（分割）は Lichtman（arXiv:2611.28392）の分割の変形で、新しくありません。「$p+2$ の側の関数が任意でよい」第 2 種の評価も、OpenAI の原稿の定理 3.1 と Hu–Lü–Wang–Wu の補題 4.1 に明示されています。残るのは、定理 C・D の主張そのもの（と $\lambda_2$）、および 4 節の使い方（覆われていない数を Ford の上界で抑え、$x\to\infty$ の後で $N\to\infty$ とする）です。2026-12-06 の検索の記録は docs/46。検索した範囲（docs/39 §9）では、ずらした素数の $\omega$ についての局所的な漸近式は見つかっていません。Ford 2021 は下界を「どの $k$ についても未知」としています。
- **定数**：$K>4800$（docs/42 §4）で、$N$ はさらに大きく取る必要があり、(C) の $o(1)$ が小さくなる $x$ は実用的な大きさではありません。漸近的な主張です。
- **範囲**：$k<\varepsilon\log_2x$（固定した $k$ を含む）では、覆われていない数が主になり、この方法は漸近式を与えません。docs/40 の系 1（下界）がそこでの結果です。
- **近い既存の結果**：整数の組 $(n,n+1)$ については、$(\omega(n),\omega(n+1))$ などの同時の局所極限定理が無条件で出ています（対数密度 1 の $x$ に沿って。[Andreevski 2026](https://doi.org/10.48550/arXiv.2610.28328)、取得ツールの要約で確認）。素数の引数は扱っていません。2026-12-05 に arXiv で 8 通りの検索（shifted primes と number of prime factors、local limit、exactly k、Erdős–Kac など）をし直しましたが、ずらした素数についての局所的な漸近式は見つかりませんでした。
- **追記（2026-12-05）：見落としていた近い結果**。整数 $k\ge2$ について $\sum_{x<n\le2x}\Lambda(n)\tau_k(n+h)\sim C_{k,h}x(\log x)^{k-1}$ が無条件の定理として発表されています（[Hu, Lü, Wang & Wu 2026](https://doi.org/10.48550/arXiv.2611.12756)、査読前、取得ツールの要約で確認）。$\omega(p+h)=k$ の個数の漸近式や等分布は扱っていませんが、同じ系統の応用で、こちらの模型の定数は彼らの $C_{k,2}$ と一致します（docs/45 の 5 節）。
- **docs/41 との関係**：定理 B は系 2 として出直しました。docs/41 の証明（Granville–Shao、補題 S、補題 H、LWW の命題 2.3 を使う）は、重み $W$ つきの等式 (T′) を与える点だけが残る違いです。

## 9. 検算

`python3 checks/exact_k_shifted_primes.py`（約 5 秒）[検算]。(C) と (D) の両辺の比較で、(H) の証拠ではありません。$x=10^7$。「主項」は 6 節の閉じた形を $1.5x$ で評価したものです。

| $k$ | (C) の左辺 $P_k$ | 右辺 $M_k$ | $P_k/M_k$ | 閉じた形の主項 | $M_k/$主項 |
|---:|---:|---:|---:|---:|---:|
| 1 | 799568.0 | 800387.2 | 0.9990 | 799055.1 | 1.0017 |
| 2 | 2823463.9 | 2832438.3 | 0.9968 | 2458614.0 | 1.1520 |
| 3 | 3706733.7 | 3693336.5 | 1.0036 | 3001975.2 | 1.2303 |
| 4 | 2124414.6 | 2127868.3 | 0.9984 | 2075913.7 | 1.0250 |
| 5 | 509471.5 | 508169.1 | 1.0026 | 950305.3 | 0.5347 |
| 6 | 36645.6 | 37463.0 | 0.9782 | 314719.8 | 0.1190 |

(C) の両辺はよく合います。閉じた形は、この高さ（$\log_2x\approx2.8$）ではまだ粗く、$k\ge5$ では範囲の外です（誤差項が $k/(\log_2x)^2$ の大きさ）。

全変動距離（定理 D）[検算]。素数の側と模型の側の分布の全変動距離と、素数の個数から見込まれる標本のゆらぎだけの大きさ：

| $x$ | 素数の個数 | $(\omega,\Omega)$ の同時分布 | ゆらぎの見込み | $\omega$ の分布 | ゆらぎの見込み |
|---:|---:|---:|---:|---:|---:|
| $10^6$ | 70435 | 0.00593 | 0.00512 | 0.00227 | 0.00274 |
| $10^7$ | 606028 | 0.00202 | 0.00183 | 0.00144 | 0.00097 |

この高さでは、差は標本のゆらぎと区別できません。

## 10. 次

（追記 2026-12-05：下の 2 は docs/45 で済みました。）

1. (H) の検証を続ける（docs/42 §7）。
2. $\Omega(p+2)=k$ についての局所的な漸近式（覆われていない数についての、$\Omega$ を固定した上界が要る。Ford の上界は $\omega$ についてのもの）。
3. 定理 D の型の主張を、印より大きい素因数だけで決まる量に広げる（7 節の注意）。
