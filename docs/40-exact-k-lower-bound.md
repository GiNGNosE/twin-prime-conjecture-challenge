# 40. $\omega(p+2)=k$ となる素数の個数の下界：Lü–Wang–Wu の 2 つの命題からの帰結（2026-12-05）

出どころの印：[文献] 論文の本文で確認、[導出] こちらで書いた証明、[検算] 数値で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号：$L=\log x$、$\log_2x=\log\log x$、$p,q,\ell$ は素数、$\omega(n)$ は相異なる素因数の個数、$C_2=\prod_{p>2}(1-(p-1)^{-2})=0.6601\ldots$、

$$\mathfrak S(u)=2C_2\prod_{q\mid u,\ q>2}\frac{q-1}{q-2}\quad(u\ \text{は奇数}).$$

LWW は Lü–Wang–Wu, arXiv:2610.20242v2（本文を PDF から取り出して読みました。原稿はリポジトリに写していません）。検算は `checks/exact_k_shifted_primes.py`。

docs/39 の候補 2（$\omega(p+2)$ の値の分布）の最初の結果です。

**結論**

1. **条件つきの定理が 1 つ出ました**（1 節）。LWW の命題 4.2 と命題 5.3 が正しければ、$\omega(p+2)=k$ となる素数 $p\le x$ の個数は、$\varepsilon\log_2x\le k\le C\log_2x$ の範囲で
$$\asymp\ \pi(x)\,\frac{(\log_2x)^{k-1}}{(k-1)!\,\log x}$$
です。上界は Ford（2021）の無条件の定理、下界が今回の分です。Ford の論文は、この下界は「どの $k$ についても知られていない」と書いています [文献]。
2. 固定した $k$ についても、ある定数 $K_0$ があって、$k\ge K_0+1$ なら $p+2$ がちょうど $k$ 個の相異なる素数の積になる素数 $p$ が無限個あります（個数 $\gg x(\log_2x)^{k-K_0-1}/\log^2x$）。$K_0$ は LWW の命題 4.2 が要求する印の帯の個数で、値は分かりません。$k=1$（双子素数）や $k=2$ には届きません。
3. 新しく書いたのは、第 1 種の和の主項の計算（3 節）と数え上げ（5 節）です。偶奇の壁を越える部分は LWW の第 2 種の和の評価をそのまま使っています。**この定理は LWW の 45 ページの証明が正しいことに全面的に依存し、その証明は検証していません。**
4. 新しさの見積もり：専門家には決まった手順の系です。docs/16 §2 で「成果として数えない」とした原理と同じものを、Ford の未解決の記述に当てはめた形です。検索した範囲では、この形で述べた文献は見つかっていません（7 節）。
5. docs/39 の第 1 候補（素数＋偶奇を指定した数）は、近くありませんでした（6 節）。LWW の第 2 種の和の評価は、行列式が小さいベクトルの対の幾何に作りつけられており、ずれが $x$ 程度になるとその部分（45 ページ）の作り直しになります。docs/39 の順位を訂正します。

## 1. 主張

**設定**（LWW §2 のとおり）。$Z=\exp(L^{0.24})$。$K\ge1$ と $\tfrac1{10}<a_1<\dots<a_K<\tfrac15$ を固定し、
$$\mathcal P_i=\{p:\ \exp(L^{a_i})<p\le\exp(2L^{a_i})\},\qquad V_i=\sum_{p\in\mathcal P_i}\frac1p=\log2+o(1),\qquad \mathcal A=\{p_1\cdots p_K:\ p_i\in\mathcal P_i\}.$$
$\mathcal P_i$ の素数を「印」と呼びます。

**仮定 (H)**。LWW の命題 4.2 と命題 5.3。内容は 2 節に書きます。

**定理 A**（(H) の下で）[導出]。$C\ge1$ を固定する。$K$ を、(H) が $A=A(C)$ に対して要求する個数とする。このとき定数 $c=c(C,K)>0$ があって、十分大きい $x$ と $0\le j\le C\log_2x$ を満たす全ての整数 $j$ について

$$\#\bigl\{x<p\le2x:\ p+2\ \text{は平方因子を持たず}\ \omega(p+2)=K+1+j\bigr\}\ \ge\ c\,\frac{x}{\log^2x}\cdot\frac{(\log_2x)^{j}}{j!}.$$

数えているのは $p+2=a\,s\,\ell$ の形の素数です。$a\in\mathcal A$（各帯から印を 1 個ずつ）、$s\le x^{0.1}$ は印を含まない $j$ 個の相異なる奇素数の積、$\ell$ は素数。

**系 1**（固定した $k$）。$K_0$ を $A=3$ に対する $K$ とする。$k\ge K_0+1$ なら
$$\#\{p\le x:\ \mu^2(p+2)=1,\ \omega(p+2)=k\}\ \gg_k\ \frac{x(\log_2x)^{k-K_0-1}}{\log^2x}.$$

**系 2**（中心の範囲）。$0<\varepsilon<C$ を固定する。$\varepsilon\log_2x\le k\le C\log_2x$ で一様に
$$\#\{p\le x:\ \omega(p+2)=k\}\ \asymp_{\varepsilon,C}\ \pi(x)\,\frac{(\log_2x)^{k-1}}{(k-1)!\,\log x}.$$

**系 3**。各 $m\ge2$ と各 $r$ について、$\omega(p+2)\equiv r\pmod m$ となる素数は正の下密度を持つ。

系 2 の上界は [Ford 2021](https://doi.org/10.1007/s10986-021-09523-y) の系 1（$a=2$ の場合）で、無条件です：全ての $k$ で一様に $\#\{p\le x:\omega(p+2)=k\}\ll\pi(x)(\log_2x+O(1))^{k-1}/((k-1)!\log x)$ [文献：原文で確認]。同じ箇所に「対応する下界はどの $k$ についても知られておらず、$k=O(\log\log x)$ の全てで成り立つと予想される。下界の問題は篩の偶奇の問題と結びついている。最良は Timofeev の $\omega(p+2)\in\{k,k+1\}$ の下界」とあります [文献]。

系の導出 [導出]。系 1 は $j=k-K_0-1$。系 2 は $j=k-K-1$ と置き、
$$\frac{(\log_2x)^{k-K-1}}{(k-K-1)!}=\frac{(\log_2x)^{k-1}}{(k-1)!}\prod_{i=1}^{K}\frac{k-i}{\log_2x}\ \ge\ \Bigl(\frac{\varepsilon}{2}\Bigr)^{K}\frac{(\log_2x)^{k-1}}{(k-1)!}\qquad(k\ge\varepsilon\log_2x\ge2K)$$
と、$k\le C\log_2x$ なら $(\log_2x+O(1))^{k-1}\ll_C(\log_2x)^{k-1}$ であることを使います。区間 $(x,2x]$ から $p\le x$ へは、上半分の区間だけで下界が出ます。系 3 は、系 2 を $|k-\log_2x|\le\sqrt{\log_2x}$、$k\equiv r\pmod m$ の $k$ について足します（この範囲で右辺は $\asymp\pi(x)/\sqrt{\log_2x}$、該当する $k$ は $\asymp\sqrt{\log_2x}/m$ 個）。

小さい例（定理の形を見るためのもので、定理の範囲ではありません）[検算]。印を $\{5,7,11\}$ と $\{13,\dots,29\}$ の 2 帯、$a=5\cdot13=65$、$s=1$ とすると、対象は $p+2=65\ell$（$\ell$ は印でない素数）の形の素数 $p$ です。$\ell=31$ なら $65\ell-2=2013=3\cdot11\cdot61$、$\ell=37$ なら $2403=3^3\cdot89$ で、どちらも素数ではありません。$\ell=41$ なら $2663$ は素数で、$2665=5\cdot13\cdot41$ はちょうど 3 個の素数の積です。$\ell=59$ も同様です（$3833$ は素数、$3835=5\cdot13\cdot59$）。

## 2. 仮定 (H) の中身

LWW の §4.1 の記号で、$M,N\ge x^{\delta}$、$X=MN\asymp x$、$\eta$ は滑らかな 2 進分割、$Y$ は 2 のべき、

$$Q_Y(\alpha,\beta)=\prod_{i=1}^K\frac1{V_i^2}\sum_{h\ge1}\Bigl|\sum_{a\in\mathcal A}\eta\Bigl(\frac aY\Bigr)\sum_{\substack{M<m\le2M,\ N<n\le2N\\ mn+2=ah}}\alpha_m\beta_n\Bigr|^2 .$$

- **命題 4.2**（LWW）：$|\alpha_m|,|\beta_n|\le L^{C}$ で、$Z$ 以下の素因数を持つ数の上で 0 なら、任意の $A$ について、主要弧のパラメータ $A_0$ と帯の個数 $K$ を（指数 $a_i$ によらずに）選べて $|Q_Y-Q_Y^{\rm maj}|\ll_A XYL^{-A}$。$Q_Y^{\rm maj}$ は主要弧の模型（LWW (4.14)）。
- **命題 5.3**（LWW）：$\alpha_m=\mu(m)R_Z(m)m^{iv}$（$R_Z$ は「$Z$ 以下の素因数を持たない」の指示関数、$|v|\le x^{C_0}$）なら $|Q_Y^{\rm maj}|\ll_AXYL^{-A}$。

[文献：原文で確認]。どちらも $p+2$ 側の関数を含みません。$\beta$ は任意です。命題 4.2 の証明は LWW の §4.2〜§4.8 と付録 A（約 45 ページ）で、**こちらでは検証していません**。

## 3. 証明

$\gamma:\mathbb N\to\mathbb C$ を、$|\gamma|\le1$ で、印を素因数に持つ数の上で 0 となる関数とし、
$$G(u)=\prod_{i}\frac1{V_i}\sum_{a\in\mathcal A,\ a\mid u}\gamma(u/a),\qquad F(n)=G(n+2)$$
と置きます。$G$ は有界です（$u$ の分解 $u=ah$ は、$h$ が印を持たないので一意）。

### 3.1 Vaughan の恒等式（LWW 命題 2.1）[文献]

$U=V=x^{1/5}$、$c_V(r)=\sum_{\ell\mid r,\ \ell>V}\Lambda(\ell)$ として
$$\sum_{x<n\le2x}\Lambda(n)F(n)=T_1(F)-T_2(F)+T_3(F)+O(Z),$$
$$T_1=\sum_{d\le U}\mu(d)R_Z(d)\sum_{x<dk\le2x}R_Z(k)\log k\,F(dk),\quad T_2=\sum_{d\le U,\ \ell\le V}\mu(d)\Lambda(\ell)R_Z(d\ell)\sum_{x<d\ell k\le2x}R_Z(k)F(d\ell k),$$
$$T_3=\sum_{d>U,\ r>V,\ x<dr\le2x}\mu(d)R_Z(d)\,c_V(r)R_Z(r)\,F(dr).$$

### 3.2 第 2 種の和：$T_3(F)\ll xL^{-A}$（(H) から）

LWW の (4.1)〜(4.8) をそのままたどります [文献＋導出]。変数を滑らかに分け、$\alpha_m=\mu(m)R_Z(m)m^{iv}$、$\beta_n=c_V(n)R_Z(n)n^{iv}$ として
$$T(M,N)=\sum_{m,n}\alpha_m\beta_nG(mn+2)=\prod_i\frac1{V_i}\sum_{a\in\mathcal A}\ \sum_{mn+2=ah}\alpha_m\beta_n\gamma(h).$$
$a$ を 2 進に分け、$h$ についてコーシーの不等式をかけると $|T_Y|^2\ll(X/Y)\,Q_Y$。ここで使うのは $|\gamma(h)|\le1$ だけです。LWW では $\gamma(h)=(-1)^K\mu(h)\rho^{\omega(h)}$ で、同じ不等式の後は $\gamma$ が現れません。(H) から $Q_Y\ll XYL^{-A'}$、LWW (5.32) と同じ計算で $T_3(F)\ll_AxL^{-A}$。

これが偶奇の壁を越える部分で、$\gamma$ は任意です。

### 3.3 第 1 種の和：主項の計算 [導出]

**仮定 BV($G$)**：任意の $A$ について
$$\sum_{m\le x^{0.41}}\ \max_{(c,m)=1}\ \max_{x<y_1<y_2\le3x}\Bigl|\sum_{\substack{y_1<u\le y_2\\ u\equiv c\ (m)}}G(u)-\frac1{\varphi(m)}\sum_{\substack{y_1<u\le y_2\\ (u,m)=1}}G(u)\Bigr|\ll_A xL^{-A}.$$

**命題 B**。$G$ が有界で BV($G$) を満たせば
$$T_1(F)-T_2(F)=\sum_{\substack{x+2<u\le2x+2\\ u\ \text{奇数}}}G(u)\,\mathfrak S(u)+O_A(xL^{-A}).$$

証明。$R_0=\lceil10\log L\rceil$、$P_Z=\prod_{2<p\le Z}p$。

（訂正 2026-12-05：$R_0=\lceil10\log L\rceil$ では打ち切りの誤差は $L^{-27}$ 程度までしか小さくなりません（$(e\cdot0.24\log L/R_0)^{R_0}$）。任意の $A$ に対して $O(xL^{-A})$ とするには $R_0=\lceil B_0\log L\rceil$、$B_0=B_0(A)$ を大きく取ります。$r\le Z^{R_0}=x^{o(1)}$ は変わらないので、他の部分はそのままです。英語の原稿（paper/）ではこの形にしてあります。）

(i) $k$ の篩を打ち切る。$k$ が奇数のとき $\prod_{2<p\le Z}(1-1_{p\mid k})=\sum_{r\mid(k,P_Z)}\mu(r)$ で、$\omega(r)\le R_0$ で打ち切った誤差は $\#\{r\mid(k,P_Z):\omega(r)=R_0+1\}$ 以下（LWW (3.3) と同じ）。$T_2$ への寄与は
$$\ll L\sum_{q\le x^{2/5},\ R_Z(q)=1}\ \sum_{\omega(r)=R_0+1}\Bigl(\frac{x}{qr}+1\Bigr)\ll xL^{2}\frac{(\sum_{p\le Z}1/p)^{R_0+1}}{(R_0+1)!}+x^{2/5+o(1)}\ll xL^{-A}.$$

(ii) 等差数列に直す。$q$ は $Z$ 以下の素因数を持たず、$r\mid P_Z$。$k=rj$（$j$ は奇数）、$u=qrj+2$ と書くと、条件は $u\equiv qr+2\pmod{2qr}$ で、$(qr+2,2qr)=1$。法 $m=2qr\le x^{2/5+o(1)}$ から $(q,r)$ は一意に決まります。BV($G$) により
$$T_2=\sum_{\substack{x+2<u\le2x+2\\ u\ \text{奇数}}}G(u)\,A_2(u)\,v(u)+O(xL^{-A}),\qquad T_1=\sum_uG(u)\,A_1(u)\,v(u)+O(xL^{-A}),$$
$$v(u)=\sum_{\substack{r\mid P_Z,\ \omega(r)\le R_0\\ (r,u)=1}}\frac{\mu(r)}{\varphi(r)},\quad A_1(u)=\sum_{\substack{d\le U\\ R_Z(d)=1,\ (d,u)=1}}\frac{\mu(d)}{\varphi(d)}\log\frac{u-2}{d},\quad A_2(u)=\sum_{\substack{d\le U,\ \ell\le V\\ R_Z(d\ell)=1,\ (d\ell,u)=1}}\frac{\mu(d)\Lambda(\ell)}{\varphi(d\ell)}.$$
（$\varphi(2qr)=\varphi(q)\varphi(r)$。$T_1$ の重み $\log k=\log(u-2)-\log q$ は部分和で処理。）

(iii) $v(u)=v_\infty(u)+O(L^{-A})$、$v_\infty(u)=\prod_{2<p\le Z,\ p\nmid u}\bigl(1-\tfrac1{p-1}\bigr)$。

(iv) **補題 E**。奇数 $u\le3x$ について一様に $A_1(u)-A_2(u)=C(u)+O(\exp(-c\sqrt L))$、
$$C(u)=\prod_{p\le Z\ \text{または}\ p\mid u}\Bigl(1-\frac1p\Bigr)^{-1}\prod_{p>Z,\ p\nmid u}\Bigl(1-\frac1{p-1}\Bigr)\Bigl(1-\frac1p\Bigr)^{-1}.$$

(v) $v_\infty(u)\,C(u)=\mathfrak S(u)$。素数ごとに見ます：$p=2$ は $C$ の $2$。$p>2$、$p\nmid u$ は $(1-\frac1{p-1})(1-\frac1p)^{-1}=1-\frac1{(p-1)^2}$。$p>2$、$p\mid u$ は $(1-\frac1p)^{-1}=\bigl(1-\frac1{(p-1)^2}\bigr)\frac{p-1}{p-2}$。

$C(u)\ll L^{0.24}$ なので、(ii)〜(v) から命題 B が出ます。∎

**補題 E の証明**。$h_u(d)=\mu(d)/\varphi(d)$（$d$ が $Z$ 以下の素因数を持たず $(d,u)=1$ のとき。他は 0）と置くと
$$\sum_dh_u(d)d^{-s}=\prod_{p>Z,\ p\nmid u}\Bigl(1-\frac{p^{-s}}{p-1}\Bigr)=\frac1{\zeta(1+s)}\prod_{p\le Z\ \text{or}\ p\mid u}\bigl(1-p^{-1-s}\bigr)^{-1}\prod_{p>Z,\ p\nmid u}\frac{1-p^{-s}/(p-1)}{1-p^{-1-s}} .$$
したがって $h_u(d)=\sum_{kge=d}\frac{\mu(k)}{k}\cdot\frac{1_{\mathcal G}(g)}{g}\cdot\kappa(e)$。$\mathcal G$ は「素因数が全て $Z$ 以下か $u$ の約数」の数の集合、$\kappa$ は乗法的で $\kappa(p^j)=-1/(p^j(p-1))$（$p>Z$、$p\nmid u$）。$\sum_e|\kappa(e)|e^{1/2}=1+O(Z^{-1/2})$。

$M(y)=\sum_{k\le y}\mu(k)/k\ll\exp(-c\sqrt{\log y})$、$\sum_{k\le y}\mu(k)\log k/k=-1+O(\exp(-c\sqrt{\log y}))$（素数定理）を使います [記憶：古典的]。

$S_0(t)=\sum_{d\le t}h_u(d)=\sum_{g,e}\frac{1_{\mathcal G}(g)}{g}\kappa(e)M(t/(ge))$。$g\le t^{1/2}$、$e\le t^{1/4}$ の部分は $\ll(\sum_{g\in\mathcal G}1/g)\exp(-c\sqrt{\log t})\ll L^{0.24}\exp(-c'\sqrt L)$（$t\ge x^{1/10}$）。$g>t^{1/2}$ の部分：$g=g_1g_2$（$g_1$ は $Z$ 以下の素数の積、$g_2$ は $u$ の $Z$ より大きい素因数の積）。$g_2>1$ の項の重みは $\ll L/Z$。$g_2=1$、$g_1>t^{1/2}$ は Rankin の方法で $\ll L^{O(1)}\exp(-\log t/(2\log Z))=L^{O(1)}\exp(-cL^{0.76})$。$e>t^{1/4}$ は $\ll t^{-1/8}$。よって $S_0(t)\ll\exp(-c\sqrt L)$。

同じ分解で $S_1=\sum_{d\le U}h_u(d)\log d=-\sum_{g\in\mathcal G}\frac1g\sum_e\kappa(e)+O(\exp(-c\sqrt L))=-C(u)+O(\exp(-c\sqrt L))$。

$A_1=\log(u-2)S_0(U)-S_1=C(u)+O(\exp(-c\sqrt L))$。$A_2$ は、$\ell=p^j$ について $p\nmid d$ なら $\varphi(d\ell)=\varphi(d)\varphi(\ell)$、$p\mid d$ なら $\varphi(d\ell)=\varphi(d)\ell$ なので
$$A_2=\sum_{\ell\le V}\Lambda(\ell)\Bigl[\frac{S_0(U)}{\varphi(\ell)}+\Bigl(\frac1\ell-\frac1{\varphi(\ell)}\Bigr)\sum_{d\le U,\ p\mid d}h_u(d)\Bigr]\ll L\,|S_0(U)|+\frac{L^2}{Z}\ll\exp(-c\sqrt L).\ ∎$$

### 3.4 まとめ

$G$ が有界で BV($G$) を満たし、$G=\prod V_i^{-1}(1_{\mathcal A}*\gamma)$ の形なら、(H) の下で

$$\sum_{x<p\le2x}\log p\ G(p+2)=\sum_{\substack{x+2<u\le2x+2\\ u\ \text{奇数}}}G(u)\,\mathfrak S(u)+O_A(xL^{-A}).\tag{T}$$

（素数のべきの寄与は $O(x^{1/2}L)$。）docs/16 §2 の (C1)、(C2) はこの式の特別な場合です。

## 4. 定理 A の証明 [導出]

$\mathcal S$ を、印を含まない奇素数の相異なる積で $x^{0.1}$ 以下のものの任意の集合とし、$\gamma(h)=1$（$h=s\ell$、$s\in\mathcal S$、$\ell$ は素数で $\ell>x^{0.5}$）、他は 0 とします。$G(u)=\prod V_i^{-1}$（$u=as\ell$ のとき）で、この表示は一意です（$\ell$ は最大の素因数、$a$ は印の部分）。

**BV($G$)**。$t=as\le x^{0.1+o(1)}$ とすると、$(t,m)=1$ のとき条件は $\ell\equiv c\,\bar t\pmod m$、$t\ell\in(y_1,y_2]$。素数についての Bombieri–Vinogradov の定理を長さ $3x/t\ge x^{0.89}$、法 $m\le x^{0.41}\le(x^{0.89})^{1/2}L^{-B}$ で使い、$t$ について足すと誤差は $\ll xL^{-A}\prod V_i^{-1}\sum_a\frac1a\sum_s\frac1s\ll xL^{-A+1}$。$(t,m)>1$ のときは両辺とも 0 です。

**主項**。(T) から
$$\sum_{\substack{x<p\le2x\\ p+2=as\ell}}\log p=\sum_{\substack{x+2<as\ell\le2x+2}}\mathfrak S(as\ell)+O\bigl(xL^{-A}\bigr)\ \ge\ (2C_2-o(1))\,\frac{x}{L}\ \prod_iV_i\ \sum_{s\in\mathcal S}\frac1s-O(xL^{-A}).$$
（$\mathfrak S\ge2C_2$、各 $t$ について素数定理、$\sum_{a\in\mathcal A}1/a=\prod V_i$。）$\log p\le\log 2x$ で割ると
$$\#\{x<p\le2x:\ p+2=as\ell\}\ \ge\ (2C_2-o(1))(\log2)^K\Bigl(\sum_{s\in\mathcal S}\frac1s\Bigr)\frac{x}{L^2}-O(xL^{-A-1}).\tag{4.1}$$

**数え上げ**（5 節）：$\mathcal S=\mathcal S_j$（$j$ 個の素数の積）について $\sum_{s\in\mathcal S_j}1/s\ge c(C,K)(\log_2x)^j/j!$（$0\le j\le C\log_2x$）。$C>e$ のとき、右辺は $j=C\log_2x$ で $L^{-C(\log C-1)}$ 程度まで小さくなるので、$A=A(C)$ をそれより大きく取ります。これで定理 A。∎

## 5. $\sum_{s\in\mathcal S_j}1/s$ の下界 [導出]

$c_0=1/(100C)$、$y=x^{c_0}$、$\mathcal P$ を $y$ 以下の奇素数から印を除いた集合、$E=\sum_{p\in\mathcal P}1/p=\log_2x-O_{C,K}(1)$、$E_2=\sum_{p\in\mathcal P}1/p^2<0.21$。$e_i$ を $\mathcal P$ の $i$ 個の相異なる素数の積の逆数の和とします。

$i\,e_i=\sum_{p\in\mathcal P}\frac1p\,e_{i-1}(\mathcal P\setminus\{p\})\ge E\,e_{i-1}-E_2\,e_{i-2}$。$\rho_i=e_i/e_{i-1}$ とすると $\rho_i\ge\frac1i\bigl(E-E_2/\rho_{i-1}\bigr)$。帰納法で、$i-1\le E^2/(4E_2)$ の範囲で $\rho_i\ge\frac Ei\bigl(1-\frac{2E_2(i-1)}{E^2}\bigr)\ge\frac E{2i}$。よって $j\le C\log_2x$ で
$$e_j\ \ge\ \frac{E^j}{j!}\exp\Bigl(-\frac{2E_2j^2}{E^2}\Bigr)\ \ge\ e^{-2C^2}\frac{E^j}{j!}.$$

大きさの制限 $s\le x^{0.1}$：$\sum_s\frac{\log s}{s}\le\bigl(\sum_{p\le y}\frac{\log p}p\bigr)e_{j-1}\le(c_0L+O(1))\cdot\frac{2j}{E}e_j$ なので、$\log s>0.1L$ の $s$ の重みは $\frac{10}{L}\sum_s\frac{\log s}{s}\le\frac{20c_0\,j}{E}(1+o(1))\,e_j\le0.4\,(1+o(1))\,e_j$ 以下（$j/E\le2C$）。したがって
$$\sum_{s\in\mathcal S_j}\frac1s\ \ge\ \frac12e_j\ \ge\ c(C,K)\,\frac{(\log_2x)^j}{j!}.\ ∎$$

## 6. docs/39 の訂正：第 1 候補は近くない

docs/39 は、ずれを $N$ にした $\sum_{p<N}\mu(N-p)$ を第 1 候補にしていました。本文を読んだ結果、近くありません [文献＋見立て]。

- LWW の第 2 種の和は、$mn+2=ah$、$rs+2=bh$ から出る方程式 $bmn-ars=2(a-b)$ の解の個数を扱います。右辺は $x^{o(1)}$ で、ベクトル $(Dbm,\,s)$ と $(Dar,\,n)$ の行列式が非常に小さい（ほぼ平行）という幾何が、§4.2 の状態空間・核・「良い状態」の条件と付録 A の数え上げに作りつけられています。
- ずれを $-N$ にすると方程式は $bmn-ars=N(b-a)$ で、右辺は $x$ 程度、行列式は成分の積と同じ大きさになります。$|t|\ll Y$ への局所化が使えず、§4 の 45 ページを別の幾何で作り直す必要があります。
- LWW の注意 3 が挙げる準リーマン予想は、主要弧の側（§5 の、印の素数の Dirichlet 多項式が大きくなる $t$ の集合の処理）を簡単にするためのものと読めます [見立て]。第 2 種の和の作り直しについては何も書かれていません。

したがって docs/39 §6 の順位は、候補 2（$\omega(p+2)$ の分布）が先、候補 1 は「遠い」に変わります。

## 7. 位置づけと未確認の点

- **依存**：定理 A は (H) に依存します。LWW は査読前で、謝辞に ChatGPT による確認とあります。こちらは命題 4.2 の証明を追っていません。
- **新しい部分**：命題 B（第 1 種の和の主項）、(T) の形の定式化、5 節の数え上げ、系 2 の形。LWW は $\mu$ の場合しか扱わないので主項が出ません（Bombieri–Vinogradov 型の定理で全て $O(xL^{-A})$ になる）。
- **既にあるもの**：$p+2$ 側の関数が任意でよいこと（docs/16 §2、docs/32）。OpenAI の「偶数個の素因数を持つ素数の前者」の原稿は、$p-1$ について印つきの数から素数を取り出す節を持っており、固定した個数の素因数の場合は実質的に含まれている可能性があります [見立て：手元の原稿の節の見出しによる。本文の主張は未確認]。
- **検索**：docs/39 §9 の範囲では、系 2 の形（中心の $k$ での下界）を述べた文献は見つかっていません。
- **$K_0$ の値**（2026-12-05 追記、docs/42 §4）：LWW の定数の選び方（$K>200(A+3)$ など）を逆にたどると $K_0>4800$ です。系 1 は $k$ が数千を超える場合の主張で、系 2 の定数は $(\log2)^K(\varepsilon/2)^K$ を含み、実用的な大きさの $x$ では意味を持ちません。漸近的な主張としては変わりません。

## 8. 検算

`python3 checks/exact_k_shifted_primes.py`（約 5 秒）[検算]。主項の関数 $\mathfrak S$ と数え方の確認で、(H) の証拠ではありません。印の帯が存在しない高さでの計算です。

$x=10^7$、$P_k=\sum_{x<p\le2x,\ \omega(p+2)=k}\log p$、$M_k=\sum_{u\ \text{奇数},\ \omega(u)=k}\mathfrak S(u)$：

| $k$ | $P_k$ | $M_k$ | $P_k/M_k$ |
|---:|---:|---:|---:|
| 1 | 799568.0 | 800387.2 | 0.9990 |
| 2 | 2823463.9 | 2832438.3 | 0.9968 |
| 3 | 3706733.7 | 3693336.5 | 1.0036 |
| 4 | 2124414.6 | 2127868.3 | 0.9984 |
| 5 | 509471.5 | 508169.1 | 1.0026 |
| 6 | 36645.6 | 37463.0 | 0.9782 |
| 7 | 364.2 | 338.8 | 1.0751 |

$z^{\omega}$ の重みつきの和（$x$ で割った値）：$z=-1$ で素数側 $-0.00316$、模型 $-0.00045$。$z=e(1/3)$ で $0.06147-0.03538i$ と $0.05962-0.03568i$。$z=i$ で $-0.07357-0.23981i$ と $-0.07420-0.23851i$。$z=\tfrac12$ で $0.17183$ と $0.17194$。

印つきの形の小型版（$x=10^8$、$a=p_1p_2$、$p_1\in\{5,7,11\}$、$p_2\in\{13,\dots,29\}$、$s\le300$、$\omega(s)=j$）：

| $j$ | 素数の個数 | $\sum\log p$ | 模型 $\sum\mathfrak S(as\ell)$ | 比 |
|---:|---:|---:|---:|---:|
| 0 | 76524 | 1438831.0 | 1437754.0 | 1.0007 |
| 1 | 109722 | 2062955.2 | 2065862.2 | 0.9986 |
| 2 | 21972 | 413078.4 | 410584.2 | 1.0061 |

補題 E と (v) の数値確認（別に計算。スクリプトには入れていません）：$v_\infty C=\mathfrak S$ は 4 桁まで一致。$A_1-A_2$ と $C(u)$ の相対差は、$Z=5$、$U=V=3\cdot10^6$ で $-0.00003$ と $-0.0009$、$Z=2$、$U=V=10^6$ で $-0.0011$ と $-0.0017$。$Z=30$、$U=V=10^6$ では $-0.7\%$ から $-2\%$（$\log U/\log Z$ が小さく、収束が遅い）。

## 9. 次

（追記 2026-12-05：下の 1 は docs/41 で済みました。2 の漸近式は、一様性を使わない方法で docs/43 に出ました。中心の範囲では、定理 A の下界は docs/43 の漸近式に置き換わります。）

1. **法 $m$ での均等分布**（$\sum_pz^{\Omega(p+2)}=o(\pi(x))$）。(T) の形に $W$ の重みと $z^{\Omega}$ を入れる。要るのは $z^{\Omega}$ についての Bombieri–Vinogradov 型の定理（[Granville & Shao 2018](https://doi.org/10.1017/fms.2018.14) (not read in full) の判定条件）と、主項が $o(x)$ であること（Halász の定理）。
2. **漸近式（局所極限定理）**。重み $W$ を外すには、互いに素な帯の組を $\gg\sqrt{\log_2x}$ 個使う必要があり、(H) が指数 $a_i$ について一様に成り立つことが要ります。LWW の命題は「固定した指数」についての主張で、一様性は書かれていません。
3. **(H) の検証**。定理 A の価値は LWW の命題 4.2 にかかっています。
