# 48. 余因子の小さい「ほぼ双子素数」の個数の漸近式：条件つきの定理（2026-12-06）

出どころの印：[原典] 論文の本文をこちらで読んだ、[文献] 要旨または取得ツールの要約で確認、[導出] こちらで書いた証明、[検算] 計算で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号：$L=\log x$、$C_2=0.6601\ldots$、$\mathfrak S(u)=2C_2\prod_{q\mid u,\,q>2}\frac{q-1}{q-2}$、$P^+(n)$ は $n$ の最大の素因数。(H) は Lü–Wang–Wu（LWW、arXiv:2610.20242v2）の命題 4.2 と命題 5.3 を合わせた仮定（`paper/` の Hypothesis H）。帯、印の素数、「きれい」「覆われている」、$\mathcal A_T$、補題 P、転送の命題は docs/43 と `paper/`（補題 3.1、命題 2.1）と同じです。

**結論**

1. docs/47 の第 1 候補（定理 E）を**証明しました**（(H) の下で）[導出]。$p+2=mq$（$q$ は素数）と書いたときの余因子 $m$ が $\exp((\log x)^{\theta})$ 以下（$\theta>0.1$ は任意）である素数 $p$ の個数が、Hardy–Littlewood の予測を $m$ について足したものに漸近的に等しい、という主張です。
2. そのために 2 つの一般的な部品を書きました：任意の有界な $\gamma$ についての Bombieri–Vinogradov 型の評価（補題 BV′、2 節）と、「印の素数が見えない関数」についての転送（命題 G、3 節）。命題 G は docs/43 の定理 D の覆われた部分を含みます。
3. **新しい道具はありません。** 使ったのは (H)、Lichtman 型の分割（補題 P）、古典的な大きな篩、Ford の論文が引く Halberstam–Richert の上界の篩、初等的な Euler 積です。主張としては、最大素因数の分布の「端」（$P^+(p+2)\ge x^{1-o(1)}$）にあたり、OpenAI の原稿と Lichtman の定理がパラメータを固定している範囲の外です（9 節）。
4. **双子素数予想には届きません。** 余因子 $m$ が印の素数を $K$ 個以上含むことが必要で、$m=1$ は扱えません。また「$m$ についての和」の主張で、個々の $m$ については何も言いません。

## 1. 主張

素数 $p$ について $p+2=mq$、$q=P^+(p+2)$ と書き、$m$ を余因子と呼びます（$p=19$ なら $21=3\times7$ で $m=3$。双子素数は $m=1$）。

**定理 E**（(H) の下で）[導出]。$\tfrac1{10}<\theta<1$ を固定する。$x\to\infty$ のとき、$\exp(L^{\theta})\le D\le x^{1/3}$ について一様に
$$\sum_{x<p\le2x}\log p\cdot 1_{P^+(p+2)\ge x/D}=(1+o(1))\,x\log\frac{L}{L-\log D},\tag{E1}$$
$$\#\{x<p\le2x:\ p+2=mq,\ q\ \text{は素数},\ m\le D\}=(1+o(1))\,\frac{x}{L}\log\frac{L}{L-\log D}.\tag{E2}$$

- $D=\exp(L^{\theta})$ のとき、(E2) の右辺は $\sim x(\log x)^{\theta-2}$。素数全体に対する割合は $(\log x)^{\theta-1}$。
- $D=x^{\delta}$（$0<\delta\le\tfrac13$ は固定）のとき、(E2) の右辺は $\sim\log\frac1{1-\delta}\cdot\frac xL$。これは整数についての「最大素因数が $n^{1-\delta}$ 以上である割合は $\log\frac1{1-\delta}$」と同じ形です。
- (E2) の右辺は、各 $m$ についての Hardy–Littlewood の予測 $\mathfrak S(m)\frac{x}{mL\log(x/m)}$ を奇数 $m\le D$ について足したものの主要部です（4 節）。

## 2. 任意の $\gamma$ についての Bombieri–Vinogradov 型の評価

関数 $G$ が **BV を満たす**とは、任意の $A>0$ について
$$\sum_{m\le x^{0.41}}\max_{(c,m)=1}\max_{x<y_1<y_2\le3x}\Bigl|\sum_{\substack{y_1<u\le y_2\\ u\equiv c\ (m)}}G(u)-\frac1{\varphi(m)}\sum_{\substack{y_1<u\le y_2\\ (u,m)=1}}G(u)\Bigr|\ll_AxL^{-A}$$
が成り立つことでした（`paper/` の式 (2.1)）。

**補題 BV′** [導出]。$K\ge1$、長さ $K$ の配置 $\mathbf a$、$\mathcal A=\mathcal A(\mathbf a)$ とする。$|\gamma|\le1$ である任意の $\gamma:\mathbb N\to\mathbb C$ について、$G(u)=\sum_{a\in\mathcal A,\ a\mid u}\gamma(u/a)$ は BV を満たす。定数は $\gamma$ によらない（$A$、$K$、$\mathbf a$ だけによる）。

`paper/` の補題 4.1 は「大きい素数 $\ell$ を 1 個外した残りの関数」についてのもので、Siegel–Walfisz 型の条件を満たす側が素数 $\ell$ でした。ここでは印の素数の積 $a\in\mathcal A$ がその役をします。

*証明。* $w_1=\exp(\sum_iL^{a_i})$、$w_2=\exp(2\sum_iL^{a_i})$ とすると $\mathcal A\subset(w_1,w_2]$、$w_1\ge\exp(L^{0.1})$、$w_2=x^{o(1)}$。$A>0$ を固定し、$Q=x^{0.41}$、$D_1=A+K+4$、$R=L^{A+4}$、$\vartheta=1+L^{-D_1}$ とおく。$u\in(x,3x]$、$a\mid u$、$a\in\mathcal A$ なら $h=u/a>H_1:=x/w_2$。

*箱。* $h$ と $a$ の範囲を $I_i=(\vartheta^iH_1,\vartheta^{i+1}H_1]$、$J_j=(\vartheta^jw_1,\vartheta^{j+1}w_1]$ で覆う。関係する $(i,j)$ は $O(L^{2D_1+1})$ 個。箱 $I_i\times J_j$ が $ha\le y_r$ の点と $ha>y_r$ の点を両方含むなら、その箱の積は全て $(\vartheta^{-2}y_r,\vartheta^{2}y_r]$ に入る。$u\le3x$ で $|G(u)|\le\prod_i\omega_i(u)\le L^{K}$ なので、そのような箱の寄与は
$$\ll\sum_{m\le Q}\Bigl(\frac{L^{K}x(\vartheta^{2}-\vartheta^{-2})}{\varphi(m)}+L^{K}\Bigr)\ll xL^{K+1-D_1}+QL^{K}\ll xL^{-A}.$$
残りの箱は範囲 $y_1<ha\le y_2$ に完全に入るか完全に外れる。

*1 つの箱。* $H=\vartheta^iH_1$、$\Lambda_0=\vartheta^jw_1$（$H\Lambda_0\asymp x$）、$\alpha_h=\gamma(h)$、$\beta_a=1_{\mathcal A}(a)$ とおく。指標の直交性と、法 $m=rs$ の指標を法 $r$ の原始指標 $\psi$ に戻す操作で（`paper/` の補題 4.1 の証明と同じ）
$$\sum_{m\le Q}\max_{(c,m)=1}|\Delta_{ij}(m,c)|\le\sum_{s\le Q}\frac1{\varphi(s)}\sum_{1<r\le Q}\frac1{\varphi(r)}\sideset{}{^*}\sum_{\psi\ (r)}|A_s(\psi)||B_s(\psi)|,$$
$A_s(\psi)=\sum_{h\in I_i,(h,s)=1}\alpha_h\psi(h)$、$B_s(\psi)=\sum_{a\in J_j,(a,s)=1}\beta_a\psi(a)$。二つの列の項数はそれぞれ $\le2(\vartheta-1)H$、$\le2(\vartheta-1)\Lambda_0$（どちらも 1 以上。$\Lambda_0\ge\exp(L^{0.1})$ による）。

- $r>R$：大きな篩の不等式（原始指標の形）と Cauchy–Schwarz で、`paper/` の補題 4.1 と同じ計算になり、箱について足して
$$\ll\frac{xL^{2}}{R}+xL^{D_1/2+3}\bigl(H_1^{-1/2}+w_1^{-1/2}\bigr)+x^{0.91}L^{D_1+2}\ll xL^{-A}.$$
- $1<r\le R$：$|A_s(\psi)|\le2(\vartheta-1)H$ と自明に抑える。$B_s(\psi)$ については、$a=p_1\cdots p_K$（$p_i\in\mathcal P_i$）と書き、$p_1,\dots,p_{K-1}$ を固定して $p_K$ について和を取る。$p_K$ は長さの上端が $X_2\ge\exp(L^{a_K})$ の区間の素数を動き、$r\le L^{A+4}\le(\log X_2)^{10(A+4)}$ なので、Siegel–Walfisz の定理から内側の和は $\ll X_2\exp(-c\sqrt{\log X_2})\le\frac{\vartheta\Lambda_0}{p_1\cdots p_{K-1}}\exp(-cL^{0.05})$。$\sum1/(p_1\cdots p_{K-1})\le1$ なので $\sum_{a\in J_j}\beta_a\psi(a)\ll\Lambda_0\exp(-cL^{0.05})$。$(a,s)>1$ である $a\in J_j$ は、$s$ を割る印の素数（高々 $L$ 個）のどれかで割れるので $\ll L\bigl((\vartheta-1)\Lambda_0\exp(-L^{0.1})+1\bigr)$ 個。したがって $B_s(\psi)\ll\Lambda_0\exp(-cL^{0.05})$ が $s$ について一様に成り立つ。箱について足して $\ll xL^{D_1+2}R\exp(-cL^{0.05})\ll xL^{-A}$。∎

## 3. 印の素数が見えない関数についての転送

$N\ge K$、長さ $N$ の配置を固定する。$u^{\flat}$ を、$u$ の約数のうち全ての印の素数と互いに素な最大のものとする。

**命題 G**（(H) の下で）[導出]。$A>0$、$K\ge K_0(2A+10)$ とする。$|F|\le1$ である任意の $F:\mathbb N\times\mathbb Z_{\ge0}^{N}\to\mathbb C$ について、$\Phi(u)=F\bigl(u^{\flat};\omega_1(u),\dots,\omega_N(u)\bigr)$ とおくと
$$\sum_{x<p\le2x}\log p\ \Phi(p+2)\,1_{p+2\ \text{は覆われている}}=\sum_{\substack{x<u\le2x\\ u\ \text{奇数}}}\Phi(u)\,1_{u\ \text{は覆われている}}\,\mathfrak S(u)+O\bigl(xL^{-A}\bigr).$$
$O$ の定数は $A$、$N$、配置だけにより、$F$ によらない。

言葉にすると：$u$ の「印の素数以外の部分」と「各帯にある素因数の個数」だけで決まる量なら、何でも、覆われた数の上では素数の側と模型の側が一致する。

*証明。* $K$ 個組 $T$ について $\Phi_T(h)=F\bigl(h^{\flat};(\omega_i(h)+1_{i\in T})_i\bigr)$ とおく。$a\in\mathcal A_T$、$(a,h)=1$ なら $(ah)^{\flat}=h^{\flat}$、$\omega_i(ah)=\omega_i(h)+1_{i\in T}$ なので $\Phi(ah)=\Phi_T(h)$。補題 P により、$\gamma_T(h)=\Phi_T(h)\prod_{i\in T}\frac1{\omega_i(h)+1}\binom{|\mathrm{hits}(h)\cup T|}{K}^{-1}$、$G_T=1_{\mathcal A_T}*\gamma_T$ とおくと、きれいな $u$ で $\sum_TG_T(u)=\Phi(u)1_{u\ \text{は覆われている}}$。$|\gamma_T|\le1$ なので、補題 BV′ により $G_T$ は BV を満たし、転送の命題（`paper/` の命題 2.1）から各 $T$ について
$$\sum_{x<p\le2x}\log p\ G_T(p+2)=\sum_{\substack{x<u\le2x\\ u\ \text{奇数}}}G_T(u)\mathfrak S(u)+O(xL^{-A}).$$
$\binom NK$ 個の $T$ について足す。きれいでない $u\le3x$ は $\le\sum_{p\ 印}3x/p^{2}\le3x\exp(-L^{0.1})$ 個で、そこでの両辺の寄与は $\ll\binom NKL^{K+1}x\exp(-L^{0.1})$。∎

例：

- $\Phi(u)=1_{P^+(u)\ge Q}$（$Q$ は全ての印の素数より大きい）。$P^+(u)\ge Q$ かどうかは $u^{\flat}$ だけで決まる。
- $\Phi(u)=g(\omega(u),\Omega(u))$。きれいな $u$ では $\omega(u)=\omega(u^{\flat})+\sum_i\omega_i(u)$、$\Omega$ も同じ。docs/43 の定理 D の覆われた部分がこれで出ます（補題 4.1・4.2 を通らない別の道）。
- **入らない例**：$\Phi(u)=1_{u/P^+(u)\le D}$（余因子の大きさで切る形）。印の素数を 1 個外すと余因子の大きさが変わるので、補題 P の仮定を満たしません。小さい帯での検算では、等式が 163797 個中 19485 個で崩れます（8 節）。定理 E を $P^+(p+2)\ge x/D$ の形で証明し、(E2) を挟み撃ちで出すのはこのためです。

## 4. 模型の側の和

**補題 M** [導出]。
(a) $S(y):=\sum_{m\le y,\ m\ 奇数}\mathfrak S(m)=y+O(y^{1/2})$。
(b) $2\le D\le x^{1/3}$ について一様に
$$M_E(x;D):=\sum_{\substack{x<u\le2x,\ u\ 奇数\\ P^+(u)\ge x/D}}\mathfrak S(u)=x\log\frac{L}{L-\log D}+O\Bigl(\frac xL\Bigr).$$

*証明。* (a) $f(m)=1_{m\ 奇数}\prod_{p\mid m}\frac{p-1}{p-2}$ の Dirichlet 級数は $\zeta(s)(1-2^{-s})\prod_{p>2}\bigl(1+\frac{p^{-s}}{p-2}\bigr)$ なので、$f=1*g$、$g$ は乗法的で $g(2)=-1$、$g(p)=\frac1{p-2}$（$p>2$）、素数のべき $p^j$（$j\ge2$）で 0。$\sum_d|g(d)|d^{-1/2}<\infty$ から $\sum_{m\le y}f(m)=y\sum_dg(d)/d+O(y^{1/2})$、$\sum_dg(d)/d=\frac12\prod_{p>2}\bigl(1+\frac1{p(p-2)}\bigr)=\frac1{2C_2}$（$1+\frac1{p(p-2)}=\frac{(p-1)^2}{p(p-2)}$ による）。$\mathfrak S(m)=2C_2f(m)$ なので (a)。

(b) $u=mq$、$q=P^+(u)\ge x/D\ge x^{2/3}$、$m=u/q\le 2D<q$ と一意に書ける。$\mathfrak S(u)=\mathfrak S(m)\bigl(1+\frac1{q-2}\bigr)$。$m\le D$ なら $x/m\ge x/D$ なので条件 $q\ge x/D$ は自動的で、$q$ の個数は $\pi(2x/m)-\pi(x/m)=\frac{x}{m(L-\log m)}+O\bigl(\frac{x}{mL^{2}}\bigr)$（素数定理）。$D<m\le2D$ なら個数は 0 以上でこれ以下。$m>2D$ は現れない。$w(t)=\frac1{t(L-\log t)}$ とおくと、(a) と部分和の公式から
$$\sum_{m\le D,\ 奇数}\mathfrak S(m)w(m)=\int_1^Dw(t)\,dt+O\Bigl(\frac1L\Bigr)=\log\frac{L}{L-\log D}+O\Bigl(\frac1L\Bigr)$$
（$|w'(t)|\ll t^{-2}L^{-1}$、$t\le x^{1/3}$）。$D<m\le2D$ の寄与は $\ll\frac xL\cdot\frac{S(2D)-S(D)}{D}\ll\frac xL$。∎

$\log\frac{L}{L-\log D}\ge\frac{\log D}{L}$ なので、$D\ge\exp(L^{\theta})$ では $M_E=(1+O(L^{-\theta}))\,x\log\frac{L}{L-\log D}$。

## 5. 覆われていない余因子

**補題 U′** [導出]。帯の指数が全て $\theta_0$ より小さいとし、$y\ge\exp(L^{\theta_0})$ とする。$x$ が大きいとき
$$\sum_{\substack{m\le y,\ m\ 奇数\\ |\mathrm{hits}(m)|\le K-1}}\frac1{\varphi(m)}\ \le\ C\binom{N}{K-1}2^{-(N-K+1)}\log y,\qquad \sum_{\substack{m\le y,\ m\ 奇数\\ |\mathrm{hits}(m)|\le K-1}}\frac{\mathfrak S(m)}{m}\ \le\ C\binom{N}{K-1}2^{-(N-K+1)}\log y,$$
$C$ は絶対定数。

*証明。* $|\mathrm{hits}(m)|\le K-1$ なら、$m$ が素因数を持たない帯の集合 $S$ で $|S|=N-K+1$ のものがある。$S$ を固定すると、Euler 積で
$$\sum_{\substack{m\le y,\ 奇数\\ (m,\,\prod_{i\in S}\prod_{p\in\mathcal P_i}p)=1}}\frac1{\varphi(m)}\le\prod_{2<p\le y}\Bigl(1+\frac{p}{(p-1)^2}\Bigr)\prod_{i\in S}\prod_{p\in\mathcal P_i}\Bigl(1+\frac{p}{(p-1)^2}\Bigr)^{-1}.$$
最初の積は $\ll\log y$。帯 1 つ分の積は $\le\prod_{p\in\mathcal P_i}(1+\frac1p)^{-1}\le\exp\bigl(-\sum_{p\in\mathcal P_i}\frac1p+\sum_{p\in\mathcal P_i}\frac1{2p^{2}}\bigr)=\frac12(1+o(1))$（$\sum_{p\in\mathcal P_i}\frac1p=\log2+O(L^{-a_i})$）。$S$ の選び方は $\binom N{K-1}$ 通り。2 つ目は $1+\frac{p}{(p-1)^2}$ を $1+\frac1{p-2}$ に替えて同じ。∎

**篩の上界** [原典：Ford 2021 の系 3 の証明での引用。出典は Halberstam–Richert の系 2.4.1]。奇数 $m<y$ について一様に
$$\#\{q\le y/m:\ q\ \text{と}\ mq-2\ \text{がともに素数}\}\ll\frac{m}{\varphi(m)}\cdot\frac{y}{m\log^{2}(2y/m)}.$$

## 6. 定理 E の証明 [導出]

$\theta_0=\min(\theta,\tfrac15)$ とし、$A=1$、$K=K_0(12)$、$N\ge K$、指数が全て $(\tfrac1{10},\theta_0)$ にある長さ $N$ の配置を固定する。$\exp(L^{\theta})\le D\le x^{1/3}$、$Q=x/D$、$\Phi(u)=1_{P^+(u)\ge Q}$ とおく。$Q\ge x^{2/3}$ は全ての印の素数より大きいので、$\Phi$ は命題 G の形をしている。

*覆われた部分。* 命題 G から
$$\sum_{x<p\le2x}\log p\ \Phi(p+2)1_{\text{cov}}(p+2)=\sum_{\substack{x<u\le2x\\ u\ 奇数}}\Phi(u)1_{\text{cov}}(u)\mathfrak S(u)+O_N(xL^{-1}),$$
定数は $D$ によらない。

*覆われていない部分。* $\Phi(u)=1$ のとき $u=mq$、$q\ge Q$、$m\le(2x+2)/Q\le3D$ で、$q$ は印の素数でないから $\mathrm{hits}(u)=\mathrm{hits}(m)$。

- 素数の側：$\sum_{x<p\le2x}\log p\,\Phi(p+2)1_{\text{uncov}}(p+2)\le(L+1)\sum_{m}\#\{q\le(2x+2)/m:\ q,\ mq-2\ \text{素数}\}$、和は $|\mathrm{hits}(m)|\le K-1$ である奇数 $m\le3D$ にわたる。篩の上界（$\log(2y/m)\asymp L$）と補題 U′（$y=3D\ge\exp(L^{\theta_0})$）から $\ll\varepsilon_N\,x\frac{\log D}{L}$、$\varepsilon_N:=\binom N{K-1}2^{-(N-K+1)}$。
- 模型の側：$\sum_{u}\Phi(u)1_{\text{uncov}}(u)\mathfrak S(u)\le\sum_m2\mathfrak S(m)\,\pi(2x/m)\ll\varepsilon_N\,x\frac{\log D}{L}$（補題 U′ の 2 つ目）。

*合わせる。* 補題 M (b) と合わせて
$$\Bigl|\sum_{x<p\le2x}\log p\ \Phi(p+2)-x\log\frac{L}{L-\log D}\Bigr|\le C_N\frac xL+C\,\varepsilon_N\,x\frac{\log D}{L}.$$
右辺を $x\log\frac{L}{L-\log D}\ge x\frac{\log D}{L}$ で割ると $\le\frac{C_N}{\log D}+C\varepsilon_N\le C_NL^{-\theta}+C\varepsilon_N$。$x\to\infty$ の後で $N\to\infty$ とすると $\varepsilon_N\to0$（$K$ は固定）。これで (E1)。

*(E2)。* $x<p\le2x$ で $\log p=L+O(1)$。$u=p+2\in(x,2x+2]$ について $\{P^+(u)\ge(2x+2)/D\}\subseteq\{m\le D\}\subseteq\{P^+(u)\ge x/D\}$。(E1) を $D$ と $D/3$ で使うと、両端の差は $x\bigl(\log\frac{L}{L-\log D}-\log\frac{L}{L-\log(D/3)}\bigr)+o\bigl(x\tfrac{\log D}{L}\bigr)=o\bigl(x\tfrac{\log D}{L}\bigr)$。（$D/3\ge\exp(L^{\theta'})$、$\theta'=\frac{\theta+0.1}2$ として (E1) を $\theta'$ で使う。）∎

## 7. 何が効いているか

- **誤差が $xL^{-A}$（$A$ は任意）であること。** 数えている集合は素数全体の $(\log x)^{\theta-1}$ 倍しかない薄い集合ですが、転送の誤差がそれより小さい。LWW の重みを 2 乗平均で外す方法（誤差 $o(1)$ 倍）ではこの薄さに届かず、等式による分割（Lichtman 型）が必要です。
- **覆われていない部分を「相対的に」抑えること。** 上界の篩は各 $m$ について正しい大きさの上界を与えるので、帯に当たらない $m$ の割合 $\varepsilon_N$ がそのまま相対誤差になります。
- **$\theta>0.1$ の由来。** 余因子 $m\le 3D$ が帯の素数を含むためには、帯が $D$ より下にある必要があります。(H) の帯は $\exp(L^{0.1})$ より上です。Lichtman の枠組み（帯の下端を $\exp(L^{\alpha})$、$\alpha>0$ は任意、にできる）に (H) を取り替えれば、同じ証明で $\theta>0$ は任意になるはずです [見立て：彼の命題 7.1 を仮定の形に書き直して確かめる必要がある]。

## 8. 検算 [検算]

`checks/almost_twin_cofactor.py`（約 5 秒）。

1. 模型（各 $m$ の Hardy–Littlewood の予測）と実際の個数、$10^7<p\le2\cdot10^7$：$m=1,3,\dots,15$ で比 $0.990$〜$1.008$。奇数 $m\le M$ の和では $M=101$ で $225793$ 対 $225956.6$（比 $0.9993$）、$M=1001$ で $354892$ 対 $355668.4$（比 $0.9978$）。主要部 $\frac xL\log\frac{L}{L-\log M}$ は $M=1001$ で $327703.6$ と 8% 小さく、補題 M (b) の $O(x/L)$（相対的に $O(1/\log D)$）の大きさと合います。**これは模型の側の確認で、定理 E の証拠ではありません。**
2. 補題 P の等式を、小さい帯 $\{3,5\},\{7,11\},\{13,17,19\}$、$K=2$、$u\le200000$ で有理数の計算により全数確認：$\Phi(u)=1_{P^+(u)\ge23}$ では、きれいな $u$ 163797 個（うち覆われたもの 23755 個）で不一致 0。$\Phi(u)=1_{u/P^+(u)\le30}$ では不一致 19485 個（3 節の「入らない例」）。
3. 補題 M (a)：$y=10^3,10^4,10^5,10^6$ で $\sum_{m\le y,\ 奇数}\mathfrak S(m)-y$ は $-0.3,-0.1,-0.2,0.6$。$\sum\mathfrak S(m)/m-\log y$ は $0.7366,0.7366,0.7365,0.7365$。

## 9. 位置づけと未確認の点

- **依存**：(H)（LWW の命題 4.2・5.3。査読前。こちらの読みは docs/42、44）。Halberstam–Richert の系 2.4.1 は本を直接見ておらず、Ford の論文の引用の文面によります。大きな篩、Siegel–Walfisz、素数定理は古典的な形です。
- **既存の結果との関係**：
  - 固定した $u\ge1$ についての $\#\{p\le x:P^+(p-1)\le x^{1/u}\}\sim\rho(u)\pi(x)$ は OpenAI の原稿（ポアソン–ディリクレ則）の定理で、「パラメータは $x$ が増えても固定」と明記されています [原典]。Lichtman の定理 1.3 も固定した $u$ です [原典]。定理 E の $D=x^{\delta}$ の場合はこれと同じ型（ずれが $+2$）で、$D=\exp(L^{\theta})$ の場合はその範囲の外です。
  - 無条件では、$c$ が 1 に近いときの上界 $\limsup T_c(x)/\pi(x)\le\frac72\log\frac1c$ が知られています（[Ding & Wang 2025](https://doi.org/10.48550/arXiv.2510.04026) (not read in full)。$T_c(x)=\#\{p\le x:P^+(p-1)\ge p^c\}$）。定理 E は、条件つきで、係数 1 の漸近式を $c\to1$ の範囲まで与える形です。
  - 2026-12-06 の検索（docs/47 の 3 節）では、この端での漸近式を述べた文書は見つかっていません。古い文献（$P^+(p+a)$ についての 1970〜2000 年代の論文）は調べていません。
- **新しさについて**：道具は全て既存です。OpenAI の原稿の第 2 種の評価（定理 3.1、任意の $F$）と Lichtman の分割を知っている人には、短い手間で出せる内容だと見ます [見立て]。この題材（$T_c(x)$）は LWW の著者のうち 2 人が扱っているので、先に書かれる可能性があります。
- **定数**：$K=K_0(12)$ は数千で、$N$ はさらに大きく取ります。$o(1)$ が小さくなる $x$ は実用的な大きさではありません。
- **証明の読み直し**：この文書の証明は書いた直後に 1 回読み直しただけです。（追記 2026-12-06：依存する命題からたどり直した記録と、古い文献の確認は docs/51。誤りは見つかっていません。主項への収束は $1/\log D$ の速さで遅いこと、定理 E が素数の法 $q\ge x/D$ についての平均での一様分布と同じ主張であることを docs/51 に書きました。）

## 10. 次

1. 余因子の素因数の個数を固定した形（$p+2=mq$、$\omega(m)=j$）の局所的な漸近式。覆われていない部分に Ford の定理 1 が要ります。
2. (H) を Lichtman の命題に取り替えて $\theta>0$ を任意にする。
3. `paper/` への反映（定理 1.6 として追加）。
