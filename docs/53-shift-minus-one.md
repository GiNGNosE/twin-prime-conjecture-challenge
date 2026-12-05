# 53. ずれ $-1$ への拡張：$\omega(p-1)$、$\Omega(p-1)$ の個数の漸近式（条件つき、2026-12-06）

出どころの印：[原典] 論文・原稿の本文をこちらで読んだ、[文献] 要旨または要約で確認、[導出] こちらで導いた、[検算] 計算で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号：$L=\log x$、$\ell=\log\log x$、$Z=\exp(L^{0.24})$、$R_Z$ は「素因数が全て $Z$ より大きい数」の指示関数、$C_2=\prod_{p>2}(1-(p-1)^{-2})$。docs/43、docs/45、`paper/` と同じです。

**このリポジトリはどの予想の証明も主張していません。** 下の定理は仮定 (H$_{-1}$) の下での主張で、仮定は査読前の原稿（AI が書いたものを含む）に依存し、専門家の確認は受けていません。新しさの確認は 4 節のとおりで、十分ではありません。

## 結論

1. **docs/43、45、48、49 の条件つきの定理は、ずれ $-1$ でも同じ形で成り立ちます**（仮定 (H$_{-1}$) の下で）[導出]。変わるのは 3 点です。
   - 模型：奇数 $u$ の代わりに**偶数** $u$。重みの式 $\mathfrak S(u)=2C_2\prod_{q\mid u,\ q>2}\frac{q-1}{q-2}$ は同じ。
   - 定数：$\lambda_-(z)=z\,\lambda(z)$、$\lambda^\Omega_-(z)=\dfrac{z}{2-z}\,\lambda_\Omega(z)$（$\lambda$、$\lambda_\Omega$ は $p+2$ の定数）。
   - $\Omega$ の範囲：$k\le(3-\delta)\ell$ が $k\le(2-\delta)\ell$ に縮む（$p-1$ は偶数なので、$2$ の高いべきが効く）。
2. **docs/52 の「$p-1$ は OpenAI の原稿の定理をそのまま仮定にできる」という見立ては不正確でした**（2 節）。OpenAI の原稿の定理 3.1 は係数が「素数 − 篩の模型」で、こちらの転送（Vaughan の恒等式、係数 $\mu(m)R_Z(m)$）にはそのまま入りません。必要な仮定 (H$_{-1}$) は、**OpenAI の原稿の命題 2 つと Lü–Wang–Wu の命題 2.2 を組み合わせると出る形**ですが、1 つの文書にその形で書かれてはいません。組み合わせが係数の形に依存しないことは原典で確かめました（2 節）。原稿の証明そのものの正しさは確かめていません。
3. 道具は docs/43〜48 と同じで、新しいものはありません。型どおりの拡張です。

小さい例。$p=31$：$p-1=30=2\cdot3\cdot5$ で $\omega=\Omega=3$。$p=17$：$p-1=16=2^4$ で $\omega=1$、$\Omega=4$。$p-1$ は必ず $2$ で割れるので、$\omega(p-1)=1$ となるのは $p-1$ が $2$ のべきのときだけです（$\lambda_-(0)=0$ はこのことに対応します）。

## 1. 主張

**仮定 (H$_{-1}$)**。`paper/` の Hypothesis H で、条件 $mn+2=ah$ を $mn-1=ah$ に、$|v|\le x$ を $|v|\le L^{C}$（$C$ は任意の固定した定数）に替えたもの：
$$\sum_{h\ge1}\Bigl|\sum_{a\in\mathcal A}\eta\Bigl(\frac aY\Bigr)\sum_{\substack{M<m\le2M,\ N<n\le2N\\ mn-1=ah}}\mu(m)R_Z(m)m^{iv}\,\beta_n\Bigr|^{2}\ll_{A,\mathbf a,C}xYL^{-A}\qquad(|\beta_n|\le L^2R_Z(n),\ M,N\ge x^{1/6},\ MN\asymp x).$$

**模型**。偶数 $u$ に重み $\mathfrak S(u)$ を付けます。$\mathfrak S(u)/\log u$ は「$u+1$ が素数である確率」の Hardy–Littlewood 型の予測です [導出]：素数 $q>2$ ごとの因子は、$q\nmid u$ なら $(1-\frac1{q-1})(1-\frac1q)^{-1}$、$q\mid u$ なら $(1-\frac1q)^{-1}$。$q=2$ は、$u$ が奇数なら $0$、偶数なら $2$。$p+2$ の場合と式は同じで、台が偶数に変わるだけです。偶数 $u$ にわたる $\mathfrak S(u)$ の平均は $2$ なので、$\sum_{x<u\le2x,\ 偶数}\mathfrak S(u)\sim x$（素数の側の $\sum\log p\sim x$ と合う）。

**定数**。
$$\lambda_-(z)=z\lambda(z)=\frac{2C_2}{\Gamma(z)}\,2^{-z}\prod_{p>2}\Bigl(1+\frac z{p-2}\Bigr)\Bigl(1-\frac1p\Bigr)^{z},\qquad
\lambda^\Omega_-(z)=\frac{2C_2}{\Gamma(z)\,(2-z)}\,2^{-z}\prod_{p>2}\frac{p(p-2)+z}{(p-2)(p-z)}\Bigl(1-\frac1p\Bigr)^{z}\quad(0\le z<2).$$
$\lambda_-(1)=\lambda_-^\Omega(1)=1$、$\lambda_-(0)=\lambda_-^\Omega(0)=0$、$\lambda_-(2)=\tfrac12$ [導出＋検算]。

**定理 C$_-$**（(H$_{-1}$) の下で）。$0<\varepsilon<C$ を固定。$\varepsilon\ell\le k\le C\ell$ について一様に
$$\#\{p\le x:\ \omega(p-1)=k\}=(1+o(1))\,\lambda_-\Bigl(\frac{k-1}{\ell}\Bigr)\frac{x}{\log^2x}\cdot\frac{\ell^{k-1}}{(k-1)!}.$$

**定理 C$_-^\Omega$**（同じ仮定）。$\varepsilon\ell\le k\le(2-\varepsilon)\ell$ について一様に、同じ式が $\Omega(p-1)$ と $\lambda_-^\Omega$ で成り立つ。

**定理 D$_-$**（同じ仮定）。$\sup_{|g|\le1}\bigl|\sum_{x<p\le2x}\log p\ g(\omega(p-1),\Omega(p-1))-\sum_{x<u\le2x,\ u\ 偶数}g(\omega(u),\Omega(u))\mathfrak S(u)\bigr|=o(x)$。

**系 M$_-$**（同じ仮定）。固定した $z>0$ について $\sum_{p\le x}z^{\omega(p-1)}\sim z\lambda_-(z)\,x(\log x)^{z-2}$。$0<z<2$ について $\sum_{p\le x}z^{\Omega(p-1)}\sim z\lambda_-^\Omega(z)\,x(\log x)^{z-2}$。$|z|\le1$、$z\ne1$ ならどちらも $o(\pi(x))$（したがって $\omega(p-1)$、$\Omega(p-1)$ は各 $m$ を法として等分布）。

- $z=2$ の確認 [導出]：$z\lambda_-(z)=1$ なので $\sum_{p\le x}2^{\omega(p-1)}\sim x$。これは古典的な計算 $2^{\omega(n)}=\sum_{d\mid n}\mu^2(d)$、$\sum_{d\le y}\mu^2(d)/\varphi(d)\sim\log y$ から出る値と一致します（$p+2$ では $d$ が奇数に限られて $x/2$）。この一致は定数 $\lambda_-$ の独立な確認です。

**系 LD$_-$**（大きな偏差）。docs/49 の式が $\lambda_-$、$\lambda_-^\Omega$ で成り立つ。$\Omega$ の上側は $1<\kappa<2$。

**定理 E$_-$**（同じ仮定）。$\tfrac1{10}<\theta<1$ を固定。$\exp(L^\theta)\le D\le x^{1/3}$ について一様に
$$\#\{x<p\le2x:\ p-1=mq,\ q\ \text{は素数},\ m\le D\}=(1+o(1))\,\frac xL\log\frac{L}{L-\log D}.$$
主項は $p+2$ の場合と同じです（偶数 $m$ にわたる $\mathfrak S(m)$ の平均は $2$、偶数の密度は $\tfrac12$）。$m$ の最小値は $2$ で、$m=2$ は $p=2q+1$（Sophie Germain 型の素数の対）にあたります。定理 E$_-$ は個々の $m$ については何も言いません。

**定理 A$_-$**（固定した $k$ の下界）は $k\ge K_*+2$ で同じ形（$u=2\cdot a\cdot s\cdot\ell$ と取るので 1 つずれる）。

## 2. 仮定 (H$_{-1}$) の出どころ

docs/52 の 4 節と docs/47 の候補 4 に「$p-1$ は OpenAI の原稿の定理をそのまま仮定にできる」と書きました。原典を読み直した結果は次のとおりです。

- OpenAI の原稿（*The Poisson–Dirichlet law for prime predecessors*）の定理 3.1 は、ずれ $-1$ の第 2 種の評価ですが、係数は $\alpha_m=m^{iv}\bigl(1_{m\ 素数}-\frac{1_{m\ 粗い}}{V(W)\log m}\bigr)$ です [原典]。Hu–Lü–Wang–Wu の補題 4.1 も同じ係数です [原典]（docs/44 の 8 節に既に記録）。この形は「合成数の素因数を 1 個ずつ篩の模型に置き換える」ためのもので、そのあと両側に印のある相関の定理（OpenAI の原稿の 6 節、Hu–Lü–Wang–Wu の命題 4.2）が要ります。こちらの転送（`paper/` の 2 節）は Lü–Wang–Wu の形の Vaughan の恒等式を使い、係数 $\mu(m)R_Z(m)m^{iv}$ の第 2 種の評価 1 本で済ませています。
- 定理 3.1 の証明は 2 つの命題に分かれています [原典]。
  1. **副弧**（命題 4.1、「The minor-arc moment」）：コーシーの不等式のあとの量 $\mathcal Q_Y$ と主要弧の模型 $\mathcal Q_Y^{\rm maj}$ の差が $O(XYL^{-A})$。
  2. **主要弧**（命題 5.1、「The determinant major term」）：$\mathcal Q_Y^{\rm maj}\ll XYL^{-D}$。
- **主要弧の証明が係数 $\alpha$ について使うのは 2 つだけです** [原典：5 節の該当箇所を通読]。(i) $|\alpha_m|\le L^{C}$ で台が粗い数にあること（$M_\alpha N_\beta$ の係数の評価）。(ii) 補題 5.2（「The long coefficient」）：法 $\le L^{A_0}$ の指標 $\chi$ と $|t|\le2XL^{B}$ について $\frac1{H_m}\sum_m\alpha_m\chi(m)m^{it}\ll L^{-A}$。
- $\alpha_m=\mu(m)R_Z(m)m^{iv}$ について (ii) にあたるのが Lü–Wang–Wu の命題 2.2 です [原典：主張の文面]：$x^\delta\le D\le2x$、$I\subseteq[D,2D]$、法 $\le(\log x)^B$ の指標について $\sup_{|t|\le x^C}|\sum_{d\in I}\mu(d)R_Z(d)\chi(d)d^{it}|\ll DL^{-A}$。ずれに関係しない無条件の主張です（証明は外部の補題を引いており、そちらは確かめていません）。
- **副弧の証明が係数について使うもの** [原典：3 節の該当箇所と 4 節の最後の小節「Removing goodness and stripping the pads」を通読。2026-12-06 の 2 回目の読み]。証明は 3 段です。
  1. *モーメントの評価*（命題 4.1 の前半、式 (mem:moment-bound)）：$\frac1{UV}\sum_P\langle\mathbf u_P,(\mathcal A\mathcal A^*)^R\mathbf u_P\rangle\le L^{-E_0N}$。作用素 $\mathcal A$ の核（式 (eq:det-kernel)）は位置・印の素数・減衰の因子 $q^{\omega}$ だけで決まり、**主張の中に係数 $\alpha,\beta$ が現れません**。4 節の大部分（約 900 行）はこの評価の証明で、係数と無関係な主張の証明なので、係数への依存を調べる対象になりません（証明が正しいかどうかは別の問題で、確かめていません）。
  2. *端点の対への移行*（3 節の「From the moment to endpoint pairings」）：$|\langle f,\mathcal Ag\rangle|\ll UVL^{-E_0+O_C(1)}$。使うのは $\|f\|,\|g\|\ll(UV)^{1/2}L^{O_C(1)}$ と $\sup|f|+\sup|g|\ll L^{O_C(1)}$ だけ。端点のベクトルは $\overline{f(P)}=\alpha_{P_1/G(P_1)}\overline{\beta_{P_2}}$ で、この 2 つの評価は係数の上界 $L^{C}$ から出ます。
  3. *元の和への戻し*（4 節の最後の小節）：良い状態への射影を外す所は「端点の係数を対数のべきの上界で押さえる」。印の素数の重なりを捨てる所は、係数の上界と約数関数のモーメント。位置が原始的であること、箱に入ること、減衰の因子が $1$ であることは、**$m,n,r,s$ が粗い数であること**（と印の素数が $W$ より小さいこと）から出ます（3 節の式 (det:lift) の後）。

  したがって副弧の命題（$|\mathcal Q_Y-\mathcal Q_Y^{\rm maj}|\ll XYL^{-A}$）は、$[H_m,2H_m]$、$[H_n,2H_n]$ の粗い数に台を持ち絶対値が $L^{C}$ 以下の**任意の**係数で成り立つ形の証明になっています。$\alpha_m=\mu(m)R_Z(m)m^{iv}$ はこの条件を満たします。Lü–Wang–Wu の命題 4.2 が、ずれ $+2$ について同じ一般性で述べられていること [原典：主張の文面] とも合います。コーシーの不等式の前の整理（3 節の最初の小節）も係数の上界だけを使います。
- 主要弧の残りの部品も読みました [原典]：補題 5.3（「A small prime factor and sparse frequencies」）は印の素数の多項式と $\beta$ だけについての主張。命題 5.1 の証明の冒頭の指標への展開は「全ての変数が法 $k\le L^{A_0}$ と互いに素」を使い、これは粗さから出ます。

したがって (H$_{-1}$) は「OpenAI の原稿の命題 4.1（証明は任意の粗い係数で通る）＋命題 5.1 の証明で補題 5.2 を Lü–Wang–Wu の命題 2.2 に替えたもの」です。**この組み合わせを述べた文書は見ていません。** 係数への依存については、上のとおり読んで確かめました。確かめていないのは、(a) OpenAI の原稿の証明そのものが正しいこと（特にモーメントの評価。査読前で、AI が書いた原稿）、(b) 命題 2.2 が引く外部の補題、です。

依存の比較：$p+2$ の仮定 (H) は Lü–Wang–Wu（OpenAI の原稿のずれ $+2$ への移植）に依存し、$p-1$ の仮定 (H$_{-1}$) は OpenAI の原稿の本体と Lü–Wang–Wu の命題 2.2 に依存します。どちらが確かとは言えません。

## 3. 証明で変わる箇所

`paper/local-laws-shifted-primes.tex` の節の順に、変更点だけを書きます。書いていない箇所はずれに依存しません [導出：全ての節を読んで確認]。

**(1) 第 2 種の和（補題 2.2）。** $mn+2=ah$ を $mn-1=ah$ に替えるだけ。$\gamma$ は任意のまま。

**(2) 第 1 種の和（命題 2.3）。** ここだけ形が変わります。$T_1$、$T_2$ の内側の変数 $k$ は $Z$ より小さい素因数を持たないので奇数で、$u=dk-1$（$d$ も奇数）は偶数です。$R_Z(k)=1_{k\ 奇数}\sum_{r\mid(k,P_Z)}\mu(r)$ と展開して $k=rj$ と書くと、

- 「$j$ が奇数」は「$u$ が偶数」と同値（$dr$ は奇数）。
- 残る条件は $u\equiv-1\pmod{dr}$。$-1$ は法 $dr$ と互いに素。

$p+2$ のときは「$u\equiv qr+2\pmod{2qr}$、既約な類」と 1 つの合同にまとめましたが、$p-1$ では類 $qr-1\pmod{2qr}$ が既約でない（偶数）ので、まとめられません。代わりに $G^{\rm e}(u)=G(u)1_{2\mid u}$ を考え、**$G^{\rm e}$ が条件 BV を満たす**ことを仮定に替えます。すると
$$\sum_{\substack{u\equiv-1\ (dr)\\ u\ 偶数}}G(u)=\frac1{\varphi(dr)}\sum_{(u,dr)=1}G^{\rm e}(u)+(\text{BV の誤差})$$
となり、以後の計算（$v_\infty(u)$、$A_1-A_2=C(u)$、$v_\infty C=\mathfrak S$）は一字も変わりません。$C(u)$ の中の $p=2$ の因子 $(1-\frac12)^{-1}=2$ は元の証明でも $u$ の偶奇によらず入っています。結論：
$$T_1(F)-T_2(F)=\sum_{\substack{x-1<u\le2x-1\\ u\ 偶数}}G(u)\,\mathfrak S(u)+O(xL^{-A}).$$

小さい例 [導出]：$d=3$、$r=5$ なら $u\equiv-1\pmod{15}$ かつ偶数、つまり $u\equiv14\pmod{30}$。$u=14,44,74,\dots$ で $u+1=15,45,75,\dots$ は $15$ の奇数倍です。

**(3) 条件 BV（4 節）。** $G^{\rm e}$ は元の $G$ と同じ型に入ります。印の素数も「大きい素数」も奇数なので、

- 補題 4.1（$F_\Psi(u)=\sum_{\ell\mid u}\Psi(u/\ell)$）：$\Psi$ を $\Psi\cdot1_{偶数}$ に替えると $F_\Psi\cdot1_{偶数}$。補題は任意の $|\Psi|\le1$ で成り立つ。
- 補題 4.3（$1_{\mathcal A}*\gamma$）：$\gamma$ を $\gamma\cdot1_{偶数}$ に替える。任意の $\gamma$ で成り立つ。

つまり転送の命題は「$\gamma$ を $\gamma\cdot1_{偶数}$ に替えて適用する」だけです（$p>2$ なら $G(p-1)=G^{\rm e}(p-1)$）。分割の補題（3 節）は整数の等式で、ずれと無関係です。

**(4) 帯に当たらない数（5 節）。**

- Ford の上界（補題 5.1）：**形が少し変わります** [原典：Ford の系 3 と定理 1 の文面、系 3 の証明を読んだ。2026-12-06]。系 3 は $a\ne0$ について、$a$ が偶数なら $s=1$、奇数なら $s=2$ として
  $$\#\{-a<p\le x:\ \tfrac{p+a}{s}\in Q(E),\ \omega(\tfrac{p+a}{s})=k\}\ll\frac{|a|}{\varphi(|a|)}\,\pi(x)\frac{(E(x)+O(1))^{k-1}}{(k-1)!\log x}$$
  です。$a=2$ では $s=1$ で、原稿の補題 5.1 のとおり。$a=-1$ では $s=2$ で、数えているのは $\omega(\frac{p-1}2)=k$ です。$\omega(p-1)$ は、$4\mid p-1$ なら $\omega(\frac{p-1}2)$、そうでなければ $\omega(\frac{p-1}2)+1$ なので、$2\in E$ のとき
  $$\#\{p\le x:\ p-1\in Q(E),\ \omega(p-1)=k\}\ll\frac{\pi(x)}{\log x}\Bigl[\frac{(E(x)+c_0)^{k-1}}{(k-1)!}+\frac{(E(x)+c_0)^{k-2}}{(k-2)!}\Bigr].$$
  第 2 項は第 1 項の $\frac{k-1}{E(x)+c_0}$ 倍で、$k\le C\ell$、$E(x)\ge\frac12\ell$ なら $\ll_C1$ 倍です。したがって帯に当たらない数の評価（原稿の 6 節「The weighted local laws」の命題の証明）は定数が変わるだけで通ります。例：$p=13$ は $p-1=12$、$\frac{p-1}2=6$ で $\omega$ はどちらも $2$。$p=7$ は $p-1=6$、$\frac{p-1}2=3$ で $\omega$ は $2$ と $1$。
  $\Omega$ の上界（補題 5.3）は Ford の定理 1 を $s=s_0$（平方因子の部分）で直接使うので、$s$ の取り方はこちらで決められます。篩の上界は系 3 の証明と同じ形（$q$ と $qrs-a$ がともに素数、係数 $\frac{|a|rs}{\varphi(|a|rs)}$）です。
- 模型の上界（補題 5.2）：$\mathfrak S(u)=2C_2\sum_{e\mid u}\theta(e)$ の展開は偶数 $u$ でも同じ（$e$ は奇数の約数）。
- $\Omega$ の上界（補題 5.3、5.4）：平方因子の部分 $s_0$ に $2$ のべきが入ります。$\sum_{s_0}\vartheta^{\Omega(s_0)}/\varphi(s_0)=\prod_q\bigl(1+\frac q{q-1}\sum_{j\ge2}(\vartheta/q)^j\bigr)$ の $q=2$ の因子が収束するのは $\vartheta<2$ のときだけです。これが範囲 $(2-\delta)\ell$ の出どころです。篩の上界は「$q'$ と $q'rs_0+1$ がともに素数」の形（$rs_0$ は偶数）で使います。補題 5.4 は $0<y<2$ で $\sum_{p\le x}y^{\Omega(p-1)}\ll x(\log x)^{y-2}$。

**(5) 模型の漸近式（6 節）。** 偶数 $u$ についての Dirichlet 級数は
$$\sum_{u\ 偶数}\frac{z^{\omega(u)}\mathfrak S(u)}{u^s}=2C_2\cdot\frac{z\,2^{-s}}{1-2^{-s}}\prod_{p>2}\Bigl(1+z\frac{p-1}{p-2}\cdot\frac{p^{-s}}{1-p^{-s}}\Bigr),\qquad
\sum_{u\ 偶数}\frac{z^{\Omega(u)}\mathfrak S(u)}{u^s}=2C_2\cdot\frac{z\,2^{-s}}{1-z\,2^{-s}}\prod_{p>2}\Bigl(1+\frac{p-1}{p-2}\cdot\frac{zp^{-s}}{1-zp^{-s}}\Bigr).$$
奇数の場合との違いは $p=2$ の因子だけで、$s=1$ での値は $1$ から $z$（$\omega$）、$\dfrac z{2-z}$（$\Omega$、$|z|<2$）に変わります。$\zeta(s)^{-z}$ を掛けた残りは同じ領域で正則・有界なので、Selberg–Delange の補題と取り出しの補題はそのまま使え、$h(z)=G(1;z)/\Gamma(1+z)$ が $\lambda_-(z)=z\lambda(z)$、$\lambda_-^\Omega(z)=\frac z{2-z}\lambda_\Omega(z)$ になります。

注意：$\lambda_-(0)=0$ なので、模型の下界 $M_k(x)\asymp\frac x{\log x}\frac{\ell^{k-1}}{(k-1)!}$ は $k\ge\varepsilon\ell$ でだけ成り立ちます（$p+2$ では $k\ge1$ から）。定理は $k\ge\varepsilon\ell$ でしか使わないので支障はありません。$p-1$ が偶数であることから、$\omega(p-1)=k$ の個数は $\omega(p+2)=k$ の個数の約 $(k-1)/\ell$ 倍です（$k<\ell$ では少なく、$k>\ell$ では多い）。

**(6) 余因子（8 節）。** $\sum_{m\le y,\ 偶数}\mathfrak S(m)=y+O(y^{1/2})$（$f(m)=1_{偶数}\prod_{p\mid m,\ p>2}\frac{p-1}{p-2}$ の平均は奇数の場合と同じ $1/(2C_2)$）。$\mathfrak S(mq)=\mathfrak S(m)(1+\frac1{q-2})$ も同じ。覆われていない余因子の和は $p=2$ の因子が定数倍変わるだけ。篩は「$q$ と $mq+1$ がともに素数」。

## 4. 検算と、確かめていないこと

**検算**（`checks/shifted_minus_one.py`、$10^7<p\le2\cdot10^7$）[検算]。模型（偶数の上の重み $\mathfrak S$）と定数の確認で、仮定 (H$_{-1}$) の証拠ではありません。定理の言う帯は計算の届く高さにありません。

| $k$ | $\sum\log p$（$\omega(p-1)=k$） | 模型 | 比 | $\sum\log p$（$\Omega(p-1)=k$） | 模型 | 比 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 883704.5 | 878193.6 | 1.0063 | 418689.5 | 417309.5 | 1.0033 |
| 3 | 3026487.2 | 3033495.9 | 0.9977 | 1433884.3 | 1433687.0 | 1.0001 |
| 4 | 3753717.6 | 3749032.8 | 1.0012 | 2219780.7 | 2223625.5 | 0.9983 |
| 5 | 1938555.0 | 1941455.0 | 0.9985 | 2197006.8 | 2191466.5 | 1.0025 |
| 6 | 379174.6 | 378612.0 | 1.0015 | 1615188.5 | 1617465.6 | 0.9986 |
| 7 | 18939.8 | 19158.3 | 0.9886 | 996474.5 | 999722.7 | 0.9968 |

- 全体：$\sum\log p=10000661.6$、模型の総和 $9999999.8$。
- $z^{\omega}$、$z^{\Omega}$ の和（$z=0.5,\ 1.5,\ 2$）：素数の側と模型の比は $0.9998$〜$1.0008$。
- $z=-1$：素数の側 $32697.7$、模型 $11778.7$（$\omega$）。どちらも総和 $10^7$ の $0.3\%$ 以下で、「$o(x)$」という主張と矛盾しませんが、差 $2.1\times10^4$ は $(-1)^k$ を付けた $P_k-M_k$ が同じ符号でそろうことから来ています。独立な符号なら揺らぎは $\sqrt{\sum\log^2p}\approx1.3\times10^4$ 程度なので、偶然の範囲と見ます [見立て]。
- 定数：$\sum_{x<p\le2x}2^{\omega(p-1)}/x=1.0697$（極限 $1$、誤差は $1/\log x$ の大きさ）。模型の和 $\sum_{u\le2\cdot10^7,\ 偶数}z^{\omega(u)}\mathfrak S(u)$ を $x(\log x)^{z-1}$ で割った値は $z=0.5,1.5,2$ で $0.3785,\ 1.2071,\ 1.0092$、主項の定数 $z\lambda_-(z)$ は $0.3504,\ 1.2378,\ 1.0000$。$\Omega$ では $0.2213,\ 2.9227$ に対して $0.2112,\ 3.2614$（$z=1.5$ は極 $z=2$ に近く、収束が遅い）。
- 余因子：$p-1=mq$ の個数と予測の比は $m=2,4,6,8,10,12,30$ で $0.9985$〜$1.0125$。$m\le M$ の和では $M=2,10,100,1000$ で $1.0033,\ 1.0052,\ 1.0014,\ 1.0009$。$\sum_{m\le10^6,\ 偶数}\mathfrak S(m)=999992.6$。

**確かめていないこと**

1. 仮定 (H$_{-1}$) の土台（2 節の (a)、(b)）。係数への依存は確かめたが、OpenAI の原稿の証明の正しさは確かめていない。
2. 全文の読み直し。原稿（`paper/`）は 2026-12-06 に一般のずれ $b$ で書き直し、$b=-1$ はその特別な場合になりました（docs/54）。書き直しの読み直しは組版後の通読 1 回です。
3. 専門家の確認。証明も読み直しも Claude によるものです。
4. **新しさ**（2026-12-06、$p-1$ に絞った検索）。$\omega(p-1)=k$ または $\Omega(p-1)=k$ の個数の漸近式を述べた文書は、次の範囲では見つかっていません。
   - OpenAI の原稿 3 本（ポアソン–ディリクレ則の序文と 8 節、「偶数個の素因数」の序文、「重みつき膨張グラフ」の序文と準備の節）を語で検索：該当なし [原典：TeX の原文の検索]。ポアソン–ディリクレ則の主定理は、大きい方から固定した個数の素因数の対数の同時分布についてで、個数の法則ではありません。
   - 公開資料の目次（2026-12-04 版）を「$p-1$」「shifted prime」「number of prime factors」「Erdős–Kac」「Sathe」「local limit」「Titchmarsh」で検索：第 11 群の 3 本だけ [文献]。
   - Lichtman（arXiv:2611.28392）の本文を「Sathe」「Erdős–Kac」「local limit」「number of prime factors」で検索：該当なし。定理は 1.1〜1.3 の 3 つ [原典：HTML 版の検索]。
   - arXiv（API、新着順、2026-06 以降を見る）：「prime predecessor(s)」、要旨に「p-1」と「number of prime factors / prime divisors」、「shifted primes」と「local limit / Sathe / Selberg–Delange / Erdős–Kac」、「shifted primes」と「prime factors / distinct prime」、「Poisson–Dirichlet」と「shifted / p-1」、「Hardy–Ramanujan」と「shifted」：該当なし [文献：題名]。
   - ウェブ検索 2 回：該当なし。Ford の論文の序文は、$\omega(p+a)=k$ の下界が知られていないと述べています（検索結果の要約による）[文献]。
   - **未確認の 1 本**：Gorodetsky–Grimmelt, *On an Erdős–Kac-type conjecture of Elliott*（arXiv:2307.13585）。検索結果の要約では、ずらした素数についての Elliott の確率的な予想を Bombieri–Vinogradov から導く論文で、ポアソン–ディリクレ分布に関係する結果を含みます。題からは中心極限定理の型で、個数の漸近式ではないと見ますが [見立て]、要旨を取得できず（arXiv の API が応答しなかった）、確かめていません。（追記 2026-12-06：要旨を読みました。重み $2^{\omega(n-p)}$ つきの正規分布の定理で、こちらの主張とは重なりません。docs/46 の 6 節。）
   - 限界は docs/46 の 3 節と同じです。arXiv の 12-04 以降の投稿分は未確認。OpenAI の原稿と Lichtman の論文は $p-1$ を直接扱うので、著者たちがこの系を書く可能性は $p+2$ の場合より高いと見ます [見立て]。

## 5. 一般のずれ $h$ について [導出：模型のみ。証明の点検はしていない]

模型の重みは、素数 $q$ ごとに次の因子の積になります：$q\mid h$ なら「$q\nmid u$ のとき $(1-\frac1q)^{-1}$、$q\mid u$ のとき $0$」、$q\nmid h$ なら「$q\nmid u$ のとき $(1-\frac1{q-1})(1-\frac1q)^{-1}$、$q\mid u$ のとき $(1-\frac1q)^{-1}$」。$h=2$ と $h=-1$ はこの式の特別な場合です。証明の側では、(i) 仮定を OpenAI・Lü–Wang–Wu・Hu–Lü–Wang–Wu のどの形で書くか、(ii) 第 1 種の和で $h$ の素因数を別扱いにすること（3 節 (2) の「偶数」の扱いの一般化）、が要ります。していません。

## 文献

- OpenAI, *The Poisson–Dirichlet law for prime predecessors*（2026-09-24）：<https://github.com/openai/math>（定理 3.1、命題 4.1、命題 5.1、補題 5.2 を TeX の原文で読んだ。4 節は部分的）
- G. Lü, Z. Wang, J. Wu, *On the Hardy–Littlewood–Chowla conjecture*：<https://arxiv.org/abs/2610.20242>（v2。命題 2.2、4.2、5.3 の文面を HTML 版で読んだ）
- G. Hu, G. Lü, Z. Wang, J. Wu, *On the higher-order Titchmarsh divisor problem*：<https://arxiv.org/abs/2611.12756>（補題 4.1、命題 4.2、5 節の冒頭を HTML 版で読んだ）
- K. Ford, *A Hardy–Ramanujan type inequality for shifted primes and sifted sets*：<https://arxiv.org/abs/2101.03440>（系 3、定理 1、系 3 の証明を ar5iv の HTML 版で読んだ）
- J. D. Lichtman, *Improved bounds for the binary Chowla conjecture*：<https://arxiv.org/abs/2611.28392>（HTML 版を語で検索）
- O. Gorodetsky, L. Grimmelt, *On an Erdős–Kac-type conjecture of Elliott*：<https://arxiv.org/abs/2307.13585>（未読。著者名は検索結果による）
