# 28. 一般リーマン予想の下での、ずれについて平均した素数の対：証明の書き下し（2026-11-30）

出どころの印：[文献] 論文・教科書の結果、[導出] こちらで書いた証明、[検算] 数値で確認、[見立て] 未検証の判断、[記憶] 記憶による引用で今回は原典を開いていない。

docs/27 §3.2 の概略を、証明として書き下した記録です。

## 0. 位置づけ

- **双子素数予想の証明ではありません。** ずれ $h$ を 1 個に固定した主張ではなく、長さ $H$ の窓の中のほとんど全ての $h$ についての主張です。
- 仮定は Dirichlet の $L$ 関数（と $\zeta$）についての一般リーマン予想です。2026-11 の形式証明（査読前）を認めるなら無条件になります。
- 2 個の素数の和についての同じ形の結果は、Kaczorowski–Perelli–Pintz（1993）にあります [文献、要旨]。
  その元の証明には誤りがあり、Languasco–Perelli（1996）に訂正があります [文献、要約で確認]：Gallagher の補題を使ったあと、
  和の範囲が区間の端で切れること（$n\in[x,x+\tfrac12qQ]\cap[1,2N]$）が見落とされていた、というものです（指摘は R. C. Vaughan）。
  切れた部分は平均化の技法で扱えず、一般には $\log$ のべきが 2 から 4 に増えます。$q$ と $Q$ が制限された範囲では元の $\log^2$ のままで、$H$ が小さい場合の結果は保たれる、とされています。
  下の証明では、この「端で切れた部分」が補題 8 の 2 つの端の範囲に当たります。そこは自明な評価で処理しており、それが許されるのは区間の長さが $X^{1/2}$ 以下のときです。
  定理の範囲を $H\le X^{2/5}$ に限っているのはこのためです。
- 差の版（下の定理）が文献にあるかは、探した範囲では見つかりませんでした。方法は標準的（円周法、Gallagher の補題、明示公式）で、既知か、少なくとも専門家には自明な系である可能性があります。
  **注記（2026-12-04、docs/39 §8）**：Pintz の概説「Landau's problems on primes」（2009）は、Goldbach の例外集合の結果は素数の差の問題にも移せると述べており、Perelli–Pintz「On the exceptional set for the 2k-twin primes problem」（Compositio Math. 82 (1992) 355–372）という論文があります [文献：概説の抜粋。どちらも本文は未読]。この定理に新規性は主張しません。
- 証明はこちらで書いたもので、第三者の検証を受けていません。補題 1、2 と Gallagher の補題の主張は記憶による引用です（Gallagher の補題は証明をつけました）。

## 1. 主張

$X\ge3$、$L=\log X$、$e(t)=e^{2\pi it}$。整数 $h\ge1$ に対して
$$r(h)=\sum_{n\le X-h}\Lambda(n)\Lambda(n+h),\qquad
\mathfrak S(h)=\sum_{q\ge1}\frac{\mu(q)^2c_q(h)}{\varphi(q)^2}=\prod_{p\mid h}\Bigl(1+\frac1{p-1}\Bigr)\prod_{p\nmid h}\Bigl(1-\frac1{(p-1)^2}\Bigr).$$
$c_q$ は Ramanujan 和。$h$ が奇数なら $\mathfrak S(h)=0$、偶数なら $\mathfrak S(h)\ge1.32$。

**定理 1.** 一般リーマン予想を仮定する。$X$ が十分大きく、$H$ が整数で $4\le H\le X^{2/5}$ なら
$$\sum_{1\le h\le H}\bigl(r(h)-\mathfrak S(h)X\bigr)^2\ \ll\ H^{1/2}X^2L^3 .$$

**系 2.** 同じ仮定で、
- $r(h)\le\tfrac12\mathfrak S(h)X$ となる偶数 $h\le H$ は $O(H^{1/2}L^3)$ 個。
- 任意の $A>0$ で、$|r(h)-\mathfrak S(h)X|>XL^{-A}$ となる $h\le H$ は $O(H^{1/2}L^{3+2A})$ 個。

**系 3.** $H/L^6\to\infty$、$H\le X^{2/5}$ なら、偶数 $h\le H$ のうち $o(H)$ 個（$O(H^{1/2}L^3)$ 個）を除く全てで、$p\le X$、$p+h$ も素数となる $p$ が $\gg X/L^2$ 個ある。
（$r(h)$ に入る真の素数べきの寄与は $O(\sqrt XL^2)$。）

上限 $X^{2/5}$ は証明を簡単にするための制限です。

## 2. 道具

以下、$\chi$ は法 $q$ の Dirichlet 指標、$\psi(x,\chi)=\sum_{n\le x}\Lambda(n)\chi(n)$、$\delta_\chi$ は $\chi$ が主指標なら 1、他は 0、$f_\chi(x)=\psi(x,\chi)-\delta_\chi x$。
零点は $\rho=\tfrac12+i\gamma$。

**補題 1（単位区間の零点の個数）[記憶：Davenport, Multiplicative Number Theory, 15・16 章].** 原始的な $\chi$（$q=1$ の $\zeta$ を含む）と実数 $t$ について、$|\gamma-t|\le1$ の零点は $\ll\log(q(|t|+2))$ 個。

**補題 2（打ち切った明示公式）[記憶：同 17・19 章].** 一般リーマン予想の下で、原始的な $\chi$、$x\ge2$、$T\ge2$ について
$$\psi(x,\chi)=\delta_\chi x-\sum_{|\gamma|\le T}\frac{x^\rho}{\rho}-c(\chi)+O\Bigl(\frac xT\log^2(qxT)+\log x\Bigr),$$
$c(\chi)$ は $x$ によらず、$c(\chi)\ll\log3q$。特に $T=x$ として $\psi(x,\chi)=\delta_\chi x+O(\sqrt x\log^2(3qx))$。
（非原始的な $\chi$ では、原始的なものとの差は $O(\log q\log x)$。）

**補題 3（Gallagher）[文献、証明つき].** 実数 $\nu_k$ と複素数 $c_k$（有限個）について $D(t)=\sum_kc_ke(\nu_kt)$ とすると、$T>0$ で
$$\int_{-T}^{T}|D(t)|^2dt\le\pi^2T^2\int_{-\infty}^{\infty}\Bigl|\sum_{x<\nu_k\le x+1/(2T)}c_k\Bigr|^2dx .$$
*証明.* $\delta=1/(2T)$、$F(x)=\sum_{x<\nu_k\le x+\delta}c_k$。$F$ の Fourier 変換の絶対値は $|D(t)|\cdot|\sin(\pi\delta t)/(\pi t)|$。
$|t|\le T$ では $|\pi\delta t|\le\pi/2$ なので $|\sin(\pi\delta t)|\ge2\delta|t|$、よって $|\sin(\pi\delta t)/(\pi t)|\ge2\delta/\pi=1/(\pi T)$。Plancherel の等式から従う。∎

**補題 4（零点についての 2 乗平均）[導出].** 一般リーマン予想の下で、原始的な $\chi$、有限個の零点に載せた係数 $c_\rho$、$X\ge1$ について
$$\int_X^{3X}\Bigl|\sum_\rho c_\rho x^\rho\Bigr|^2dx\ll X^2\sum_\rho|c_\rho|^2\log(q(|\gamma|+2)).$$
*証明.* $|\sum c_\rho x^\rho|^2=x\,|\sum c_\rho x^{i\gamma}|^2$。$x=\sqrt3Xe^u$ と置くと $u\in[-1,1]$、$dx=x\,du$ で、左辺は $\le9X^2\int_{-1}^1|\sum c'_\rho e^{i\gamma u}|^2du$（$|c'_\rho|=|c_\rho|$）。
補題 3 を $T=1$、$\nu=\gamma/2\pi$ で使うと $\le9\pi^2X^2\int\bigl(\sum_{2\pi x<\gamma\le2\pi x+\pi}|c_\rho|\bigr)^2dx$。
括弧の中の零点は補題 1 から $\ll\log(q(|x|+2))$ 個なので、Cauchy–Schwarz の不等式で $\ll\log(q(|x|+2))\sum|c_\rho|^2$。各零点が現れる $x$ の範囲は長さ $1/2$。∎

**補題 5（Saffari–Vaughan の平均化）[文献、証明つき].** $f$ が $(0,\infty)$ 上の局所有界な可測関数、$0<h\le X$ なら
$$\int_X^{2X}|f(x+h)-f(x)|^2dx\le\frac{10X}h\int_0^{2h/X}\Bigl(\int_X^{3X}|f((1+\theta)x)-f(x)|^2dx\Bigr)d\theta .$$
*証明.* $v\in[h,2h]$ について $f(x+h)-f(x)=(f(x+v)-f(x))-(f(x+v)-f(x+h))$。2 乗して $v$ で平均すると、左辺は
$\frac2h\int_X^{2X}\!\int_h^{2h}|f(x+v)-f(x)|^2dv\,dx+\frac2h\int_X^{2X}\!\int_h^{2h}|f(x+v)-f(x+h)|^2dv\,dx$ 以下。
第 1 項は $v=\theta x$（$\theta\le2h/X$、$dv\le2X\,d\theta$）、第 2 項は $z=x+h\in[X,3X]$、$v-h=\theta z$（$\theta\le h/X$、$dv\le3X\,d\theta$）と置く。係数は $4X/h$ と $6X/h$。∎

## 3. 短い区間での 2 乗平均

**補題 6 [導出。Selberg、Prachar の型].** 一般リーマン予想の下で、法 $q\le X$ の任意の $\chi$、$X\ge2$、$1\le y\le X$ について
$$\int_X^{2X}|f_\chi(x+y)-f_\chi(x)|^2dx\ll yX\log^2(3qX).$$
*証明.* まず $\chi$ が原始的な場合。$0<\theta\le2$、$x\in[X,3X]$ に対して、補題 2 を $T=X^2$ で $x$ と $(1+\theta)x$ に使うと（$c(\chi)$ は打ち消す）
$$f_\chi((1+\theta)x)-f_\chi(x)=-\sum_{|\gamma|\le X^2}c_\rho(\theta)x^\rho+O(\log(3qX)),\qquad c_\rho(\theta)=\frac{(1+\theta)^\rho-1}{\rho}=\int_1^{1+\theta}u^{\rho-1}du .$$
$|c_\rho(\theta)|\le\min(\theta,3/|\rho|)$。補題 4 から
$$\int_X^{3X}|f_\chi((1+\theta)x)-f_\chi(x)|^2dx\ll X^2\sum_\rho\min\Bigl(\theta^2,\frac9{|\rho|^2}\Bigr)\log(q(|\gamma|+2))+X\log^2(3qX)\ll X^2\theta\log^2\bigl(q(2+\tfrac1\theta)\bigr)+X\log^2(3qX).$$
（$|\gamma|\le1/\theta$ の零点は補題 1 から $\ll\theta^{-1}\log(q(2+1/\theta))$ 個で、各々 $\theta^2$。残りは $\sum_{k>1/\theta}k^{-2}\log^2(q(k+2))$。$\theta>1$ のときは全体が $\ll\log^2(3q)$。）
補題 5 を $h=y$ で使い、$\int_0^{a}\theta\log^2(q(2+1/\theta))d\theta\ll a^2\log^2(q(2+1/a))$ を $a=2y/X$ で使うと
$$\int_X^{2X}|f_\chi(x+y)-f_\chi(x)|^2dx\ll\frac Xy\Bigl[X^2\frac{y^2}{X^2}\log^2(3qX)+\frac yX\,X\log^2(3qX)\Bigr]\ll yX\log^2(3qX).$$
非原始的な $\chi$ では、原始的な $\chi^*$ との差は $(x,x+y]$ の中の $p\mid q$ のべきからの寄与で、$y\le x$ なら各 $p$ につき高々 1 個、合計 $\le\log q$。∎

**補題 7 [導出].** 一般リーマン予想の下で、$(a,q)=1$、$q\le X$、$X\ge2$、$1\le y\le X$、$g(n)=\Lambda(n)e(an/q)-\mu(q)/\varphi(q)$ について
$$\int_X^{2X}\Bigl|\sum_{x<n\le x+y}g(n)\Bigr|^2dx\ll q\,y\,X\log^2(3qX).$$
*証明.* $(n,q)=1$ のとき $e(an/q)=\varphi(q)^{-1}\sum_\chi\tau(\bar\chi)\chi(an)$（$\tau$ は Gauss 和）。主指標では $\tau(\chi_0)=\mu(q)$。したがって
$$\sum_{x<n\le x+y}g(n)=\frac1{\varphi(q)}\sum_\chi\tau(\bar\chi)\chi(a)\bigl[f_\chi(x+y)-f_\chi(x)\bigr]+O(\log3q)$$
（誤差は $(n,q)>1$ の項と、区間の中の整数の個数と $y$ の差）。$|\tau(\bar\chi)|\le\sqrt q$ と Cauchy–Schwarz の不等式で、第 1 項の絶対値の 2 乗は $\le\frac q{\varphi(q)}\sum_\chi|f_\chi(x+y)-f_\chi(x)|^2$。補題 6 を $\varphi(q)$ 個の指標に使う。∎

（$a$ について平均すれば因子 $q$ は $q/\varphi(q)$ に下がりますが、下では個々の $a$ での評価が要るので、この弱い形を使います。）

**補題 8 [導出].** 補題 7 の仮定に加えて $1\le y\le X^{1/2}$ とし、$G(x,y)=\sum_{x<n\le x+y,\ 1\le n\le X}g(n)$ とすると
$\int_{-\infty}^\infty|G(x,y)|^2dx\ll q\,y\,XL^2$。
*証明.* $x_0=\max(y,q)$ とする。$x\in(x_0,X-y]$ は 2 進の区間 $[Z,2Z]$（$Z\ge x_0$、したがって $q\le Z$、$y\le Z$）に分けて補題 7 を尺度 $Z$ で使う。
$x\in(-y,x_0]$ と $x\in(X-y,X]$ では自明に $|G|\ll yL$ で、寄与は $\ll(y+q)\,y^2L^2\le2q\,yXL^2$（$y^2\le X$）。∎

## 4. Farey 分割と窓の上の評価

$S(\alpha)=\sum_{n\le X}\Lambda(n)e(n\alpha)$、$T(\beta)=\sum_{n\le X}e(n\beta)$（$|T(\beta)|\le\min(X,1/(2\|\beta\|))$）。$Q\ge2$ を整数とする。

**補題 9（弧の上の積分）[導出].** 一般リーマン予想の下で、$q\le Q$、$(a,q)=1$、$Q^2\le2X^{1/2}$、$R_{q,a}(\alpha)=S(\alpha)-\dfrac{\mu(q)}{\varphi(q)}T(\alpha-a/q)$ について
$$\int_{|\beta|\le1/(qQ)}|R_{q,a}(a/q+\beta)|^2d\beta\ll\frac{XL^2}Q .$$
*証明.* $R_{q,a}(a/q+\beta)=\sum_{n\le X}g(n)e(n\beta)$。補題 3 を $T=1/(qQ)$ で使うと、左辺は $\le\pi^2(qQ)^{-2}\int|G(x,qQ/2)|^2dx$。補題 8（$y=qQ/2$）から $\ll(qQ)^{-2}\cdot q\cdot qQ\cdot XL^2$。∎

**補題 10（Farey の弧）[文献：Hardy–Wright 3 章の事実から].** 位数 $Q$ の Farey 分数 $a/q$ ごとに、両隣との中間数（mediant）を端とする弧 $M(q,a)$ を取ると、$\mathbb R/\mathbb Z$ の分割になり、
(i) $\{|\alpha-a/q|<1/(2qQ)\}\subset M(q,a)\subset\{|\alpha-a/q|\le1/(qQ)\}$。特に各弧の長さは $1/Q^2$ 以上。
(ii) $\alpha\in M(q,a)$、$r/s\ne a/q$（$s\le Q$）なら $\|\alpha-r/s\|\ge1/(2sQ)$。
（隣り合う $a/q<a'/q'$ では $a'q-aq'=1$、$Q<q+q'\le2Q$ で、中間数は $a/q$ から $1/(q(q+q'))$ の距離。(ii) は弧が交わらないことから。）

模型：$\Lambda_Q(n)=\sum_{q\le Q}\dfrac{\mu(q)}{\varphi(q)}c_q(n)$、$\rho(n)=\Lambda(n)-\Lambda_Q(n)$（$n\le X$）、$P(\alpha)=\sum_{n\le X}\rho(n)e(n\alpha)$。
$\sum_{n\le X}\Lambda_Q(n)e(n\alpha)=\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}\sum_{b}^{*}T(\alpha-b/q)$ なので、$M(q,a)$ の上で
$$P=R_{q,a}-E_{q,a},\qquad E_{q,a}(\alpha)=\sum_{q'\le Q}\frac{\mu(q')}{\varphi(q')}\sum_{b/q'\ne a/q}^{*}T(\alpha-b/q').$$

**補題 11（ほかの山の裾）[導出].** $\alpha\in M(q,a)$ なら $|E_{q,a}(\alpha)|\ll Q^2$。
*証明.* $q'$ を止める。点 $b/q'$ は間隔 $1/q'$ で並び、$a/q$ 以外のものは補題 10 (ii) から $\alpha$ との距離が $1/(2q'Q)$ 以上。
両側のいちばん近い点の寄与は合わせて $\le2q'Q$、それ以外は $\le q'(1+\log q')$。$\sum_{q'\le Q}q'/\varphi(q')\ll Q$ で足す。∎

**補題 12（窓の上の評価）[導出].** 一般リーマン予想の下で、$H$ が整数、$Q=\lfloor\sqrt H\rfloor\ge2$、$H\le X^{2/5}$ なら、長さ $1/H$ の任意の区間 $W$ について
$$\int_W|P(\alpha)|^2d\alpha\ll\frac{XL^2}{\sqrt H}.$$
*証明.* 弧の長さは $1/Q^2\ge1/H$ 以上なので、$W$ と交わる弧は高々 3 個。各弧で $|P|^2\le2|R_{q,a}|^2+2|E_{q,a}|^2$。
補題 9 と 11 から $\int_W|P|^2\ll XL^2/Q+Q^4/H$。$Q^4/H\le H\le X^{2/5}$。∎

## 5. Fejér 核の不等式

**補題 13 [導出].** $F\in L^1(\mathbb R/\mathbb Z)$、$\hat F(h)=\int_0^1F(\alpha)e(-h\alpha)d\alpha$、$H$ が正の整数、$M=\sup_W\int_W|F|$（$W$ は長さ $1/H$ の区間）なら
$$\sum_{|h|\le H}|\hat F(h)|^2\le14\,H\,M\int_0^1|F| .$$
*証明.* $K(\theta)=\sum_{|h|<2H}(1-\tfrac{|h|}{2H})e(h\theta)=\tfrac1{2H}\bigl(\tfrac{\sin2\pi H\theta}{\sin\pi\theta}\bigr)^2\ge0$。$|h|\le H$ では重みが $1/2$ 以上なので
$\sum_{|h|\le H}|\hat F(h)|^2\le2\iint F(\alpha)\overline{F(\beta)}K(\alpha-\beta)\le2\int|F(\alpha)|\Bigl(\int|F(\beta)|K(\alpha-\beta)d\beta\Bigr)d\alpha$。
$K\le\min(2H,1/(8H\|\theta\|^2))$。円周を長さ $1/H$ の区間 $W_j$ に分けると、$\alpha$ の区間から $d\ge2$ 個離れた区間では $K\le H/(8(d-1)^2)$。
内側の積分は $\le M\,(3\cdot2H+2\sum_{d\ge2}H/(8(d-1)^2))\le7HM$。∎

## 6. 主項

**補題 14 [導出].** $1\le h\le X$ で
$$\sum_{n\le X-h}\Lambda_Q(n)\Lambda_Q(n+h)=\lfloor X-h\rfloor\,\mathfrak S_Q(h)+O(Q^4),\qquad\mathfrak S_Q(h)=\sum_{q\le Q}\frac{\mu(q)^2c_q(h)}{\varphi(q)^2},$$
また $\sum_{n\le X}\Lambda_Q(n)^2=\lfloor X\rfloor\sum_{q\le Q}\mu(q)^2/\varphi(q)+O(Q^4)$。
*証明.* 展開すると $\sum_{q,q'}\frac{\mu(q)\mu(q')}{\varphi(q)\varphi(q')}\sum_{a,a'}^{*}e(a'h/q')\sum_{n\le X-h}e(n(a/q+a'/q'))$。
$a/q+a'/q'\in\mathbb Z$ となるのは $q=q'$、$a'\equiv-a$ のときだけで、主項を与える。それ以外では $\|a/q+a'/q'\|\ge1/(qq')$ で、内側の和は $\le qq'/2$。∎

**補題 15 [導出].** $|\mathfrak S(h)-\mathfrak S_Q(h)|\ll3^{\omega(h)}/Q$、$|\mathfrak S_Q(h)|\ll\log\log(3h)$。したがって $\sum_{h\le H}|\mathfrak S(h)-\mathfrak S_Q(h)|^2\ll H(\log2H)^8/Q^2$。
*証明.* 平方因子のない $q$ では $|c_q(h)|=\varphi((q,h))$。$q=dm$、$d=(q,h)$ と書くと項は $1/(\varphi(d)\varphi(m)^2)$。
$\sum_{m>Y}\varphi(m)^{-2}\ll\min(1,1/Y)$ から、裾は $\ll Q^{-1}\sum_{d\mid h}\mu(d)^2d/\varphi(d)\le3^{\omega(h)}/Q$。最後は $\sum_{h\le H}9^{\omega(h)}\ll H(\log2H)^8$。∎

## 7. 交差項

**補題 16 [導出].** 一般リーマン予想の下で、$1\le h\le X$、$2\le Q\le X^{1/2}$ について
$$\Bigl|\sum_{n\le X-h}\Lambda_Q(n)\rho(n+h)\Bigr|+\Bigl|\sum_{n\le X-h}\rho(n)\Lambda_Q(n+h)\Bigr|\ll Q^{3/2}X^{1/2}L^2+Q^3 .$$
*証明.* $A_{q,a}(Y)=\sum_{m\le Y}\rho(m)e(am/q)$ と置く（$q\le Q$、$(a,q)=1$、$Y\le X$）。
- $\Lambda$ の部分：補題 7 の証明と同じ指標の分解と、補題 2 の $\psi(Y,\chi)=\delta_\chi Y+O(\sqrt Y\log^2(qY))$ から、$\sum_{m\le Y}\Lambda(m)e(am/q)=\frac{\mu(q)}{\varphi(q)}Y+O(\sqrt{qX}L^2)$。
- $\Lambda_Q$ の部分：$\sum_{m\le Y}\Lambda_Q(m)e(am/q)=\sum_{q'\le Q}\frac{\mu(q')}{\varphi(q')}\sum_b^{*}\sum_{m\le Y}e(m(a/q+b/q'))$。$(q',b)=(q,-a)$ の項が $\frac{\mu(q)}{\varphi(q)}\lfloor Y\rfloor$。
  それ以外は $\|a/q+b/q'\|\ge1/(qq')$ で、$q'$ ごとに点が間隔 $1/q'$ で並ぶので、和は $\le qq'+q'(1+\log q')$。合計 $\ll qQ+Q\log2Q$。

よって $A_{q,a}(Y)\ll\sqrt{qX}L^2+Q^2$。交差項は
$\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}\sum_a^{*}e(-ah/q)\bigl[A_{q,a}(X)-A_{q,a}(h)\bigr]$ と $\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}\sum_a^{*}e(ah/q)A_{q,a}(X-h)$ なので、$\ll\sum_{q\le Q}(\sqrt{qX}L^2+Q^2)$。∎

## 8. 定理 1 の証明

$H$ を整数、$4\le H\le X^{2/5}$、$Q=\lfloor\sqrt H\rfloor$ とする。$\Lambda=\Lambda_Q+\rho$ を代入して
$$r(h)=\underbrace{\sum_{n\le X-h}\Lambda_Q(n)\Lambda_Q(n+h)}_{\text{主項}}+\underbrace{\sum_{n\le X-h}\bigl[\Lambda_Q(n)\rho(n+h)+\rho(n)\Lambda_Q(n+h)\bigr]}_{\text{交差項}}+\underbrace{\sum_{n\le X-h}\rho(n)\rho(n+h)}_{\rho\rho(h)} .$$

1. 補題 14、15、16 から、$1\le h\le H$ で
   $$r(h)-\mathfrak S(h)X=\rho\rho(h)+O\Bigl(\frac{X\,3^{\omega(h)}}{\sqrt H}\Bigr)+O\bigl(H^2+H^{3/4}X^{1/2}L^2\bigr).$$
2. $\rho$ は実数値なので $\rho\rho(h)=\int_0^1|P(\alpha)|^2e(-h\alpha)d\alpha$。補題 13 を $F=|P|^2$ に使う。
   補題 12 から $M\ll XL^2/\sqrt H$。$\int_0^1|P|^2=\sum_{n\le X}\rho(n)^2\le2\sum\Lambda(n)^2+2\sum\Lambda_Q(n)^2\ll XL$（補題 14）。よって
   $$\sum_{1\le h\le H}\rho\rho(h)^2\ll H\cdot\frac{XL^2}{\sqrt H}\cdot XL=H^{1/2}X^2L^3 .$$
3. 残りの項の 2 乗の和：$\frac{X^2}{H}\sum_{h\le H}9^{\omega(h)}\ll X^2(\log2H)^8\ll H^{1/2}X^2$、$H\cdot H^4\le X^2$、$H\cdot H^{3/2}XL^4\le H^{1/2}X^2L^3$（$H\le X^{2/5}$ から）。

合わせて定理 1。系 2 は Chebyshev の不等式（偶数の $h$ で $\mathfrak S(h)\ge1.32$）。∎

指数の出どころ：$L^3$ は「短い区間の 2 乗平均の $L^2$」×「$\sum\rho^2\approx XL$ の $L$」。$H^{1/2}$ は $H/Q$ で、$Q=\sqrt H$ が弧の幅と窓の幅をつり合わせる選び方です。

## 9. 数値での検算 [検算]

`checks/prime_pairs_average_proof_check.py`。一般リーマン予想そのものは確かめられませんが、分解の恒等式と、各補題の不等式の向き・大きさを小さい $X$ で確かめました。

| 項目 | $X=2\times10^5$、$H=400$、$Q=20$ | $X=2\times10^6$、$H=2500$、$Q=50$ |
|---|---|---|
| 恒等式 $r=$ 主項 $+$ 交差項 $+\rho\rho$ の残差 | $1.7\times10^{-8}$ | $8.5\times10^{-7}$ |
| $\lvert\text{主項}-(X-h)\mathfrak S_Q(h)\rvert$ の最大（上界 $Q^4/2$） | 24（80000） | 91（$3.1\times10^6$） |
| $\lvert\mathfrak S-\mathfrak S_Q\rvert\,Q/3^{\omega(h)}$ の最大 | 0.68 | 0.64 |
| 交差項の最大（$X$ との比） | 1281（0.6%） | 7845（0.4%） |
| 弧の上の $\int\lvert R_{q,a}\rvert^2$ の最大 ÷ $(XL^2/Q)$ | 0.098 | 0.081 |
| 窓の上の $\int\lvert P\rvert^2$ の上限 $M$ ÷ $(XL^2/Q)$ | 0.0044 | 0.0014 |
| $\sum_h\rho\rho(h)^2$ ÷ $(14HM\lVert P\rVert^2)$（補題 13） | 0.0014 | 0.0008 |
| $r(h)<\mathfrak S(h)X/2$ となる偶数 $h$ | 0 個 | 0 個 |
| $\max_h\lvert r(h)-\mathfrak S(h)X\rvert/X$ | 0.047 | 0.024 |

検算の途中で、スクリプトの側の位相の因子 $e(-a/q)$ の付け忘れが 1 件ありました（弧の積分が $q=2$ で大きく出て気づき、直しました。証明の式には影響しません）。

## 10. 例外の集合の構造（正定値性）[導出]

誤差 $\rho\rho(h)$ は、非負の関数 $|P|^2$ の Fourier 係数なので、$h$ について正定値です：任意の実数 $w_k$ で
$$\sum_{k,l}w_kw_l\,\rho\rho(k-l)=\int_0^1|P(\alpha)|^2\Bigl|\sum_kw_ke(k\alpha)\Bigr|^2d\alpha\ge0 .$$
$w$ を $\{0,2,\dots,2(m-1)\}$ の指示関数にとると
$$2\sum_{j=1}^{m-1}(m-j)\,\rho\rho(2j)\ \ge\ -m\sum_{n\le X}\rho(n)^2\approx-mX\log(X/Q).$$
$\rho\rho(2j)\approx r(2j)-\mathfrak S(2j)X$ で、$\mathfrak S(2j)$ の平均は 2 なので $\sum_{j<m}(m-j)\mathfrak S(2j)\approx m^2$ [記憶]。したがって
$$\sum_{j=1}^{m-1}(m-j)\,r(2j)\ \gtrsim\ X\Bigl(m^2-\tfrac m2\log(X/Q)\Bigr).$$
右辺が正になるのは $m>\tfrac12\log(X/Q)$ のときです。

- これは「$2,4,\dots,2m-2$ の全てで素数の対がない、ということは起きない（$m$ が $\tfrac12\log(X/Q)$ を超えれば）」という制約で、Bombieri–Davenport の方法（素数の小さい間隔）と同じ原理です [記憶]。
  $Q$ を $X^{1/2-\varepsilon}$ まで取れば、間隔 $(\tfrac12+\varepsilon)\log X$ 以下の素数の対の存在になります。
- 窓の長さが $\log X$ 程度以上でないと何も出ません。固定した $h$（たとえば 2）が例外になれない、という制約は出ません。
- この種の主張は Goldston–Pintz–Yıldırım と Maynard の結果（有界な間隔）に既に追い越されています。

判定：正定値性から出る制約は既知の原理で、ずれ 2 には届きません。

## 11. 証明の状態

- 自分で書いて確かめた部分：補題 3〜16 と 8 節の組み立て。
- 記憶による引用に頼った部分：補題 1、2（Davenport の教科書の標準的な結果）、補題 10 の Farey 分数の性質、補題 15 の 2 つの平均値、Gauss 和の評価 $|\tau(\chi)|\le\sqrt q$。
- 文献の訂正との照合：Kaczorowski–Perelli–Pintz の証明の誤り（区間の端での切れ）は、補題 8 の端の範囲に当たり、$y\le X^{1/2}$ の下で自明な評価で処理済みです（0 節）。
  Languasco–Perelli の和の版の組み立て（劣弧の積分を「$H\cdot X\log X\cdot$ 弧の上の積分の最大」で抑える）は、補題 12、13 と同じ形です [文献、要約]。
- 未確認：第三者による検証。
- 範囲：$H\le X^{2/5}$。$H$ が小さい側は制限なし（ただし主張が意味を持つのは $H\gg L^6$）。

## 12. 次の候補

1. **検証を重ねる。** 補題 1、2 を原典で照合する。証明を別の読み手（人または別の検証用の実行）に通す。
2. **固定したずれへの距離を、この枠組みの中で正確に書く。** 定理 1 は $\rho\rho(h)$ の 2 乗平均の評価で、$h=2$ には $\rho\rho(2)\ge-(1-\delta)\mathfrak S(2)X$ という 1 点の片側評価が要ります。
   docs/26 の $Q_2$ と同じ対象で、ここが偶奇の障害の位置です。

## 出典

- J. Kaczorowski, A. Perelli, J. Pintz, Monatsh. Math. 116 (1993), 275–282（要旨）
- A. Languasco の概説（Goldbach 数の例外集合。該当箇所を要約で確認）
- A. Languasco, A. Perelli, A pair correlation hypothesis and the exceptional set in Goldbach's problem, Mathematika 43 (1996), 349–361（訂正の記述を要約で確認）
- A. Languasco, A. Perelli, On Linnik's theorem on Goldbach numbers in short intervals and related problems, Ann. Inst. Fourier 44 (1994)（Selberg の評価 $J(N,H)\ll NHL^2$ の引用を確認）
- P. X. Gallagher, A large sieve density estimate near $\sigma=1$, Invent. Math. 11 (1970)；B. Saffari, R. C. Vaughan, Ann. Inst. Fourier 27 (1977) [記憶]
- H. Davenport, Multiplicative Number Theory [記憶]
