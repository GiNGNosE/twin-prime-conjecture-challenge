# 41. $\omega(p+2)$ と $\Omega(p+2)$ の法 $m$ での均等分布：条件つきの定理（2026-12-05）

出どころの印：[文献] 論文の本文で確認、[導出] こちらで書いた証明、[検算] 数値で確認、[記憶] 記憶による引用、[見立て] 未検証の判断。
記号は docs/40 と同じです：$L=\log x$、$\log_2x=\log\log x$、印の帯 $\mathcal P_i$、$V_i$、$\mathcal A$、$Z=\exp(L^{0.24})$、$\mathfrak S(u)=2C_2\prod_{q\mid u,\,q>2}\frac{q-1}{q-2}$、LWW は Lü–Wang–Wu（arXiv:2610.20242v2）、(H) は LWW の命題 4.2 と命題 5.3。
重み $W(n)=\prod_{i=1}^K\rho^{\omega_i(n)-1}\omega_i(n)/V_i$（$\omega_i(n)$ は $n$ を割る $\mathcal P_i$ の素数の個数、$0<\rho<1$）は LWW (2.13) のものです。検算は `checks/exact_k_shifted_primes.py`。

docs/40 §9 の 1 の結果です。

**結論**

1. **条件つきの定理が出ました**（1 節）。(H) が正しければ、$|z|\le1$、$z\ne1$ の複素数 $z$ について
$$\sum_{p\le x}z^{\Omega(p+2)}=o(\pi(x)),\qquad\sum_{p\le x}z^{\omega(p+2)}=o(\pi(x)).$$
したがって各 $m\ge2$ と各 $r$ について、$\Omega(p+2)\equiv r\pmod m$ となる素数の密度は $1/m$ です。$\omega$ でも同じです。$m=2$ が LWW の定理 2 の型です。
2. 重み $W$ つきの和には、主項つきの等式が出ます（(T′)、誤差は任意の $\log$ のべき）。重みを外す段で速さが落ち、重みなしの形は $o(\pi(x))$ どまりです。
3. 新しく書いたのは、重み $W$ と一般の $f$ を入れた第 1 種の和の計算（命題 B′）と、主項が $o(x)$ であること（補題 M）です。偶奇の壁を越える部分は docs/40 と同じく LWW の第 2 種の和の評価で、**その証明は検証していません。**
4. LWW の注意 1（一般の乗法的関数にも「おそらく使える」）を、$z^{\Omega}$ と $z^{\omega}$ について実行した形です。$\mu$ の場合と違うのは、$f$ の平均が 0 でないので第 1 種の和に主項が残る点です。

（追記 2026-12-05：定理 B は docs/43 の定理 D の系として、Granville–Shao の定理、補題 S、補題 H、LWW の命題 2.3 を使わずに出直しました。概略しか書いていない補題 S に依存しない点で、docs/43 の証明を正とします。この文書に残る固有の内容は、重み $W$ つきの等式 (T′) です。）

## 1. 主張

**定理 B**（(H) の下で）[導出]。$z\in\mathbb C$、$|z|\le1$、$z\ne1$ とし、$f=z^{\Omega}$ または $f=z^{\omega}$ とする。

(a) LWW (2.13) の重み $W$（帯の個数 $K$ は (H) が要求するもの）と任意の $A>0$ について
$$\sum_{x<p\le2x}\log p\ f(p+2)\,W(p+2)=\sum_{\substack{x+2<u\le2x+2\\ u\ \text{奇数}}}f(u)\,W(u)\,\mathfrak S(u)+O_A\bigl(xL^{-A}\bigr).\tag{T′}$$

(b) $\displaystyle\sum_{p\le x}f(p+2)=o(\pi(x))$。

**系**。(H) の下で、各 $m\ge2$ と $0\le r<m$ について
$$\lim_{x\to\infty}\frac{\#\{p\le x:\ \Omega(p+2)\equiv r\pmod m\}}{\pi(x)}=\frac1m,$$
$\omega$ についても同じ。（$z=e(j/m)$、$1\le j<m$ に (b) を使い、指標の直交性で出ます。）

小さい数での様子 [検算]。$10^7<p\le2\cdot10^7$ の素数を $\log p$ の重みで数えると、$\omega(p+2)$ を 3 で割った余り $0,1,2$ の割合は $0.3743,\ 0.2924,\ 0.3333$、$\Omega(p+2)$ では $0.3406,\ 0.3100,\ 0.3494$ です。$\tfrac13$ にはまだ遠く、収束は $\log x$ のべきの速さでしか期待できません。同じ範囲の奇数 $u$ を $\mathfrak S(u)$ の重みで数えた模型の値は $0.3731,\ 0.2929,\ 0.3341$ と $0.3395,\ 0.3105,\ 0.3500$ で、素数の側と $0.002$ 以内で一致します（7 節）。

## 2. (T′) の証明

$F(n)=f(n+2)W(n+2)$ とし、docs/40 §3.1 の Vaughan の恒等式 $\sum\Lambda(n)F(n)=T_1-T_2+T_3+O(Z)$ を使います。

### 2.1 第 2 種の和（(H) から）

$u=mn+2$ が印の素数の 2 乗で割れないとき、$u=ah$（$a\in\mathcal A$、$(a,h)=1$）と書く仕方は $\prod_i\omega_i(u)$ 通りで、$f(u)=z^Kf(h)$、$\prod_i\rho^{\omega_i(u)-1}=\rho^{\omega_{\rm 印}(h)}$（$\omega_{\rm 印}$ は印の素因数の個数）。したがって
$$f(u)W(u)=z^K\prod_i\frac1{V_i}\sum_{\substack{a\in\mathcal A,\ a\mid u\\ (a,u/a)=1}}f(u/a)\,\rho^{\omega_{\rm 印}(u/a)}.$$
印の素数の 2 乗で割れる $u$ の寄与と、条件 $(a,h)=1$ を外す誤差は、LWW の (4.5) の前の評価と同じく $O(XL^{C}\exp(-L^{1/20}))$ [文献＋導出]。$\gamma(h)=z^Kf(h)\rho^{\omega_{\rm 印}(h)}$ は $|\gamma|\le1$ なので、docs/40 §3.2 のとおり $h$ についてコーシーの不等式をかけて $|T_Y|^2\ll(X/Y)Q_Y$、(H) から $T_3(F)\ll_AxL^{-A}$。

### 2.2 第 1 種の和 [導出]

**仮定 BV($f$)**：任意の $A$ について
$$\sum_{m\le x^{0.41}}\max_{(c,m)=1}\max_{y\le3x}\Bigl|\sum_{\substack{t\le y\\ t\equiv c\ (m)}}f(t)-\frac1{\varphi(m)}\sum_{\substack{t\le y\\ (t,m)=1}}f(t)\Bigr|\ll_AxL^{-A}.$$
（3 節で $f=z^\Omega,z^\omega$ について確かめます。）

**命題 B′**。$f$ が乗法的、$|f|\le1$、全ての素数 $p$ で $f(p)=z$ で、BV($f$) を満たせば
$$T_1(F)-T_2(F)=\sum_{\substack{x+2<u\le2x+2\\ u\ \text{奇数}}}f(u)W(u)\mathfrak S(u)+O_A(xL^{-A}).$$

証明。docs/40 の命題 B の証明との違いは、$G=fW$ について BV($G$) を仮定する代わりに、$W$ を約数の和に直してから BV($f$) を使う点だけです。$T_2$ で書きます（$T_1$ は同じ）。

(i) $k$ の篩の打ち切りは docs/40 §3.3 (i) のまま（$|F|\ll1$ だけを使う）。

(ii) $W$ を約数の和に直す（LWW (3.5)〜(3.6)）[文献]。$R_0=\lceil10\log L\rceil$ として
$$W(u)=\sum_{d\mid u}c'_d+O\Bigl(\sum_{d\mid u}e_d\Bigr),\qquad\sum_d\frac{|c'_d|}{d}\ll1,\quad e_d\ge0,\quad\sum_d\frac{e_d}{d}\ll\frac1{R_0!},$$
$d$ は印の素数の相異なる積で $d\le x^{o(1)}$。誤差の項の寄与は $\ll xL^3/R_0!+x^{2/5+o(1)}\ll xL^{-A}$。

(iii) $m=2qr$、$c=qr+2$ とする。$d$ の素因数は印で、$q$ とも $r$ とも互いに素な場合だけが残ります（$p\mid r\mid k$ かつ $p\mid qk+2$ なら $p\mid2$）。内側の和は
$$\sum_{\substack{u\in I,\ u\equiv c\ (m)\\ d\mid u}}f(u)=z^{\omega(d)}\sum_{\substack{v\in I/d\\ v\equiv c\bar d\ (m)}}f(v)+O\Bigl(\sum_{p\mid d}\Bigl(\frac{x}{dmp}+1\Bigr)\Bigr).$$
誤差は $(d,v)>1$ となる $v$ の分で、$f=z^\Omega$ なら 0 です。合計は $\ll xL^{C}\exp(-L^{0.1})+x^{2/5+o(1)}$。

(iv) BV($f$) を長さ $\ge x^{1-o(1)}$、法 $m\le x^{2/5+o(1)}$ で使う。誤差は $\sum_d|c'_d|\,(x/d)L^{-A+1}\ll xL^{-A+1}$。主項を $u$ の和に戻すと（(iii) を逆にたどる）
$$T_2=\sum_{q,r}\varpi_qR_Z(q)\mu(r)\frac1{\varphi(2qr)}\sum_{\substack{u\in I\\ (u,2qr)=1}}f(u)\sum_{d\mid u}c'_d+O(xL^{-A}),$$
$\sum_{d\mid u}c'_d$ を $W(u)$ に戻す誤差は $\ll L^{2}\,x/R_0!$。

(v) 以下は docs/40 §3.3 の (ii) 後半〜(v) と同じ：$T_2=\sum_uf(u)W(u)A_2(u)v(u)+O(xL^{-A})$、$T_1$ も同様で、補題 E と $v_\infty C=\mathfrak S$ から結論が出ます。∎

2.1 と命題 B′ から (T′)。

## 3. BV($f$)

**$f=z^{\Omega}$**。[Granville & Shao 2018](https://doi.org/10.1017/fms.2018.14) の定理 1.1(b)：$f$ が類 $\mathcal C$（有界な完全乗法的関数を全て含む）に属し、$f\cdot1_{\mathcal P}$ が Bombieri–Vinogradov の仮定を満たし、$f$ が Siegel–Walfisz の条件を満たすなら、$f$ は Bombieri–Vinogradov の仮定
$$\sum_{q\le\sqrt x/(\log x)^B}\max_{(a,q)=1}\Bigl|\sum_{\substack{n\le x\\ n\equiv a\ (q)}}f(n)-\frac1{\varphi(q)}\sum_{\substack{n\le x\\ (n,q)=1}}f(n)\Bigr|\ll_A\frac{x}{(\log x)^A}$$
を満たす [文献：原文で定理と定義を確認。証明は読んでいない]。$z^\Omega\cdot1_{\mathcal P}=z\cdot1_{\mathcal P}$ なので、最初の条件は素数についての Bombieri–Vinogradov の定理です。

**補題 S**（$z^\Omega$ の Siegel–Walfisz の条件）。$|z|\le1$、$q\le(\log x)^A$、$\chi$ を法 $q$ の主指標でない指標とすると $\sum_{n\le x}\chi(n)z^{\Omega(n)}\ll_Ax\exp(-c_A\sqrt{\log x})$。

証明の素描 [記憶と導出：古典的な論法。この形の主張を文献で確認していない]。$\sum\chi(n)z^{\Omega(n)}n^{-s}=L(s,\chi)^z\,e^{h(s)}$、$h(s)=\sum_p\sum_{k\ge2}(z^k-z)\chi(p)^kp^{-ks}/k$ は $\mathrm{Re}\,s\ge\tfrac34$ で有界。$L(s,\chi)$ の零点のない領域（Siegel の定理を含む）の中で $|\log L(s,\chi)|\ll\log\log(q(|t|+2))+\log\frac1{|s-\beta_1|}$ なので $L^z$ は $\log$ のべきで抑えられ、Perron の公式で積分路を移すと結論が出ます。$z=-1$ がリウヴィル関数についての古典的な場合です。

区間についての最大値は、$y$ を間隔 $x/L^{A'}$ の点に丸め、端数を自明に評価して得ます（法が $x^{0.41}$ 以下なので、端数の合計は $\ll xL^{-A'+1}$）。以上で BV($z^\Omega$)。

**$f=z^{\omega}$**。$z^{\omega}=z^{\Omega}*\kappa$、$\kappa$ は乗法的で $\kappa(p)=0$、$\kappa(p^j)=z(1-z)$（$j\ge2$）[導出：$(1-zX)\bigl(1+\frac{zX}{1-X}\bigr)=1+\frac{z(1-z)X^2}{1-X}$]。$\kappa$ の台は「全ての素因数が 2 乗以上で入る数」で、$|\kappa(w)|\le2^{\omega(w)}$。$w\le L^{4A}$ には BV($z^\Omega$) を長さ $y/w$ で使い、$w>L^{4A}$ は $\sum_{w>W_0}|\kappa(w)|/w\ll W_0^{-1/2+\varepsilon}$ と自明な評価で処理すると BV($z^\omega$) が出ます。

## 4. 主項は $o(x)$ [導出]

**補題 H**。$f$ は乗法的、$|f|\le1$、全ての素数で $f(p)=z$、$z\ne1$。$D\ge1$、$s(D)=\sum_{p\mid D}1/p$ とすると、$w\ge3$ で
$$\Bigl|\sum_{t\le w,\ (t,D)=1}f(t)\Bigr|\ll w\Bigl[(1+m(w))e^{-m(w)}e^{s(D)}+(\log w)^{-1/2}\Bigr],$$
$$m(w)=\min\bigl\{(1-\mathrm{Re}^+z)\log_2w,\ \log_2w-\log_3w\bigr\}-C_0\ \to\infty .$$

証明。Halász の定理の Montgomery–Tenenbaum の形 [記憶]：有界な乗法的関数 $g$ と $T\ge1$ について $\sum_{t\le w}g(t)\ll w(1+M)e^{-M}+w/\sqrt T$、$M=\min_{|\tau|\le T}\sum_{p\le w}(1-\mathrm{Re}\,g(p)p^{-i\tau})/p$。$g=f\cdot1_{(\cdot,D)=1}$、$T=\log w$ に使います。$p\mid D$ の項は $1/p$ になるので $M\ge M_1-s(D)$、$M_1$ は $D=1$ の値。$M_1$ の下界：$\sum_{p\le w}p^{-1-i\tau}=\log\zeta(1+\tfrac1{\log w}+i\tau)+O(1)$ [記憶]。$|\tau|\le1$ では実部が $\log\frac1{|1/\log w+i\tau|}+O(1)\le\log_2w+O(1)$、虚部は有界なので $\sum_p\mathrm{Re}(zp^{-i\tau})/p\le\mathrm{Re}^+z\,\log_2w+O(1)$。$1\le|\tau|\le\log w$ では $|\log\zeta|\le\log_2(|\tau|+2)+O(1)\le\log_3w+O(1)$ [記憶]。∎

**補題 M**。$f=z^\Omega$ または $z^\omega$、$z\ne1$ のとき $\displaystyle\sum_{x<u\le2x,\ u\ \text{奇数}}f(u)W(u)\mathfrak S(u)=o(x)$。

証明。(i) $W$ を $W_R=\sum_{d\mid u}c_d$（$R=\lceil\log L\rceil$）に替える。LWW (2.20) より $\sum_{u\le3x}|W-W_R|\ll x/R!$、$\mathfrak S(u)\ll\log_2x$ なので誤差は $o(x)$。$\sum_d|c_d|/d\ll1$、$d$ は印の積で $d\le x^{o(1)}$。

(ii) $u=dv$。$(d,v)>1$ の項は $o(x)$。$(d,v)=1$ なら $f(u)\mathfrak S(u)=z^{\omega(d)}\prod_{p\mid d}\frac{p-1}{p-2}\cdot f(v)\mathfrak S(v)$。したがって、$y\ge x^{1/2}$ と印の積 $d$ について一様に
$$\sum_{v\le y,\ (v,2d)=1}f(v)\mathfrak S(v)=o(y)\tag{4.1}$$
を示せば足ります。

(iii) $\mathfrak S(v)=2C_2\sum_{e\mid v}\theta(e)$（$e$ は奇数で平方因子なし、$\theta(e)=\prod_{p\mid e}\frac1{p-2}$）。$v$ のうち $e$ の素数だけからなる部分を $e'$ とすると
$$\sum_{v\le y,\ (v,2d)=1}f(v)\mathfrak S(v)=2C_2\sum_{(e,d)=1}\theta(e)\sum_{e\mid e'\mid e^\infty}f(e')\sum_{\substack{w'\le y/e'\\ (w',2de)=1}}f(w').$$
$e'\le\sqrt y$ の部分に補題 H を使うと、$e^{s(2de)}\le e^{1/2+o(1)}\prod_{p\mid e}e^{1/p}$、$\sum_{e'}1/e'=\prod_{p\mid e}\frac1{p-1}$、
$$\sum_e\theta(e)\prod_{p\mid e}\frac{e^{1/p}}{p-1}\le\prod_{p>2}\Bigl(1+\frac{e^{1/p}}{(p-2)(p-1)}\Bigr)<\infty$$
なので寄与は $\ll y\,[(1+m(\sqrt y))e^{-m(\sqrt y)}+(\log y)^{-1/2}]=o(y)$。$e'>\sqrt y$ の部分は収束する級数の裾で $o(y)$。∎

速さ：補題 M の $o(x)$ は $x(\log x)^{-(1-\mathrm{Re}^+z)+o(1)}$ 程度です（$z$ が 1 に近いと遅い）。

## 5. 重み $W$ を外す（(b) の証明）

LWW 命題 2.3 [文献：原文で確認]：互いに交わらない帯の組 $b$ 個から作った重み $W_1,\dots,W_b$ と、その平均値 $m_j\gg1$ について
$$\frac1x\sum_{x<p\le2x}\log p\Bigl(\frac1b\sum_{j=1}^b\frac{W_j(p+2)}{m_j}-1\Bigr)^2\le\frac{C_{K,\rho}}{b}+o(1).$$
コーシーの不等式と、各 $j$ についての (T′) と補題 M から
$$\Bigl|\sum_{x<p\le2x}\log p\,f(p+2)\Bigr|\le x\sqrt{\frac{C_{K,\rho}}b+o(1)}+\frac1b\sum_{j}\frac1{m_j}\Bigl|\sum_{x<p\le2x}\log p\,f(p+2)W_j(p+2)\Bigr|=x\sqrt{\frac{C_{K,\rho}}b+o(1)}+o(x).$$
$b$ を固定して $x\to\infty$、その後 $b\to\infty$。2 進の区間で足し、部分和で $\log p$ を外すと (b)。∎

帯は指数 $\tfrac1{10}<a<\tfrac15$ の範囲に $\log_2x$ の定数倍個しか取れないので、この外し方で得られる速さはせいぜい $(\log_2x)^{-1/2}$ です（LWW の注意 2 と同じ事情）。

## 6. 位置づけと未確認の点

- **依存**：(H)（LWW の命題 4.2・5.3、未検証）。Granville–Shao の定理 1.1(b)（主張は確認、証明は未読）。補題 S（古典的な論法の素描）。Halász–Montgomery–Tenenbaum の定理と $\log\zeta$ の評価（記憶）。LWW 命題 2.3 と (2.20)、(3.5)〜(3.6)（原文で確認）。
- **新しい部分**：命題 B′、補題 M、(T′) の形。
- **既にあるもの**：$m=2$ の場合の型（LWW 定理 2）。LWW の注意 1 は一般の $f$ への拡張を予告しています。検索した範囲（docs/39 §9）では、法 $m$ での均等分布を述べた文献は見つかっていません。
- **範囲**：$f$ が印の素数の上で一定値 $z$ を取ることを使っています。素数ごとに値が変わる $f$（指標をかけたものなど）には、このままでは使えません。

## 7. 検算

`python3 checks/exact_k_shifted_primes.py`（約 5 秒）の出力から [検算]。$10^7<p\le2\cdot10^7$、素数の側は $\log p$ の重み、模型は奇数 $u$ に $\mathfrak S(u)$ の重み。主項の式の確認で、(H) の証拠ではありません。

| | 素数の側 | 模型 |
|---|---|---|
| $\omega$ を 2 で割った余り 0, 1 | 0.4984, 0.5016 | 0.4998, 0.5002 |
| $\omega$ を 3 で割った余り 0, 1, 2 | 0.3743, 0.2924, 0.3333 | 0.3731, 0.2929, 0.3341 |
| $\omega$ を 4 で割った余り 0, 1, 2, 3 | 0.2124, 0.1309, 0.2860, 0.3707 | 0.2128, 0.1309, 0.2870, 0.3694 |
| $\Omega$ を 2 で割った余り 0, 1 | 0.4985, 0.5015 | 0.4999, 0.5001 |
| $\Omega$ を 3 で割った余り 0, 1, 2 | 0.3406, 0.3100, 0.3494 | 0.3395, 0.3105, 0.3500 |
| $\Omega$ を 4 で割った余り 0, 1, 2, 3 | 0.2196, 0.1904, 0.2789, 0.3110 | 0.2201, 0.1904, 0.2797, 0.3098 |

$x=10^8$ の同じ計算はメモリ不足（8 GB）で止まったので、載せていません。

## 8. 次

1. **(H) の検証**。docs/40 と docs/41 の 2 つの定理は、LWW の命題 4.2 にかかっています。証明（§4.2〜§4.8、付録 A）を読んで、少なくとも構造と、数値で確かめられる部分（付録 A の数え上げ、状態の遷移の数）を確認する。
2. **個数の漸近式（局所極限定理）**。帯の指数についての一様性が要る（docs/40 §9 の 2）。これも 1 の中で分かる。
3. Brun 定数（docs/39 §5）は独立に進められる。
