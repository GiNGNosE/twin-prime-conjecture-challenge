# p+2 版で変わる箇所

原稿（*Prime Predecessors with an Even Number of Prime Factors*）は、重み $A(u)$ をもつ $u$ について
$N_u=2u+1$ が素数になることを示します。ここでは同じ重みのまま

$$N_u = u-2$$

に置き換えます。$u=p+2$、$p=N_u$ です。原稿の重みでは $u$ は奇数で $\Omega(u)$ は奇数なので、
$N_u$ が素数なら $\lambda(p+2)=-1$ です。

以下、節ごとに変更点だけを書きます。記号は原稿に合わせています。

## 1. Type II 評価（原稿 05 節）

対象は $\sum_{mn=u-2}\alpha_m\beta_n A(u)\Psi(u/x)$ です。$u=e\,h$ と割り当てると

$$mn = eh-2 .$$

同じ $(e,n)$ をもつ 2 つの解 $(m,h)$、$(m',h')$ について：

| | 原稿（$mn=2eh+1$） | p+2 版（$mn=eh-2$） |
|---|---|---|
| 互いに素 | $(n,2e)=1$ | $e$ が奇数なので $(n,e)=1$ |
| 差 | $m'-m=2ek$、$h'-h=kn$ | $m'-m=ek$、$h'-h=kn$ |
| 行列式 | $mh'-m'h=k$ | $mh'-m'h=-2k$ |
| 相関のずれ | $k$ | $2k$（常に 4 の倍数） |
| 合同条件 | $m'\equiv m \pmod{2\lvert k\rvert}$ | $m'\equiv m \pmod{\lvert k\rvert}$ |
| 逆向き | $e=(m'-m)/(2k)$、$n=(2eh+1)/m$ | $e=(m'-m)/k$、$n=(eh-2)/m$ |
| 対角項 | $\sum\tau(v)\tau(v-1)^3$ | $\sum\tau(v)\tau(v+2)^3$ |

- 相関定理はずれ $0<\lvert k\rvert\le L^C$ に偶奇や整除の条件を課していないので、ずれ $2k$ にもそのまま使えます。
- 変数変換（互いに素、$k$ の存在と一意性、逆向きの復元）は Lean で確認済みです：`lean/TwinPrimeChallenge/P2/Reduction.lean`。
- 割り当て、Fourier による分離、Cauchy–Schwarz、端の関数の同定は、原稿の段落がそのまま通ります。

## 2. 合同式の分布（原稿 06 節）

$$r(d)=\sum_{d\mid u-2}a_x(u)-\frac{X_A}{\varphi(d)}\qquad(d\ \text{は奇数、平方因子なし})$$

- 剰余類が $u\equiv-1/2$ から $u\equiv 2 \pmod d$ に変わるだけです。
- 証明（指標による展開、大きなふるい、Siegel–Walfisz）は剰余類の値に依存しません。

## 3. 素数の抽出（原稿 07 節）

| 箇所 | 原稿 | p+2 版 |
|---|---|---|
| 奇数であること | $2u+1$ は常に奇数 | $u$ が奇数なので $u-2$ は奇数 |
| 奇素数 $l$ での密度 | $1/(l-1)$ | $1/(l-1)$（同じ） |
| 特異級数 | $\mathfrak S=2\prod_{l\ge3}(1-1/(l-1)^2)$ | 同じ |
| $D_1\mid u$ のとき | $mn\equiv1 \pmod{D_1}$ | $mn\equiv-2 \pmod{D_1}$ |
| 禁止素数 $l$ の条件 | $mn\equiv1 \pmod l$（$l-1$ 組） | $mn\equiv-2 \pmod l$（$l-1$ 組） |
| 大きさ | $mn\in[2x+1,4x+1]$ | $mn\in[x-2,2x-2]$ |

結論の形は変わりません。

$$\sum_{u-2\ \text{素数}}a_x(u)\ \ge\ \Bigl(\frac{\mathfrak S}{2}-C_{\rm bal}\kappa-o(1)\Bigr)\frac{X_A}{L}$$

## 4. 変わらない部分

- 重み $A(u)$ の構成（原稿 04 節）と、$\Omega(u)$ が奇数であること。
- 相関定理（原稿 03 節）と、それが借りている付随論文の定理。
- 長い素数多項式の評価（原稿 02 節）。

## 5. 未了

- 上の変更を反映した全文の書き下し。
- 原稿 01、02、04、06 節を原文で読み、上の表に漏れがないか確かめること。
