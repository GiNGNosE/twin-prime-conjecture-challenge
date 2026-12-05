# 49. $\omega(p+2)$ と $\Omega(p+2)$ の大きな偏差：条件つきの系（2026-12-06）

出どころの印：[導出] こちらで書いた証明、[文献] 論文で確認、[記憶] 記憶による引用。
記号：$\ell=\log\log x$、$X=x/\log^2x$、$\lambda$、$\lambda_\Omega$ は `paper/` の 1.3 節の関数（docs/43 の $\lambda_2$、docs/45 の $\lambda_2^\Omega$）。(H) は docs/40〜48 と同じ仮定。

**結論**

1. 局所的な漸近式（`paper/` の定理 1.1・1.2）を $k$ について足すと、「素因数が平均よりずっと多い／少ない」素数の個数の漸近式が出ます [導出]。新しい道具は使いません。定理 1.1・1.2 の系です。
2. 整数についての同じ型の公式は古典的です（Sathe–Selberg の公式からの帰結）[記憶]。ずらした素数については、定理 1.1・1.2 と同じく (H) に条件づけられます。

## 1. 主張

**系 LD**（(H) の下で）[導出]。$x\to\infty$ のとき：

(i) $\kappa>1$ を固定し $k_0=\lceil\kappa\ell\rceil$ とすると
$$\#\{p\le x:\ \omega(p+2)\ge\kappa\ell\}\sim\frac{\kappa}{\kappa-1}\,\lambda(\kappa)\,X\,\frac{\ell^{\,k_0-1}}{(k_0-1)!}.$$

(ii) $0<\kappa<1$ を固定し $k_0=\lfloor\kappa\ell\rfloor$ とすると
$$\#\{p\le x:\ \omega(p+2)\le\kappa\ell\}\sim\frac{1}{1-\kappa}\,\lambda(\kappa)\,X\,\frac{\ell^{\,k_0-1}}{(k_0-1)!}.$$

(iii) $\Omega$ についても、(i) は $1<\kappa<3$ で、(ii) は $0<\kappa<1$ で、$\lambda$ を $\lambda_\Omega$ に替えて成り立つ。

大きさの目安：Stirling の公式から $\frac{\ell^{k_0-1}}{(k_0-1)!}=(\log x)^{\kappa-\kappa\log\kappa+o(1)}$ なので、(i)(ii) の個数は $x(\log x)^{-2+\kappa-\kappa\log\kappa+o(1)}$。$\kappa=1$ のとき指数は $-1$（素数全体）で、$\kappa$ が 1 から離れるほど小さくなります。例：$\kappa=2$ なら指数は $-2+2-2\log2=-1.386$。

## 2. 証明 [導出]

$N_k=\#\{p\le x:\omega(p+2)=k\}$ とおく。使うもの：

- 定理 1.1：$0<\varepsilon<C$ を固定すると、$\varepsilon\ell\le k\le C\ell$ について一様に $N_k=(1+o(1))\lambda\bigl(\tfrac{k-1}\ell\bigr)X\frac{\ell^{k-1}}{(k-1)!}$。
- Ford の上界（`paper/` の補題 5.1、$E$ を全ての素数とする）[文献]：全ての $k\ge1$ について一様に $N_k\ll X\frac{(\ell+c_1)^{k-1}}{(k-1)!}$。

**(i)。** $C=3\kappa$ とする。$k=k_0+j$（$j\ge0$）について $r_j=\prod_{i=0}^{j-1}\frac{\ell}{k_0+i}$ とおくと $\frac{\ell^{k-1}}{(k-1)!}=r_j\frac{\ell^{k_0-1}}{(k_0-1)!}$、$r_j\le\kappa^{-j}$、$j$ を固定すれば $r_j\to\kappa^{-j}$。$\lambda$ は $[0,C]$ で連続かつ有界なので、優収束により
$$\sum_{k_0\le k\le C\ell}N_k=(1+o(1))\,X\frac{\ell^{k_0-1}}{(k_0-1)!}\sum_{j\ge0}\lambda(\kappa)\kappa^{-j}=(1+o(1))\frac{\kappa}{\kappa-1}\lambda(\kappa)X\frac{\ell^{k_0-1}}{(k_0-1)!}.$$
$k>C\ell$ の部分：Ford の上界の右辺は、$k>C\ell$ では隣り合う項の比が $\frac{\ell+c_1}{C\ell}\le\frac12$ 以下なので、和は $k_1=\lfloor C\ell\rfloor+1$ の項の 2 倍以下。それと $\frac{\ell^{k_0-1}}{(k_0-1)!}$ の比は $\le e^{c_1C}\prod_{i=k_0}^{k_1-1}\frac{\ell}{i}\le e^{c_1C}\kappa^{-(k_1-k_0)}\to0$。

**(ii)。** $\varepsilon=\kappa/3$ とする。$k=k_0-j$（$j\ge0$）について $r_j=\prod_{i=1}^{j}\frac{k_0-i}{\ell}\le\kappa^{j}$、$r_j\to\kappa^{j}$。同じく優収束で $\sum_{\varepsilon\ell\le k\le k_0}N_k=(1+o(1))\frac1{1-\kappa}\lambda(\kappa)X\frac{\ell^{k_0-1}}{(k_0-1)!}$。$k<\varepsilon\ell$ の部分：Ford の上界の右辺は $k<\ell$ で $k$ について増加なので、和は $\le\varepsilon\ell\cdot X\frac{(\ell+c_1)^{k_2-1}}{(k_2-1)!}$、$k_2=\lceil\varepsilon\ell\rceil$。$\frac{\ell^{k_0-1}}{(k_0-1)!}$ との比は $\le e^{c_1}\varepsilon\ell\prod_{i=k_2}^{k_0-1}\frac{i}{\ell}\le e^{c_1}\varepsilon\ell\,\kappa^{\,k_0-k_2}\to0$。

**(iii)。** 定理 1.2（$\varepsilon\ell\le k\le(3-\delta)\ell$）を使う。(ii) の裾は `paper/` の補題 5.3 の第 1 式（$k-1\le(3-\delta)(\ell+c_1)$ で一様な上界。誤差項 $x\exp(-\frac12\sqrt{\log x})$ は無視できる）で同じ。(i) では $\delta>0$ を $\kappa<3-2\delta$ となるように取り、$k_0\le k\le(3-\delta)\ell$ は定理 1.2 と優収束（$\lambda_\Omega$ は $[0,3-\delta]$ で有界）。$k>(3-\delta)\ell$ の部分は `paper/` の補題 5.4（$\sum_{p\le x}y^{\Omega(p+2)}\ll x(\log x)^{y-2}$、$0<y<3$）を $y=3-\delta$ で使って
$$\#\{p\le x:\Omega(p+2)>(3-\delta)\ell\}\le y^{-(3-\delta)\ell}\sum_{p\le x}y^{\Omega(p+2)}\ll x(\log x)^{-2+y-y\log y}.$$
$t\mapsto t-t\log t$ は $t>1$ で減少なので、$y=3-\delta>\kappa$ から指数は $-2+\kappa-\kappa\log\kappa$ より真に小さく、主項に対して無視できる。∎

## 3. 位置づけ

- 定理 1.1・1.2 の系で、依存も同じです（(H)、Ford 2021）。
- 範囲：$\omega$ の上側は全ての $\kappa>1$、$\Omega$ の上側は $\kappa<3$ まで。$\kappa\ge3$ では $3$ の高いべきで割れる数が主になり、形が変わります（docs/45）。下側は $\kappa>0$ を固定した範囲で、$\kappa\to0$（固定した $k$。双子素数は $\Omega=1$）には届きません。
- 数値の検算はしていません。計算の届く高さ（$\ell\approx2.8$）では「$\kappa\ell$ 以上」が意味のある範囲になりません。
