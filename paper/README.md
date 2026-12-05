# paper/

`local-laws-shifted-primes.tex`（と PDF、16 ページ）：docs/40、43、45 の条件つきの定理をまとめた英語の原稿の**下書き**（2026-12-05、同日に改訂）。

作り方：`latexmk -pdf local-laws-shifted-primes.tex`

## 状態

- 著者名は空欄（`[Author]`）。末尾に AI の使用についての記述を入れてあります。どう書くかは著者が決めてください。
- 専門家の確認は受けていません。
- 仮定（Hypothesis H）は Lü–Wang–Wu（arXiv:2610.20242v2）の命題 4.2 と命題 5.3 を合わせた形です。こちらでの読みの記録は docs/42、docs/44。

## 2026-12-05 の改訂で確かめたこと

1. **補題 4.1（双線形の Bombieri–Vinogradov 型の評価）**。引用に頼るのをやめ、原稿の中に証明を書きました。使うのは 3 つの古典的な定理だけです：素数についての Bombieri–Vinogradov の定理、Siegel–Walfisz の定理、原始指標についての大きな篩の不等式 $\sum_{r\le R}\frac{r}{\varphi(r)}\sum^*_\psi|\sum_na_n\psi(n)|^2\le(N+R^2)\sum|a_n|^2$。不等式の形と、「片方の列が Siegel–Walfisz 型の条件を満たし、両方の変数が $\log x$ のべきより大きければよい」という一般の定理の形は、Tao の講義録（254A Notes 3、命題 10 と定理 16）の文面で確認しました。
2. **Selberg–Delange の公式**。一様な形の定理（補題 6.1）を明示し、そこから個数の漸近式を取り出す部分（補題 6.2、Selberg の議論）と、重み $\mathfrak S(u)$ つきの 2 つの級数が仮定を満たすことの確認（補題 6.3）を原稿に書きました。補題 6.1 は Tenenbaum の本の定理 II.5.2 です。定義（性質 $\mathcal P$、型 $\mathcal T$）と主張の形、定数の依存は、Chang–Martin（Int. J. Number Theory 16 (2020)）の付録の定理 A.13 の文面（arXiv:1908.00035）と、それを引く arXiv:2311.04324 の命題 3.1 で確認しました。
3. **補題 5.3 の後半と系 1.4 (ii)**。証明を全部書きました。そのために補題 5.4（$\sum_{p\le x}y^{\Omega(p+2)}\ll x(\log x)^{y-2}$、$0<y<3$）を加えました。

## 公開前にまだ確かめるべき箇所

1. **本そのものでの確認**。Tenenbaum の定理 II.5.2、Davenport の第 22・27・28 章、Iwaniec–Kowalski の定理 17.4、Halberstam–Richert の系 2.4.1 は、本を直接見ていません（他の論文や講義録による文面の確認と、Ford の論文での引用による）。定理番号と版の対応を本で確かめてください。
2. **Hypothesis H と LWW の命題の対応**。$M,N\ge x^{1/6}$、$|v|\le x$、$|\beta_n|\le L^2R_Z(n)$ という形にまとめました。LWW の命題 4.2（$0<\delta<1/5$、$|\alpha|,|\beta|\le L^C$）と命題 5.3（$|v|\le x^{C_0}$）の範囲に入っていることを、原文でもう一度確かめてください。
3. **$z=2$ の注意**。$\sum_{p\le x}2^{\omega(p+2)}\sim x/2$ が古典的な方法で出るはずだという一文は、出典を付けていません（「探していない」と書いてあります）。
4. **引用の書誌情報**。Ford、Iwaniec–Kowalski、Tenenbaum、Timofeev、Chang–Martin、Davenport、Motohashi は Crossref で確認済み（Motohashi はページ番号なし）。OpenAI の原稿は LWW の文献 [17] の孫引きです。
5. **新しさ**。2026-12-05 の検索（arXiv、話題の語と著者名）では、$\omega(p+h)=k$ の個数の漸近式は見つかっていません。同じ著者たちが応用を続けて発表しているので、投稿の直前に検索し直してください。
6. **証明全体の通読**。補題 4.1、5.3、5.4、6.2 の証明は今回書いたばかりで、私自身の読み直しは 1 回です。
