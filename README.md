# twin-prime-conjecture-challenge

双子素数予想に向けた試行錯誤の記録です。計算、文献の読解、Lean による形式化を置いています。

## 現在の状態（2026-11-30）

**このリポジトリは、どの予想の証明も主張していません。**

最初の中間目標は次の主張です。

> **P₂**：λ(p+2) = −1 となる素数 p が無限に存在する（λ は Liouville 関数。p+2 の素因数の個数が奇数）。

| 項目 | 状態 |
|---|---|
| P₂ | **このリポジトリの成果ではない**。2026-10-14 に Lü–Wang–Wu（arXiv:2610.20242、未査読）が、より強い主張 $\sum_{p\le x}\mu(p+2)=o(\pi(x))$ の証明を公開済みで、P₂ はその系。ここでの導出は、同じ公開資料の別の原稿の方法を、それを知らずに遅れてたどったもの（`docs/15-literature-survey-2026-11.md`） |
| 原稿の定理の検証 | 中心の定理を原文で通読し、誤りは見つかっていない。査読の代わりにはならない |
| p+2 版への書き換え | 変更点を特定済み（`docs/02-p2-adaptation.md`）。全文の書き下しは未了 |
| Lean による形式化 | 代数・組合せの補題 4 本のみ（`lean/`。4 本目は分割の等式の組合せの部分、`docs/50`）。解析的な部分は未着手 |
| 双子素数予想 | 未解決（2026-11-30 に公開成果を調べ直して確認）。この方法では届かない理由を `docs/04-findings-and-strategy.md`、残る距離の言い直しを `docs/15-literature-survey-2026-11.md` §3 に整理 |
| 外部の成果の確認 | 2026-11-30 に初めて系統的に調査。それ以前の docs/01〜14 は 2026 年 6 月より後の成果を踏まえていない箇所がある |
| 条件つきの定理（`docs/40`、`43`、`45`、`48`、`49`、`paper/`。2026-12-05〜06） | Lü–Wang–Wu の命題 4.2・5.3（査読前）が正しければ、$\omega(p+2)=k$ と $\Omega(p+2)=k$ となる素数の個数の漸近式、$p+2$ が「素数 × 余因子 $m\le\exp((\log x)^{\theta})$」となる素数の個数の漸近式（$\theta>0.1$）などが出る。主張そのものは 2026-12-06 の検索では他に見つかっていない。**証明の道具は既存の原稿（Lichtman、OpenAI、Hu–Lü–Wang–Wu、Ford）の組み合わせで、新しい方法ではない**（`docs/46`）。専門家の確認は受けていない。双子素数予想（$k=1$）には届かない。2026-12-06 に $p-1$（`docs/53`）と一般の固定したずれ $p+b$（`docs/54`）へ拡張し、原稿もその形に書き直した。型どおりの拡張で、ずれごとに仮定の土台の強さが違う（$b=2$、$b=-1$、一般の $b$ の順に弱い） |

P₂ は双子素数予想ではありません。P₂ で得られる p+2 は、小さい素数を含む多数の素因数を持ちます。

## 方法の出どころ

P₂ の論法は、こちらの独自のものではありません。次の原稿の方法を、ずれ p−1 から p+2 に移したものです。

- OpenAI, *Prime Predecessors with an Even Number of Prime Factors*（2026-09-17）
- OpenAI, *Weighted dilation graphs, smooth shifted primes and totient fibers*（2026-09-24）
- OpenAI, *The Poisson–Dirichlet law for prime predecessors*（2026-09-24）。2026-11-30 から参照（`docs/14-other-manuscripts.md`）
- 公開場所：<https://github.com/openai/math>
- G. Lü, Z. Wang, J. Wu, *On the Hardy–Littlewood–Chowla conjecture*（arXiv:2610.20242、2026-10-14）。上の方法を $p+2$ に移した論文。2026-11-30 に存在を確認
- J. D. Lichtman, *Improved bounds for the binary Chowla conjecture*（arXiv:2611.28392、2026-11-20。HTML 版を 1 区間を除いて要約で読んだ。`docs/16` §1、`docs/17`、`docs/32` §1）
- W. Sawin, M. Shusterman, *On the Chowla and twin primes conjectures over $\mathbb F_q[T]$*（arXiv:1808.04001、Ann. of Math. 2022）
- H. A. Helfgott, *On the behaviour of root numbers in families of elliptic curves*（arXiv:math/0408141）
- L. Wang, Zenodo 10.5281/zenodo.23733715、10.5281/zenodo.23804621（2026-10、AI 支援・未査読。説明文のみ確認）
- M. O. Rubinstein, *An outline of the shortened proof of the Riemann Hypothesis*（第 1.5 版、2026-11-27、https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/ 。要約で読んだ。`docs/24`、`docs/25`）
- N. Kandhil, A. Languasco, P. Moree, *Pair correlation of zeros of Dirichlet L-functions: a possible path towards the conjectures of Chowla, Elliott–Halberstam and Montgomery*（Math. Ann. 394 (2026), article 43。arXiv:2411.19762。要約で確認。`docs/25` §4、`docs/26` §3）
- J. P. Keating, D. J. Smith, *Twin prime correlations from the pair correlation of Riemann zeros*（arXiv:1903.07057。要約で確認。`docs/26` §3）
- L. Alpöge, 発表文（https://alpo.ge/remark.pdf 、2026-11-20。要約で確認。`docs/26` §5）
- J. Kaczorowski, A. Perelli, J. Pintz, *A note on the exceptional set for Goldbach's problem in short intervals*（Monatsh. Math. 116 (1993)。要旨で確認。`docs/27` §3）
- H. Li, Z. Liu, *Fourth moments of prime exponential sums and exceptional sets for sums and differences of primes*（arXiv:2610.26756。要旨で確認。`docs/27` §3）
- L. Wang, *Why expansion methods for Chowla do not reach twin primes*, v1.2（Zenodo 10.5281/zenodo.23734041、2026-10-28。AI の補助つき・未検証と明記。記録の説明文を要約で確認。`docs/29` §6）
- B. Gross, D. Zagier, *On singular moduli*（J. reine angew. Math. 355 (1985)。記憶による引用、`docs/29` §4.3 で 10 組を数値で確認）
- R. Zhang, *A preliminary note on Alpöge's proposed proof of the generalized Riemann hypothesis*（IHES、2026-11-22。著者が「第 2 節以降の大半は AI が書いた」と明記。前半を要約で確認。`docs/30`）
- N. C. Ankeny, *Representations of primes by quadratic forms*（Amer. J. Math. 74 (1952)）、J. Kubilius（1955）：Hecke の $L$ 関数の一般リーマン予想の下で $p=a^2+b^2$、$b\ll\log p$（他の論文の引用で確認。`docs/30` §6）
- 「第 3 の道」（$p+2$ の最大の素因数）：arXiv:2508.18285、Y. Ding, Z. Wang, arXiv:2510.04026（序文を検索結果で確認。`docs/32` §1）
- arXiv:2508.12340（*On the analytic rank of the twin prime elliptic curve $y^2=x(x-2)(x-p)$*）、M. Young, arXiv:math/0412464、arXiv:0708.4042（検索結果の抜粋で確認。`docs/32` §3）
- N. Debouzy, arXiv:1907.06393、K. Ford, arXiv:math/0401215、M. R. Murty, A. Vatwani, *Twin primes and the parity problem*（J. Number Theory 180 (2017)）：Bombieri の漸近篩とその限界、偶奇の仮定を足す道（要旨と抜粋で確認。`docs/36`）
- C. Pomerance, *On the distribution of pseudoprimes*（Math. Comp. 37 (1981)。要旨で評価の式を確認。`docs/35` §2）
- J. Silverman, K. Stange, arXiv:0912.1831、arXiv:1212.1983、P. Mihăilescu, arXiv:0709.4113（楕円曲線の点の個数でつながる素数の組。検索結果の抜粋で題と主題だけ確認。`docs/35` §1）

最初の 3 本（OpenAI の原稿）は AI が書いた未査読の原稿で、Lean の形式化はついていません。それ以外は人の著者による論文・解説です（査読の有無は各行のとおり）。このリポジトリには原稿の本文を複製していません。
同じ公開資料には約 730 本の原稿があり、対数平均なしの 2 点のチャウラ予想を主張する原稿（形式化つきとされる）も含まれます。こちらでは構築・照合していません。

## 構成

| 場所 | 内容 |
|---|---|
| `docs/01-status.md` | 何が確認済みで、何が未確認か |
| `docs/02-p2-adaptation.md` | p+2 版で変わる箇所と式 |
| `docs/03-verification-log.md` | 読んだ範囲と数値検算の記録 |
| `docs/04-findings-and-strategy.md` | 得られた知見と、双子素数に向けた方針 |
| `docs/05-new-structures.md` | 「素数をさらに分解する」構造の探索（12 通りの検討と数値確認） |
| `docs/06-predictors-and-exponential-worlds.md` | 素数を出す数・関数を仮定した場合の帰結、足し算を掛け算に移す試み |
| `docs/07-new-mechanisms.md` | 粗い数に働く仕組みの候補を試した記録（行列式の式の上の 4 変数の和、数値探索） |
| `docs/08-parity-margin.md` | 片側の形の内訳と、符号の違う項を結ぶ関係が既存の情報からは出ない理由 |
| `docs/09-mark-window-barrier.md` | 印の範囲が exp(√log x) で止まる原因の特定、別の評価の試み、外せた場合に言えること |
| `docs/10-missing-information.md` | 足りない双線形情報の量（線形計画と文献）、その和の直接の数値測定、6 変数の和、模型の数列 |
| `docs/11-how-accurate.md` | 足りない不等式に必要な精度（定数倍で足りる）、長方形の個数による言い換え、既知の上界との距離 |
| `docs/12-below-two.md` | 2 倍を下回る余地の候補を当たった記録、λ(p+2) の打ち消しへの絞り込み、出せる上界の訂正 |
| `docs/13-what-the-method-reaches.md` | 原稿の証明を段階ごとに追った結果：届く主張（素数 × 小さい因子の対）、同じ定理から出るチャウラ型の系、印が外せない理由 |
| `docs/14-other-manuscripts.md` | 同じ公開資料の他の原稿（2 点のチャウラ予想、素数の 1 つ前の数の素因数の分布）の内容と、そこから出る主張、双子素数に届かない理由の更新 |
| `docs/15-literature-survey-2026-11.md` | 2026 年 6 月以降の公開成果の調査：すでに公開されていた主張との対応、検証の状態、双子素数まで残る距離の言い直し |
| `docs/16-modulus-is-not-the-obstacle.md` | 2 本の論文の双線形の評価の形、法 $k$ を入れた場合の到達範囲（印つきの部分は法 $x^{1-\varepsilon}$ まで）、双子素数の和の分解と数値確認、残る 2 つの障害 |
| `docs/17-mark-ceiling.md` | 印の上端 $\exp(\sqrt{\log x})$ が出てくる 2 つの条件（4 つの証明で共通）、上げる案 4 通りの結果、上端より先での数値確認、上げた場合に言えること |
| `docs/18-determinant-sums.md` | 行列式の条件つきの 4 変数の和を、滑らかな変数の個数で分けた文献の現状。双子素数の和の Vaughan の恒等式による分解と数値、残る量（印を持たない合成数の対） |
| `docs/19-semiprime-twins.md` | 2 個の素数の積どうしの差 2 の現状、双子素数の個数との正確な関係（未知量は 1 つ）と数値、偶数個の側から下界が取れない理由。docs/15〜19 の整理の表 |
| `docs/20-two-variable-and-mobius-form.md` | 2 次体（2 変数）の形が双子素数に新しい情報を与えない理由。$\mu$ を両側で使った形と、既知の評価が届く領域・届かない領域の数値。関数体での証明との対応 |
| `docs/21-function-field-mechanism-over-integers.md` | 関数体での証明（Sawin–Shusterman）の整数版を探した記録。仕組みを 3 つの部品に分けた整数側の状況、$\mathbb F_3[T]$ での小さい例と打ち消しの実測、$\lambda(n)\lambda(n+2)$ を楕円曲線の根数で書く式（既知の辞書の具体形）、$q$ が大きくなければならない理由 |
| `docs/22-small-q-three-directions.md` | 小さい $q$ の関数体で剰余類の上の 2 点の和を調べた記録。$\mu$ が 3 方向の直線に沿って指標になること、どの方向でも長さが必要な長さの 2/3 乗であること、全ての $q$ で成り立つ薄い族、止まった試みの一覧 |
| `docs/23-fifth-mechanism-screening.md` | 既知の 4 つ以外に偶奇を区別できる情報源があるかの探索。判定の基準（感度と独立な計算）と、6 つの候補（根数と Selmer 群、跡公式、素因数の個数についての解析接続など）の判定 |
| `docs/24-fifth-mechanism-screening-2.md` | 探索の続き。一般リーマン予想の形式証明の仕組み（惰性的な素数についての片側の鋭い上界を、割り切れと大きさの比較で出す）とその検算、双子素数に届かない理由、候補 D ほか 5 件の判定、感度の測定 |
| `docs/25-divisibility-versus-size-toy-model.md` | 形式証明の仕組みの縮小模型（形式群の指数関数の Hankel 行列式で、片側の評価の先頭の項が鋭く出る）、高さを指定した形式群で双子素数を割り切れで検出できるが大きさが計算できないこと、片側の上界への書き直しと数値、一般リーマン予想の後に残る 2 段の仮定 |
| `docs/26-twin-primes-in-terms-of-zeros.md` | 双子素数の和を $\zeta$ の零点の 2 次形式として書いた記録。零点からの数値での再現、必要な主張が「符号の定まらない形式の片側の下界」であること、水準 $1/2$ 超を導く既知の仮定（零点の対相関の上界）とは種類が違うこと、Tao の記事と Alpöge の発表文の内容 |
| `docs/27-grh-as-input.md` | 一般リーマン予想を入力に入れたときに印の方法の各段が動くかの点検（壁は動かない）と、素数の対についての条件つき定理の棚卸し。ずれについて平均した形（窓 $\log^{6+\varepsilon}X$、例外 $O(H^{1/2}\log^3X)$ 個）と、双子素数までに残る距離 |
| `docs/28-prime-pairs-on-average-under-grh.md` | 一般リーマン予想の下で、ずれ $h\le H$ について平均した素数の対の評価 $\sum_{h\le H}(r(h)-\mathfrak S(h)X)^2\ll H^{1/2}X^2\log^3X$ の証明の書き下し（補題 16 本）、数値での検算、正定値性から出る制約。双子素数予想の証明ではない |
| `docs/29-substitutes-for-the-derivative.md` | 形式証明の「整数の微分の代用品」の読解（微分されるのは補助のテータ関数で、重複度の役は $p$ 進付値）、関数体の証明の部品との照合（微分の役は余因子の固定・族の大きさ・素数ごとの符号 $-1$ の 3 つ）、整数への移し替えの試みと失敗の理由、整数で $-1$ を出す仕組みの一覧（Gross–Zagier の公式、新形式の個数、類数による双子素数の判定）。代用品は見つかっていない |
| `docs/30-signs-in-the-theta-chain.md` | 形式証明の解説の第 III 部以降と R. Zhang の覚え書きの読解：テータリフトの鎖に局所符号の条件はなく、符号は補助の 2 次指標 2 つだけ（補助の体は小さい素数が全て分裂するように選ばれる）。指標による「なりすまし」と篩の組み合わせが使えない理由と数値。約数 $\sqrt x$ で切った分解の数値。5 つの仕組みが固定したずれ 2 で詰まる場所の一覧 |
| `docs/31-original-ideas-round.md` | 既知の 5 つの仕組みに頼らない案を立てて、その場で確かめた記録。$\mu(N)=\sum_{a\bmod N}\bigl(\tfrac{a(a+t)}{N}\bigr)$（Jacobi 記号、素因数分解なし）とその Fourier 側、高次のモーメントから下ろす不等式、素因数の個数の母関数の外挿、割り切れ対大きさの直接の適用。どれも言い換えか否定で、壁を越える案は出ていない |
| `docs/32-lichtman-reread-and-saturation.md` | Lichtman の論文の再読（docs/16、17 の確認。一般リーマン予想では印の上端は動かない）。「割り切れ対大きさ」の基準としての飽和率（二項係数 0.72、双子素数に結びつく作り方では 0 に近づく）。偶奇に結びついた負にならない量 $L(E_p,1)$（$E_p:y^2=x(x-p)(x+2)$）：0 でなければ $p+2$ の素因数は奇数個。足し上げる手段は元の問題と同じ所で止まる |
| `docs/33-one-curve-at-a-time.md` | $E_p:y^2=x(x-p)(x+2)$ を 1 本ずつ扱う判定式（Fricke の固定点での値 $\Theta$、片側の符号、明示公式による短い判定、3-Selmer 群）。どれも $p+2$ を分解せずに偶奇を決めるが、足し上げる手段がない。2 進的な道具は素因数ごとのデータを要する。双対側は $\mu(m)$ つきの Kloosterman 和。docs/32 §3 の「正値性」の訂正を含む |
| `docs/34-three-division-fields.md` | $E_p$ の 3 等分点の体での偶奇の見え方。根数が数えるのは $p+2$ の素因数のうち分裂還元のもの（$r\equiv1,3\bmod8$）の個数で、3 等分点の体ではそれが分岐素イデアルの分解の型として現れる。類群の 3 階数は偶奇と無関係。docs/33 §6 の訂正を含む。$E_p$ を 1 本ずつ扱う方向の打ち切り |
| `docs/35-certificates-and-the-ladder.md` | 3 条件を満たす案の探索。跡 3 の楕円曲線（$p$ を $p+2$ の証明書に使う。飽和率は 1 に近いが循環する）、偶奇が現れない合同式 $2^{m+1}\equiv3m+5\ (\mathrm{mod}\ m^2-1)$（例外は擬素数だけ。解を数える手段がない）、素因数の型を絞る梯子（偶奇の障害が 2 次の項の精度の問題に変わる）。道は出ていない |
| `docs/36-chain-from-marks.md` | 印つきの定理を篩の恒等式で印のない数まで運ぶ鎖。1 段の式 $x_P\ge\rho(2-x_F)-\varepsilon$、十分条件（小さい素因数つきの $p+2=q\ell$ の個数に $2-\eta$ 倍の上界）、$K$ 段では $(1-a)K<1$ が要り現状は届かないこと、等式版の誤り 2 回と反例の世界の構成、精度の床の正体。道は出ていない |
| `docs/37-level-tradeoff-and-single-mark.md` | docs/36 の訂正と、印 1 個の命題への直接の試み。約数の大きさで分けた恒等式 $w_Y(N)=\mu(r)w_Y(s)$、分布の水準 $x/\exp(L^{\theta})$ と公開済みの評価の交換（$\theta<\tfrac14$ なら双子素数が出る、$\tfrac12$ 未満まで伸びる見込み、$\theta>\tfrac12$ なら出ない）、残る場所の形（乗数が窓にあるときの $\mu$ の和）、印 1 個の命題の 5 通りの試みが全て素数の対の個数の問題に戻ること。道は出ていない |
| `docs/38-first-step-beyond-the-ceiling.md` | 印の上端 $\exp(\sqrt{\log x})$ の先の最初の 1 歩（$\sum_p\mu(p+2)$ の節約の指数 $\tfrac12$ を超える問題と同じ）。形 (R2)：粗い数の上の $\lambda$ の 2 点の相関。試した入り口 4 つ（定理の出力による自己改良、素数の積が $x$ を超える歩みの数え上げ、4 次のモーメント、印の対についての Hardy–Littlewood の平均）と、戻った 2 種類の壁。docs/37 §2 への補足。道は出ていない |
| `docs/39-open-problems-near-twin-primes.md` | 文献調査（2026-12-04）：双子素数の周辺で、まだ書かれておらず手が届きそうな問題。候補は、素数と「素因数の個数の偶奇を指定した数」の和（$\sum_{p<N}\mu(N-p)=o(\pi(N))$）、$\omega(p+2)$ の法 $m$ での均等分布と局所極限定理、関数体の小さい $q$ への移植、Brun 定数の上界。届かない問題と混んでいる問題の一覧、docs/28 への補足。新しい定理はない |
| `docs/40-exact-k-lower-bound.md` | 条件つきの定理：Lü–Wang–Wu（arXiv:2610.20242）の命題 4.2・5.3 が正しければ、$\omega(p+2)=k$ となる素数 $p\le x$ の個数は $\varepsilon\log_2x\le k\le C\log_2x$ で $\asymp\pi(x)(\log_2x)^{k-1}/((k-1)!\log x)$（上界は Ford 2021 の無条件の定理）。固定した $k\ge K_0+1$ でも無限個。新しく書いたのは第 1 種の和の主項の計算と数え上げ。命題 4.2 の証明は未検証。docs/39 の順位の訂正（ずれ $N$ の場合は近くない） |
| `docs/41-equidistribution-mod-m.md` | 条件つきの定理：同じ 2 つの命題の下で、$|z|\le1$、$z\ne1$ について $\sum_{p\le x}z^{\Omega(p+2)}=o(\pi(x))$（$\omega$ も同じ）。系として $\Omega(p+2)$、$\omega(p+2)$ は各 $m$ を法として均等に分布する。重み $W$ つきの和には主項つきの等式。新しく書いたのは、重みと一般の $f$ を入れた第 1 種の和の計算と、主項が $o(x)$ であること。命題 4.2 の証明は未検証 |
| `docs/42-lww-proposition-42-reading.md` | docs/40・41 が依存する Lü–Wang–Wu の命題 4.2 の検証（第 1 回）。証明の地図、偶奇の壁を越える仕組み（箱の上の行列式の行列のノルム）、確かめた部分（命題 4.3、4.4、4.6 節の中心の評価、付録 A の主張）と確かめていない部分（4.5、4.7、4.8 節、5 節）。帯の個数 $K$ は 4800 より大きい。指数についての一様性は未確認 |
| `docs/43-local-law-for-shifted-primes.md` | 条件つきの定理：同じ 2 つの命題の下で、$\varepsilon\log_2x\le k\le C\log_2x$ について $\#\{p\le x:\omega(p+2)=k\}\sim\lambda_2(\tfrac{k-1}{\log_2x})\,\tfrac{x}{\log^2x}\tfrac{(\log_2x)^{k-1}}{(k-1)!}$（Sathe–Selberg の公式のずらした素数での対応物。$\lambda_2(0)=2C_2$）。新しい道具は「$K$ 個組についての分割」と、余因子の関数についての Bombieri–Vinogradov 型の評価。覆われていない数は Ford 2021 の無条件の上界で抑える。帯の指数についての一様性は不要。同じ分割から、$(\omega(p+2),\Omega(p+2))$ の同時分布と模型の全変動距離が 0 に収束すること（定理 D）と、docs/41 の定理 B の依存の少ない別証明も出る |
| `docs/44-lww-verification-second-pass.md` | Lü–Wang–Wu の命題 4.2・5.3 の検証の 2 回目：命題 4.5 の証明、4.7 節、4.8 節、5 節（主要弧）、命題 2.2、付録 A を読んだ記録。誤りは見つからず。パラメータの大小関係の表、残っている部分の表。7 節に 3 回目（4.1〜4.3 節前半、4.6 節）、8 節に 4 回目（4.7 節前半の等式、Hu–Lü–Wang–Wu の補題 4.1）の記録 |
| `docs/45-local-law-for-Omega.md` | 条件つきの定理：同じ 2 つの命題の下で、$\varepsilon\log_2x\le k\le(3-\delta)\log_2x$ について $\#\{p\le x:\Omega(p+2)=k\}\sim\lambda_2^\Omega(\tfrac{k-1}{\log_2x})\,\tfrac{x}{\log^2x}\tfrac{(\log_2x)^{k-1}}{(k-1)!}$。新しい部品は、覆われていない数についての $\Omega$ を固定した無条件の上界（Ford 2021 の定理 1 を平方因子の部分ごとに使う）。系として $\sum_{p\le x}z^{\omega(p+2)}$（$z>0$）と $\sum_{p\le x}z^{\Omega(p+2)}$（$0<z<3$）の漸近式。Hu–Lü–Wang–Wu（2026）の $\tau_k(p+h)$ の結果との関係と定数の照合 |
| `docs/46-novelty-search-2026-12-06.md` | 「まだ誰も公表していないか」の検索の記録（arXiv の math.NT の新着 1807 本、Lü–Wang–Wu の引用元、OpenAI の公開資料、ウェブ検索）と、新しさについての訂正。docs/40・43・45 の**主張**を述べた文書は見つからず。ただし証明の道具（$K$ 個組についての分割）は Lichtman（arXiv:2611.28392）の分割の変形で、新しくない。docs/43 と原稿の「新しい道具」という記述を訂正 |
| `docs/47-next-candidates.md` | 次に出せそうな成果の候補（2026-12-06）。第 1 候補：$p+2=mq$（$q$ 素数、余因子 $m\le\exp((\log x)^\theta)$）となる素数 $p$ の個数の漸近式（条件つき、**未証明の見通し**）。ほかに一般の転送定理、量的な形、$p-1$ への拡張、大きな偏差、補題 P の形式化。模型の側の検算は `checks/almost_twin_cofactor.py` |
| `docs/48-small-cofactor.md` | 条件つきの定理 E：同じ 2 つの命題の下で、$p+2=mq$（$q$ 素数）の余因子が $m\le D$ である素数 $x<p\le2x$ の個数は $(1+o(1))\frac xL\log\frac{L}{L-\log D}$（$\exp(L^{\theta})\le D\le x^{1/3}$、$\theta>0.1$、$L=\log x$）。双子素数（$m=1$）には届かない。部品：任意の $\gamma$ についての Bombieri–Vinogradov 型の評価（補題 BV′）、印の素数が見えない関数についての転送（命題 G）。道具は既存 |
| `docs/49-large-deviations.md` | 条件つきの系：$\#\{p\le x:\omega(p+2)\ge\kappa\log_2x\}$（$\kappa>1$）と $\le\kappa\log_2x$（$0<\kappa<1$）の漸近式。$\Omega$ は上側が $\kappa<3$ まで。局所的な漸近式を $k$ について足したもの |
| `docs/50-lean-partition.md` | 分割の等式（補題 P）の組合せの部分を Lean 4 で検証した記録。`lean/TwinPrimeChallenge/LocalLaw/Partition.lean`（`sorry` なし、標準の公理のみ）。整数と「帯ごとの印の素因数の集合」の対応は形式化していない |
| `docs/51-reread-and-older-literature.md` | 定理 E（docs/48）の証明の読み直し（誤りは見つからず）と、古い文献の確認。$P^+(p+a)\ge x^{1-o(1)}$ の範囲での漸近式は見つからず、無条件で知られているのは上界（Erdős、Ding、Ding–Wang、Yang、Bharadwaj–Rodgers）と $c\le0.677$ での下界。定理 E は「素数の法 $q\ge x/D$ についての平均での一様分布」と同じ主張。$x=10^7$ での両辺の比は 0.999、主項への収束は $1/\log D$ の速さ |
| `docs/52-handover.md` | 引き継ぎ（2026-12-06 時点）：条件つきの定理の一覧、新しさについての注意、確かめていないこと、次の候補、失敗から決めたこと、リポジトリに入っていないもの。別の環境で作業を続けるときに最初に読む文書 |
| `docs/53-shift-minus-one.md` | ずれ $-1$ への拡張（条件つき）：$\omega(p-1)=k$、$\Omega(p-1)=k$ の個数の漸近式など、docs/43〜49 の定理の $p-1$ 版。模型は偶数 $u$、定数は $\lambda_-(z)=z\lambda(z)$、$\lambda_-^\Omega(z)=\frac z{2-z}\lambda_\Omega(z)$、$\Omega$ の範囲は $(2-\delta)\log_2x$ まで。仮定 (H$_{-1}$) は OpenAI の原稿の命題 4.1・5.1 と Lü–Wang–Wu の命題 2.2 の組み合わせで、1 つの文書に書かれた形ではないが、証明が係数の形に依存しないことは原典で確認（docs/52 の「OpenAI の定理をそのまま仮定にできる」は不正確だった）。原稿は一般のずれ $b$ に書き直して吸収済み。検算は `checks/shifted_minus_one.py` |
| `docs/54-general-shift.md` | 一般の固定したずれ $h\ne0$ への拡張（条件つき）：模型の重み $\mathfrak S_h(u)=1_{(u,h)=1}1_{2\mid uh}\,2C_2\prod_{q\mid uh,\ q>2}\frac{q-1}{q-2}$、定数 $\lambda_h$、$\lambda_h^\Omega$、$\Omega$ の範囲は「$h$ を割らない最小の素数」まで。$2\lambda_h(2)=\varphi(\lvert h\rvert)/\lvert h\rvert$ が古典的な値と一致。仮定 (H$_h$) は Hu–Lü–Wang–Wu の補題 4.1 の証明（変更点の一覧）に頼り、$h=2,-1$ より土台が弱い。原稿（`paper/`）はこの形に書き直し済み。検算は `checks/shifted_general.py`（10 通りの $h$） |
| `docs/55-oai-minor-arcs-reading.md` | 仮定の土台の読解：OpenAI の原稿（ポアソン–ディリクレ則）の副弧の議論（3 節・4 節）を通読した記録。Lü–Wang–Wu の証明との段ごとの対応、式を追って確かめた箇所、計算で確かめた部品 5 つ（`checks/oai_structure_checks.py`）、Hu–Lü–Wang–Wu の変更点の一覧と元の式の突き合わせ（ずれが現れる 9 か所の全てに触れている）、確かめていない箇所。4.2 節の等式（作用素の積＝経路の和）は小さい模型で両辺を総当たりで計算して一致を確認（`checks/oai_history_identity.py`）。誤りは見つけていないが、1 回の読みで、検証ではない |
| `docs/56-liouville-at-shifted-primes.md` | 新しい問いの回（1）。**数値の観察と予想で、証明はない**。$\sum_{p\le x}\lambda(p+b)$ を全てのずれ $b$ について計算すると、$b$ によって大きさも符号も変わる偏りがあり（$b=30030$ で乱数の揺らぎの 7.9 倍）、docs/54 の模型から定数つきで予測できる：$\frac{H_b(1/2)}{\zeta(1/2)}\cdot\frac{\mathrm{li}(\sqrt x)}2$。帰結として「打ち消しはずれについて一様でない」という予想。偏りを引いた残りの分散は乱数の 0.87 倍で、これも $\lambda$ の有理数での指数和から予測できる。文献の検索は浅く、新しさは未確定。検算は `checks/liouville_shifted_primes.py` |
| `docs/57-ideas-round-2.md` | 新しい問いの回（2）。**数値の観察と予想で、証明はない**。docs/56 の説明の訂正（「素数が増えるから」は誤り。内訳の表）。偏りは $b$ の平方剰余にも依存する：$\frac{\mathrm{li}(\sqrt x)}2\sum_q\frac{\mu(q)}{\varphi(q)}(\frac bq)\frac{H_{b,q}(1/2)}{L(1/2,\chi_q)}$（2 次指標の $L$ 関数の中心値の逆数が重み）。$q=3,\dots,23$ の 20 通りで符号は 19 通り一致。$\mu$ を対照にすると偏りは出ない。この回に出した 9 個の案と判定。検算は `checks/liouville_shifted_primes_characters.py` |
| `docs/58-ideas-round-3.md` | 新しい問いの回（3）。種類の違う問い 10 個と判定：母多項式の実根性と対数凹性は計算で否定、乱数の乗法的関数の中心極限定理（Soundararajan–Xu）と最大素因数の反復（Back–Caragiu ほか）は既知、双子素数を $x^{1-\delta}$ の手間で数える問題は未解決らしいが手がかりなし。**成果として残るものは出ていない**。検算は `checks/ideas_round3.py` |
| `docs/59-anomaly-scan.md` | 新しい問いの回（4）。統計量を広く計算して、乱数の場合と合わない数字を探した記録。素数のまわりの $\lambda$ は 58 個の統計量で乱数と区別できない（大きくずれた 3 個は自明な理由）。整数の上の 2 点の和 $C(h)=\sum\lambda(n)\lambda(n+h)$ には、$h$ の小さい素因数に依存する平均（$n(n+h)$ が平方数になる $n$ の個数でほぼ説明がつくが、負の成分が残る）と、分散の不足（$210\mid h$ で $1.8\%$、未説明）がある。検算は `checks/anomaly_scan.py` |
| `docs/60-chowla-variance-deficit.md` | docs/59 の分散の不足を掘った記録。不足は和が $0$ から始まり $h<Y$ のときだけ出る（$h$ に条件がなくても $Y=2^{16}$ で $2.2\%$）。比べる相手はランダムな完全乗法的関数で、それに対しては $-1.7$〜$-3.0$ 標準偏差（docs/59 の有意性の書き方を訂正）。小さい $D$ の強制関係では説明できず、仕組みは未特定。検算は `checks/chowla_variance_deficit.py` |
| `docs/61-prime-pair-residue-bias.md` | 新しい問いの回（5）。素数の組 $(p,p+h)$ の成分の平方非剰余への偏り：双子素数では大きいほうだけ、$h=4$ では小さいほうだけ、$h=6$ では両方。大きさは $-\frac12\#\{q:q^2\mp h\ \text{素数}\}$ と予測でき、$2^{32}$ まで・1000 個の法の平均で合う（$2^{28}$ の双子素数：実測 $-193\pm28$、予測 $-190.5$）。差を $8$〜$30$ に広げても偏る側は予測どおり（$h\bmod3$ で決まる）で、3 次の指標では偏りが出ない。実測と予測の共通のずれは、法 3000 個で $-12\pm6$（約 $2\sigma$）で、確定しない。発見的な予測で証明はない。同じ現象を述べた資料は、探した範囲（arXiv の語と著者名、ウェブ）では見つからなかった（範囲と限界は同文書 2 節）。検算は `checks/prime_pair_residue_bias.py`、`checks/prime_pair_residue_bias_more.py`、`checks/prime_pair_residue_bias_offset.py` |
| `paper/` | 英語の原稿の下書き `local-laws-shifted-primes.tex`（と PDF、25 ページ）。docs/40、43、45、48、49、53、54 の条件つきの定理を、**一般の固定したずれ $b\ne0$** についてまとめたもの（2026-12-06 に書き直し。題は *Local laws for the number of prime factors of shifted primes*）。仮定の出どころは $b=2$、$b=-1$、一般の $b$ の 3 通りに分けて注意 1.1 に書いてあり、一般の $b$ がいちばん弱い。確かめたことと、公開前にまだ確かめるべき箇所は `paper/README.md` |
| `lean/` | Lean 4 のプロジェクト（Lean 4.36.0、Mathlib v4.36.0 で確認） |
| `CLAUDE.md` | このリポジトリで作業する Claude への指示（応答のしかた、進め方、扱いの決まり、構築の手順）。Claude Code は作業の開始時にこのファイルを読む |
| `checks/` | 数値検算に使った Python スクリプト |

## Lean の構築

```
cd lean
lake exe cache get   # Mathlib の構築済みファイルを取得
lake build
```

## English summary

Working notes toward the twin prime conjecture. **Nothing here is a proof.** The first milestone is the
statement P₂ (infinitely many primes p with λ(p+2) = −1). **P₂ is not a result of this repository**: a
stronger statement (Σ_{p≤x} μ(p+2) = o(π(x))) was posted by Lü, Wang and Wu on 2026-10-14 (arXiv:2610.20242,
unrefereed), adapting a manuscript from the same OpenAI collection. This repository records a later walk
through a similar adaptation made without knowledge of that paper, what was checked (reading, numerical checks, four lemmas formalised in Lean 4), a survey
of results published since June 2026 (`docs/15`), and what remains open.
