# 46. 「まだ誰も公表していないか」の検索の記録と、新しさについての訂正（2026-12-06）

出どころの印：[原典] 論文の本文（PDF から取り出した文面）をこちらで読んだ、[文献] 取得ツールの要約または要旨で確認、[検算] 計算で確認、[見立て] 未検証の判断。

**結論**

1. docs/40、43、45 と `paper/` の**主張そのもの**（$\omega(p+2)=k$、$\Omega(p+2)=k$ の個数の漸近式、全変動距離、$z^{\omega(p+2)}$ の平均、固定した大きい $k$ での下界）を述べた文書は、下の範囲の検索では見つかりませんでした。
2. **証明の道具は新しくありません。** docs/43 と原稿で「新しい道具」と書いた「$K$ 個組についての分割」は、[Lichtman 2026](https://doi.org/10.48550/arXiv.2611.28392)（11 月 20 日）の分割の変形です。「$p+2$ の側の関数が任意でよい」第 2 種の評価も、OpenAI の原稿と [Hu, Lü, Wang & Wu 2026](https://doi.org/10.48550/arXiv.2611.12756) に明示されています。docs/43、docs/45、原稿を訂正しました。
3. したがって位置づけは「公開済みの 4 本の原稿の部品を組み合わせて書ける系を、最初に書き下した（かもしれない）もの」です。専門家には短い手間で出せる内容で、しかも査読前の原稿の命題に条件づけられています。
4. 検索で「ない」と言える範囲には限りがあります（3 節）。同じ著者たちは 4〜5 週間おきに応用を発表しているので、同じ内容が準備中である可能性は高いと見ます [見立て]。

## 1. 検索した範囲

| 対象 | 方法 | 結果 |
| --- | --- | --- |
| arXiv の math.NT の新着、2026-10-01〜12-03 投稿分（1807 本。API が返す最新は 12-03 投稿分で、12-04 以降の投稿はまだ掲載されていない） | 題名と要旨を語で絞る（shifted prime、$p+2$、number of prime factors、Erdős–Kac、local limit、Hardy–Ramanujan、Sathe、Selberg–Delange、Titchmarsh、Chowla、parity、twin prime、Poisson–Dirichlet など）：55 本。別に、関係する著者名（綴りの違いを含めて約 50 通り）で絞る：70 本。両方の題名を全て見て、関係しそうなものは要旨を読んだ | $\omega(p+h)=k$ の個数、局所極限、全変動距離、$z^{\omega(p+h)}$ の平均を述べた論文はなし [検算：一覧は作業用の控えに保存] |
| Lü–Wang–Wu を引用している論文（Semantic Scholar の引用一覧） | 一覧を取得 | 4 本：Lichtman、Hu–Lü–Wang–Wu、[Jiang, Lau & Lü 2026](https://doi.org/10.48550/arXiv.2611.12467) (not read in full)、[Wang & Yi 2026](https://doi.org/10.48550/arXiv.2609.14492) (not read in full)。どれも上の主張を扱っていない [文献] |
| OpenAI の公開資料（2026-12-04 までの更新） | 目次の第 7 群・第 11 群と、関係する 3 本の原稿（ポアソン–ディリクレ則、偶数個の素因数、重みつき膨張グラフ）の本文を語で検索 | 素因数の個数についての局所的な主張はなし。第 11 群は $p-1$ の**大きい**素因数の同時分布（ポアソン–ディリクレ則）で、個数の法則は含まない [原典] |
| Lichtman の論文の本文 | 要旨、定理 1.1〜1.3、著者の寄与の説明、2 節、4 節の冒頭、補題 6.1、7 節を読み、全文を語で検索 | 下の 2 節。$\omega(p+2)=k$、局所極限、Erdős–Kac、$\tau_k$ についての記述はなし [原典] |
| ウェブ検索 | 英語で 12 通り（shifted primes と exactly k prime factors、local limit、Sathe–Selberg analogue、Timofeev lower bound、Erdős–Kac、Lichtman の分割の応用、著者名と HAL、Tao のブログ、MathOverflow、erdosproblems.com など） | 該当する主張はなし。Ford 2021 の「下界はどの $k$ についても未知」という記述より後に、それを覆す主張は見つからない |

検索で新しく分かった近い結果：

- [Ford 2024](https://doi.org/10.48550/arXiv.2408.03803)：$p+a$ の素因数のうち $y$ 以下のものについて、Kubilius 型の模型との全変動距離を $\ll e^{-\alpha u\log u}+(\log x)^{-A}$（$u=\log x/\log y$）で抑える。応用は $y\le x^{o(1)}$ の素数の集合についてのもので、$\omega(p+a)$ 全体の局所的な法則は与えない [文献]。こちらの定理 D（全ての素因数についての全変動距離、条件つき）の「小さい素因数だけ・無条件」の版にあたります。原稿の背景と注意に加えました。
- [Fan 2025](https://doi.org/10.48550/arXiv.2508.06005) (not read in full)：篩で残る集合についての重みつきの Hardy–Ramanujan 型の不等式。上界の側。
- [Tao & Teräväinen 2025](https://doi.org/10.48550/arXiv.2512.01739) (not read in full)：整数の組 $(n,n+1)$ についての $\omega$ の問題（$\omega(n)=\omega(n+1)$ の個数など）。素数の引数ではない。
- [Sehrawat 2026](https://doi.org/10.48550/arXiv.2603.11196) (not read in full)：$\varphi(p-1)/(p-1)$ などの極限分布の性質。素因数の個数の法則ではない。

## 2. Lichtman の論文との関係 [原典]

Lichtman の証明の骨組み（2 節、4 節、6 節、7 節）：

- $[\exp(L^{\alpha}),\exp(L^{\beta})]$（$0<\alpha<\beta<\tfrac12$）を $(y,y^2]$ の形の区間 $B\approx\frac{\beta-\alpha}{\log 2}\log L$ 個に分ける。区間が $n$ の素因数を含むとき「成功」と呼ぶ。成功した区間が $3k$ 個以上ある $n$ を「典型的」、それ以外を「例外的」と呼ぶ。
- 典型的な数の指示関数 $T$ を、「最初に成功した $3k$ 個の区間の組が $J$ である」という互いに交わらない指示関数 $\phi_J$ の和に**等式で**書く（式 (4.3)）。$J$ のうち 3 つおきの $k$ 個を「能動的」な区間とし、そこから素数を 1 個ずつ取り出すのに Ramaré の恒等式（補題 6.1。重み $\prod_i\frac1{\omega_i(v/a)+1}$）を使う。
- 各型 $\phi_J$ について、$\log$ の任意のべきを節約する評価を示す（命題 7.3、系 7.4）。相手側の重みは絶対値 1 以下なら何でもよい。
- 例外的な数は密度 $L^{-(\beta-\alpha)+o(1)}$ で、これが最終的な誤差になる。

こちらの補題 P（docs/43 の 2 節、原稿の補題 3.1）との対応：

| | Lichtman | 補題 P |
| --- | --- | --- |
| 帯 | 隣り合う区間 $(y,y^2]$、個数は $\asymp\log L$ | 指数 $a_i\in(0.1,0.2)$ を固定した離れた帯、個数 $N$ は固定 |
| 等式の作り方 | 「最初に成功した $3k$ 個」で分ける | 当たった帯の $K$ 個組を全て同じ重み $\binom{|\mathrm{hits}|}{K}^{-1}$ で使う |
| 素数の取り出し | Ramaré の恒等式、重み $\prod\frac1{\omega_i+1}$ | 同じ重み $\prod_{i\in T}\frac1{\omega_i(h)+1}$ |
| 残る数 | 密度 $L^{-(\beta-\alpha)+o(1)}$（量的） | Ford の上界で、$\omega=k$ の数の中での割合 $\ll\binom N{K-1}2^{-\varepsilon N/2}$（$N\to\infty$ で 0。速さなし） |

小さい例で見ると同じ仕組みです。帯が 3 個、$K=2$、$u$ が帯 1 に素因数 1 個、帯 3 に 2 個持つとき、補題 P は $T=\{1,3\}$ だけを使い、帯 3 の素因数の選び方 2 通りにそれぞれ重み $\tfrac12$ を付けます。この「選び方の数で割る」のが Ramaré の恒等式です。

**経緯。** Lichtman の論文の本文は 12 月 1 日以降に読んでおり、「典型的／例外的」の分け方は docs/32、docs/37、docs/38 に記録してあります。それにもかかわらず、12 月 5 日に補題 P を書いたときに結びつけず、docs/43 と原稿、および 12 月 5 日のユーザーへの説明で「新しい道具」と書きました。これは誤りです。

**Lichtman の論文にないもの。** 定理は $\mu$、$\lambda$ と、$p-1$ の最大素因数（定理 1.3、主項つき）についてです。素因数の個数についての主張はありません。ただし、彼の枠組みは帯の個数が増える量的な形なので、こちらの定理 C・D を「$\log x$ のべきの誤差つき」で出せると見ます [見立て：確かめていない]。その場合、こちらの定理（速さなし）はその弱い形になります。

## 3. 「見つからなかった」と言える範囲の限界

- arXiv の 12 月 4 日以降の投稿分は、検索の時点でまだ掲載されていません。
- 講演、準備中の原稿、検索エンジンに載っていないページ、英語以外の資料は調べられていません。
- 語による絞り込みなので、別の言い回しで同じ内容を述べた論文を落とす可能性があります。著者名での絞り込みはその対策ですが、完全ではありません（docs/39 で Hu–Lü–Wang–Wu を見落とした前例があります）。
- このリポジトリ自体が公開されていて検索エンジンに載っています。「インターネット上で公表されている」という意味では、12 月 5 日のコミット（`ef40f1e`〜`055caea`）がこれらの主張の公開の記録になっています。

## 4. 何が新しいと言えて、何が言えないか

| 項目 | 状態 |
| --- | --- |
| 定理 C、C$_\Omega$、D、系 M、定理 A の**主張** | 検索した範囲では、他に述べた文書なし |
| 補題 P（分割） | 新しくない（Lichtman の分割の変形） |
| 任意の関数についての第 2 種の評価 | 新しくない（OpenAI の原稿の定理 3.1、Hu–Lü–Wang–Wu の補題 4.1、LWW の命題 4.2・5.3） |
| 覆われていない数を Ford の上界で抑え、$x\to\infty$ の後で $N\to\infty$ とする議論 | 他で見ていない。ただし Lichtman の例外的な数の評価の、速さのない版 |
| 補題 U（$\Omega$ を固定した無条件の上界） | Ford の定理 1 の使い方。既にある可能性あり [見立て] |
| 定数 $\lambda_2$、$\lambda_2^\Omega$ と数値の検算 | こちらで計算。模型（重み $\mathfrak S(u)$ の奇数）は Hardy–Littlewood の予想から自然に決まるもの |

読み方について：Ford 2024 と Andreevski の論文は取得ツールによる全文の要約で読んでおり、本文そのものではありません。そこから引いた式や範囲を使う前に、原文で確かめてください。

## 5. 追記：再検索（2026-12-06、別の環境から）

結論：**新しく見つかったものはありません。ただし arXiv の 12 月 4 日以降の投稿分は、今回もまだ確認できていません**（API が返す最新が 12-03 投稿分のまま）。次に作業するときにもう一度検索が必要です。

| 範囲 | 方法 | 結果 |
| --- | --- | --- |
| arXiv、著者名（Lichtman、Zhiwei Wang、Jie Wu、Guangshi Lü、Kevin Ford、Yuchen Ding） | API、新着順、11-15 以降の投稿・改訂を見る | 既知の 2 本（arXiv:2611.28392v1、arXiv:2610.20242v2）のほかに該当なし [文献：題名] |
| arXiv、語（shifted prime(s)、Chowla、largest prime factor、Sathe / Selberg–Delange、Hardy–Littlewood–Chowla、twin prime(s)、Titchmarsh divisor、Erdős–Kac + shifted） | 同上 | 該当なし。出てきたのは §1 に既にある Yang、Sehrawat など [文献：題名] |
| arXiv の math.NT、12-02〜12-03 投稿分（66 本） | 題名と要旨を語で絞る | 該当なし [文献：題名と要旨] |
| OpenAI の公開資料 | 更新履歴 | 12-04 付の更新は 4 次元球面の原稿 6 本の追加（履歴の説明文による）。数論の追加は説明文からは読み取れない。目次そのものは見直していない [文献] |
| ウェブ検索 2 回（$\omega(p+2)$ の局所的な法則、Sathe–Selberg とずらした素数） | 標準の検索 | 該当なし。出てきたのは Ford（arXiv:2101.03440、arXiv:2408.03803）、Ding–Wang など既に引いているもの |

限界は §3 と同じです。著者名での検索は arXiv に載っている名前の綴りに依存します。Hu–Lü–Wang–Wu の 4 人目（G. Hu）は名前だけでは絞れず、語との組み合わせでしか探していません。

## 6. 追記：3 回目の検索（2026-12-06、原稿を一般のずれ $b$ に書き直したあと）

結論：**同じ主張の続報は見つかっていません。arXiv の 12 月 4 日以降の投稿分は、今回も確認できていません。** 検索した時刻は協定世界時で 12 月 5 日（土）19 時 40 分で、API が返す数論の最新は 12-03 投稿分（26 本）のままでした。金曜の投稿分が載るのは週明けです。**次に作業するときに、まずこの検索をやり直してください。**

| 範囲 | 方法 | 結果 |
| --- | --- | --- |
| arXiv の math.NT、新しい順に 150 本（11-30〜12-03 投稿分） | 題名と要旨を語で絞る | 該当なし（当たったのは無関係の 3 本）[文献：題名と要旨] |
| 著者名（Lichtman、Zhiwei Wang、Jie Wu、Guangshi Lü、Teräväinen、Gorodetsky、Kevin Ford、Pilatte） | API、更新順、12-01 以降の投稿・改訂 | 該当なし [文献：題名] |
| 語（shifted primes、Chowla、prime predecessor(s)、Hardy–Littlewood–Chowla、Titchmarsh divisor、local limit / Sathe ＋ prime） | 同上 | 12-01 以降は既知の 2 本の改訂だけ（Sehrawat、Chowla の余弦問題） |
| OpenAI の公開資料 | 更新履歴 | 最新は 12-05 付（4 次元球面の原稿 6 本）。5 節の時点から変化なし |
| ウェブ検索 2 回 | 標準の検索 | 該当なし |

**5 節・docs/53 で未確認としていた論文** [文献：要旨]。O. Gorodetsky, L. Grimmelt, *On an Erdős–Kac-type conjecture of Elliott*（arXiv:2307.13585、2023 年 7 月。v3 は 2024 年 7 月）。

- 内容：Elliott–Halberstam の $\sum_{p<n}2^{\omega(n-p)}\sim\varphi(n)$ を出発点に、重み $2^{\omega(n-p)}$ をつけた $\omega(n-p)$ が $2\log\log n$ を中心とする正規分布に従うこと（Elliott の予想）を、Bombieri–Vinogradov の定理から示す。ポアソン–ディリクレ分布についての関連する結果も含む。
- こちらとの関係：**こちらの主張と重なりません**が、関連研究として引くべきものです。$z=2$ では $2^{\omega}$ が約数についての和なので、分布が（積分した形で）無条件に分かります。こちらの定理は個々の $k$ についての局所的な形で、全ての $z>0$ を扱い、条件つきです。ずれも違います（あちらは $n-p$、こちらは固定した $b$）。
- 原稿への反映：系 1.5 の後の「$z=2$ の場合の出典は探していない」という記述を、この論文と Elliott–Halberstam への言及に替え、文献に加えました。要旨しか読んでいないことも原稿に書きました。
- docs/53 の 4 節で「題からは中心極限定理の型と見る」とした見立ては当たっていました。

限界は 3 節・5 節と同じです。

## 7. 追記：4 回目の検索（2026-12-07、予約した自動実行）

結論：**同じ主張の論文は見つかっていません。今回は arXiv の 12 月 4 日投稿分が掲載されていて、5 節・6 節で残っていた穴の大部分が埋まりました。** 検索した時刻は協定世界時で 12 月 7 日（月）4 時 33 分〜4 時 37 分。API が返した数論の最新は 12-04 の 18 時 35 分（協定世界時）投稿の 1 本で、12-04 投稿分は 17 本でした。**12-04 の 19 時ごろ（締め切り）より後から週末にかけての投稿分は、まだ掲載されていません**（掲載は協定世界時で 12-08 の 1 時ごろの見込み [記憶：arXiv の掲載の日程]）。

| 範囲 | 方法 | 結果 |
| --- | --- | --- |
| arXiv の math.NT、新しい順に 300 本（11-26〜12-04 投稿分。12-03 が 35 本、12-04 が 17 本） | 12-03 以降の題名と要旨を語で絞る（shifted prime(s)、Chowla、Liouville、Möbius、twin prime、prime factors、largest prime factor、$p+2$、$p-1$、Bombieri、Sathe、Erdős–Kac、parity、Titchmarsh、Hardy–Littlewood、local limit、prime predecessor、Poisson–Dirichlet）。12-04 の 17 本は題名を全部見た | 該当なし。語に当たったのは無関係の 6 本（下に記す）[文献：題名と要旨] |
| 著者名（Lichtman、Zhiwei Wang、Jie Wu、Guangshi Lü、Teräväinen、Gorodetsky、Kevin Ford、Pilatte、Guangwei Hu） | API、更新順、12-01 以降の投稿・改訂 | 該当なし（12-01 以降の投稿・改訂は 1 本もない）[文献：題名] |
| 語（shifted prime(s)、Chowla、prime predecessor(s)、Hardy–Littlewood–Chowla、Titchmarsh divisor、local limit ＋ prime、Sathe ＋ prime、Erdős–Kac、twin primes、largest prime factor） | 同上 | 12-01 以降は 3 本だけ：既知の 2 本の改訂（Sehrawat arXiv:2603.11196v18、Chowla の余弦問題 arXiv:2610.17160v4）と、下の arXiv:2612.06904 |
| 既知の 3 本の版 | 番号で照会 | 変化なし：arXiv:2610.20242 は v2（11-19）、arXiv:2611.12756 は v1、arXiv:2611.28392 は v1 |
| OpenAI の公開資料 | 更新履歴（最新 5 件） | 最新は 12-05 付（4 次元球面の原稿 6 本）のまま。それより後の更新はない |

語に当たったが無関係と判断したもの [文献：題名と要旨]：

- arXiv:2612.06904（Yu-jie Wang、12-04）：題に Chowla とあるが、剰余類の和集合についての Chowla の定理の類似で、加法的組合せ論。チャウラ予想やずらした素数とは別の話題。
- arXiv:2612.04863（J. Wang, T. Zhu, X. Song、12-03）：ゴールドバッハ問題での Chen 型の評価の改良。篩の話題としては近いが、$\omega(p+b)$ の個数の法則ではない。
- arXiv:2612.07569、arXiv:2612.05177（parity の語）、arXiv:2612.06113（Bombieri の語）、arXiv:2612.06532（prime factors の語）：$L$ 関数、岩澤理論、無理数度の話題。

限界は 3 節・5 節と同じです。加えて、(1) 12-04 の締め切り後から 12-07 までの投稿分は未掲載なので、**12-08 以降にもう一度だけ検索が要ります**。(2) 今回はウェブ検索をしていません（予約した手順に含まれていないため）。(3) math.NT 以外の分類（math.PR、math.CO）だけに出された論文は、語と著者名の検索でしか拾えません。

## 文献

- J. D. Lichtman, *Improved bounds for the binary Chowla conjecture*：<https://arxiv.org/abs/2611.28392>
- G. Lü, Z. Wang, J. Wu, *On the Hardy–Littlewood–Chowla conjecture*：<https://arxiv.org/abs/2610.20242>
- G. Hu, G. Lü, Z. Wang, J. Wu, *On the higher-order Titchmarsh divisor problem*：<https://arxiv.org/abs/2611.12756>
- OpenAI, *The Poisson–Dirichlet law for prime predecessors*（2026-09-24、公開資料の第 11 群）
- K. Ford, *A Hardy–Ramanujan type inequality for shifted primes and sifted sets*：<https://arxiv.org/abs/2101.03440>
- K. Ford, *Poisson approximation of prime divisors of shifted primes*：<https://arxiv.org/abs/2408.03803>
- S. Fan, *The Hardy–Ramanujan inequality for sifted sets and its applications*：<https://arxiv.org/abs/2508.06005>
- T. Tao, J. Teräväinen, *Quantitative correlations and some problems on prime factors of consecutive integers*：<https://arxiv.org/abs/2512.01739>
