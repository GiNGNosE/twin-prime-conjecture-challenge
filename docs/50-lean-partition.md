# 50. 分割の等式（補題 P）の組合せの部分の Lean による検証（2026-12-06）

出どころの印：[検算] 機械で検査した、[導出] こちらで書いた。

**結論**

1. 補題 P（docs/43 の 2 節、`paper/` の補題 3.1）の**組合せの部分**を Lean 4 で形式化し、検査を通しました [検算]。ファイルは `lean/TwinPrimeChallenge/LocalLaw/Partition.lean`（125 行、`sorry` なし）。使っている公理は Lean の標準の 3 つ（`propext`、`Classical.choice`、`Quot.sound`）だけです。
2. **形式化していない部分があります。** 整数 $u$ と「帯ごとの印の素因数の集合」の対応（きれいな $u$ では、$u/a$ の印の素因数は $u$ のものから $a$ の素数を除いたものになる）は、Lean では書いていません。解析的な部分（(H)、転送、Bombieri–Vinogradov 型の評価）も対象外です。
3. 数学としては小さい結果です。補題 P の証明は 6 行で、誤りの入りにくい箇所です。意味があるのは、「重みを $h=u/a$ の側のデータから計算して足すと、ちょうど 1 になる」という等式が、定義の書き方まで含めて機械で確かめられた点です。

## 1. 何を形式化したか

整数 $u$ を、帯 $i$ ごとの印の素因数の集合 $S_i$ だけで表します（$\omega_i(u)=|S_i|$）。

| Lean の名前 | 中身 | 補題 P での対応 |
| --- | --- | --- |
| `hits S` | $S_i$ が空でない帯 $i$ の集合 | $\mathrm{hits}(u)$ |
| `remove S T c` | $T$ の各帯 $i$ から、選んだ元 $c_i$ を除いた集合の族 | $h=u/a$ の印の素因数（$a=\prod_{i\in T}c_i$） |
| `weight 𝕜 S T K c` | $\prod_{i\in T}\frac{1}{|(\mathrm{remove})_i|+1}\cdot\binom{|\mathrm{hits}(\mathrm{remove})\cup T|}{K}^{-1}$ | $\gamma_T(h)$ から $\Phi_T(h)$ を除いたもの |
| `partition_identity` | $K\le|\mathrm{hits}\,S|$ なら $\sum_{T}\sum_{c}\mathrm{weight}=1$ | きれいで覆われた $u$ での等式 |
| `partition_identity_uncovered` | $|\mathrm{hits}\,S|<K$ なら同じ和は 0 | 覆われていない $u$ |

和は、$\mathrm{hits}\,S$ の $K$ 元部分集合 $T$ と、$T$ の各帯から $S_i$ の元を 1 つずつ選ぶ選び方 $c$ にわたります。重みは「除いた後」の族から計算しているので、補題 P の $\gamma_T(h)$ の定義どおりです。係数体 $\Bbbk$ は標数 0 の任意の体です。

途中の補題：`remove_card`（$i\in T$ なら $|(\mathrm{remove})_i|+1=|S_i|$）、`hits_remove`（$T\subseteq\mathrm{hits}\,S$ なら $\mathrm{hits}(\mathrm{remove})\cup T=\mathrm{hits}\,S$）、`partition_core`（$\prod w_i$ 通りの選び方と重み $\prod 1/w_i$ が打ち消し、$K$ 元部分集合の個数が二項係数になる）。

小さい例：帯が 3 つ、$K=2$、$S_1=\{3\}$、$S_2=\emptyset$、$S_3=\{13,17\}$。$\mathrm{hits}=\{1,3\}$、$T=\{1,3\}$ だけが現れ、選び方は $(3,13)$ と $(3,17)$ の 2 通り。どちらも重みは $\frac11\cdot\frac12\cdot\binom22^{-1}=\frac12$ で、和は 1。

## 2. どう検査したか

- `lean`（4.36.0）で、このファイル単体を、手元にある Mathlib v4.36.0 の構築済みの部分（782 モジュール）に対して検査しました。警告もエラーも出ません。`#print axioms` の結果は上の 3 つです。
- `lake build`（プロジェクト全体の構築）は今回は回していません。この環境から Mathlib の構築済みファイルを取得できないためです。`lean/TwinPrimeChallenge.lean` に import を 1 行足しただけなので、通常の環境では `lake exe cache get` の後に `lake build` で通るはずですが、未確認です。
- 整数との対応を書かなかった理由：手元の Mathlib の構築済みの部分に素数の理論（`Nat.Prime`）が入っておらず、構築し直す時間をかける価値がないと判断しました。数値の側では、`checks/almost_twin_cofactor.py` の第 2 部が、実際の整数（$u\le200000$、小さい帯）で等式を全数確認しています（不一致 0）。

## 3. 位置づけ

README の「Lean による形式化」は、これで代数・組合せの補題 4 本になりました。条件つきの定理（docs/40〜49）の主張そのものは、どれも Lean では検証していません。
