# twin-prime-conjecture-challenge

双子素数予想に向けた試行錯誤の記録です。計算、文献の読解、Lean による形式化を置いています。

## 現在の状態（2026-11-30）

**このリポジトリは、どの予想の証明も主張していません。**

最初の中間目標は次の主張です。

> **P₂**：λ(p+2) = −1 となる素数 p が無限に存在する（λ は Liouville 関数。p+2 の素因数の個数が奇数）。

| 項目 | 状態 |
|---|---|
| P₂ | **条件つき**。OpenAI が 2026 年に公開した AI 生成の原稿（未査読）の定理が正しければ従う、という段階 |
| 原稿の定理の検証 | 中心の定理を原文で通読し、誤りは見つかっていない。査読の代わりにはならない |
| p+2 版への書き換え | 変更点を特定済み（`docs/02-p2-adaptation.md`）。全文の書き下しは未了 |
| Lean による形式化 | 代数・組合せの補題 3 本のみ（`lean/`）。解析的な部分は未着手 |
| 双子素数予想 | 未解決。この方法では届かない理由を `docs/04-findings-and-strategy.md` に整理 |

P₂ は双子素数予想ではありません。P₂ で得られる p+2 は、小さい素数を含む多数の素因数を持ちます。

## 方法の出どころ

P₂ の論法は、こちらの独自のものではありません。次の原稿の方法を、ずれ p−1 から p+2 に移したものです。

- OpenAI, *Prime Predecessors with an Even Number of Prime Factors*（2026-09-17）
- OpenAI, *Weighted dilation graphs, smooth shifted primes and totient fibers*（2026-09-24）
- OpenAI, *The Poisson–Dirichlet law for prime predecessors*（2026-09-24）。2026-11-30 から参照（`docs/14-other-manuscripts.md`）
- 公開場所：<https://github.com/openai/math>

いずれも AI が書いた未査読の原稿で、Lean の形式化はついていません。このリポジトリには原稿の本文を複製していません。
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
| `lean/` | Lean 4 のプロジェクト（Lean 4.36.0、Mathlib v4.36.0 で確認） |
| `checks/` | 数値検算に使った Python スクリプト |

## Lean の構築

```
cd lean
lake exe cache get   # Mathlib の構築済みファイルを取得
lake build
```

## English summary

Working notes toward the twin prime conjecture. **Nothing here is a proof.** The first milestone is the
statement P₂ (infinitely many primes p with λ(p+2) = −1). It is *conditional* on unrefereed AI-generated
manuscripts released by OpenAI in 2026; this repository records how their argument for p−1 transfers to p+2,
what was checked (reading, numerical checks, three lemmas formalised in Lean 4), and what remains open.
