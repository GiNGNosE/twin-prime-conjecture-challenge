# 数値検算のスクリプト

Python 3（numpy）で動きます。`root_number_check.py` は `cypari`、下の表の後半は `sympy`、零点の計算は `mpmath` が必要です。

| スクリプト | 実行 | 内容 |
|---|---|---|
| `lemma_checks.py` | `python3 lemma_checks.py` | 保持率の不等式、組合せ恒等式、重みの恒等式、双線形評価、変数変換 |
| `ideal_operator_toy.py` | `python3 ideal_operator_toy.py` | 理想作用素の定理の有限模型 |
| `lifespan_check.py` | `python3 lifespan_check.py` | 素数 1 個の寿命の展開 |
| `memory_identity_check.py` | `python3 memory_identity_check.py` | 記憶の恒等式（両辺を別々に実装して比較） |
| `root_number_check.py` | `python3 root_number_check.py 12001` | 曲線の符号と λ(n)λ(n+2) の関係 |
| `representation_counts.py` | `python3 representation_counts.py` | 平方の和への表し方の個数と素数の判定、双子素数と 2 次曲面の点の対応 |
| `ff_moebius_periodicity.py` | `python3 ff_moebius_periodicity.py` | F_3[t] で μ(f+g³) が g mod f' だけで決まること |
| `liouville_additive_structure.py` | `python3 liouville_additive_structure.py` | 整数の λ に足し算の方向の構造があるかの検定 |
| `zeros_gen.py`、`zeros_resolution.py` | `python3 zeros_gen.py 1000 && python3 zeros_resolution.py` | ゼータの零点から素数を再現するのに必要な零点の数 |
| `circle_method_arcs.py` | `python3 circle_method_arcs.py` | 双子素数の和の周波数ごとの内訳 |
| `arithmetic_derivative_check.py` | `python3 arithmetic_derivative_check.py` | 算術的な微分とヤコビ記号の恒等式 |

結果は `docs/03-verification-log.md`（前半）と `docs/05-new-structures.md`（後半）にまとめています。
