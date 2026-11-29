# 数値検算のスクリプト

Python 3（numpy）で動きます。`root_number_check.py` だけ `cypari` が必要です。

| スクリプト | 実行 | 内容 |
|---|---|---|
| `lemma_checks.py` | `python3 lemma_checks.py` | 保持率の不等式、組合せ恒等式、重みの恒等式、双線形評価、変数変換 |
| `ideal_operator_toy.py` | `python3 ideal_operator_toy.py` | 理想作用素の定理の有限模型 |
| `lifespan_check.py` | `python3 lifespan_check.py` | 素数 1 個の寿命の展開 |
| `memory_identity_check.py` | `python3 memory_identity_check.py` | 記憶の恒等式（両辺を別々に実装して比較） |
| `root_number_check.py` | `python3 root_number_check.py 12001` | 曲線の符号と λ(n)λ(n+2) の関係 |

結果は `docs/03-verification-log.md` にまとめています。
