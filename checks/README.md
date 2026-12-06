# 数値検算のスクリプト

Python 3（numpy）で動きます。`root_number_check.py` は `cypari`、下の表の後半は `sympy`、零点の計算は `mpmath` が必要です。

| スクリプト | 実行 | 内容 |
|---|---|---|
| `lemma_checks.py` | `python3 lemma_checks.py` | 保持率の不等式、組合せ恒等式、重みの恒等式、双線形評価、変数変換 |
| `ideal_operator_toy.py` | `python3 ideal_operator_toy.py` | 理想作用素の定理の有限模型 |
| `lifespan_check.py` | `python3 lifespan_check.py` | 素数 1 個の寿命の展開 |
| `memory_identity_check.py` | `python3 memory_identity_check.py` | 記憶の恒等式（両辺を別々に実装して比較） |
| `root_number_check.py` | `python3 root_number_check.py 12001` | 曲線の符号と λ(n)λ(n+2) の関係 |
| `reading_checks.py` | `python3 reading_checks.py` | 原稿 02、04、06 節と補題 2.9、7.4 で使われる補題・恒等式（解の個数、ふるいの挟み込み、密度の積分恒等式） |
| `representation_counts.py` | `python3 representation_counts.py` | 平方の和への表し方の個数と素数の判定、双子素数と 2 次曲面の点の対応 |
| `ff_moebius_periodicity.py` | `python3 ff_moebius_periodicity.py` | F_3[t] で μ(f+g³) が g mod f' だけで決まること |
| `liouville_additive_structure.py` | `python3 liouville_additive_structure.py` | 整数の λ に足し算の方向の構造があるかの検定 |
| `zeros_gen.py`、`zeros_resolution.py` | `python3 zeros_gen.py 1000 && python3 zeros_resolution.py` | ゼータの零点から素数を再現するのに必要な零点の数 |
| `circle_method_arcs.py` | `python3 circle_method_arcs.py` | 双子素数の和の周波数ごとの内訳 |
| `arithmetic_derivative_check.py` | `python3 arithmetic_derivative_check.py` | 算術的な微分とヤコビ記号の恒等式 |
| `prime_machines.py` | `python3 prime_machines.py` | 素数を順に出す分数の列と定数、打ち切りの影響、Robinson の恒等式 |
| `character_predictor.py` | `python3 character_predictor.py` | μ を真似る指標から作った素数の予測関数の純度（実在の指標と仮想の関数） |
| `character_records.py` | `python3 character_records.py` | 小さい素数で −1 が最も長く続く実指標の記録 |
| `smooth_pairs.py` | `python3 smooth_pairs.py` | 7 以下の素因数だけの数で差が 2 の組 |
| `det_form_mu.py` | `python3 det_form_mu.py` | 行列式の式 ad−bc=2 の上の 4 変数の和（μ、λ、無作為な符号） |
| `det_form_worst.py` | `python3 det_form_worst.py 1500` | 和を大きくする数列の探索と、掛け算の波との相関 |
| `det_form_zoo.py` | `python3 det_form_zoo.py 1500` | 波でない構造的な数列での値、変数 2 つを素数にした行列の特異値 |
| `pell_trace.py` | `python3 pell_trace.py` | チェビシェフ写像での不変性、類群の 2 階数と双子素数（要 cypari） |
| `ff_det_form.py`、`ff_two_point.py` | `python3 ff_det_form.py` など | F_3[t] での 4 変数の和、3 乗の方向の 1 周期分の 2 点和 |
| `det_more.py`、`det_starts.py` | `python3 det_more.py` など | 極値の近く、滑らかな変数 1 つの場合、出発点による違い（`det_form_worst.py` と同じ場所で実行） |
| `det_anomaly.py`〜`det_anomaly3.py`、`det_check_random.py` | 順に実行 | 波と合わないように見えた数列の解析（周波数の大きい波だった）と、到達点の再確認 |
| `one_sided.py` | `python3 one_sided.py` | 片側の形：S₁、S₂ と素因数の個数ごとの内訳、ずらした素数の上の μ の和 |
| `parity_split.py` | `python3 parity_split.py` | 片側の形を偶奇で分けた恒等式の確認、各項の正負の部分、等差数列の中の λ(p+2) |
| `f2_rank.py`、`f2_types.py` | `python3 f2_rank.py` など | 粗い対の間の乗法的な関係の個数（F₂ 上の階数）と、対の種類ごとの内訳 |
| `four_sums.py` | `python3 four_sums.py` | 粗い対の上の 4 つの和と双子素数の個数の一致、粗い数の上の λ の平均、λ を使った片側の形 |
| `bloch_check.py` | `python3 bloch_check.py`（`checks/` の中で実行） | 周期性による移し替え：整数の上のノルムと、剰余の模型でのノルムの一致 |
| `moments_small_vs_haar.py`、`moments_small_windows.py`、`moments_threshold.py` | 同上（数分かかる） | 小さい整数の区間での閉じた歩みの和を、剰余が独立一様な模型と比べる |
| `trace_loss.py` | 同上 | 「最大固有値は跡以下」で実際にどれだけ失っているか |
| `sieve_lp.py`、`lp_tables.py`、`lp_gamma.py`、`lp_refine.py` | `python3 sieve_lp.py` など（`checks/` の中で実行、数分） | 素数を出すのに必要な双線形情報の量：仮想の世界を探す線形計画。文献の値との照合、範囲と水準を変えた表 |
| `m3.py` | `python3 m3.py` | 具体的な仮想の世界のしきい値（$M_3(\theta)=1/2$ となる $\theta$） |
| `type2_svd.py`、`type2_svd_rect.py` | `python3 type2_svd.py big` | 必要な双線形の和の最大特異値を、独立な乱数の模型と比べる |
| `six_form.py`、`six_form_se.py` | `python3 six_form.py 200` | $abc-def=2$ の 6 変数の和を大きくできる係数の探索、$\lambda$ の値の有意性 |
| `pseudo_twin.py` | `python3 pseudo_twin.py` | 模型の数列（擬似双子素数）の個数と、本物の相手の集合との構造の違い |
| `lp_eta.py`、`lp_eta_onesided.py` | `python3 lp_eta.py 60 5`（十数分） | 双線形の情報が粗い場合（両側・片側）に残る素数の下界 |
| `rectangles.py` | `python3 rectangles.py`（数分） | 「mn−2 が素数」のグラフの長方形の個数を、予測・乱数のグラフ・偶奇の世界と比べる |
| `lp_patterns.py`、`lp_patterns_g0.py` | `python3 lp_patterns.py` | どの型の個数が分かれば足りるか（目安）と、小さい素因数を許したときの変化 |
| `folded_identity.py` | `python3 folded_identity.py` | 約数を √n 未満に折り返した恒等式 $T=S_1-S_\lambda$ の確認と内訳 |
| `lp_lambda.py`、`lp_lambda_b.py`、`lp_eta_g0.py` | `python3 lp_lambda.py`（十数分） | λ を掛けた 1 変数の情報だけで足りるか、必要な水準と精度、切り捨てへの依存 |
| `almost_twin.py` | `python3 almost_twin.py 2e8` | 「素数 × 小さい因子」の差 2 の対の個数と、素数を代用（小さい素因数を持たない整数 × 密度）に置き換えた値の比較 |
| `lp_one_side.py` | `python3 lp_one_side.py 120`（`checks/` の中で実行、数分） | 双線形の情報が小さい因子の側だけにある場合の、素数の下界 |
| `bilinear_chowla.py` | `python3 bilinear_chowla.py`（1 分程度） | 行列 λ(ef+2) の最大特異値を、独立な符号の行列と比べる |
| `semiprime_twin.py` | `python3 semiprime_twin.py 2e8` | N = p'P'（素数 2 個）で N−2 = s·q となる個数と、大きい素数を代用に置き換えた値の比較 |
| `almost_twin_constant.py` | `python3 almost_twin_constant.py 2e8` | `almost_twin.py` の個数を、局所密度からの予測（主項の定数）と照合 |
| `vaughan_twin_split.py` | `python3 vaughan_twin_split.py 1e7 0.2 5 47`（数秒） | $\sum\Lambda(n)\Lambda(n+2)$ を Vaughan の恒等式で 4 つの部分に分け、(II,II) を印の有無で分ける。恒等式の照合つき（docs/18） |
| `twin_sum_by_divisor_product.py` | `python3 twin_sum_by_divisor_product.py 1e6`（20 秒程度） | $\sum\Lambda(n)\Lambda(n+2)$ を $\mu(d_1)\mu(d_2)$ の和として書き、2 つの約数の大きさで領域に分けた寄与と絶対値の和（docs/20 §2） |
| `rough_pair_types.py` | `python3 rough_pair_types.py 1e7 47`、`python3 rough_pair_types.py 4e7 342 0.5`（数秒〜1 分） | 小さい素因数を持たない対 $(n,n+2)$ を素因数の個数で分けた重みつきの個数、（素数, 素数）−（合成数, 合成数）の恒等式、偶奇の和 $R,S_1,S_2,S_{12}$ と双子素数の個数の関係（docs/18 §3、docs/19 §2） |
| `large_marks_offdiag.py` | `python3 large_marks_offdiag.py 2e7 11`（数秒） | 印を 1 個の素数とし、その大きさを $\exp(\sqrt{\log X})$ の先まで上げたとき、2 乗和の非対角部分が自明な上界に比べて小さいままか（docs/17 §4） |
| `marked_unmarked_split.py` | `python3 marked_unmarked_split.py 1e8 0.45 5 7`（30 秒程度） | $\sum_p\Lambda(p+2)$ を、約数 $d\le\alpha$ の部分と残りに分け、$p+2$ が印の素数を持つ場合と持たない場合で比べる（docs/16 §3） |
| `ff_coset_character.py` | `python3 ff_coset_character.py 7`（1 秒） | $\mathbb F_3[T]$ で Pellet の公式と、微分が同じ剰余類の上で $\mu$ が法 $r'$ の指標になることを総当たりで確認し、例を 1 つ表にする（docs/21 §2.2） |
| `ff_coset_sums.py` | `python3 ff_coset_sums.py 200 7 6,9,12,15,18,21`（40 秒） | $q=3$ で、その剰余類の上の $\mu$ の和と 2 点の和が実際にどれだけ打ち消すかを測り、証明済みの上界と並べる（docs/21 §3.3） |
| `root_number_twin.py` | `python3 root_number_twin.py 300000`（5 秒、`cypari` が必要） | $y^2=x(x-n)(x+2)$ の根数と $\lambda(n)\lambda(n+2)$ の関係、1 点の形 $\mu(n)=\pm w(E'_n)$、$q$ 展開から符号を読む方法の照合（docs/21 §4） |
| `ff_digit_formula.py` | `python3 ff_digit_formula.py 6`（30 秒） | $\mathbb F_3[T]$ で $\mu$ を $U=T^3$ の 3 つの桁の Jacobi 記号で書く式の照合と、$f''=0$ の平面の上の 2 点の和（docs/21 §8） |
| `ff_three_directions.py` | `python3 ff_three_directions.py 3`（数秒） | $\mathbb F_3[T]$ で、$f$ を通る 3 方向の直線に沿って $\mu$ が指標になること、判別式の形 $e f=f'^2-D$ と $\mu$ の式、微分の次数ごとの剰余類の上の 2 点の和（docs/22） |
| `ff_char2_probe.py` | `python3 ff_char2_probe.py 200 5 34 16 8`（数秒） | $\mathbb F_2[T]$ で、同じ微分を持つ $f+f't^2$ に沿った $\mu$ の変化を $t$ の係数の関数として表にし、$\mathbb F_2$ 上の多項式としての次数を測る（docs/22 §9） |
| `fifth_method_screen.py` | `python3 fifth_method_screen.py 1e6 100 20000`（10 分程度、`cypari` が必要） | 候補の判定用：Selmer 群の階数の極限分布でモーメントが偶奇を区別しないこと、$y^2=x(x-n)(x+2)$ の 2-Selmer 階数の型ごとの分布、類数関係式と素数の検出（docs/23） |
| `lemniscate_divisibility.py` | `python3 lemniscate_divisibility.py 2001`（30 秒） | レムニスケート正弦の原点での微分 $A_a$ が、$p\equiv3\pmod4$ の素数の $\lfloor ap/(p^2-1)\rfloor$ 乗で割り切れることの確認と、割り切れと大きさの比較（docs/24 §1.3） |
| `parity_sensitivity.py` | `python3 parity_sensitivity.py 400000 74 1500`（4 分、`cypari` が必要） | 小さい素因数のない対の上で、候補の量と $\lambda(n)\lambda(n+2)$・根数との相関を測る（docs/24 §4） |
| `formal_group_hankel.py` | `python3 formal_group_hankel.py 96 64`（30 秒、`cypari` が必要） | 形式群の指数関数の係数の Hankel 行列式について、分母（$p$ 進の側）と大きさ（複素数の側）を比べ、通常還元の素数の和の下界を出す。乗法群、CM を持つ 2 曲線、CM のない 1 曲線（docs/25 §2） |
| `honda_prescribed_heights.py` | `python3 honda_prescribed_heights.py 200 18`（数秒、`cypari` が必要） | 素数ごとに高さを指定した形式群（全素数で高さ 2、双子素数でだけ高さ 2、対照）の整数性、割り切れ、大きさ、Hankel 行列式（docs/25 §3） |
| `twin_onesided_split.py` | `python3 twin_onesided_split.py 1e8`（数秒） | $\sum\log p\cdot\Lambda_2(p+2)$ を、双子素数の部分 $P$ と「素数 2 個の積」の部分 $E$ に分けた値（docs/25 §5） |
| `prime_pair_count_mod8.py` | `python3 prime_pair_count_mod8.py 1e6`（数秒） | $\sum2^{\omega(n)+\omega(n+2)}$ が、素数べきの対の個数を 8 を法として厳密に与えることの確認（docs/25 §5.4） |
| `zeta_zeros.py` | `python3 zeta_zeros.py 80000 zeros_80000.npy`（20 秒、`mpmath` が必要） | Riemann–Siegel の公式で $\zeta$ の零点を計算する。補正項の係数は表を使わず母関数から計算し、$Z(t)$ を `mpmath` と、零点の個数を $\theta(T)/\pi+1$ と照合する（docs/26 §2） |
| `twin_sum_from_zeros.py` | `python3 twin_sum_from_zeros.py 1000 zeros_80000.npy 2.4 0.6 0.2`（2 分） | ならした素数の密度 $D(x)$ とずれ $c$ の相関 $\int D(x)D(x+c)dx$ を、零点の側と素数の側の両方から計算して照合し、零点の対の和 $Q_c$ を出す（docs/26 §2） |
| `prime_polynomial_high_frequency.py` | `python3 prime_polynomial_high_frequency.py`（1 秒、`mpmath` が必要） | 素数の Dirichlet 多項式 $\sum_{N<p\le2N}p^{-1+it}$ を $t$ が $10^{60}$ までの高さで計算し、平方根の大きさに収まることを見る（docs/27 §2.1） |
| `prime_pairs_short_shifts.py` | `python3 prime_pairs_short_shifts.py 1e8 1000`（10 秒） | 偶数のずれ $h\le H$ の全てについて、素数の対 $(p,p+h)$ の個数と Hardy–Littlewood の予測の比を出す（docs/27 §3.3） |
| `prime_pairs_average_proof_check.py` | `python3 prime_pairs_average_proof_check.py 200000 400`（2 秒）、`... 2000000 2500`（2 分） | docs/28 の証明の式の検算：分解の恒等式、主項・交差項の大きさ、弧と窓の上の 2 乗積分、Fejér 核の不等式、例外のずれの個数 |
| `derivative_substitutes.py` | `python3 derivative_substitutes.py 200000 300000`（1 秒） | 微分の整数での類似（docs/29 §3）：算術的微分の Jacobi 記号が $\nu(m)=(-1)^{k_3(k_3-1)/2}$ になること、因数分解なしの合同式、族 $n+g^p$ での余因子と Fermat 商の一致、差が全て冪数である集合の最大の大きさ |
| `parity_sources.py` | `python3 parity_sources.py 20000 4000`（3 秒）、`... 20000 30000`（11 秒）。cypari が必要 | 素数ごとの符号 $-1$ の出どころ（docs/29 §3.4、§4）：直線 $n_0+g^3$ の上での $\mu$ と記号の相関（空振り）、Gross–Zagier の公式、$\mathbb Q(\sqrt{n(n+2)})$ と $\mathbb Q(\sqrt{-n(n+2)})$ の類数による双子素数の判定、新形式の次元公式の中の $\mu(N)$ |
| `pretender_weights.py` | `python3 pretender_weights.py 1e7`（3 秒）、`... 3e7`（8 秒、メモリ約 2 GB） | docs/30 §4、§5：(a) $\Lambda$ を約数 $\sqrt x$ で切った分解での $T,A,B$ と、$A$ の素因数の個数ごとの内訳。(b) $\psi=\chi_{-4}$ の重み $\psi*\log$ で、分裂する素数を $\sqrt x$ まで篩ったあとの和の内訳（素数、交差項、それ以外） |
| `jacobi_autocorrelation.py` | `python3 jacobi_autocorrelation.py`（数秒）。cypari が必要 | docs/31 §2：$\mu(N)=\sum_a\bigl(\tfrac{a(a+t)}{N}\bigr)$ の確認、$S_{n(n+2)}(h)=S_n(h\bar2)S_{n+2}(-h\bar2)$、Weil の上界による素数の特徴づけ、4 乗の平均と $2^{\omega(N)}$、小さい $a$ からの主項の部分和、一般のモーメントと $m(s)^{\omega(N)}$ |
| `saturation_ratio.py` | `python3 saturation_ratio.py`（3 秒）。cypari が必要 | docs/32 §2：飽和率（$\binom{2n}{n}$、$\prod(ab-2)$、$\prod\Phi_m(a)$）、von Staudt の判定が Carmichael 数で崩れること、Clement の判定 |
| `frey_central_values.py` | `python3 frey_central_values.py [PMAX]`（既定 3000、10 秒）。cypari が必要 | docs/32 §3：$w(E_p)=(\tfrac{-2}{p})\mu(p+2)$ の確認と、$p\equiv5,7\pmod 8$ での $L(E_p,1)$ の値（$\omega(p+2)$ ごとの 0 の個数） |
| `frey_certificates.py` | `python3 frey_certificates.py [PMAX]`（既定 2000 で 7 秒、4000 で 20 秒）。numpy、scipy、cypari が必要 | docs/33：$\Theta=f_p(i/\sqrt N)$ が $w=-1$ で 0 になること、$A<0$・$S<0$ の判定、明示公式による階数の上界、$a_\ell(E_n)$ の Fourier 変換と Kloosterman 和、$h(-4m)\equiv2\pmod4$ の判定、2 同種の曲線の玉河数 |
| `three_division_fields.py` | `python3 three_division_fields.py [PMAX_T3] [PMAX_T2]`（docs/34 は 330 と 1500、約 2 分）。cypari が必要。類群の計算は一般リーマン予想を仮定 | docs/34：根数が分裂還元の素因数の個数で決まること、3 等分点の 4 次体・8 次体での $r\mid p+2$ の分解の型、類群の 3 階数の表 |
| `certificates_and_ladder.py` | `python3 certificates_and_ladder.py [N1] [M3] [X4]`（既定 1200、4000000、20000000、約 20 秒）。cypari が必要 | 類多項式 $H_{1-4n}$ の根と素数性、$\mathbb Z/N$ 上の位数 $p$ の点の全数探索、合同式 $2^{m+1}\equiv3m+5$ の解と双子素数、型を絞った集合 $\mathcal A^{(k)}$ の内訳、ずらしの恒等式、素因数が奇数個のときの水準 1/2 の恒等式（docs/35） |
| `rough_bilinear_round.py` | `python3 rough_bilinear_round.py [X1] [T2]`（既定 20000000、4000、約 2 秒）。scipy、cypari が必要 | $\Lambda_2$ の台帳（素数の項と、小さい方の素因数の大きさで分けた 2 個の素数の積の項、予想値との比）、$mn-2$ が素数となる粗い $m,n$ の 2 部グラフの 4 サイクルの個数と $\lambda(m)\lambda(n)$ との相関（docs/36） |
| `level_tradeoff_and_single_mark.py` | `python3 level_tradeoff_and_single_mark.py [X2] [X3]`（既定 20000000、100000000、約 20 秒、メモリ 1 GB 弱） | 恒等式 $\Lambda=w_Y+w^Y$、$w_Y(N)=\mu(r)w_Y(s)$、裾 $\sum_p\log p\,w_Y(p+2)$ の値と絶対値の和（鋭い切り方と滑らかな切り方）、印 1 個の項、水準の側の和と打ち切った主項の照合、印 1 個の族での芯ごとの個数の分散と素数の対の個数の平均、裾の重みの質量の増え方（乱数の模型）（docs/37） |
| `beyond_ceiling_round.py` | `python3 beyond_ceiling_round.py [X1] [D2] [E2]`（既定 30000000、150、30000、約 10 秒、メモリ 1 GB 弱） | 素数の積が範囲を超える鎖 $p_1\mid n,\ p_2\mid n+p_1,\dots$ の個数と独立な場合の値の比、行列 $\lambda(de+2)1_{\text{粗い}}(de+2)$ の最大特異値と乱数の符号との比（docs/38） |
| `goldbach_mobius_check.py` | `python3 goldbach_mobius_check.py [NMAX]`（既定 10000001、約 1 秒、メモリ 200 MB 弱） | $N-p$（$p<N$ は素数）の $\mu$ の符号の個数、平方因子を持たない割合と定数 $c(N)=\prod_{q\nmid N}(1-1/(q(q-1)))$ の照合（docs/39） |
| `exact_k_shifted_primes.py` | `python3 exact_k_shifted_primes.py [XB] [XA]`（既定 10000000、100000000、約 5 秒、メモリ 1 GB 弱） | $\omega(p+2)=k$ の素数の $\log p$ の和と模型 $\sum_{\omega(u)=k}\mathfrak S(u)$ の比、$z^{\omega}$ の重みつきの和、印つきの形 $p+2=a\,s\,\ell$ の個数と模型の比（docs/40）、$\omega(p+2)$ と $\Omega(p+2)$ を 2、3、4 で割った余りの割合と模型（docs/41）、閉じた形の主項 $\lambda_2$ との比較と全変動距離（docs/43）、$\Omega$ についての同じ比較（docs/45） |
| `lww_structure_checks.py` | `python3 lww_structure_checks.py`（約 15 秒） | Lü–Wang–Wu の命題 4.2 の部品の確認：付録 A の数え上げ（$SL_2(\mathbb Z/S)$ の類ごとの個数）、行列式の行列のノルム（テンソル積、Gram の上界、有理数の近くとそれ以外）、座標変換 $T$（docs/42）。Part 5：4.5 節の類の個数、4.7 節の包除の等式、命題 2.2 の等式の小さい場合（docs/44） |
| `almost_twin_cofactor.py` | `python3 almost_twin_cofactor.py [x]`（既定 10000000、約 8 秒、メモリ 25 MB 程度） | (1) $x<p\le2x$ で $p+2=mq$（$q$ 素数）となる素数の個数を奇数 $m$ ごとに数え、Hardy–Littlewood の予測と比べる。$m\le M$ の和も出す。$10^7$ で比は 0.990〜1.008。(2) 分割の等式（補題 P）を小さい帯で全数確認：$1_{P^+(u)\ge23}$ では不一致 0、$1_{u/P^+(u)\le30}$ では 163797 個中 19485 個で不一致。(3) $\sum_{m\le y,\ 奇数}\mathfrak S(m)=y+O(\sqrt y)$ の確認。(4) $x=10^7$ での定理 E の両辺：$\sum\log p$ と模型の和の比は 0.999、模型の和は主項より 12〜29% 大きい（docs/47、docs/48、docs/51） |
| `shifted_minus_one.py` | `python3 shifted_minus_one.py [X]`（既定 10000000、約 2 秒、メモリ 1 GB 弱） | ずれ $-1$ の模型（偶数 $u$ に重み $\mathfrak S(u)$）の確認：$\omega(p-1)=k$、$\Omega(p-1)=k$ の素数の $\log p$ の和と模型の比（$10^7$ で 0.989〜1.006）、定数 $\lambda_-(z)=z\lambda(z)$、$\lambda_-^\Omega(z)=\frac z{2-z}\lambda_\Omega(z)$ の値、$z^{\omega}$・$z^{\Omega}$ の和、$\sum2^{\omega(p-1)}\sim x$ との比較、$p-1=mq$（$m$ 偶数）の個数と Hardy–Littlewood の予測（docs/53） |
| `shifted_general.py` | `python3 shifted_general.py [X] [h1 h2 ...]`（既定 10000000 と $h=-1,1,2,-2,3,4,6,-6,15,30$、約 4 秒、メモリ 1 GB 弱） | 一般のずれ $h$ の模型（重み $\mathfrak S_h$）の確認：模型の総和、$\omega(p+h)=k$・$\Omega(p+h)=k$ の $\log p$ の和と模型の比の最大のずれ（$10^7$ で 0.2〜1.7%）、$\sum2^{\omega(p+h)}/x$ と $\varphi(\lvert h\rvert)/\lvert h\rvert=2\lambda_h(2)$、広い範囲の $z$ での $z^{\Omega}$ の和、余因子 $m\le100$ の個数と模型（docs/54） |
| `oai_structure_checks.py` | `python3 oai_structure_checks.py`（約 1 秒） | OpenAI の原稿の副弧の議論の部品の確認：Kloosterman 和の 4 乗平均と初等的な上界（補題 3.3）、素数ごとの恒等式（寿命への展開、4.1 節）、異なる誕生の恒等式と階数ごとの係数の質量（4.6 節）、良い状態の条件から出る格子の箱（4.4 節）、ゴーストの作用素の Schur の重みの定数（docs/55） |
| `oai_history_identity.py` | `python3 oai_history_identity.py [試行数]`（既定 6、約 25 秒） | OpenAI の原稿の 4.2 節の等式（独立な直線の模型での経路の和＝$\prod_pb_p'$×記憶つきの作用素の積）を、帯が 1 つの小さい抽象的な模型（位置 2〜3、素数 3〜4、共有の印 0〜1、辺 1〜3）で両辺を総当たりで計算して比べる。差は $10^{-13}$ 以下。規則を 1 つ変えると一致が壊れることも確認（docs/55 の 7 節） |
| `liouville_shifted_primes.py` | `python3 liouville_shifted_primes.py [--no-spectral]`（約 50 秒、メモリ約 6 GB。`--no-spectral` で E を省くと約 10 秒） | $X=2^{24}$ で $S_b=\sum_{p\le X}\lambda(p+b)$ を全ての $1\le b<X$ について FFT で計算。A：偶奇ごとの平均。B：予測される偏り $K(X)H_b(1/2)$ との回帰と、$b$ の類ごとの平均。C：個々のずれ（素数階乗など）での $S_b$ と模型の和 $M_b$。D：$b\le40000$ での残差の平均と分散。E：$\lambda$ の有理数での指数和からの分散の予測（docs/56） |
| `liouville_shifted_primes_characters.py` | `python3 liouville_shifted_primes_characters.py`（約 40 秒、メモリ約 6 GB） | $S_b=\sum_{p\le X}\lambda(p+b)$ の平均が $b$ の平方剰余に依存することの確認：$L(1/2,\chi_q)$ と $\sum\lambda(n)\chi_q(n)$、$(\frac bq)=\pm1$ の類の平均の差の実測と予測（$q=3,\dots,23$）、$\mu$ での対照、2 つの素数の和（docs/57） |
| `ideas_round3.py` | `python3 ideas_round3.py`（約 30 秒） | 3 回目の発想の回の 2 つの検査。どちらも否定：$\sum_kN_kw^k$（$N_k$ は素因数の個数が $k$ の個数）の実根性、$N_k$ の対数凹性（docs/58） |
| `anomaly_scan.py` | `python3 anomaly_scan.py`（約 25 秒、メモリ約 6 GB） | 乱数の場合と合わない数字の走査。1：素数のまわりの $\lambda$ の統計量 58 個と符号の型の検定。2：2 点の和 $C(h)$ の類ごとの平均と分散（$Y=2^{24}$、$2^{22}$、全ての $h$）。3：$n(n+h)$ が平方数になる $n$ の個数（docs/59） |
| `chowla_variance_deficit.py` | `python3 chowla_variance_deficit.py`（約 15 秒） | $C(h)^2/Y$ の平均を $h$ の範囲・窓の位置ごとに測る。乱数の符号とランダムな完全乗法的関数での対照。$Y=2^{10}$ で $n(n+h)n'(n'+h)=D\cdot\square$ の組の個数（docs/60） |
| `prime_pair_residue_bias.py` | `python3 prime_pair_residue_bias.py`（約 3.5 分、メモリ約 2 GB） | $2^{32}$ までの素数の組 $(p,p+h)$、$h=2,4,6$ を列挙し、1000 個の素数の法で $\sum\chi_m(p)$、$\sum\chi_m(p+h)$ の主項からのずれを平均して、素数の平方の個数による予測と比べる（docs/61） |
| `prime_pair_residue_bias_more.py` | `python3 prime_pair_residue_bias_more.py`（約 12 分、メモリ約 3 GB） | 同じ検査を差 $h=8,10,12,14,16,18,30$ で行い、偏る側が $h \bmod 3$ で決まることを確かめる。3 次の指標での対照（偏りが出ないこと）（docs/61 の 4 節） |
| `prime_pair_residue_bias_offset.py` | `python3 prime_pair_residue_bias_offset.py`（約 8 分、メモリ約 2 GB） | $2^{28}$ まで、10 個の差の両側の 20 系列を 3000 個の法で測り、実測と予測の共通のずれと、系列どうしの相関を出す（docs/61 の 5 節） |

結果は `docs/03-verification-log.md`（前半）と `docs/05-new-structures.md`、`docs/06-predictors-and-exponential-worlds.md`、`docs/07-new-mechanisms.md`、`docs/08-parity-margin.md`、`docs/09-mark-window-barrier.md`、`docs/10-missing-information.md`、`docs/11-how-accurate.md`、`docs/12-below-two.md`、`docs/13-what-the-method-reaches.md`、`docs/14-other-manuscripts.md`、`docs/16-modulus-is-not-the-obstacle.md`、`docs/17-mark-ceiling.md`、`docs/18-determinant-sums.md`、`docs/19-semiprime-twins.md`、`docs/20-two-variable-and-mobius-form.md`、`docs/21-function-field-mechanism-over-integers.md`、`docs/22-small-q-three-directions.md`、`docs/23-fifth-mechanism-screening.md`、`docs/24-fifth-mechanism-screening-2.md`、`docs/25-divisibility-versus-size-toy-model.md`、`docs/26-twin-primes-in-terms-of-zeros.md`、`docs/27-grh-as-input.md`、`docs/28-prime-pairs-on-average-under-grh.md`（後半）にまとめています。
