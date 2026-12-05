# paper/

`local-laws-shifted-primes.tex`（と PDF）：docs/40、43、45 の条件つきの定理をまとめた英語の原稿の**下書き**（2026-12-05）。

作り方：`latexmk -pdf local-laws-shifted-primes.tex`

## 状態

- 著者名は空欄（`[Author]`）。末尾に AI の使用についての記述を入れてあります。どう書くかは著者が決めてください。
- 専門家の確認は受けていません。
- 仮定（Hypothesis H）は Lü–Wang–Wu（arXiv:2610.20242v2）の命題 4.2 と命題 5.3 を合わせた形です。こちらでの読みの記録は docs/42、docs/44。

## 公開前に確かめるべき箇所

1. **補題 4.1（双線形の Bombieri–Vinogradov 型の評価）**。証明は概略で、Iwaniec–Kowalski の定理 17.4 の正確な形（Siegel–Walfisz の条件の書き方、対数のべき）を本で確かめていません。
2. **Selberg–Delange の公式 (4)〜(6)**。重み $\mathfrak S(u)$ つき、奇数に限った形の一様な範囲（$\Omega$ では $k\le(3-\delta)\log\log x$）を、Tenenbaum の本の定理の仮定に当てはめて確かめていません。
3. **補題 5.3 の 2 つ目の評価と、系 1.4 (ii) の上の裾**。証明は概略です。
4. **「古典的」と書いた $\sum_{p\le x}2^{\omega(p+2)}\sim x/2$**。出典を付けていません。
5. **Hypothesis H と LWW の命題の対応**。$M,N\ge x^{1/6}$、$|v|\le x$、$|\beta_n|\le L^2R_Z(n)$ という形にまとめました。LWW の命題 4.2（$0<\delta<1/5$、$|\alpha|,|\beta|\le L^C$）と命題 5.3（$|v|\le x^{C_0}$）の範囲に入っていることを、原文でもう一度確かめてください。
6. **引用の書誌情報**。Ford、Iwaniec–Kowalski、Tenenbaum、Timofeev は Crossref で確認済み。OpenAI の原稿は LWW の文献 [17] の孫引きです。
7. **新しさ**。2026-12-05 の検索（arXiv、話題の語と著者名）では、$\omega(p+h)=k$ の個数の漸近式は見つかっていません。同じ著者たちが応用を続けて発表しているので、投稿の直前に検索し直してください。
