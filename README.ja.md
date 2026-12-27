# 各変数の係数行列のランクが 2 以下の場合の Edmonds 問題に対する決定的アルゴリズム

**Kazuki Matoya** · `tomabou/edmonds-2r` · [論文 PDF](paper/main.pdf) · [LaTeX ソース](paper/main.tex) · [引用情報](CITATION.cff) · [English](README.md)

独立な可換変数を含む行列

$$
A(x)=A_0+\sum_{i=1}^{m}x_i A_i,\qquad
A_i\in\mathbb F^{n\times p},\qquad
\operatorname{rank} A_i\le 2\quad(1\le i\le m)
$$

について、有理関数体 $\mathbb F(x_1,\ldots,x_m)$ 上のランクを決定的に求めます。定数行列 $A_0$ のランクは任意です。長方形行列や非対称行列にも適用でき、各係数行列の行空間や列空間は自由に重なってかまいません。正方行列では、ランクが行列の次数に等しいかを調べることで、行列式が非零多項式かどうかを判定できます。

[Python の参照実装](rank2.py) は可換ランクと、そのランクを達成する小行列の添字および代入点を返します。代入点で小行列式が非零であることを確認すると、ランクの下界がわかります。そこで探索を止めてよいという証明が上界を保証します。

## 変数が 2 回まで現れる場合との関係

[Edmonds（1967 年、244 ページ）](https://doi.org/10.6028/jres.071B.033) は、同じ変数が複数の位置に現れる行列のランクを効率よく計算できるかと問いました。[Aravind と Joglekar（2015 年、§5）](https://arxiv.org/pdf/1508.06511v1#page=12) は、各成分が体の定数か変数で、各変数が高々 2 回現れる正方行列を取り上げました。このような行列の行列式が恒等的に 0 かどうかを決定的多項式時間で判定できるか、というのが同節に挙げられた未解決問題の一つです。

この *read-twice* と呼ばれる行列では、変数ごとに係数行列の非零成分が高々 2 個なので、そのランクも 2 以下です。本アルゴリズムでは可換ランクを求め、行列の次数を下回るかどうかで判定します。係数行列が密でもランクが 2 以下なら扱えます。逆に、この場合も行と列をそれぞれ高々 $4m$ 本追加すれば、正方行列の行列式を保ったまま read-twice の形に変換できることを論文で示しています。ランクが 3 以上の変数係数を許す一般の場合は対象外です。

## まず試す

リポジトリのルートで Python 3.10 以降を使って実行します。有理数上の例は標準ライブラリだけで動きます。

```sh
python rank2.py --stdlib triangle.json
python rank2.py --stdlib --no-shortcuts chain7.json
python verify.py --stdlib
```

- [triangle.json](triangle.json) は 3 次交代行列で、可換ランクは 2 です。
- [chain7.json](chain7.json) は 15 次行列で、ランクが 14 から 15 に上がります。7 変数のうちどれか 1 つでも 0 に固定すると行列式は恒等的に 0 です。出力の `counts.graph_grows` が 2 であることから、ランクを上げる前に探索の基点を 2 回動かしたとわかります。`--no-shortcuts` は零判定を早める補助処理を無効にします。
- [verify.py](verify.py) は、小行列式を置換の和で直接展開して答えを照合します。標準ライブラリによる上記のテストは、小規模な 40 件と特別な構造を持つ例を扱います。

### なぜグラフを使うのか

7 変数の例では、原点から少数の変数だけを動かす方法ではランクを上げられません。そこで、まず現在の代入点で選んだ正則な小行列に関するシュール補行列に注目し、各成分が恒等的に 0 かどうかを調べます。

ある成分の入出力ブロックがすべて非零になったら、最大 5 変数への制限を調べます。どの制限でも値が恒等的に 0 で、もとの成分が非零なら、最大 3 変数の値を変えることで、ブロック間の相互作用を表す有向グラフに必ず新しい辺を追加できます。既存の辺を保つように動かすため、この移動は高々 $m(m-1)$ 回です。その間に非零の代入点を見つけるか、成分が恒等的に 0 であると確定できます。論文では、相異なる $32(m+2)^3$ 個の体の元を補間に使えるとき、アルゴリズム全体の体演算回数を $O((n+p+m+1)^{14})$ と多めに見積もっています。

### 7 変数の例を独立に検算する

[検算スクリプト](scripts/check_walkthrough.py) は `chain7.json` から行列を読み込み、行列式と 2 通りの経路での相互作用を SymPy で計算します。リポジトリのルートで、Python のアサーションを有効にしたまま実行します。SymPy が必要なのはこの検算だけです。

```sh
python -m pip install sympy==1.14.0
python scripts/check_walkthrough.py
```

行列式は $-(x_1\cdots x_7)^2$ です。図 1 では、第 2、第 3 変数を順に 1 にすると、辺が 1 本ずつ増えます。途中で $x_3=-1$ を選ぶと既存の辺が消えることも確認できます。Python 実装は添字の小さい順に調べるため、第 1、第 2 変数を先に 1 にします。どちらの経路でも、ランクは 14 のまま、ランクを上げるために変更が必要な変数の数が 7 個から 6 個、さらに 5 個と減ります。全変数に 1 を代入するとランクは 15 になります。

### 自分の行列を入力する

JSON ファイルを最後の引数で指定します。省略すると標準入力から読み込みます。例えば、対角成分が $x$ と $1+x$ の対角行列の入力は次のとおりです。

```json
{
  "A0": [[0, 0], [0, 1]],
  "terms": [[[1, 0], [0, 1]]]
}
```

`terms` には変数順に係数行列を並べます。すべての行列で行数と列数をそれぞれそろえ、どちらも 1 以上とします。成分は整数か `"2/3"` のような文字列で正確に指定します。追加の項目 `prime` に素数を指定すると、その標数で計算します。分母は指定した素数で割り切れないものに限ります。

| 出力 | 意味 |
| --- | --- |
| `rank` | 有理関数体上の可換ランク |
| `rows`, `columns` | 非零小行列式を与える 0 始まりの行番号と列番号 |
| `assignment` | `terms` の順に並んだ各変数の代入値 |
| `rank_history` | 各代入点でのランクの推移 |
| `counts` | 探索で行った各処理の回数 |

### 有限体と全テスト

仮想環境に [python-flint](requirements.txt) をインストールします。有理数の演算も高速になります。

```sh
python -m pip install -r requirements.txt
python rank2.py extension.json
python verify.py --full --report my-results.json
diff -u verification.json my-results.json
```

[extension.json](extension.json) は上の対角行列に `"prime": 2` を加えたものです。行列式 $x(x+1)$ は $\mathbb F_2$ のどちらの元を代入しても 0 になりますが、多項式としては非零なので可換ランクは 2 です。元の体でランクを達成できる場合でも、プログラムが拡大体を使うことがあります。正標数では、`modulus_coefficients` と `assignment` の各要素は、拡大体の定義多項式や代入値の係数を定数項から昇べき順に並べたものです。

[記録済みの結果](verification.json) は同じ 400 件を標数 0、2、3、5、101 のそれぞれで検算し、さらに [examples.py](examples.py) の例を検査したものです。擬似乱数を使うのはテスト入力の生成だけです。Python のアサーションを有効にしたまま実行してください。

## 証明を検証する

[elan](https://github.com/leanprover/elan) と Git を用意します。Lean 4.28.0 と mathlib v4.28.0 を指定してあり、初回は依存パッケージの取得にネットワーク接続が必要です。リポジトリのルートから、使用するモジュールのキャッシュを取得し、検証を実行します。

```sh
cd lean
MATHLIB_CACHE_GET_URL=https://cache.mathlib.org/mathlib4 lake exe cache get \
  $(grep -h '^import Mathlib\.' *.lean | cut -d' ' -f2 | sort -u)
bash recheck.sh
```

[recheck.sh](lean/recheck.sh) は警告もエラーとしてビルドし、全 27 モジュールを Lean の `leanchecker` で再検査します。[元の検証ログ](lean/verification.log) では同じバージョンの依存パッケージをローカルから読み込んでいます。主定理で報告された公理は `propext`、`Classical.choice`、`Quot.sound` のみです。

| 読み始めるファイル | 証明内容 |
| --- | --- |
| [RankTwo.lean](lean/RankTwo.lean) | `SymbolicRank.rank_two_search` は無限体での有限探索の存在と正しさを証明します。`determinant_search` は正方行列を扱います。 |
| [Extension.lean](lean/Extension.lean) | `all_fields` は任意の体から補助的な有理関数体に移り、結果を元の可換ランクと比較します。 |
| [Compress.lean](lean/Compress.lean) | `maximum_on_three` は、体の異なる任意の 3 元から各変数の値を選んで最大ランクを達成できると示します。 |
| [Active.lean](lean/Active.lean)、[Interaction.lean](lean/Interaction.lean) | 5 変数テスト、3 変数の移動と移動回数の上界。 |
| [Solve.lean](lean/Solve.lean)、[Raise.lean](lean/Raise.lean) | 入出力ブロックの活性化、停止性、ランク増加。 |

Lean では許される探索手順を数学的な関係として定義し、正しさと進捗回数の上界を証明しています。Lean 版は一様な補間点集合を使います。論文と参照実装ではテストごとに点数を絞っています。体演算回数・ビット計算量の評価、論文の派生結果、Python コードは形式証明の対象外です。

## 配布ファイルの照合

展開直後のリポジトリのルートで、Linux では `sha256sum -c SHA256SUMS`、macOS では `shasum -a 256 -c SHA256SUMS` を実行します。チェックサム一覧自体を除く全ファイルが対象です。

## 論文を再コンパイルする

pdfLaTeX と TikZ を含む TeX Live を用意し、リポジトリのルートから以下を実行します。相互参照を確定するために pdfLaTeX を 3 回実行し、同梱の PDF を上書きしないように別のディレクトリに出力します。

```sh
mkdir -p .build
cd paper
pdflatex -no-shell-escape -halt-on-error -output-directory=../.build main.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=../.build main.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=../.build main.tex
```

出力先はリポジトリのルートから見て `.build/main.pdf` です。
