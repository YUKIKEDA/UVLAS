# R-05の3形式でSI変換要求を検証する

対象は [R-05の等分布荷重](../../../../tests/io/fixtures/r05-dead-traction-v1/) の3件に限る。
`reference.py` はPythonの標準ライブラリだけを使い、Caseの入力と観測参照ファイルから期待値を計算する。
製品の一覧や換算結果は読み込まない。

## 再現手順

リポジトリのルートで実行する。生成先には新しいディレクトリを使う。

```sh
input=tests/io/fixtures/r05-dead-traction-v1
output=$(mktemp -d)
python3 -B docs/verification/IM-06/r05-si-requirements-v1/reference.py "$input" "$output"
for route in parametric gmsh nastran
do
    out/build/linux-release/uvlas si-catalog "$input/$route/case.json" > "$output/$route/actual.json"
    cmp "$output/$route/catalog.json" "$output/$route/actual.json"
done
```

各形式の `case.json` のバイト数とSHA-256を使う。観測参照ファイルの条件ハッシュとは区別する。
`catalog.json` は [FD-01〜11](../../../specs/foundation/case-schema-fields.md) に従って数量を入力順に並べ、JSON Pointerと長さ・質量・時間・角度の次元指数で識別する。
有理数の分子と分母は合わせて1件とする。パラメトリックとNastranは各273件で、Gmshには距離と法線の許容差が加わり275件になる。

`requirements.json` には [既存の試験](../../../../tests/io/external_shell_cross_format_test.cpp) の `convert` と同じく、各数量と同じ次元のSI尺度1、絶対項と相対項の係数にそれぞれ $10^{-25}$ を使う。この値は試験専用である。

## 独立計算

`oracle.json` はSI値を有理数で記録する。これらのCaseの入力単位はm、kg、s、radである。
伸長比 $\lambda=1025/1024$、ヤング率 $E$、辺長 $L$、厚さ $t=127/50000$ mから、単位参照面積あたりの力 $P=E\lambda(\lambda^2-1)/2$ と合力 $F=PLt$ を求める。
変位のy成分は $L(\lambda-1)$、反力は $(0,-F,0)$、反力モーメントは腕 $(-1,1,1)$ mと反力の外積である。変位と反力、反力モーメントの計9成分を観測参照ファイルと照合する。

SI値 $x$ を $2^q$ で割って正規化し、最近接偶数丸めで上位語 $h$、残差から下位語 $l$ を求める。1語の場合は $l=0$ とする。
`minimum_radius_at_center` はこの中心から真値までの距離をbinary64で上向きに丸めた値である。
製品が中間計算の誤差も含める場合、半径 $\rho$ はこれより大きくなり得る。照合条件は次式である。

$$
|x-2^q(h+l)|\le 2^q\rho\le 10^{-25}(1+|x|).
$$

各形式で板厚4点と `/numerics/newton/minimum_step` の計5件に2語を使い、残りは1語で足りる。
反力の不確かさは3形式ともゼロなので、長さをmmにして非ゼロの値を換算する試験を [SI変換の試験](../../../../tests/io/si_case_fields_test.cpp) に置いた。

## 3 形式の全数量を CLI と Python の結果から照合する

`python.static_import_si` では、照合済みの原本から生成した SI 変換要求を逆順にし、CLI と Python の `run` に別ファイルで渡す。Case は複製を使う。総反復上限だけを 1,000 から 0 に変更し、要求ファイルには変更後の Case のバイト数と SHA-256 を記録する。変換後、初回の Newton 補正を始める前に停止するので、両入口の結果に残る `resolved-case.json` から変換量と誤差を調べられる。R-05 の平衡解や計算時間の認定は含まない。

厚さの 4 成分について、1 成分ずつ絶対項と相対項の両方を 0 にした。$127/50000$ m は二進数の有限桁で正確には表せない。3 形式で両入口から計 24 回試し、CLI は終了コード 4、Python は `PrecisionUnresolved` を返した。要求ファイルの添字と元の Case の欄がそれぞれ一致し、結果ディレクトリは作成されなかった。

両項を $10^{-25}$ に戻すと、CLI と Python で解決済み Case のバイト列が一致した。パラメトリック 273 件、Gmsh 275 件、Nastran 273 件の計 821 件で、語数、二進指数、中心値の各語が独立計算と一致し、半径は上の不等式を満たした。共通する 273 件では、半径を含めた変換結果が 3 形式で一致した。各形式で、側面荷重の y 成分と観測点の座標 1 成分の半径は、中心から求めた最小値 0 を上回った。どちらも中間演算の誤差を含む区間に真値が入り、上限を超えなかった。

両入口の読取り結果に同じ誤りを入れて、片方の出力をもう片方と比べるだけでは検出できない変更を試した。厚さの下位語の最下位ビットを反転する、厚さの半径を隣の小さい値にする、密度の正規化後の半径を 1 にする、側面荷重の二進指数を 1 増やす、の 4 通りである。独立計算との照合は 3 形式ですべての変更を検出した。

## 別ファイルに記載した SI 変換要求の誤りを特定する

[SI 変換要求の規約](../../../specs/foundation/public-si-requirements-contract.md)に従い、診断では、数量を並べ替える前の要求文書の行と、対応する Case の欄を区別する。例えば、先頭から 3 番目の要求に絶対項がなければ `/quantities/2/absolute` を示す。余分な項目があるときには、その行を示す。重複した欄については、入力順で 2 回目に出てきた行を示す。

一覧にない `path` に書き換えた場合、対応する要求がない Case の欄が一つであれば、その欄も示す。複数あれば、どの欄に対応するのかを推測せず、要求文書で最初に見つかる不明な `path` の位置だけを示す。

[CLI と Python の試験](../../../../tests/python/test_case_file_operations.py)では、R-05 のパラメトリックな Case の数量 273 件を逆順に並べた。各必須項目を一つずつ外した 5 通り、余分な項目の追加、不明な `path` が 1 件または 2 件の場合、同じ欄を 2 回指定した場合の計 9 通りを試した。`prepare`、`run`、`resume` のすべてで CLI と Python が同じ位置を報告した。要求文書と Case は変更されず、再開先にもファイルは増えなかった。変更前の CLI では 27 通りのうち 24 通りで期待した診断と一致しなかった。
