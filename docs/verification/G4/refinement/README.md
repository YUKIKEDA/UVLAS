# 後流の時間刻みと保持時間の影響を分けて調べる

J1-D07、N4-08。Linux、GCC 14、Release。迎角+1度、自由移流、保持時間0.5秒。
[同じ入力条件](inputs.py)で刻みと後流の段数を変えた。両方とも `f96d0659` で第1世代を保存した。
各1回、並行して実行したときの保存時点までの消費時間である。
この版は両方とも7 m/sで `eigen.subspace_angle` で停止した。4行のCLIは起動から1時間38分33秒で終了値5を返した。
最後の受理点は6 m/s、未処理の試行は7 m/sで、保存されたのは第1世代だけだった。

| 実行 | 刻み（秒） | 段数 | 全履歴の次数 | 消費時間（秒） | 通算反復 | 成長率（毎秒） | 主値の周波数の絶対値（Hz） |
|---|---:|---:|---:|---:|---:|---:|---:|
| Python | 0.25 | 2 | 908 | 1,792.863 | 5 | −0.09034709 | 0.35837159 |
| CLI | 0.125 | 4 | 948 | 2,808.076 | 5 | −0.03288288 | 0.38308647 |

各点に共役な2候補がある。各候補の主値の符号をそろえた2組では、力のMACは約0.99999985、モーメントは約0.99999986だった。
符号が逆の2組ではそれぞれ約0.949532、0.950553だった。変位のMACは前者が約0.999999999979、後者が約0.999990076。
最大主角は約0.00015261 radで、Caseの上限1 rad以内だった。変位MACの下限は0で、4組全てが同じ群に残る。
細かい側から粗い側を引いた成長率差は約+0.05746420毎秒で、周波数の絶対値の差は約0.02471488 Hzである。
この差を総誤差の上限としては使わない。モードの同一性、絶対周波数、安定性は未認定である。

## 何を照合したか

[取り出し](export.cpp)には保存時と同じライブラリを使う。別ビルドでの再開は行わない。
復元した変位、整合質量の作用、乗数、端点の荷重微分を[照合](compare.cpp)に渡した。
最初の診断では整数上限16,384ビットで `eigen.consistent_mac` が停止した。
二乗内積には最大31,605ビットを使う。行列の上下限で角度を判定する `512bd295` の比較処理に、
製品側と同じ32,768ビットを指定すると計算できた。これは抽出と比較を分けた診断である。

[独立計算](check_refinement.py)は同じ変位と質量作用を使い、荷重相関と複素伝達の48端点を有理数で照合した。
周波数、角周波数差、成長率差は十進200桁の計算値が全16区間に入った。
主角は実部と虚部の2列から求め、1 rad以内であることを有理数の正定値検査でも調べた。
[変異試験](test_refinement.py)は荷重の端点、周回数、角度、原点など72通りの変更を検出した。

## 再現手順

`inputs.py` には `static_plate_fixtures` の出力先と新しい作業先を渡す。
`coarse` でPythonの `uvlas.run`、`fine` でCLIの `uvlas run case.json --si-requirements source.si` を実行する。
いずれもCaseは `case.json`、SI条件は `source.si`。第1世代の確定後、[保存内容の検査](../sweep_replay.py)で両方のマニフェストを検査する。
各版でCMakeが生成した `uvlas_operators` のC++23コンパイル条件とリンク先を使い、
`export.cpp` を保存した版、`compare.cpp` を比較する版の静的ライブラリにリンクする。
生成した実行ファイルを作業先に置き、そこで次の手順を実行する。`scripts` はこの文書のあるディレクトリの絶対パスとする。
Pythonは3.11以上を使う。粗密でCaseとSI条件が異なるため、マニフェストは各入力で個別に検査する。

~~~sh
python3 -I -B - "$scripts" <<'CHECK'
from pathlib import Path
import runpy
import sys

api = runpy.run_path(str(Path(sys.argv[1]).parent / "sweep_replay.py"))
for side in (Path("coarse"), Path("fine")):
    api["read"](side, 1, api["inputs"](side)[2:])
CHECK
./export coarse checkpoint-1 >coarse-1.json
./export fine checkpoint-1 >fine-1.json
./compare coarse-1.json fine-1.json >bounded-pairs-1.json
python3 -I -B "$scripts/check_refinement.py" coarse-1.json fine-1.json bounded-pairs-1.json
python3 -B "$scripts/test_refinement.py" .
~~~

| 今回のファイル | SHA-256 |
|---|---|
| 4段の第1世代マニフェスト | `44f7ada4585a7f9ef051cc80f83e946d1626d5f86607ddfeee1a511606474655` |
| coarse-1.json | `01c094c32077f9e6c51abc618b4cb617d0594db3142810db027309bea8326aa8` |
| fine-1.json | `66d68c19e0e906335109d167a9a4f6c457de3b87fd93959cc8b3e8cc92ad55cb` |
| bounded-pairs-1.json | `35e8e0865ac57115223cf1d6a1b024edac2cdcd637adc37cd243b23b69ea0b1e` |

マニフェストは時間予算、取り出したJSONは実行環境を含むため、別の実行に同じハッシュを要求しない。

## 6 m/sから7 m/sへ進んだときの比較

`512bd295` のライブラリで `export.cpp` をビルドし、[第2世代](../flutter-directory.md)を復元した。
試行番号と親の風速、枝、刻み、CaseとSI条件の識別子を照合してから、復元した群内の全組で
風速間の力とモーメントを比較した。CLIの連続実行とPythonでの再開から得たJSONは全バイトが一致した。
[独立検査](check_speeds.py)では、共役対の成分と親子関係を確認し、荷重のMACと複素伝達の全48端点を照合した。

6→7 m/sで最大主角は約0.00070136 rad。候補0どうしと1どうしは変位MACが約0.99999961、
力とモーメントのMACは約0.99966124と0.99966067だった。交差する2組も変位MACが約0.99998794で、下限0を全4組が満たすため、
対応は一意に決まらない。主値の周波数の絶対値は0.35837159 Hzから0.35831128 Hz、
成長率は−0.09034709毎秒から−0.09293034毎秒へ変化した。これらは粗い側の刻み0.25秒だけの値である。

~~~sh
./export "$cli" checkpoint-2 >cli-2.json
./export "$python" checkpoint-2 >python-2.json
cmp cli-2.json python-2.json
python3 -B "$scripts/check_speeds.py" cli-2.json
~~~

## 8 m/sの保存結果と最終出力

[3点の連続実行と再開](../flutter-directory.md)の第3世代で、CLI連続実行と6 m/sからのPython再開の
取り出し結果が一致した。SHA-256は `62af1b295099eed7454f9bf9b21ad1bfe1f4e1efea132b75cb7e3fcdcdb07c7c`。
7→8 m/sの最大主角は約0.00077873 radで、8 m/sの主値の周波数の絶対値は約0.35824841 Hz、
成長率は約−0.09555451毎秒だった。各速度に共役な2候補があり、2区間とも4組が同じ群に残る。

[最終出力の検査](check_terminal.py)では、保存した6個の乗数を二語のまま照合し、
十進200桁で成長率と角周波数を計算し直した。出力された12区間がそれぞれ計算値を含んだ。
未解決範囲、試行の親子、変位の群、乗数、成長率と角周波数などを一つずつ変えた
[47例](test_terminal.py)を全て拒否した。成長率の符号を含む物理的な安定判定は未解決である。

~~~sh
./export "$cli" checkpoint-3 >cli-3.json
./export "$python" checkpoint-3 >python-3.json
cmp cli-3.json python-3.json
python3 -B "$scripts/check_speeds.py" cli-3.json
python3 -B "$scripts/check_terminal.py" cli-3.json "$cli/results/status.json"
python3 -B "$scripts/test_terminal.py" cli-3.json "$cli/results/status.json"
~~~

## 4行から8行への比較条件

[比較処理](compare.cpp)と[独立計算](check_refinement.py)は刻み0.25秒と0.125秒、または0.125秒と0.0625秒をこの順で受け取る。
対象Caseの保持時間は0.5秒である。刻みを飛ばした組、同じ刻み、逆順、対象外の刻みを拒否する。
最初の粗密の組で比較結果は変更前とバイト単位で一致し、[76例の改変](test_refinement.py)を全て拒否した。

刻みと周波数・成長率の関係を調べる試験では6 m/sの取り出し結果の乗数を固定し、刻みの欄だけを両方とも半分にした。
荷重と位相の回転数は不変で、4組の周波数、角周波数差、成長率差の計16区間は両端とも正確に2倍となった。
この試験に8行の解析結果は使っていない。

## 6 m/sの保存結果を製品の比較処理に直接渡す

刻み0.25秒と0.125秒の両方を `512bd295` のCLIで実行した。4行の第1世代は通算5反復、消費時間1,768.103秒。
`f96d0659` の同じ入力で保存した第1世代と、実行環境と消費時間を除く平衡、固有対、キュー、枝の記録、
反復数と7指紋が一致した。各版で実行中の他の計算が異なるため、時間差は性能判定に使わない。

[直接比較](restore.cpp)では各CaseとSI条件を再読込し、二つの第1世代から復元した状態を
`compare_restored_trials` と `compare_restored_loads` に渡した。
4組の候補の荷重、成長率差、周波数、位相差を含む出力が、別々に取り出して比較した結果とバイト単位で一致した。
SHA-256は `35e8e0865ac57115223cf1d6a1b024edac2cdcd637adc37cd243b23b69ea0b1e`。
独立計算でも荷重の48端点と16区間を確認した。粗い側を両方に渡すと `StaleGeneration` で拒否した。
4組のどれが同じ物理モードかは未確定である。

ここでの `coarse` と `fine` は、どちらも `512bd295` で保存したディレクトリを使う。
`restore.cpp` は保存した版のライブラリを使い、`export.cpp` と同じ条件でビルドする。
両方のソースと同じ場所に `export_support.hpp` を置く。

~~~sh
./restore coarse checkpoint-1 fine >restored-1.json
cmp restored-1.json bounded-pairs-1.json
python3 -B "$scripts/check_refinement.py" coarse-1.json fine-1.json restored-1.json
~~~

4行と8行の実行には `python3 -B inputs.py --eight-rows "$fixtures" "$root"` を使う。
この組では両方の固有値計算の次数上限を1,028にそろえ、Caseの差を時間刻みだけに限定する。
4行と8行で別々にCaseのバイト数とSHA-256をSI条件に反映する。SI条件の数量別の値は変更しない。
4行の入力は上限1,000の試験とハッシュが異なるため、保存結果も分ける。

## 7 m/sでの2行と4行の照合

両方のCLIが `512bd295` で7 m/sまで進んだ第2世代を同じ方法で復元した。保持時間は0.5秒で共通。
製品の比較処理に直接渡した結果と、それぞれの保存結果から候補と荷重を取り出して比較した結果は
626,786バイト全てが一致した。SHA-256は `83f2e946b8976f93f7ddbb7419ca95bf89a145037ba3720d9b274bc3714fb493`。
[刻み間の独立検査](check_refinement.py)と[4行での風速間の検査](check_speeds.py)も通った。

| 7 m/s、候補0どうし | 2行、0.25秒刻み | 4行、0.125秒刻み |
|---|---:|---:|
| 主値の周波数（Hz） | 0.35831128 | 0.38306047 |
| 成長率（毎秒） | −0.09293034 | −0.03597581 |

この組の変位MACは0.999999999975だが、周波数は約0.02475 Hz、成長率は毎秒約0.05695違う。
共役対を含む全4組を残した。ここでは個々のモードの対応も、成長率の収束も確定していない。

~~~sh
./export coarse checkpoint-2 >coarse-2.json
./export fine checkpoint-2 >fine-2.json
./restore coarse checkpoint-2 fine >restored-2.json
./compare coarse-2.json fine-2.json >pairs-2.json
cmp restored-2.json pairs-2.json
python3 -B "$scripts/check_refinement.py" coarse-2.json fine-2.json pairs-2.json
python3 -B "$scripts/check_speeds.py" fine-2.json
~~~

## 2組の試験に共通する4行の結果を照合する

2行と4行の試験で細かい側に使ったCLI（`512bd295`）と、4行と8行の試験で粗い側に使ったPython（`5f61d9e3`）を比べた。
[比較処理](../compare_four_rows.py)は両方のCaseとSI条件のSHA-256を固定し、Caseの差が固有値計算の次数上限
1,000と1,028だけであることを調べる。7指紋のうち異なるのは算法だけで、相互の再開には使わない。

6 m/sではともに5反復。平衡、固有対、キュー、臨界区間の4ファイルがバイト単位で一致した。
消費時間はそれぞれ1,768.103秒と1,523.363秒で、実行時の並行負荷が違うため高速化の判定には使わない。
複製した4ファイルを一つずつ1ビットだけ変え、マニフェストのハッシュも更新した4例と、
モデル指紋だけを変えた1例は全て拒否した。

~~~sh
python3 -B "$scripts/../compare_four_rows.py" "$two_four/fine" "$four_eight/coarse" --through 1
~~~

7 m/sまで（`--through 2`）でも、通算9反復で6ファイルが一致した。CLIの累計は3,362.957秒、Pythonは3,393.959秒だった。

## 8 m/sまで刻みを半分にした結果

上の7 m/sの手順で第3世代を比較した。2行と4行の記録から製品の復元処理を経て比較した結果と、
個別に取り出して比較した結果は626,552バイト全てが一致した。SHA-256は
`8845dd8f1be776633fd26545ab5ea98db021525c2594d5834344525999678b2a`。
刻み間と風速間の独立検査も通った。[最終出力](check_terminal.py)では4行の3風速、乗数6個、成長率と角周波数の計12区間と未解決域を照合した。
候補0どうしの変位MACは0.999999999972だった。
周波数の主値の絶対値は0.35824841 Hzから0.38303196 Hz、成長率は毎秒−0.09555451から−0.03911920に変わった。
6、7、8 m/sの全点で差が残る。候補の対応、周波数の折り返しと収束は未確定である。

## 刻みを固定して後流の保持時間を変える

[入力の作成](retention.py)では刻みを0.25秒に固定し、保持時間を0.5、0.75、1秒とする。
[復元した試行の比較](../../../../core/app/prepare.cpp)で `RefinementAxis::Duration` を指定すると、
同一の風速・枝・試行で、後者の保持時間と行数がともに増えた場合を比較できる。
既定の刻み半減とは区別し、再開時は従来どおり刻みと保持時間を含む指紋全体を照合する。

同じ刻み $h$ で保持時間が短い側の乗数を $a$、長い側を $b$ とする。
成長率の差は $\log(|b|^2/|a|^2)/(2h)$ で、対数を取る前に比を有理数で求める。
位相差は $b\overline a$ の偏角から求める。風速を変える経路と保持時間を変える経路で
位相の周回数を照合するときも、両側の1周は同じ角周波数に対応する。

~~~sh
python3 -B "$scripts/retention.py" "$two_four/coarse" "$root"
for i in 2 3 4; do
    (cd "$root/$i" && "$cli" run case.json --si-requirements source.si) || test "$?" = 4
    ./export "$root/$i" checkpoint-1 --duration >"$i.json"
done
./compare 2.json 3.json --duration >duration-23.json
python3 -I -B "$scripts/check_refinement.py" 2.json 3.json duration-23.json --duration
~~~

`root` は作成前のディレクトリ、`cli` は実行ファイルの絶対パスとする。取り出しには実行時と同じビルドのライブラリを使う。
`compare` は入力の指紋が異なることを調べる。固定したCaseとSI条件の組と保持時間の順序は
`check_refinement.py` で検査する。両方を通して判定する。終了値4だけでは探索の停止理由は分からないため、最終出力も確認する。
