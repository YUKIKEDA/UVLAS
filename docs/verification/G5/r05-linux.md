# R-05の9観測量を得るまでの費用

[公開入口の実測](r05-solve-linux.csv)では、パラメトリック、Gmsh、Nastranの各入力をCLIとPythonから3回ずつ実行した。全18回とも5反復で収束し、所要時間は2.316〜2.518秒だった。9成分は全て独立参照の許容差内に収まり、比較用のCSVは18回ともバイト単位で一致した。

## 構造単独の求解と出力

25627519 で、[R-05の原文](../../../tests/io/fixtures/r05-dead-traction-v1)に記載された1スレッド、10秒、64 MiBを変更せずに実行した。後流の引数は渡していない。

| 形式 | 入口 | 実時間の中央値（秒） | 最小〜最大（秒） | 最大常駐量の最大値（KiB） |
|---|---|---:|---:|---:|
| パラメトリック | CLI | 2.415 | 2.399〜2.418 | 30,588 |
| パラメトリック | Python | 2.476 | 2.393〜2.518 | 41,776 |
| Gmsh | CLI | 2.400 | 2.379〜2.402 | 31,176 |
| Gmsh | Python | 2.462 | 2.443〜2.462 | 41,972 |
| Nastran | CLI | 2.414 | 2.316〜2.424 | 31,220 |
| Nastran | Python | 2.434 | 2.347〜2.446 | 41,928 |

[平衡計算](../../../core/structure/pg_equilibrium.cpp)では、一様引張りの単層矩形板で主則と独立則を確認し、各反復で自由行全体の接線を組み立てた。[疎LLT](../../../core/structure/pg_static_llt.cpp)は、小数部192ビットの二進格子で因子を保持する。まず成分半径の行和上限と因子化残差の余裕を対角から引き、正定値性を確認した。補正には元の中心行列を分解して使った。全行の線形残差と後退誤差を調べ、一様伸長の方向に戻した後も全行で元の接線作用と照合した。この分枝以外の一般変形は対象に含まない。

[観測処理](../../../core/io/traction_execution.cpp)では、全自由位置の変化に加え、同じ点の変位と同じ支持の反力・モーメントの反復間差を世界座標で検査した。各成分には全体予算の20分の1と代数誤差の配分の小さい方を使った。出力指定はID 1だけなので、返り値と `observations.csv` には変位3成分を、`comparison-input.csv` にはID 2を加えた9成分を記録した。半径零は保持した状態での有理数評価を表し、前進誤差の保証には使えない。

[計測スクリプト](r05_public.py)は各成分のID、軸、単位を照合し、SIで表した絶対差と独立参照の不確かさの和が各成分で $2\times10^{-12}$ 以下であることを確認した。その最大値は $3.99987073\times10^{-82}$ だった。参照値は比較時にだけ使用した。

10秒以内に完走し、各プロセスの最大常駐量は64 MiBを下回った。疎LLTの作業域にはCaseと線形ソルバーのメモリ上限の小さい方を適用した。他の処理にはホストが定める個別の上限もあり、[外部領域の検査を追加した版](r05-memory/external.md)では、所有配列の累積は最大47,659,576 B、Caseの外部見積もりは40,381,912 Bだった。旧実装は反復前に停止したため、速度比は求められない。

### 公開入口での再現

Linux x86_64、Ryzen 7 8845HS、GCC 14.2.0、Release、Python 3.12.3。CPU 6に固定し、毎回新しいプロセスで直列に実行した。別のCPUで試験が並行していた。経過時間にはGNU timeの起動、Pythonの読込み、結果の書込みを含めた。SI条件の生成、辞書と結果の照合は含めていない。最大常駐量はGNU timeで測った。[ビルド手順](../G1/public-input.md)で両入口を生成し、リポジトリ直下から実行する。

```sh
build=$(realpath out/operators)
work=$(mktemp -d)
taskset -c 6 python3 -B docs/verification/G5/r05_public.py "$build" "$work/solve" --solve
```

| 実行ファイル | SHA-256 |
|---|---|
| uvlas | `dfa7bbbe847ae7125f555ba66d3d91ee787ad4a96112914e7ff9e1af9a452b71` |
| uvlas.cpython-312-x86_64-linux-gnu.so | `8d7257a95a49d385459cc6a371b152581164e704d0b3155975ea6e8934585461` |

## 初期の内部試験

新実装の内部試験で、3形式とも載荷平板の平衡に到達した。変位3成分、反力3成分、モーメント3成分が参照値に合った。[9回の記録](r05-linux.csv)を示す。

| 入力 | 実時間の中央値（秒） | 最小〜最大（秒） | 最大常駐量の最大値（KiB） |
|---|---:|---:|---:|
| パラメトリック | 0.48 | 0.48〜0.49 | 17,364 |
| Gmsh | 0.48 | 0.47〜0.48 | 17,524 |
| Nastran | 0.48 | 0.48〜0.49 | 17,580 |

[旧実装の公開入口](../IM-06/r05-resources/report.md)は3形式とも領域分割の外部見積もりが23,158,024,136 Bとなり、64 MiBの上限で反復開始前に停止した。新実装は[同じ入力](../../../tests/io/fixtures/r05-dead-traction-v1)を使い、[試験用の資源上限と一様引張の求解](../../../core/io/test_traction_plate.cpp)で平衡まで進んだ。一般の連成Newton反復、公開入口の起動と結果ファイルの出力は含まない。常駐量から累積確保量や外部見積もりは求められない。速度比と10秒・64 MiBの合否は未確定。

## 再現方法

Linux、Ryzen 7 8845HS、GCC 14、Release。実装は 1d0fce3d に入力別の試験選択を加えた。実行ファイルのSHA-256は `8906e8b397734a1ce6d5cd9cc50a36dd262e0c827cd591b4ef6878a0b2cdd857`。各回を別プロセスで直列に実行した。GNU timeの時間分解能は0.01秒。各回43個の検査に合格した。応力、質量、固有振動の追加試験は通常のCTestで実行する。

```sh
cmake --build "$build" --target traction_plate --config Release
cd "$build"
for run in 1 2 3; do
  for route in parametric gmsh nastran; do
    /usr/bin/time -f "$run,$route,%e,%U,%S,%M,%x" ./traction_plate 'Three R-05*' -c "$route" -c 'nine observations' || exit 1
  done
done
```

## 公開入口の停止箇所

4be61ee5 の `run` は[18回すべて](r05-public-linux.csv)で `Unsupported` を返した。CLIとPythonが各3形式を3回ずつ読み、外部参照を含むCaseを [static.external](../../../core/io/static_input.cpp) で拒否した。パラメトリック入力にも観測値の参照ファイルがある。

3形式とも数量の一覧は独立に生成した辞書と一致した。停止したのはSI条件の読込みと平衡計算の前で、受理状態も観測値の出力もない。Python欄の終了値0は検査スクリプトが失敗の種類を確認できたことを表す。CLIは終了値2を返した。いずれも失敗結果を書いて終了するまでの計測であり、旧実装との速度比較には使えない。

Caseが定義する9成分のうち、出力に指定した観測IDは1（変位3成分）のみ。比較には、ID 2の反力とモーメントも計算した証拠を別途残す必要がある。

### 公開入口の再現方法

Linux x86_64、GCC 14.2.0、Release、Python 3.12.3。CPU 6に固定し、プロセスを毎回起動した。経過時間にはGNU timeの起動、Pythonの読込みと失敗結果の書込みを含む。最大常駐量はGNU timeで測った。SI条件の生成と辞書照合は計測外とした。Caseに記載された上限は1スレッド、10秒、64 MiB。CLIとPythonに同じ後流の年齢刻みを引数として与えた。構造単独のCaseには後流がない。

[再現スクリプト](r05_public.py)に、上記の版からビルドしたCLIとPython拡張を置いたディレクトリを渡す。再実行のたびに空の作業場所を使う。

```sh
work=$(mktemp -d)
taskset -c 6 python3 -B docs/verification/G5/r05_public.py "$build" "$work/sample"
```

| 実行ファイル | SHA-256 |
|---|---|
| uvlas | `e7de5d23b28573a904bfd862622d11431c07c09d5395db44f8ccf82532624f7a` |
| uvlas.cpython-312-x86_64-linux-gnu.so | `84d3e3e3c5c2a4d559b57f7187c7eb58775144ec4365cd6a569c17f86aeef160` |

## 外部参照を含む載荷平板の準備

8181d801 では、[公開入口での準備](../../../core/app/test_prepare.py)が3形式とも完了した。CLIとPythonは同じCaseの外部参照を検査し、数量別SI条件、PG基底、支持、材料、面力、主則と独立則の積分を確認した。構造単独のCaseに空力の尺度や後流の刻みは与えていない。

[準備の全18回](r05-prepare-linux.csv)と[同じ版で求解を試みた全18回](r05-run-linux.csv)を別々に記録した。表は `prepare` の費用で、各行は新しいプロセスで3回測った。結果ファイルの作成は含まない。

| 形式 | 入口 | 実時間の中央値（秒） | 最小〜最大（秒） | 最大常駐量の最大値（KiB） |
|---|---|---:|---:|---:|
| パラメトリック | CLI | 0.847 | 0.844〜0.849 | 23,728 |
| パラメトリック | Python | 0.873 | 0.869〜0.880 | 34,236 |
| Gmsh | CLI | 0.846 | 0.821〜0.851 | 23,944 |
| Gmsh | Python | 0.874 | 0.843〜0.880 | 34,524 |
| Nastran | CLI | 0.840 | 0.819〜0.845 | 23,912 |
| Nastran | Python | 0.875 | 0.846〜0.876 | 34,448 |

`run` は18回とも `static.external` で停止した。既存の連成経路は後流の指定を求め、構造単独の載荷平板を求解できない。当時の未実装箇所は[平面シェルの平衡契約](../../specs/structure/pg-flat-static-equilibrium-contract.md)にある全自由行の疎LLT、観測の反復間差、受理状態での世界座標の反力と変位の接続だった。内部試験では一様伸長に制限した接線で補正を求めて全自由行を検査している。準備処理はホストの作業上限で実行した。累積確保量と外部見積もりは未計測で、10秒・64 MiBでの完走は未確認。

再現には前節と同じ環境で8181d801をビルドし、次の2コマンドを実行する。

```sh
work=$(mktemp -d)
taskset -c 6 python3 -B docs/verification/G5/r05_public.py "$build" "$work/prepared" --prepare
taskset -c 6 python3 -B docs/verification/G5/r05_public.py "$build" "$work/run"
```

| 実行ファイル | SHA-256 |
|---|---|
| uvlas | `69feaf1e0ff0284877cb2d36d92316929aa3f0718f5cddb8cfb205f7af0e2158` |
| uvlas.cpython-312-x86_64-linux-gnu.so | `f82faebffab787db63d3e70d8514090180eaeef24dc49a6a565c2af2a7f031d5` |
