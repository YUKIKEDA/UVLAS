# G1　Caseの読込みと静的平板の準備

[WBS 1.1](../../plans/active-package-progress.md) ｜ [SI変換要求](../../specs/foundation/public-si-requirements-contract.md) ｜ [所有Case](../../specs/foundation/owned-case-static-contract.md)

## 検証範囲

| 入口 | 確認した結果 | 残る作業 |
|---|---|---|
| `uvlas si-catalog`、Pythonの `si_catalog` | パラメトリック273数量、Gmsh 275数量、Nastran 273数量を[R-05の独立参照](../IM-06/r05-si-requirements-v1/reference.py)とバイト単位で照合。空白を加えると原文長とSHA-256が変わる | 3形式から生成する物理モデルと荷重の同一性 |
| `load_case`、`case_from_dict` | 直接参照の実体と宣言したダイジェストを照合して内容を保持。読込み後に観測ファイルを同じ長さの別内容に変えると再取得は失敗し、取得済みのCaseでは数量一覧を取得できる | 物理変換を両入口の準備処理に接続する |
| `prepare` | 外部参照のない単層矩形板で迎角0度・±1度の3条件を受理。Caseと一致しないSI要求、同一ファイルの別名、積分次数不足、資源超過を拒否。結果ファイルは作らない | 連成実行、割込み、永続化、別プロセスでの再開 |

[入力処理](../../../core/app/catalog.hpp)ではCase原文と数量一覧をそれぞれ8 MiB、直接参照の内容を合計128 MiBまでとした。文書処理に必要なメモリの見積もりに256 MiBの上限を設けた。これは今回の検証用の上限で、実務モデルのピークメモリの実測値や保証値には使わない。

[外部参照の試験](../../../core/app/test_catalog.py)では、観測ファイル、メッシュ、対応表の中身を変え、参照のSHA-256と観測条件の照合値も更新した。旧版で受理された12例をCLIとPythonのファイル入力・辞書入力で全て拒否した。[所有の試験](../../../core/io/test_checked_case.cpp)では、Caseを移動した後も面701、節点座標、観測値9成分が保持されることを確認した。

## 同じ矩形板の節点を照合する

[R-05](../../../tests/io/fixtures/r05-dead-traction-v1/README.md)の面701を[Gmsh](../../../core/io/test_gmsh_si.cpp)と[Nastran](../../../core/io/test_nastran.cpp)から読み込んだ。節点10、20、40、99の順に、世界座標がそれぞれ $(1,2,3)$、$(1,4,3)$、$(1,4,5)$、$(1,2,5)$ mと有理数で一致した。連続面と平衡の検証は次節に示す。

Nastranの位置はGRIDのCPから求め、成分の座標系CDを別に保持する。入れ子のCORD2R、斜めの軸、インチとミリの換算を検査した。円筒・球座標は未対応で、軸の正規化に無理数が必要な場合は精度未解決として返す。

## 単層矩形板の連続面と平衡

[3形式の統合試験](../../../core/io/test_traction_plate.cpp)では、R-05の原文と数量別SI条件を読み、単層の平板を局所座標で準備した。PGの両方向の持上げ、条件付け、固定端の全厚拘束を適用し、参照配置から変形を求めた。入力した世界座標系を保持し、荷重を局所座標に、変位・支持反力を世界座標に変換した。

[面の検査](../../../core/io/plate_surface.cpp)では、参照平面がアフィン写像なので、元の四角形とPG面を同じ双一次の形状関数で表せる。三角形では同じ一次の形状関数を使う。各節点の位置の一致とチャートのヤコビアンの正値性を厳密に検査した。内部辺を同じ元節点で逆向きに組にし、残った辺が単位正方形の境界にあり、符号付き面積の和が1になることを確かめた。内部の被覆数は一定で、面積から1と決まる。

[材料](../../../core/io/test_nastran_material.cpp)はPSHELLとMAT1の明示値を単位換算し、Caseの全厚、ヤング率、せん断弾性率、ポアソン比、密度と照合した。単一の四角形と、同じ矩形を覆う二つの三角形を受理した。面外の節点ずれ、向きの誤記、半分の欠落、重複と欠落の相殺、座標・全厚・密度の不一致を拒否した。変更例では原文、参照ファイル、観測条件、SI指定の照合値も更新した。

| 観測 | 独立参照 | 3形式の結果 |
|---|---|---|
| 先端変位 | 世界Y方向に1.953125 mm | 3成分が許容差内 |
| 支持反力 | 世界Y方向に約−993641.373 N | 3成分が許容差内 |
| 指定点 $(2,1,3)$ mまわりのモーメント | XとZがそれぞれ約993641.373 N m、Yが零 | 3成分が許容差内 |

試験ではSIで表した独立値 $y$ に対し、各成分の絶対差を $10^{-12}(1+|y|)$ 以下とした。平衡解は内部の一様引張り分枝で、連続積分を使った。指定した積分則の認定、一般曲面、層内応力、質量と固有モード、CLI・Pythonからの実行は未確認である。

## Linuxでの再現

リポジトリ直下から、GCC 14、CPython 3.12の開発用ヘッダー、[固定したNumPy](../../../tests/python/requirements.txt)とvcpkgを使う。下記のビルドは `core/` のCLIとPython拡張を生成する。

```sh
CC=gcc-14 CXX=g++-14 cmake -S core -B out/operators -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DUVLAS_OPERATOR_PYTHON=ON \
  -DPython3_EXECUTABLE="$(command -v python3.12)" \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
cmake --build out/operators --parallel 3
ctest --test-dir out/operators -j 3 --output-on-failure \
  -R '^(traction_plate|nastran_material|checked_case|external_json|gmsh|gmsh_si|nastran|references|si_catalog|catalog_cli|catalog_parity|static_input|python_snapshot|prepare_cli|prepare_parity)$'
out/operators/uvlas prepare out/operators/plate-inputs/solve-plus.json \
  --si-requirements out/operators/plate-inputs/solve-plus.si
```

Pythonでは拡張のあるディレクトリを検索パスに加えて実行する。

```python
from pathlib import Path

import uvlas

plate = Path("out/operators/plate-inputs")
loaded = uvlas.load_case(plate / "solve-plus.json")
assert loaded.ok, loaded.failure.operation
prepared = uvlas.prepare(loaded.value, si_requirements=plate / "solve-plus.si")
assert prepared.ok, prepared.failure.operation
assert prepared.value is None
```
