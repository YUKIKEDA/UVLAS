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

[R-05](../../../tests/io/fixtures/r05-dead-traction-v1/README.md)の面701を[Gmsh](../../../core/io/test_gmsh_si.cpp)と[Nastran](../../../core/io/test_nastran.cpp)から読み込んだ。節点10、20、40、99の順に、世界座標がそれぞれ $(1,2,3)$、$(1,4,3)$、$(1,4,5)$、$(1,2,5)$ mと有理数で一致した。照合したのは四隅と接続順で、連続PG曲面、材料、面力、反力の同一性は未確認である。

Nastranの位置はGRIDのCPから求め、成分の座標系CDを別に保持する。入れ子のCORD2R、斜めの軸、インチとミリの換算を検査した。円筒・球座標は未対応で、軸の正規化に無理数が必要な場合は精度未解決として返す。

## Linuxでの再現

リポジトリ直下から、GCC 14、CPython 3.12の開発用ヘッダー、[固定したNumPy](../../../tests/python/requirements.txt)とvcpkgを使う。下記のビルドは `core/` のCLIとPython拡張を生成する。

```sh
CC=gcc-14 CXX=g++-14 cmake -S core -B out/operators -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DUVLAS_OPERATOR_PYTHON=ON \
  -DPython3_EXECUTABLE="$(command -v python3.12)" \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
cmake --build out/operators --parallel 3
ctest --test-dir out/operators -j 3 --output-on-failure \
  -R '^(checked_case|external_json|gmsh|gmsh_si|nastran|references|si_catalog|catalog_cli|catalog_parity|static_input|python_snapshot|prepare_cli|prepare_parity)$'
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
