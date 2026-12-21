# UVLAS

C++23で翼の空力と構造を連成し、変形と荷重を求めるソルバー。現在は **片持ち翼の静的連成（G1）** を開発しています。

[実行方法と入力例](solver/README.md) ・ [進捗と残作業](docs/plans/active-package-progress.md) ・ [検証結果](docs/verification/G1/report.md) ・ [設計](docs/plans/solver-redesign.md)

## 最初の実行

CMake 3.25以上、C++23コンパイラ、Python 3.11以上の開発環境、vcpkgを使います。新しい本体のビルド元は `solver/` です。
JSONの読み取りにはリポジトリ内の [nlohmann-jsonの修正版](cmake/vcpkg-ports/nlohmann-json)を使います。solver/ のvcpkg設定から参照するため、ビルドにはリポジトリ全体を取得してください。

```bash
cmake -S solver -B build/g1 -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
cmake --build build/g1 --parallel 2
ctest --test-dir build/g1 --output-on-failure
build/g1/uvlas run solver/examples/plate.json
```

同じ解析をPythonから実行できます。

```python
import sys
sys.path.insert(0, "build/g1")
import _uvlas

result = _uvlas.run("solver/examples/plate.json")
if result["code"] != 0:
    raise RuntimeError(result["message"])
print(result["tip_m"], result["force_N"])
```

単一の等方性平板と直線後流が対象です。積層曲面、過渡、フラッタと実務規模の認定は[後続の到達点](docs/roadmap.md)で扱います。

## 参照

[製品要求](docs/requirements/product-requirements.md) ・ [受入精度](docs/requirements/acceptance-criteria.md) ・ [ライセンス](LICENSE) ・ [外部依存の通知](THIRD_PARTY_NOTICES.md)

リポジトリ直下の従来のCMake構成、src、include、tests、rdは旧版の記録です。G1はこの構成や旧ライブラリを読み込みません。
