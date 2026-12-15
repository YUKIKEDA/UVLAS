# 検証用 wheel で求めた静変位を外部参照と照合する

[IM-06](../../plans/implementation-start-review.md) の V-USE、IO4-01、IO4-02 を対象に、Linux x86-64 で CLI と CPython 拡張を同じ Release ビルドから取り出した。空の仮想環境に検証用 wheel をオフラインで導入し、別ファイルの SI 変換要求を渡して静解析を行った。CLI と Python の出力を比較し、変位の CSV から独立に求めた判定を、C++ で平衡を求めた直後の確定状態から得た判定と照合する。

公開の `run` で確認するのは計算の完了と出力である。参照との比較は[検査用の Python コード](check-wheel-static-observations.py)と [C++ の試験](../../../tests/app/static_observation_probe.cpp)が別々に行う。製品の戻り値や終了コードに比較の合否を追加していない。配布用 wheel の互換性、載荷時の収束、実験との一致は対象外である。

## 入力と判定の根拠

一辺 1 m の無荷重の平板で、世界座標系の静変位を 3 成分ともゼロとした。比較ファイルには同じゼロの参照値を記載した。二つの入力で変えるのは比較の不確かさと成分の列順だけである。Case、比較ファイル、SI 変換要求の SHA-256 を計算開始前に記録した。検査コードの `INPUT_HASHES` はこの値を使う。

[観測比較の規約](../../specs/foundation/observation-reference-json-contract.md)に従い、各成分の誤差の上限を $E=\max(|l-r|,|h-r|)+u$ とした。$[l,h]$ は変位の区間、$r$ は参照値、$u$ は不確かさである。Case の許容値 $a+b s$ と、[A5-01](../../requirements/practical-acceptance-plan.md#a5-01-判定単位) のゼロ変位の移植試験で使う固定上限 $10^{-10}L$ の両方と比べる。代表長 $L$ は 1 m である。Case の尺度 $s$ は x、y、z の順に 2、2、1 m とし、各成分の絶対許容値 $a$ は 1/16 m、相対許容値 $b$ は 1/32 とした。

通常の入力では $u=0$ とした。境界を試す入力では Case の列を z、x、y の順、比較ファイルの成分を y、z、x の順にした。次の不確かさは判定境界の検査用で、実測値ではない。

| 成分 | 不確かさ (m) | Case の許容値 (m) | Case の判定 | 固定上限の判定 |
| --- | ---: | ---: | --- | --- |
| x | $10^{-10}$ | 1/8 | 合格 | 上限と等しく合格 |
| y | 1/8 | 1/8 | 許容値と等しく合格 | 不合格 |
| z | 1/10 | 3/32 | 不合格 | 不合格 |

## 再現手順

Linux Release の作業ツリーに未コミットの変更がない状態で、CPython 3.12 と NumPy 2.3.5 を使う。ビルド時の依存は[ビルド手順](../../build.md)を参照。次の `$numpy` は Linux x86-64、CPython 3.12 用の NumPy 2.3.5 の wheel の絶対パスである。`$p` はビルドに使う Python の絶対パスとする。

```sh
set -eu
b=out/build/linux-release
w=$(mktemp -d)
m=docs/verification/IM-06
cmake --preset linux-release -DUVLAS_BUILD_PYTHON=ON -DPython3_EXECUTABLE="$p" \
  -DUVLAS_ENABLE_PRIVATE_RUNTIME_IMAGE=ON -DUVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED=ON
cmake --build "$b" -j2 --target uvlas_runtime_artifact_manifest uvlas_test_static_observation_probe
cmake --install "$b" --config Release --component uvlas-private-runtime --prefix "$w/stage"
echo "0d8163f43acde9a73c2a33605353a4f1bc4798745a8b1d73183b28e5b435ae28  $numpy" | sha256sum -c -
sed "s/^COMMIT = .*/COMMIT = \"$(git rev-parse HEAD)\"/" \
  "$m/private-wheel-rehearsal-probe.py" > "$w/build-wheel.py"
"$p" -I "$w/build-wheel.py" build "$w/stage" "$b/runtime-artifacts-Release.json" \
  "$numpy" "$w/transport"
e="$w/env"
"$p" -m venv "$e"
house="$w/transport/wheelhouse"
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I -m pip install \
  --no-index --find-links "$house" "$house"/uvlas*.whl
"$e/bin/python" -I -m pip check
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I \
  "$m/check-wheel-static-observations.py" "$w/transport/cli/bin/uvlas" \
  "$b/tests/uvlas_test_static_observation_probe" "$w/results"
```

以前の検証記録に使ったスクリプトは変更せず、複製で対象コミットだけを差し替える。検査コードは wheel に含まれる製造記録の SHA-256 欄を CLI と読み込んだ拡張の実ファイルと照合する。結果を再検査する場合は最後のコマンドに `--verify-only` を加える。

## 実行記録

製品は `63caf26d`、比較試験は `467029f1` を使った。両版の `src/` と `include/` に差分はない。Linux Release、GCC 14.2、CPython 3.12.14 で、検証用 wheel と NumPy 2.3.5 の導入後に `pip check`、Python の所有権 10 試験、静解析の入力など 5 試験が通った。

| 実行物 | SHA-256 |
| --- | --- |
| `uvlas_private_rehearsal-0.1.0.dev0+g63caf26d383a-cp312-cp312-linux_x86_64.whl` | `e2b443361fd6471f96cecc8f69c52d40be8f7587e06eb28f1655c7fefb8668c0` |
| CLI | `4cdd6ce55bd572f2df0deab367effc9098c338d63d325406a4f6639b417ff111` |
| 導入した拡張 | `4700fe234f4740e33a377a820d59a4e39096a8ba67d7ab1e221ccfb59615fcaa` |
| 確定状態から比較した C++ の試験用実行ファイル | `c7f1607ea0e2b0f88ad97ef8ee6adb8dc84aaf7b5265c2835212ff50bdc5b354` |

CLI と Python で各 2 入力を計算し、同じ入力を C++ で各 1 回計算した。計算は入口ごとに別プロセスで開始し、比較には検査コードの `--verify-only` を使った。C++ 試験の実行ファイルは、追加した CMake ターゲットのオブジェクトを `63caf26d` のライブラリとリンクしたものとバイト単位で一致した。

境界値 $10^{-10}$ は比較ファイルに JSON 数値 `1e-10` として記載した。Python では十進字句から直接 `Fraction` を作り、C++ では比較ファイルから得た厳密な有理数を使った。固定上限は両方で整数の比 $1/10000000000$ とした。この判定には二進浮動小数点に丸めた $10^{-10}$ を使っていない。変位の CSV からは、上位語、下位語、半径、二進指数がすべてゼロであることを確認し、区間を $[0,0]$ とした。

二つの入力とも、CLI と Python で状態、来歴、解決済み Case、変位 CSV の各ファイルがバイト単位で一致した。通常の入力では 3 成分とも誤差の上限はゼロで、Case の許容値と固定上限をともに満たした。境界を試した入力では、誤差の上限は x、y、z の順に $10^{-10}$ m、1/8 m、1/10 m となり、上表の判定と一致した。計 6 成分で Python と C++ の誤差の上限、Case の許容値、二つの判定がすべて一致した。

Python の判定で Case の許容値と等しい場合を不合格にする、固定上限と等しい場合を不合格にする、不確かさを二重に加える、参照を y、z、x の順に誤って対応付ける、という変更を一つずつ加えた。4 通りとも C++ の結果との不一致を検出した。

## 一様引張を与えた平板の 9 成分を製品の CLI と wheel で照合する

[外部参照付きの移設再開](standalone-flat-resume.md#一様引張の変位と反力を一つの外部ファイルで照合する) と同じ Case、変位と支持反力の参照、273 件の SI 変換要求を使う。入力 3 ファイルの SHA-256 を固定し、同じ値を配布用の CLI と、検証用 wheel から読み込んだ Python 拡張に渡す。両方とも `run` で通常実行する。試験用の保存機能は組み込まない。

[照合スクリプト](check-wheel-loaded-observations.py) は、上の手順で `pip check` を終えた後に次のように実行する。結果を再検査する場合は末尾に `--verify-only` を加える。

```sh
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I \
  "$m/check-wheel-loaded-observations.py" "$w/transport/cli/bin/uvlas" "$w/loaded"
```

製造記録の SHA-256 を CLI と Python 拡張の実ファイルと照合する。実行後は CLI が作成した状態、来歴、確定した Case の 3 文書を Python の `inspect_result` で、Python が作成した 3 文書を CLI の `inspect` で読み出す。文書間の SHA-256 と元の Case の SHA-256、実行した版と来歴に残った版の一致も確認する。

観測 CSV は移設再開と同じ方法で照合する。外部参照の全 9 成分が解析解と厳密に一致し、各成分の計算値と参照値との差の絶対値に区間の半径を加えた値が、それぞれの単位で $10^{-14}$ 以下であることを検査する。外部参照との合否は検証スクリプトが判定する。

### 検証した版と結果

Linux x86-64、GCC 14.2、CPython 3.12.14 で、結合版 `a706b4a7` の CLI と Python 拡張を使用した。空の仮想環境に NumPy 2.3.5 と検証用 wheel をオフラインで導入し、`pip check` が通った。wheel の SHA-256 は `0a6f0f3d0cd99d3dd6fa13850773c298f522b1b8554168fc1ed43c56bfe39792` である。既存の無荷重と境界値の例についても、入力 3 ファイルずつの SHA-256 が変更前と一致した。

製品の CLI と検証用 wheel の両方で通常実行が完了し、全 4 ファイルがバイト単位で一致した。観測 CSV の SHA-256 は `e42ceed9086a1d4ebc35e86d6cf88f7849621755a3c18a3b6b9097834ba75a6a` であり、外部参照を加える前の載荷例とも一致した。

通常実行後に `e57ecc12` の検査を `--verify-only` で実行した。9 成分の照合と 3 文書の相互読出しが通った。別の結合版 `5905ad43` の結果を渡すと、観測 CSV が同じでも、検証スクリプトが来歴に記録された版の違いを検出した。ここで確認したのは同一の Linux 環境での導入と通常実行である。一般配布する wheel の互換性や、配布先での保存と再開は検証していない。

## インストールした CLI と Python で外部メッシュを照合する

[一様引張の外部メッシュ試験](standalone-flat-resume.md#一様引張の平板を-gmsh-と-nastran-で指定する)の入力を使う。Gmsh、Nastran のそれぞれについて、Case、メッシュ、対応表、観測の外部参照、SI 変換要求の 5 ファイルの SHA-256 を固定した。CLI と Python 拡張の SHA-256 を同じビルドの製造記録と照合する。検査は次の 3 段階で行う。

1. Gmsh と Nastran で外部の板厚を 20 mm から 21 mm に変更する。別の入力では Nastran のヤング率とせん断弾性率だけを 2 倍にする。入力の SHA-256、観測の比較条件の指紋、SI 変換要求も更新する。CLI と Python の `prepare` と `run` が不一致を検出することを確かめる。
2. 正しい入力を 2 形式とも CLI と Python で解く。入力は移さず、結果だけを複製する。CLI で出した結果は Python で、Python で出した結果は CLI で読み取る。状態、来歴、確定した Case の 3 文書を対象にする。元の Case と、各数量のパス、次元、SI 尺度、絶対・相対許容値を照合する。
3. 複製した確定 Case と来歴の末尾に、別々に空白を 1 バイト追加する。CLI の `inspect` と Python の `inspect_result` が、状態だけを要求しても文書間のハッシュの不一致を検出することを確かめる。観測 CSV の検査は検証スクリプトが別に行う。

[検査コード](check-wheel-imported-plate.py)は上の再現手順で `pip check` を終えてから実行する。正しい入力での求解を繰り返さずに結果を検査する場合は `--verify-only` を付ける。この場合も不一致を検出する試験は実行する。

```sh
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I \
  "$m/check-wheel-imported-plate.py" "$w/transport/cli/bin/uvlas" "$w/imports"
```

### 実行環境と不一致の検出

Linux x86-64、GCC 14.2、CPython 3.12.14 で `97ba60b8` の Release 版を使った。新しい仮想環境に NumPy 2.3.5 と検証用 wheel をオフラインで導入し、`pip check` と Python の所有権試験 10 件が通った。ホスト OS は変えていない。

| 実行物 | SHA-256 |
| --- | --- |
| 検証用 wheel | `e558e14a3f6875b12d19a806c2bfbbdecda87b0cbfe36f8d1c10578ba91c669d` |
| CLI | `a3e0f75365095fe92099e4a20c7661bc667d486ec1ac0b37b431e680b634d683` |
| CPython 拡張 | `db184e537f4daad273e11f06cc7d567fb4b0c749c01fbf799b965b836115e6c7` |

インストール先の CLI と Python は、板厚の不一致 2 通りと材料の不一致 1 通りをすべて `prepare` と `run` で検出した。結合版 `cd88a2d1` が作成した結果を使った場合、検証スクリプトは来歴に記録された版と実際に読み込んだ版の違いを検出した。

### 外部メッシュを使った求解と結果だけを移した後の検査

Gmsh と Nastran を CLI と Python で並行して解いた。求解を終えてから `42581cbd` の検査に `--verify-only` を指定し、入力 5 ファイルと SI 変換要求の全項目を照合した。Gmsh は 275 件、Nastran は 273 件だった。どちらも出力 4 ファイルが入口間で一致し、移設先で 3 文書を読み出せた。確定した Case または来歴に空白を 1 バイト加えた複製は、両入口が拒否した。

さらに Gmsh の結果の複製で、距離の誤差予算に対する SI 変換の絶対許容値だけを `1e-25` から `2e-25` に変えた。確定した Case と来歴の SHA-256 を計算し直して参照先と整合させると、結果文書の読出しは成功した。検証スクリプトは元の SI 変換要求との不一致を検出した。

同じ版の CLI と Python で、外部メッシュを使わない平板も解いた。計 6 通りで変位、反力、反力モーメントの 9 成分を解析解と照合した。観測 CSV はすべて一致した。SHA-256 は前節と同じ `e42ceed9086a1d4ebc35e86d6cf88f7849621755a3c18a3b6b9097834ba75a6a` だった。

## 保存時と異なる実行ファイルでの再開と、移設後の結果の読出し

Linux x86-64 では、[同一環境で再開できる条件](../../specs/foundation/case-checkpoint-compatibility-contract.md)に、実行中の数値処理を提供する 5 個のバイナリの照合が含まれる。試験用の保存処理を含む CLI と配布用の CLI は、同じコミットからビルドしてもバイナリが異なる。試験用と配布用の Python 拡張も同様に異なる。これらの間での再開は拒否される。

一方、計算を終えた結果は、計算時と異なる実行ファイルから読み出せる。[検査コード](check-wheel-recovery.py)では、[外部メッシュの移設再開](standalone-flat-resume.md#外部メッシュを使って再開した結果を移設する)で使った Gmsh と Nastran の入力と 4 組の結果を使う。上の再現手順で `pip check` を終えたら次を実行する。

```sh
cmake --build "$b" -j2 --target uvlas_test_resume_cli uvlas_test_resume_python
"$p" -I "$m/check-wheel-recovery.py" "$b/tests/uvlas_test_resume_cli" "$w/recovery" \
  --collect "$b"/tests/resume-python/_uvlas*.so
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I \
  "$m/check-wheel-recovery.py" "$w/transport/cli/bin/uvlas" "$w/recovery"
```

最初の Python コマンドは、試験用の入口で初回補正の直前に保存し、保存先を移してから同じバイナリの別プロセスで再開する。チェックポイント、入力と再開後の結果を `$w/recovery` に収集する。次のコマンドは、導入済みの拡張と配布用 CLI を使い、結果の検査と再開時の拒否を確かめる。結果の検査だけを繰り返す場合は、最後のコマンドに `--reports-only` を付ける。

### 実行ファイルの照合

Linux Release の結合版 `a23c8759` を GCC 14.2 でビルドした。CPython 3.12.14 の新しい仮想環境に NumPy 2.3.5 と検証用 wheel をオフラインで導入し、`pip check` を通した。wheel の SHA-256 は `9a13c4aa0b50bbfe64f4c40e9a80761fbe2f956ea8ba31b52f805b921f174cae` である。

各 ELF ファイルから、読取り可能で書込み不可の `PT_LOAD` セグメントを Python で抽出した。識別文字列、仮想アドレス、フラグ、ファイル内の長さとバイト列から SHA-256 を計算した。試験用の 2 件は Gmsh、Nastran の両方でチェックポイントの実行環境記録と一致した。次の表は先頭 16 桁を示す。照合には 64 桁すべてを使った。

| 実行物 | 試験用 | 配布用 |
| --- | --- | --- |
| CLI | `1a52f8b64a958ac0` | `42135d94389d88ad` |
| Python 拡張 | `91c87615319f3474` | `464688d5b50cfa1b` |

### 結果の検査

外部メッシュ試験で保存した実データを使い、収集処理は保存・再開時のファイルを再利用して検査した。導入後の CLI で Python の出力を、導入した Python 拡張で CLI の出力を検査した。結果だけを複製しても、状態、来歴、解決済み Case の 3 文書を元のバイト列のまま読み出せた。来歴または解決済み Case の片方だけを別の入力形式の結果に差し替えた 24 通りはすべて拒否された。

観測 CSV は文書間の照合に含まれない。試験側で変位、反力、モーメントの 9 成分を解析値と照合し、4 経路の CSV が一致することを確かめた。4 ファイルの変位の x 成分の上位語をすべて同じように符号反転すると、3 文書を読み出せても解析値との照合で不一致を検出した。

配布用 CLI の代わりに同じコミットの試験用 CLI を指定すると、wheel の製造記録にある実行ファイルの SHA-256 と一致せず、結果を検査する前に停止した。

### 配布版で再開したときの拒否

対象は Gmsh と Nastran である。試験用 CLI で保存したチェックポイントを配布用 CLI に渡した。Python では試験用の拡張で保存し、導入した拡張で再開を試みた。いずれも観測参照と外部メッシュを Case と同じディレクトリに置き、数量を逆順にした SI 変換要求ファイルを作業ディレクトリに置いた。4 件を並行して実行し、325.67 秒で全件の拒否を確認した。CLI は終了コード 6 と診断 `resume: checkpoint recovery` を返し、標準出力に何も書かなかった。Python は `Recover / CheckpointIncompatible` を返した。結果の出力はなく、チェックポイント、入力と SI 変換要求のファイルは変わらなかった。

この試験は実行ファイルが異なる場合の拒否を確認したもので、配布版での再開成功を示すものではない。初回補正直前の保存を公開入口から指定する手段はまだない。
