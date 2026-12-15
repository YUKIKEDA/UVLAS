# 構成、ビルド、試験

現在の製品コードはビルド情報、共通の失敗・誤差認定、checked寸法・資源計画、工程時間・メモリ計測とCLIの骨組みで、解析コマンドは無い。公開APIの互換性保証は始めていない。

## 必要なもの

| 道具 | 条件 |
|---|---|
| CMake | 3.25以上 |
| Ninja | Windows、Linuxとも |
| vcpkg | manifestの `builtin-baseline` のコミットを持つ版。環境変数 `VCPKG_ROOT` を設定する |
| Windows | Visual StudioのC++ツール（MSVC 19.44以上）。2026-11-11の確認はVisual Studio 2026（MSVC 19.51） |
| Linux | GCC 14と、対応する標準ライブラリ。認定済みは GCC 14.2（`linux-x64-gnu14.2-sse2`）。認定していないコンパイラの版では、基準結果の試験が落ちる |
| just | 任意。レシピは [justfile](../justfile) |
| Python | 3.10以上。試験（基準結果の照合）が使う。R&Dツリーの検査と追跡の道具は、`uv` が用意する3.12で走る |
| uv | `just` のレシピが、clang-format、clang-tidy、Python 3.12を呼ぶのに使う |

構成時に、`std::expected` のmonadic operations（`__cpp_lib_expected >= 202211L`）を検査する。Ubuntu 22.04標準のGCC 11は対象外。MSVCでは `cmake/CompilerPolicy.cmake` が `/std:c++23preview` を明示する。

## 依存

第三者ライブラリはvcpkgのmanifest（[vcpkg.json](../vcpkg.json)）が固定する（[ADR 0001](adr/0001-vcpkg-manifest-for-dependencies.md)）。CMakeの構成時に、Presetが渡すvcpkgのtoolchainが `out/vcpkg_installed/` へ導入する。初回はBoostなどの導入に時間がかかる（2026-11-11の開発機で約25分）。

| ライブラリ | 版 | 用途 |
|---|---|---|
| Eigen | 5.0.1 | 密・疎の線形代数（MPL-2.0部分のみ） |
| Spectra | 1.2.0（overlay port） | 非対称・複素固有値 |
| Boost Multiprecision、Hash2 | 1.92.0 | 精密参照、正確な線形拘束、SHA-256 |
| nlohmann/json | 3.12.0（UVLAS例外補修1、port #3） | ケースと状態のJSON |
| Catch2 | 3.16.1 | 試験（feature `tests`） |
| Google Benchmark | 1.9.5 | kernel計測専用（feature `benchmarks`、通常Presetは導入しない） |
| pybind11 | 3.1.0 | Python結合（feature `python`。現在のPresetでは導入しない） |

## Windows

Presetのジェネレータは Ninja Multi-Config で、コンパイラは環境の `cl` を使う（[ADR 0002](adr/0002-ninja-presets-with-the-msvc-environment.md)）。コマンドは [tools/dev/msvc.ps1](../tools/dev/msvc.ps1) を通して、MSVCの環境の中で実行する。このスクリプトは、Visual Studioの環境が自分の同梱版へ書き換える `VCPKG_ROOT` を、呼出し前の値へ戻す。

Windowsの製品CIでは、入力パーサーの確保量モデルを認定したMSVC 14.51（STL 145、202604）を使う。[CIの選択スクリプト](../tools/dev/ci-msvc.ps1)でコンパイラとSTL版をビルド前に照合し、製品とvcpkgに同じVisual Studioを指定する。runnerの既定が14.52へ切り替わった際は、入力パーサーが未認定の環境を拒否する分岐でMSVCの到達不能コード警告が発生した。認定済みの版がrunnerに無い場合は、固定したVisual Studio Build Toolsの配布物を使う。

```powershell
pwsh tools/dev/msvc.ps1 cmake --preset windows-msvc
pwsh tools/dev/msvc.ps1 cmake --build --preset windows-debug
pwsh tools/dev/msvc.ps1 ctest --preset windows-debug
pwsh tools/dev/msvc.ps1 cmake --build --preset windows-release
pwsh tools/dev/msvc.ps1 ctest --preset windows-release
.\out\build\windows-msvc\Release\uvlas.exe --version
```

同じことを `just gate` が行う。

## Linux

```sh
cmake --preset linux-debug   && cmake --build --preset linux-debug   && ctest --preset linux-debug
cmake --preset linux-release && cmake --build --preset linux-release && ctest --preset linux-release
cmake --preset linux-sanitize && cmake --build --preset linux-sanitize && ctest --preset linux-sanitize
```

`linux-sanitize` は、AddressSanitizerとUndefinedBehaviorSanitizerを付けたDebug。有限翼の全比較を試験時間内に実行するため、GCCの `-O1 -g1` を使う。コンパイラの指定など手元だけの設定は、追跡対象外の `CMakeUserPresets.json` に置く。共有Presetに開発機の絶対パスを書かない。

## ビルドの方針

- 生成物は `out/build/<preset>/`。`build/` はR&D時代の作業領域で、証拠が入っているため製品のビルドに使わない。
- 警告はエラー（`UVLAS_WARNINGS_AS_ERRORS`、Presetで有効）。
- 浮動小数点は、MSVCが `/fp:strict`、GCC／Clangが `-ffp-contract=off -fno-fast-math`。two-productと補償加算（N4-06）の前提であり、設計作業4の数値試作と同じ設定。
- Eigenは `EIGEN_MPL2_ONLY` と `EIGEN_DONT_PARALLELIZE`（N4-01）。

## 整形と静的検査

| コマンド | 内容 |
|---|---|
| `just format-check` | clang-format 21.1.2。`src/`、`include/`、`tests/` |
| `just lint` | clang-tidy 21.1.1。構成済みPresetのコンパイル情報（`compile_commands.json`）を使い、`src/` と `tests/` を検査する。検査項目と、対応する規則は [.clang-tidy](../.clang-tidy) に書いてある |

| `just lint-python` | `tools/` のPython。ruff 0.17.4（検査と整形）、pyright 1.1.408のstrict |

どれもゲートで、指摘はエラーになる。先に `cmake --preset …` で構成しておく。

## 試験

試験はCatch2で書き、`uvlas_add_test()`（[tests/CMakeLists.txt](../tests/CMakeLists.txt)）で登録する。CTestのラベルは `unit`、`property`、`integration`、`verification`、`negative` と、対応する受入ケース。Presetは、試験が0件のときもエラーにする。

| 試験 | 内容 |
|---|---|
| `cli.*`（5件） | CLIを別プロセスで起動し、ビルド情報、不正入力時の終了コード、標準出力と標準エラーの使い分けを確かめる |
| `toolchain.pinned_dependencies` | コンパイラへ届く依存の版がmanifestと一致すること、数値のビルド方針が効いていること、`fma` が積の誤差を正確に返すこと |
| `toolchain.linear_algebra` | 実・複素のpivot付きLU、64bit CSCのSparseLU＋COLAMD、密・疎LLT、固定前処理GMRESを既知解と原残差で照合する |
| `toolchain.arnoldi` | 実数作用素の複素共役固有値と、複素非Hermitian作用素の固有値を、行列を渡さないArnoldiで求める |
| `toolchain.precise_arithmetic` | Multiprecisionの精度、有理数の厳密算術、Hash2のSHA-256既知値を照合する |
| `toolchain.third_party_notices` | vcpkgの著作権・ライセンス通知が構成先へバイト一致で複製されていること。扱いは[第三者通知](../THIRD_PARTY_NOTICES.md) |
| `toolchain.notice_configuration` | 実ソースの複製でCatch2通知の6構成と、Benchmarkの既定OFF・明示OFF・ON・同一ビルド先のON→OFFを確認する。後者は登録済みの通知CTestも走らせ、ONの複製・上流通知欠落を拒否する。構成専用package fixtureを使い、依存原本の変更・C++ビルドは行わない |
| `core.failure` | 17種類の失敗、所有する診断、識別子の混用拒否、例外をResultへ変換する入口の契約 |
| `core.error_certificate` | 未評価・達成・未達の区別、予算境界、負値・非有限・未対応表現の拒否 |
| `core.checked_dimensions` | 符号付き64bit寸法・バイト数の検査、ゼロ次元、32bit外部APIへの検査付き変換 |
| `core.resource_plan` | 累積payloadの確保前照合、超過時の確保禁止、失敗時の予約解放と内側成功の計上保持、所有配列の寿命 |
| `core.identifier_compilation` | 正のコンパイル対照と、8種類のIDを異種IDから受け取るコンパイル失敗の確認 |
| `core.instrumentation` | 工程集計、無効時の結果不変、OSメモリ、条件と結果のJSON、入力拒否 |
| `core.allocation_audit` | C++の全new形式、workerでの確保、未対応監査の拒否、準備済みEigen演算とthread数別の結果比較 |
| `core.eigen_allocation_guard` | 同じprobeの正常対照と、Eigenの動的確保・reallocの期待診断による拒否 |
| `core.audit_configuration` | 未監査の製品ライブラリの直接・interface越しリンクを構成時に拒否 |

| `core.state` | 不変Model、親・候補・資格の所有とhash照合、一回確定、未達・未評価・変更後の拒否、全cache世代、Workspaceの再入・並行排他 |
| `numerics.storage` | 密・complex・CSC疎・PointSoA・DofLayoutの配置、所有、ID・写像・尺度・非有限の検査 |
| `numerics.eigen_views` | 非公開Eigen境界のpointer一致、padding、scalar・配置・stride・shape・非有限の拒否 |
| `numerics.storage_compilation` | 正のコンパイル対照、未対応scalarとtemporaryからの借用のコンパイル失敗 |
| `qa.numeric_canary` | 基準ケースの結果が、このプラットフォームの基準結果とビット一致すること（QA-04）。認定していないプラットフォームでは落ちる |
| `cli.build_info` | `uvlas --build-info` が来歴を返すこと |
| `cli.validate` | ケース検証の成功、構文と参照の失敗、資源上限を実行ファイルの終了コードと診断で確認する |
| `cli.inspect` | 保存済みの状態と来歴を読み、指紋の不一致、欠落、資源上限を実行ファイルで確かめる |

ソルバーの精度を確かめる試験は、まだ無い。

確保監査では通常版のuvlas_coreを混ぜず、同じ製品sourceを再コンパイルしたuvlas_core_auditを使う。Eigenのruntime確保検査とassertを全TUで揃え、Releaseでも監査用targetはNDEBUGを解除する。監視backendとthreadの範囲は [計測契約](specs/foundation/instrumentation-contract.md) に従い、未対応の経路を確保0として通さない。

kernelの計測は [benchmarks/README.md](../benchmarks/README.md) の独立した構成で行う。Benchmarkと通常構成の導入prefixを分ける。CPUプロファイルの手順は [kernel-profile](../.agents/skills/kernel-profile/SKILL.md) を使う。

## 開発用CLIの終了規約

| 入力 | 標準出力 | 標準エラー | 終了コード |
|---|---|---|---|
| `--help` | 利用方法 | 空 | 0 |
| `--version` | 開発版、コンパイラ、プラットフォーム、ビルド構成、命令セット | 空 | 0 |
| `--build-info` | 来歴のJSON：版、commit、未commitの変更の有無、コンパイラ、浮動小数点の設定、命令セット、プラットフォームの鍵、依存の版 | 空 | 0 |
| `validate case.json` | 構文・スキーマ・ケース内参照の検査完了を表示 | 失敗した工程と、取得できた元入力上の位置 | 成功は0、入力不正・未対応は2、資源上限は5、中断は130 |
| `si-catalog case.json` | SI 変換対象の一覧（JSON） | 入力または一覧の検査が止まった工程 | `validate` と同じ |
| `prepare case.json --si-requirements requirements.json` | 準備の検査完了を表示 | 検査が止まった工程と、取得できた入力位置 | 成功は0、入力不正・未対応は2、幾何・拘束の不適格は3、精度未解決は4、資源上限は5、中断は130 |
| `run case.json --si-requirements requirements.json` | 空 | 失敗した工程と、取得できた入力位置 | 成功は0、入力不正・未対応は2、幾何・拘束の不適格は3、数値未収束・精度未解決は4、資源上限は5、保存失敗は6、中断は130 |
| `resume checkpoint-dir --case case.json --si-requirements requirements.json` | 空 | 失敗した工程と、取得できた入力位置 | `run` と同じ |
| `inspect result-dir` | 既定では `status.json`、`--provenance` で `provenance.json`、`--resolved-case` で `resolved-case.json` | 取得や照合に失敗したファイル、または資源上限の診断 | 照合成功は0、引数不正は2、資源上限は5、保存結果の不整合は6、中断は130 |
| 引数なし・余分な引数 | 空 | 引数個数の診断と利用方法 | 2 |
| 想定外の例外 | 不定 | 不定 | 1 |
| 未知のオプション | 空 | 未知のオプションの診断と利用方法 | 2 |

`prepare`、`run`、`resume` の処理中に Ctrl+C を押すと、CLI は中断を要求する。Linux では SIGINT を使い、親プロセスが SIGINT を無視する設定は引き継ぐ。Windows のコンソールでは Ctrl+Break も使える。中断を受け付けた場合は標準エラーに工程を表示し、終了コード 130 を返す。

中断時にチェックポイントを自動作成する機能はない。`run` と `resume` は結果ディレクトリを確定する直前まで中断要求を確認する。最後の確認を過ぎて確定に成功した場合は、結果を残し、本来の終了コードを返す。

`validate`、`si-catalog`、`inspect` も、標準出力へ書き出す前なら Ctrl+C で中断できる。中断を受け付けると、標準出力は空で終了コードは 130 になる。書き出す直前に元の割り込み処理に戻す。既定の設定では、パイプの読み手が止まって書き込みが進まない場合にも Ctrl+C が効く。書き込み開始後は出力が途中で切れる場合がある。

Python のメインスレッドから `prepare`、`run`、`resume` を呼ぶと、処理中も Python がシグナルを扱える。既定の Ctrl+C で `KeyboardInterrupt` が発生すると、計算に中断を要求し、計算用スレッドが終了してから例外を伝える。独自のハンドラーが送出した例外もそのまま伝える。すでに確定した結果は削除しない。中断時には新しいチェックポイントを作成しない。[検証記録](verification/IM-06/python-static-interrupt.md)に対象と確認手順を示す。

`validate` は読取り専用のコマンドである。全スキーマとケース内の参照を検査し、外部参照があればマニフェスト直下のファイルを宣言順に処理する。ファイルごとに元バイト列の SHA-256 を照合する。

再開を指定する場合は、`restart.directory` に `saved/checkpoint-17` のような相対パスを書く。ファイル入力では Case ファイルの親ディレクトリが基準になる。Python の辞書入力では、ほかに外部参照がなくても `reference_root` に基準ディレクトリを指定する。

入力検査では、基準ディレクトリの有無、パスの正規形、末尾のチェックポイント番号を確認する。パスの長さは UTF-8 で最大 4096 バイト、正規化後の成分数は最大 128 とする。チェックポイントのファイルはこの段階では開かない。保存内容と実行環境の照合は復元時に行う。

MSH 4.1 ASCII は節とタグを検査し、Nastran の単一ファイル Bulk Data は採用カード名と継続行を検査する。どちらも照合したバイト列を使い、本体に子参照がないことを確かめてから次のファイルへ進む。Nastran の `INCLUDE` と採用範囲外のカードはデッキ内の位置を示して拒否する。Gmsh や Nastran の sidecar など、形式別の依存関係を検査できない宣言は、その位置を診断して終了コード 2 を返す。外部メッシュと Case が同じ平板を表すかどうかは、[参照配置の準備](#静的平板の準備)で検査する。

開発用の入力受入上限は、マニフェスト 8 MiB、外部参照 1 ファイル 32 MiB、外部ファイル全体 64 MiB、所有ペイロードの累積確保 256 MiB。パーサーの外部確保には別に 256 MiB の見積もり上限を適用する。ケースの入力制限も型検査時に適用する。

`inspect` は一つの結果ディレクトリから `status.json` と `provenance.json` を読み、状態の各項目と来歴の SHA-256 を照合する。来歴が `resolved-case.json` の指紋を持つ場合は、そのファイルのバイト列も照合する。照合に成功すると、選んだファイルの元のバイト列を標準出力へ返す。`uvlas inspect result-dir --provenance` で、結果を保存したときのビルド情報や元の Case の識別情報を確認できる。`uvlas inspect result-dir --resolved-case` は、来歴に解決済み Case の SHA-256 があり、ファイルと一致する場合だけ原本を返す。SHA-256 の記録がない場合は、同名のファイルが残っていても終了コード 6 を返す。二つの出力指定を併用すると終了コード 2 を返す。`status.json` の `exit_code` は保存された解析の終了コードで、コマンド自身の終了コードは読取りと照合の結果を表す。

結果ディレクトリは単独で移せる。たとえば、再開後に `results` を `archive/plate` に移した場合は、`uvlas inspect archive/plate --resolved-case` で元の Case と数量別の SI 変換要求を確認できる。照合するのは状態、来歴、解決済み Case の 3 文書である。観測 CSV は別途確認する。[移設後の照合例](verification/IM-06/standalone-flat-resume.md#外部メッシュを使って再開した結果を移設する)では、観測 CSV が一致する 2 形式の一様引張でも、異なる形式の来歴を組み合わせると読取りを拒否する。

状態・来歴は各 1 MiB、解決済み Case は書出しと読込みの両方で 256 MiB を上限とする。`inspect` で C++ 側が所有するデータの累積確保上限は 320 MiB である。Python で結果を受け取るときは、返却する `bytes` の容量も必要になる。

## 開発用 Python のケース検査

`_uvlas.load_case(path)` は CLI の `validate` と同じ C++ 処理を呼ぶ。成功値の `ValidatedCase` は検査済み入力と外部参照を所有し、入力バイト数と SHA-256 を返す。`_uvlas.inspect_result(directory)` は CLI の `inspect` と同じ照合を行い、`status.json` のバイト列を返す。`_uvlas.inspect_result(directory, provenance=True)` は、照合済みの `provenance.json` を Python が所有する `bytes` として返す。`_uvlas.inspect_result(directory, resolved_case=True)` では、照合済みの `resolved-case.json` を同じ形式で取得できる。来歴に解決済み Case の SHA-256 がない場合や、両方の引数に `True` を指定した場合は `InvalidInput` を返す。

`_uvlas.case_from_dict(document, reference_root=None)` は組み込みの辞書とリスト、文字列キー、JSON に対応する組み込みの値と標準の `decimal.Decimal` から UTF-8 の入力を作り、同じ検査へ渡す。有限の `float` は、binary64 が表す値と厳密に等しい有限十進数で渡す。 CPython 標準の有限 `decimal.Decimal` は十進値として保持する。`Decimal(1)` も小数型のまま扱い、整数専用の欄へ暗黙に変換しない。辞書・リスト・数値のサブクラスは受け取らない。入力バイト数と SHA-256 は、キーの挿入順を保って生成した入力の値である。外部参照がある場合は `reference_root` に読み取り元のディレクトリを指定する。呼び出し後に元の辞書やリストを書き換えても、検査済み入力は変わらない。

`uvlas si-catalog case.json` は、検査したCaseのSI変換対象をUTF-8のJSONで標準出力に書く。
Pythonでは `checked = _uvlas.load_case(path)` または `checked = _uvlas.case_from_dict(...)` の成功を確認し、`result = _uvlas.si_catalog(checked.value)` を呼ぶ。
`result.ok` が真なら `result.value` に同じ形式の `bytes` が入る。
[一覧](specs/foundation/public-si-requirements-contract.md)には、入力のバイト数とSHA-256、各数量のJSON Pointerと次元を記載する。尺度と許容差は補わない。
一覧の出力上限は8 MiBで、超過時に部分的な結果は返さない。

[非公開ランタイムの配置検査](verification/IM-06/private-runtime-case-suite.md)に `--case-validation-suite tests/python/test_case_file_operations.py docs/specs/foundation/case-schema-examples.json` を加えると、移設した CLI と新規仮想環境に導入した Python 拡張で、この入口を再検証する。

## 連結梁の静解析

同じ向きの直線梁を左から順に並べ、隣り合う終端と始端を溶接する。左端を固定し、端点に軸方向の一定荷重を加えた場合、`prepare` で接続と観測軸を検査し、`run` で点の位置、変位、固定端反力とモーメントを求められる。初期ひずみがなく、軸方向の伸びがほかの変形成分と連成しない場合に限る。

[4 本の連結梁の実行例](verification/IM-06/nastran-welded-chain.md)では、Nastran のデッキと対応表を取り込む。GRID に指定した座標系は節点位置の解決に使う。結果の表示には、世界座標または観測ごとに `basis` で指定した軸を使う。各列を世界座標で表した単位ベクトルとする右手系を指定する。出力する観測を絞っても、`prepare` は Case に書いたすべての観測軸を検査する。

## 静的平板の準備

[通常実行](#静的平板の通常実行)の前に、Caseと数量別のSI変換要求を使って参照配置を検査できる。

```sh
uvlas prepare case.json --si-requirements requirements.json
```

```python
import _uvlas as uvlas

checked = uvlas.prepare("case.json", si_requirements="requirements.json")
if not checked.ok:
    print(checked.failure.code, checked.diagnostic)
```

`validate` で調べる構文や外部参照に加え、主求積での参照基底の階数、幾何、拘束、材料と層、初期荷重、尺度と観測の準備を検査する。準備中はCaseのメモリ上限と時間上限を適用する。Newton反復を開始せず、結果ファイルもチェックポイントも書かない。成功時はCLIに `Case preparation succeeded.` と表示し、Pythonでは `checked.ok` が真、`checked.value` が `None` となる。

`prepare` の成功は、接線の組立てや求解に必要な容量、平衡計算の収束を保証しない。準備結果は保存せず、`run` は同じ処理で参照配置を組み立てる。

## 静的平板の通常実行

静的な平板1枚を、CLIとPythonから同じC++の処理で解析できる。元のCaseには `restart` を書かない。Caseの主求積を使い、荷重係数を固定し、Newton法の相対許容差をゼロにした場合が対象である。[数量別のSI変換要求](specs/foundation/public-si-requirements-contract.md)をファイルで渡す。

シェルの材料点を世界座標で観測するには、`observations` の要素に `kind: "point"` と `basis: {"kind":"world"}` を指定する。`quantity` が `"position"` なら現在位置、`"displacement"` なら同じ点の参照位置からの変位を得る。`output.observations.observations` に観測 ID を列挙すると、その順に各点の x、y、z 成分を `observations.csv` に m 単位で出力する。[上面・下面・内部の例](verification/IM-06/standalone-flat-resume.md#材料点の現在位置と変位)では、一つの Case で両方の量を観測する。現在位置の観測には外部の比較参照を指定できない。

材料点の位置と変位、支持の反力とモーメントには、世界座標のほかに観測ごとの軸を指定できる。次の例では、観測の x 軸が世界座標の $(0.6,0.8,0)$ を向く。

```json
{"kind":"explicit","rotation":[[0.6,0,-0.8],[0.8,0,0.6],[0,-1,0]]}
```

このオブジェクトを観測の `basis` に指定する。行列は行ごとに記述し、各列が世界座標で表した観測軸になる。3 軸は長さ 1 で、互いに直交し、右手系をなす必要がある。判定は入力値を有理数にして行い、丸めた軸を自動で正規化しない。基底を変えても世界座標で指定したモーメントの基準点は動かない。

CSV の `basis` 欄は世界座標なら `world`、軸を指定した場合は `/observations/0/basis` のように Case 内の指定位置を示す。添字は Case の観測の宣言順で 0 から数える。[計算例](verification/IM-06/standalone-flat-resume.md#観測ごとに指定した軸での位置変位反力モーメント)で、両方の基底を同時に使う。外部参照との比較は世界座標での点変位と支持レンチに限る。

`model.geometry` の PG 形状に加え、対応する Gmsh または Nastran の宣言を一つ指定できる。メッシュと対応表の相対パスは Case の親ディレクトリを起点とする。[一様引張の例](verification/IM-06/standalone-flat-resume.md#一様引張の平板を-gmsh-と-nastran-で指定する)では、Gmsh は MSH 4.1 ASCII と対応表、Nastran は単一の Bulk Data ファイルと対応表を使う。外部入力の厚さや材料が Case と一致しない場合、`prepare` は結果を作らずに停止し、`run` は失敗を記録して停止する。

```sh
uvlas run case.json --si-requirements requirements.json
```

```python
import _uvlas as uvlas

result = uvlas.run("case.json", si_requirements="requirements.json")
if result.ok:
    print(result.value.decode("utf-8"))
else:
    print(result.failure.code, result.diagnostic)
```

`output.checkpoint.kind` は `off`、`overwrite` は `reject_existing`、`resume` は `explicit_only` とする。観測の出力間隔は1とし、可視化を使わない場合は無効にする。相対パスの `output.directory` はCaseの親ディレクトリを起点とする。出力先の親ディレクトリを用意し、出力先にはまだ存在しない名前を指定する。SI変換要求の相対パスは呼出し時の作業ディレクトリを起点とする。

静的平板の可視化には、例えば次のように `output.visualization` を指定する。ここでは Case にある層 1 の上下面を出力する。

```json
{
  "enabled": true,
  "every_steps": 1,
  "layers": ["1"],
  "interfaces": "both",
  "reference_geometry": true,
  "current_geometry": true
}
```

`run` または `resume` が正常に終了したら、結果ディレクトリの `segment-0.pvd` を開く。層の下面と上面が別々の VTU ファイルに対応する。変形後の位置を格子点とし、変形前の位置、変形前後の法線と厚さ、世界座標系でのひずみと応力を点ごとに記録する。変形後の厚さは同じ面内座標で上下の外面を結ぶ直線距離であり、板全体の厚さを表す。格子点は可視化用の標本であり、PG の自由度を表さない。

この出力を使えるのは、静的平板一枚で、一つ以上の層を指定し、変形前後の形状を両方とも出力する場合である。出力間隔は 1 とする。試験 `python.static_visualization` の条件と照合手順は[静的平板の可視化](verification/IM-06/static-visualization.md)を参照する。

計算結果の `status.json`、`provenance.json`、`resolved-case.json` をまとめて保存する。収束し、出力対象の観測がある場合は `observations.csv` も保存する。静解析で最初に確定した状態の番号は0となる。Pythonの成功値は、保存した `status.json` と同じ内容の `bytes` である。Case の読込みや SI 変換要求の照合に失敗したときは、結果を作らずに診断を返す。[実行例の検証](verification/IM-06/standalone-flat-resume.md#cliとpythonによる通常実行)では、総反復上限に達して計算を進められなかったときの失敗記録も確認した。

### Python で取得済みの Case を使う

ファイルから取得した Case に対しては、次のように準備と求解を続けて実行できる。いずれも [Case の取得時に確定した入力](specs/foundation/owned-case-static-contract.md)を使う。SI 変換要求のファイルは呼出しごとに読み取る。相対パスの基点は呼出し時の作業ディレクトリとなる。

```python
import _uvlas as uvlas

loaded = uvlas.load_case("input/case.json")
if loaded.ok:
    checked = uvlas.prepare(loaded.value, si_requirements="requirements.json")
    if checked.ok:
        result = uvlas.run(loaded.value, si_requirements="requirements.json")
        print(result.value if result.ok else result.diagnostic)
    else:
        print(checked.diagnostic)
else:
    print(loaded.diagnostic)
```

辞書から取得する場合は、上の例の `uvlas.load_case("input/case.json")` を `uvlas.case_from_dict(document, reference_root="input")` に置き換える。`reference_root` は外部参照と出力先の両方の基点となる。外部参照のない辞書で基点を省いた場合、`prepare` は使えるが、`run` は `InvalidInput` を返す。

辞書の数値の表記やキーの順序によっては、ファイルと数量が同じでも入力の SHA-256 が変わる。`uvlas.si_catalog(loaded.value)` を使い、取得した Case に対応する SI 変換要求を用意する。単独再開の `case` には引き続きファイルパスを指定する。

## 確認の記録

| 日付 | 環境 | 確認したこと |
|---|---|---|
| 2026-10-29 | Windows／MSVC 14.44、Ubuntu 22.04／GCC 14.4 | 依存なしの構成で、Debug・ReleaseのビルドとCLI試験5件。[記録](../rd/foundation/build/records/cpp23-2026-10-29.md) |
| 2026-11-11 | Windows／MSVC 19.51（Visual Studio 2026）、CMake 3.30.4、vcpkg 2026-10-29（baseline `2ec0f174`） | vcpkg manifestでの構成、Debug・Releaseのビルド、試験8件、clang-format 21.1.2とclang-tidy 21.1.1の検査 |
| 2026-11-12 | GitHub Actions：ubuntu-24.04／GCC 14.2.0、windows-2025／MSVC | PR #28のCI。Linuxは `linux-debug`、`linux-release`、`linux-sanitize` のビルドと試験8件、Windowsは同じ8件、フォーマット、Skillの複製、追跡、R&Dツリーの検査 |

開発機にLinux（GCC 14）の環境は無い。Linuxの確認は、CIの実行による。

## Python結合の任意構成

`UVLAS_BUILD_PYTHON=ON` とvcpkgの `tests;python` featureを、通常構成とは別の導入prefixへ指定する。外部CPython 3.12のInterpreter・Development.ModuleとNumPy 2.xを使う。構築例とAPIの使い方は [Python拡張](../src/python/README.md)。通常の `just lint` は任意moduleを除き、その構成のcompile databaseを使う専用のclang-tidyと `python.ownership` をWindows/LinuxのCIで実行する。静的平板の対応範囲は[通常実行](#静的平板の通常実行)と[単独再開](verification/IM-06/standalone-flat-resume.md)を参照。

## 非公開のランタイム用ディレクトリ

ReleaseのCLI、CPython拡張、ライセンスを一つの場所へ配置し、ビルド先と異なる場所で実行できる。CPython 3.12と実行環境向けNumPy wheelを用意し、[構成・作成・移設の手順](verification/IM-06/private-runtime-image-producer-review.md)に従う。検証には新規venvを使う。

Linux/glibc の配布候補を監査する場合は、[既存のランタイム監査](verification/IM-06/runtime-artifact-audit.md)の呼び出しに `--linux-exception-provider-sha256 <候補環境で認定したSHA-256>` を加える。NumPy だけを導入した新規仮想環境を使う。構文不正の同じ JSON を移設 CLI と Python 拡張に渡し、実際に選ばれた例外コンストラクターの共有ライブラリーを二つのプロセスで照合する。照合に失敗した場合は監査結果を返さない。期待値は実行前に配布候補の台帳で固定する。これはその環境でのロード先の検査であり、ヘッダーと確保モデルの認定には対応するソースと確保回帰が要る。[Linux の配布候補と実行時条件](verification/IM-06/linux-release-runtime-qualification.md)

Linux の配布候補について元のビルドから外部参照までを通して確認する場合は、同じ監査に `--linux-parser-build <CMakeのReleaseビルド先>`、`--linux-parser-header <名前> <SHA-256>`、`--linux-external-case <事前に用意したCase>`、`--linux-external-case-sha256 <SHA-256>` も指定する。ヘッダーは `stl_vector.h`、`vector.tcc`、`stl_bvector.h`、`basic_string.tcc` の四つを個別に指定する。使うのはリンク済みの元ディレクトリと、読み取り専用に保ったビルド用ヘッダーである。Ninja では記録済みの依存データベースから、Unix Makefiles ではコンパイル時の依存ファイルから、入力文書のオブジェクトに対応するヘッダーを特定する。Ninja のレコードはオブジェクトに対して有効であることを確認する。ヘッダーの SHA-256 を照合し、移設後に同じ Case を受理できることを確かめる。実行時 COW 文字列の根拠は、例外ライブラリーの照合と確保試験で確認する。

## 疎求解の対象検証

`numerics.sparse_spd` は外向きSPD bound、`numerics.sparse_triangular` は抽出・両置換・非重複span、`numerics.sparse_solve` は元CSCの求解と認定、`numerics.sparse_allocation` は準備済み三角kernelのC++/Eigen確保を検査する。`numerics.sparse_capacity` は10万未知数の合成三重対角で、準備・求解時間とprocess lifetime peak RSSを出す。容量試験を実務graphの性能やメモリprofileの認定に転用しない。

確保監査は製品のnumerics全体を監査用policyで再compileし、依存するcoreも同じpolicyの版を使う。通常版のEigen inline定義と混ぜない。

## 凍結参照fixtureの対象検証

`numerics.foundation_reference` は、既存PG24状態行列の代数adapterを製品DensePreparedで処理し、独立なDecimal参照と比較する。`tools.foundation_reference` は取込み・来歴・上書き拒否・全複素成分の負対照、`tools.foundation_reference_verify` は凍結fixtureの検証である。Pythonはrepo rootからmoduleとして起動し、CTestも同じ作業directoryを明示する。

```text
python -m tools.qa.foundation_reference verify tests/numerics/fixtures/j1-pg-free-history-24-v1
ctest --test-dir <configured-build> -C Debug -R "^(numerics.foundation_reference|tools.foundation_reference.*)$" --output-on-failure
```

この先行整備はIssue #15全体のgateではない。製品固有値・Arnoldi、GMRESを含む未達は [fixture契約](specs/foundation/reference-fixture-contract.md) に記す。取込み・別directoryでの再生成はreference-fixture Skillに従う。
