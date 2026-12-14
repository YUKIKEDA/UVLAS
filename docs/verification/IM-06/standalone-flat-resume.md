# 静的平板の単独再開と実行時間・反復数の通算

## 対象

[単独再開](../../specs/foundation/standalone-resume-contract.md)と[数量別のSI変換要求](../../specs/foundation/public-si-requirements-contract.md)を、静的な平板1枚に適用した。対象は初回のNewton反復を開始し、接線と縮約右辺を組み立てた直後で、まだ補正を求めていない状態である。保存する値は[七群の指紋](../../specs/foundation/flat-replay-fingerprint-fields.md)に従う。

```sh
uvlas resume checkpoint-7 --case case.json --si-requirements requirements.json
```

```python
import _uvlas as uvlas

result = uvlas.resume("checkpoint-7", case="case.json", si_requirements="requirements.json")
```

元のCaseには `restart` を書かない。外部参照はCaseの親ディレクトリから解決する。SI変換要求ファイルと読み込むチェックポイントの相対パスは、呼出し時の作業ディレクトリを起点とする。
[共通処理](../../../src/app/standalone_resume.cpp)は、可視化を無効にし、`output.checkpoint.kind` が `off`、`overwrite` が `reject_existing`、`resume` が `explicit_only` のときに結果を保存する。相対指定の `output.directory` は今回の実装ではCaseの親ディレクトリを起点とした。出力先の親は既に存在し、出力先自体はまだ存在しないことを求める。
観測の出力間隔は1に限り、出力対象が空なら観測CSVを作らない。

[平板の準備](flat-replay-profile.md)ではCaseの主求積を使う。Newton法の相対判定に必要な力の基準値を補わず、相対項がゼロの場合に限った。
初回補正の直前に保存する操作は、内部のC++試験から呼んだ。`every_steps=1` にこの意味を持たせていない。同一環境の照合には実行ファイルを含むので、試験実行ファイルで作った保存先は、別の実行ファイルからの復元成功を示す証拠にはならない。

## 入力と照合の順序

[CLIとPythonの試験](../../../tests/python/test_case_file_operations.py)では、R-05のパラメトリック、Gmsh、Nastranの3形式を使う。作業ディレクトリに同名の別ファイルを置いた。要求行を反転し、尺度1を分数2/2に変えても、両入口は空の保存先の検査まで進んだ。数量の欠落・重複、誤った次元、負の係数、分母ゼロ、数値の字面やCaseの識別値の不一致はSI変換要求の段階で拒否した。

[指紋の試験](../../../tests/io/checkpoint_directory_test.cpp)では、[独立に列挙した数量](r05-si-requirements-v1/reference.py)をJSON Pointerで整列した。尺度を1、絶対項と相対項をともに $10^{-25}$ として、Pythonの `struct.pack` と `hashlib.sha256` で比較値を作った。試験のために定めた値であり、既定の許容差には使わない。ほかの精度レコードを入れないときの `precision` 群について次の値と一致した。

| 入力 | 数量 | SHA-256 |
|---|---:|---|
| パラメトリック、Nastran | 各273 | `a7c8003adc06120f4c8ca8368c4ded4f4591032992d8413af8c7cd6df68cf372` |
| Gmsh | 275 | `f15934ed837bf33b968734f9ba04c3a8c2dab423872101b93ed7d5350ee26130` |

版、保存時の上限と消費量、初回反復の開始履歴を、接線を再構築する前に検査する。接線の準備後に七群すべての指紋、実行環境、再計算した右辺の高語と低語を照合する。照合後に右辺を新たな世代に移すまで、失敗時も結果を保存しない。シェルが2枚のCaseと、版・予算を読める保存先を与えると、両入口は `Unsupported` を返した。出力先は作られず、Caseと保存先の全ファイルも変わらなかった。この段階の出力制限を外す変異は、失敗箇所の違いで検出した。

## 時間と反復の境界

[時間と反復の試験](../../../tests/io/checkpoint_directory_test.cpp)では、10秒のうち6秒を使った状態で、現在のCaseに12秒、ホストに3秒の上限を与えた。今回の上限は3秒となり、2秒後に再保存すると累計8秒、ホスト上限なしで再開したときの残りは2秒になった。総反復20回のうち18回目の途中と完了後の両方で、次に開始できたのは19回目と20回目だった。消費済み時間を差し引かない、再保存時に過去の時間を捨てる、途中の反復を二度数える、期限ちょうどの復元を許す、という4件の変異を個別に検出した。

## 保存側を終了してから再開した載荷試験

Linux Releaseの `b9da7472` で [Pythonによる照合](../../../tests/coupling/check_flat_recovery.py)を実行した。GCC 14.2、CPython 3.12を使った。

```sh
b=out/build/linux-release
python3 -I tests/coupling/check_flat_recovery.py "$b/tests/uvlas_test_coupling_case_pg_flat_quadrature" "$b/uvlas" --physical "$b/src/python"
```

[一様引張の検証](flat-projected-rhs.md#2-回目の線探索)と同じ載荷条件で、試験用の幾何内積には面内各6点と厚さ方向3点の求積を使った。保存側の実行を終えると連続計算の比較値を入力から取り除き、保存先を移した。復元側には、元のCaseと行順・表記を変えたSI変換要求を渡した。両方の実行で実接線を組み立てた。

Pythonで全7チャンクの長さとSHA-256を確認した。保存した予算の4整数を独立に読み、時間上限7,200秒、消費時間が0より大きく時間上限未満、総反復上限1,000回、消費済み1回であることを確認した。連続計算と復元後の計算は、2回目の受理後に残り998回となった。歩幅、配置327成分、全ポテンシャルと変位3成分の上下限が一致した。変位と理論値の差は各成分ともCaseの代数計算への配分 $10^{-14}$ m 以内だった。保存側59項目と復元側60項目、Pythonの比較が通った。実行時間は1,434.872秒だった。

## 主求積を使う無荷重試験

[再開試験](../../../tests/coupling/case_pg_flat_quadrature_test.cpp)は無荷重、静止支持、参照配置から始める。外力とひずみはゼロなので、求める補正と変位は厳密にゼロである。総反復の上限を1回とし、初回の接線を組み立てる直前に1回分を消費する。接線の組立後に保存した右辺を使って、同じ実行ファイルで再開する。試験用の時間上限は7,200秒、メモリ上限は1 TiBに広げた。

`UVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED=ON` で構成する。

```sh
ctest --preset linux-release -j2 --output-on-failure -R '^coupling[.]case_pg_flat_quadrature[.]resume-equilibrium$'
```

先行試験では変更した翻訳単位を先行版の静的ライブラリとリンクし、補正と収束までの21項目が通った。復元した右辺の世代は2、消費反復数は1のままだった。補正は厳密にゼロで、変位3成分の上下限もすべてゼロだった。

続いて、C++試験用の実行ファイルからCLIとPythonに共通の `app::resume_case` を呼び出した。SI変換要求の行順を逆にし、尺度を3/3で指定した。返された状態、来歴、SI変換後のCaseの各JSONが保存ファイルとバイト単位で一致した。観測CSVには変位3成分だけが出力され、全成分の上位語、下位語、半径はゼロだった。出力まで含む33項目が通った。変更した翻訳単位を `b9da7472` の静的ライブラリとリンクした先行試験である。

## 結果を確定する直前の検査

`32020109` では、入力の3パスを最初に同じ作業ディレクトリから解決した。出力対象の観測IDとその順序を[観測CSVの規約](../../specs/foundation/observation-csv-contract.md)に合わせた。また、成功を示す文書と観測を書いて読み戻した後、名前を確定する直前に残り時間を再検査する。Linux Releaseで、上記の再開試験を含む18試験が通った。共通の再開処理から結果を保存した無荷重試験は943.73秒、18試験全体は996.40秒だった。

```sh
ctest --preset linux-release -j2 --output-on-failure -R '^(io[.](checkpoint_directory|resolved_case_document|checkpoint_publication)|cli[.].*|python[.](case_file_operations|ownership)|coupling[.]case_pg_flat_quadrature[.](resume-equilibrium|recovery|convergence|recovery-launch|displacement))$'
```

`3817b9bf` では、Windowsで名前変更を再試行するときも毎回、取消と期限を検査するようにした。変更した保存処理をLinux Releaseでコンパイルし、`32020109` の試験とリンクした。結果文書734項目と保存処理92項目が通った。[時刻を指定した試験](../../../tests/io/resolved_case_document_test.cpp)では、経過時間と上限がともに42 nsなら結果の確定を拒否し、一時ディレクトリも残らなかった。上限を43 nsに変えて同じ出力先に再試行すると成功した。Windows固有の名前変更は実行していない。

## 通常実行から保存を指定するための条件

[FD-11](../../specs/foundation/case-schema-fields.md#fd-11-資源出力保存) の `output.checkpoint.kind=on` で指定できるのは、保存間隔 `every_steps`、保存先 `directory`、保持数 `retain` である。初回のNewton補正を求める直前に保存する指定と、保存後に停止するか計算を続けるかは決まっていない。静的平板の単独再開で現在受け付けるのは `kind=off` のため、保存を有効にした元のCaseを再開時にどう扱うかも決める必要がある。

[IM06-0](../../roadmap.md) では、[CLIの通常実行](../../specs/foundation/io-execution-adoption-specification.md) `uvlas run case.json --si-requirements requirements.json` と、`si_requirements` を受け取るPythonの通常実行から同じ保存処理を呼び、各入口で作った保存先を同じ実行環境の `resume` に渡して照合する。

## 通常の入力ファイルを使った初回保存

`664089f0` では、保存と再開に同じ[Case・SI変換要求の読込み](../../../src/app/standalone_resume.cpp)を使う。公開用の指定方法は変えていない。C++の試験から確定名 `checkpoint-7` を渡し、無荷重の平板1枚でCaseの主求積を使った。SI変換要求は217行で、尺度を1、絶対項と相対項をともに $10^{-25}$ とした。これらは試験値である。

保存された各ファイルの長さとSHA-256をPythonで求め、マニフェストと照合し、次の値を確認した。

- 七群の指紋がそろい、7チャンクとマニフェストの合計は6,201 Bだった。Caseの一時保存上限は1,048,576 Bである。
- 縮約右辺の上位語と下位語をそれぞれ `struct.unpack("<216d", data)` で読むと、全成分がゼロだった。
- 実行予算を `struct.unpack("<4Q", data)` で読むと、時間上限7,200,000,000,000 ns、消費済み369,660,251,921 ns、総反復上限1回、消費済み1回だった。時間の値はこの実行の記録である。

保存前に取消を要求した場合、出力先を作らないことを確認した。その後の正例では同じ保存先に再試行した。同じC++試験用の実行ファイルで保存先を読み戻すと、復元した右辺の世代は2となり、補正が厳密にゼロで収束した。総反復数は1回のままだった。

次に、数量の順序を反転し、尺度を3/3で指定したSI変換要求を共通の再開処理に渡した。状態、来歴、SI変換後のCaseはそれぞれ戻り値と保存ファイルがバイト単位で一致した。観測CSVの変位3成分もゼロだった。`664089f0` のLinux Releaseで、初回保存から再開までの40項目を含む上記18試験が1,046.12秒で通った。

`444c178c` では、[チェックポイントの確定](../../../src/io/checkpoint_publication.cpp)にも、結果文書と同じ時計で期限を検査する処理を加えた。[保存試験](../../../tests/io/checkpoint_publication_test.cpp)で、時刻7 ns、上限7 nsなら確定を拒否した。上限を8 nsにしても、一時保存の上限がマニフェストと全チャンクの合計より1 B少なければ拒否した。合計と同じ上限で同じ保存先に再試行すると成功した。期限検査を省く、上限ちょうどの容量を拒否する、マニフェストの大きさを合計に含めないという3件の変更を個別に検出した。

`b260ab75` で、総反復上限が0回の場合と、保存容量が予算記録32 Bにも満たない31 Bの場合を、接線を準備する前に拒否した。両方の入力で要求ファイルのCaseのハッシュを変えると、先にSI変換要求の段階で拒否した。出力先も一時ファイルも作られなかった。

`fd75bfa3` のLinux Releaseで、上記の18試験から `resume-equilibrium` を除いた17試験が42.68秒で通った。

## CLIとPythonによる通常実行

[通常実行の試験](../../../tests/python/test_static_run.py)は、R-05のパラメトリックな入力から、荷重をゼロにした正方形の平板を作る。支持点は動かず、参照配置でひずみと外力はゼロなので、変位3成分の厳密値はすべてゼロである。R-05の参照結果は流用しない。総反復上限は1回、時間上限は7,200秒、メモリ上限は1 TiBとし、チェックポイントの一時保存容量は0 Bとした。SI変換の尺度と許容差は上記の初回保存試験と同じ値である。

通常実行では新たに組み立てた縮約右辺を、単独再開では照合後に復元した右辺を使う。初回の接線を組み立てた後は同じ平衡計算で収束を判定する。CLIとPythonに同じCaseとSI変換要求を渡し、別々の出力先に保存したファイルをバイト単位で比較する。来歴とSI変換後のCaseのSHA-256はPythonで再計算する。

```sh
ctest --preset linux-release --output-on-failure -R '^python[.]static_run_(inputs|equilibrium)$'
```

`UVLAS_BUILD_PYTHON=ON` が必要で、収束試験には `UVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED=ON` も必要である。

総反復上限を0回にすると、CLIの終了コードは5、Pythonの失敗は `ResourceExceeded` となった。どちらも最後の確定状態がないことを記録し、観測CSVを出力しなかった。既存の結果を上書きせず、元のCaseと要求ファイルも変わらなかった。SI変換要求に記載したCaseのSHA-256を変えた場合と、チェックポイント保存を有効にした場合は出力前に拒否した。

`2980bf4b` の先行試験では、上記のC++保存試験から無荷重のCaseとSI変換要求を取り出した。このCaseの一時保存上限は1,048,576 Bである。実CLIとPython拡張から、それぞれチェックポイント保存を無効にして実行した。状態、来歴、SI変換後のCase、観測CSVの4ファイルがバイト単位で一致した。変位3成分の上位語、下位語、誤差半径はすべてゼロだった。Linux ReleaseでCLIは418.04秒、Pythonは455.86秒かかった。

## 反復前の準備

[準備の試験](../../../tests/python/test_static_run.py)では、通常実行の無荷重平板で総反復上限を0回とした。正方形の辺は互いに直交し、右手系の単位基底を指定している。CLIとPythonの `prepare` はどちらも参照配置を検査できた。通常実行は最初のNewton反復に入れずに終了した。準備の前後でCaseと要求ファイルは変わらず、ほかのファイルも増えなかった。

回転行列の第2行を第1行と同じにすると、回転行列の行列式は0となる。CLIの `validate` で構文と参照の検査を通過した同じ入力が、`prepare` ではCLIの終了コード3、Pythonの `GeometryInvalid` で拒否された。メモリ上限を8 MiBに下げると、両入口でSI変換後の参照配置の準備に進み、CLIの終了コード5、Pythonの `ResourceExceeded` で終了した。

検査には、通常実行と同じ主求積によるGram行列、基底の階数と幾何の検査、拘束、層、参照配置の試行、尺度、観測の準備を使う。呼出しをまたいで準備結果を保存または再利用する機能は含まない。

```sh
ctest --preset linux-release --output-on-failure -R '^python[.]static_(run_inputs|prepare_reference)$'
```

`d96622ac` の変更した翻訳単位をLinux Releaseでコンパイルし、`cdb6faa8` のライブラリとリンクしてCLIとPython拡張を検査した。準備と通常実行の入力試験と、反復上限に達したときの出力試験は合わせて3件が通った。参照配置の準備失敗を無視する変異を入れると、メモリ不足でもCLIが0を返し、終了コードを調べる試験が失敗した。平衡計算と再開の準備に関するC++試験は5件、150項目が通った。

CLIとPythonを並行して呼び出した `StaticRun.test_prepare_reference` は389.521秒で通った。

## 再開前に必須の記録を検査する

[単独再開の規約](../../specs/foundation/standalone-resume-contract.md)に従い、平板の初回補正前の保存先では、時間と反復の予算に加え、右辺の上位語と下位語、ビルド情報、実行イメージ、主スレッドの浮動小数点設定、Gram 行列の組立に参加したワーカーの記録を必要とする。

保存形式、版、予算を検査した後、[再開の共通処理](../../../src/app/recover_flat_rhs.cpp)は、接線を組み立てる前にマニフェストで各記録の名前、型、形状を調べる。右辺の二つの配列は正の長さで成分数が等しく、ビルド情報には先頭 2 語の後に本文が必要である。実行イメージは 26 語、主スレッドの設定は 5 語、Gram 行列のワーカーの記録は 31 語である。右辺の成分数が実際の縮約系と一致するかどうかと、各記録の内容は、従来どおり七群の指紋を照合してから検査する。

[CLI と Python の試験](../../../tests/python/test_case_file_operations.py)は、準備に進めば未対応となるシェル 2 枚の Case を使う。Python で各記録の長さと SHA-256 を計算してマニフェストを作った。予算以外の内容は、準備前の検査に必要な型と形状だけを満たす試験用の値である。

7 種類の記録を一つずつ外す、型を符号付き整数に変える、同じ要素数の二次元配列に変えるという 21 通りと、予算以外の 6 種類の長さを一つずつ 1 語短くする対照を試した。27 通りとも CLI は終了コード 6、Python は `CheckpointCorrupt` を返した。保存先の全ファイルは変わらず、結果の出力先も作られなかった。型と形状を戻すと、シェルの枚数によって `Unsupported` となった。変更前の `89ffbd99` では、予算以外の 6 種類を一つずつ外すと、どの場合も準備まで進み、CLI の終了コードが 2 になった。

Linux Release、GCC 14.2、CPython 3.12.14 で、`28389e4c` の変更した翻訳単位と `89ffbd99` の静的ライブラリをリンクした。Python の `test_case_file_operations.py` は 13 件、C++ の `uvlas_test_io_checkpoint_directory` は 9 件 705 項目が通った。C++ では検査の取消後に同じ保存先の情報を取得できた。所有権を移した後に元のオブジェクトから取得しようとすると `StaleGeneration` となった。

## 通常実行と別プロセスでの再開を照合する

[別プロセス試験](../../../tests/python/test_static_run.py)では、通常実行の無荷重の平板を使い、チェックポイントの一時保存上限を 1 MiB とした。総反復上限は 1 回である。保存と再開には同じ [C++ 試験用の実行ファイル](../../../tests/coupling/case_pg_flat_quadrature_test.cpp)からそれぞれ `app::save_initial_flat_case` と `app::resume_case` を呼ぶ。CLI と Python の製品入口からは、同じ Case と SI 変換要求で通常実行する。

```sh
ctest --preset linux-release --output-on-failure -R '^python[.]static_checkpoint_processes$'
```

`89ffbd99` の Linux Release で、初回補正の前に保存したプロセスを終了し、Case と SI 変換要求とチェックポイントを別の場所へ移した。Python で 7 チャンクの長さと SHA-256 をマニフェストと照合した。右辺の上位語と下位語は各 216 成分すべてがゼロだった。時間上限 7,200,000,000,000 ns のうち 449,030,732,089 ns を使い、反復は 1 回目を開始済みだった。

保存先を移してから別のプロセスで再開した。CLI と Python の通常実行と再開の 3 経路で、状態、来歴、解決済み Case の各文書がバイト単位で一致した。変位 3 成分の CSV は確定番号だけが通常実行で 0、再開で 7 となり、ほかの欄はすべて一致した。試験は 928.12 秒で通った。

この保存先を複製し、`28389e4c` の差分を含む CLI と Python で、7 種類の記録を一つずつ外してマニフェストの宣言も削除した場合を調べた。検査の順序を確かめるため、Case の観測出力の間隔を未対応の 2 に変更し、SI 変換要求に記載した元の Case のバイト数と SHA-256 を更新した。7 通りとも出力設定の検査前に保存先の破損を検出した。7 種類の記録をすべて戻すと出力の間隔が拒否された。この対照では復元の成否を判定していない。
