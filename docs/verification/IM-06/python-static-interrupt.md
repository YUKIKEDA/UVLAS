# Python で静解析を中断し、同じプロセスで再び実行する

IO4-02 の対象は通常の GIL を使う CPython 3.12 の単一インタープリターである。対象の OS は Linux とした。従来は GIL を解放して計算しても、Python のメインスレッド自体が計算から戻るまで、保留中の SIGINT を処理できなかった。

`prepare`、`run`、`resume` は C++ の計算を別スレッドで実行する。呼び出し側は GIL を解放して完了を待ち、20 ms ごとに待機を抜けて Python のシグナル処理を呼ぶ。これは待機の単位であり、中断完了までの時間に上限を設けるものではない。計算側の浮動小数点環境が呼び出し側と異なれば、計算を始めずに `Unsupported` を返す。

ハンドラーが例外を送出すると、計算側にキャンセルを通知する。既存の中断判定を通じて処理を終え、計算用スレッドの終了後に元の例外を伝える。Python のハンドラーを数値反復から直接呼ばない。結果の確定直前に行う最後の判定に間に合わない場合、例外を受け取った時点で結果が残っていることがある。

## Linux での確認

統合後の中断試験では、平板の準備が中断通知より先に資源不足で終わる場合があった。この試験用の複製に限り、静解析の試験と同じ 1 TiB の上限を指定する。R-05 の 64 MiB・10 秒の判定は別に行う。

```sh
ctest --preset linux-release --output-on-failure -R '^python\.(case_file_operations|static_beam_run)$'
```

`python.case_file_operations` は移設した試験用ファイルを使う。隔離した Python プロセスの中で、平板のファイル入力での準備、実行、再開と、取得済み Case での準備、実行を順に中断する。各呼び出しでプロセスの CPU 時間が 0.15 秒進んだら、自分のプロセスだけに SIGINT を送る。ファイル入力では既定の `KeyboardInterrupt` を、取得済み Case では利用者が定義した例外を受け取る。各回でハンドラーと取得済み Case の数量一覧が変わらず、出力先が存在しないことを確かめる。最後に、チェックポイントを含む全入力のファイル名、内容とディレクトリ構成を開始前と照合する。この短い試験の再開入力は、読み込み後の再計算中に中断するために作ったものである。

Linux Release の比較元 `b2e534a8` では、ファイルからの `run` で例外を受け取った後に `results` が残り、試験が失敗した。`e2d8bd61` では 5 通りがすべて通った。所有権、ファイル操作、連結梁の準備と実行、静解析の入力、外部メッシュ取り込み時の整合性、結果の検査容量に関する CTest 7 件も通った。

さらに、移設した試験スクリプトの複製で、5 回の中断を終えた直後に同じプロセスで `StaticRun.test_static_chain_run` を実行した。4 本の連結梁の結果を解析値と照合し、ファイルから取得した Case での実行結果は CLI と全ファイルが一致した。辞書から取得した Case でも観測 CSV が一致した。この追加確認は上記の CTest 2 件を別々に実行するだけでは再現しない。

この確認を再現するには、ビルドに使った CPython 3.12 の環境で次のコマンドを実行する。`--chain-after-interrupt` は試験スクリプトだけが受け付ける。移設試験の複製には連結梁の試験スクリプトを含めないため、リポジトリのルートで実行する。

```sh
b=out/build/linux-release
python -I -B tests/python/test_case_file_operations.py \
  "$b/src/python" "$b/uvlas" docs/specs/foundation/case-schema-examples.json \
  --chain-after-interrupt \
  CaseFileOperations.test_original_case_and_exact_requirements_are_bound_before_recovery
```

`python.static_split_recovery` には、試験用の入口で保存した一様引張のチェックポイントを移設し、同じ 5 通りの中断後に別プロセスで再開する検査を加えた。初回保存の公開方法は対象に含めない。
