# 保存時の Case と数量ごとの SI 変換要求を照合する

`prepare_saved_static_case` は静的構造の元 Case、ホストの変換要求、結果ディレクトリを明示的に受け取る。ファイルまたは辞書から取得した Case と外部参照の親が一致することを確かめ、[SI 変換契約](../../specs/foundation/si-precision-conversion-contract.md) に従って元の入力から変換をやり直す。保存した値はこの変換に使わない。

[結果の来歴の検査](inspect-provenance.md) と同じ処理で、開いた結果ディレクトリから `status.json`、`provenance.json`、`resolved-case.json` の対応を SHA-256 で検査する。次に、元 Case の識別子、バイト数、SHA-256 を来歴と照合する。最後に、[解決済み Case の文書](resolved-case-document.md) を再生成し、再生成した文書と読み取ったファイルの SHA-256 が一致する場合だけ、変換結果を返す。

ここで確かめるのは保存時の入力記録の一致である。原文の空白や十進表記だけが変わっても入力記録は異なる。別の Case から再開する場合の物理的な互換性は、[七群の指紋](../../specs/foundation/case-checkpoint-compatibility-contract.md) で別途照合する。単独の `resume` で元の入力をどこから取得するか、結果文書をどの確定番号に結び付けるかは未確定である。

## 実ファイルの検証

`io.saved_static_case` は [静的構造の Case](static-observation-case.json) と [変位・反力の参照値](parametric-observations.json) の複製を使う。試験用の SI 尺度は最初の数量に 3/2、他の数量に 1/2 を指定し、絶対係数を `1e-25`、相対係数を `3e-25` とした。これらは試験の入力である。

- ファイルと辞書の両方で元の入力と保存時の記録が一致した。ホスト側で二つ目の数量の絶対係数だけを変えると照合に失敗した。
- 保存した元の文書、次元、尺度の分子、絶対係数、相対係数、数量の通し番号、下位語の最下位ビットを一つずつ変更した。その都度、結果文書間の SHA-256 を計算し直した。通常の `inspect` でファイル間の整合が取れていても、再生成した記録との照合では全て拒否した。
- 元 Case の末尾に空白を加えた場合、来歴の元文書 ID だけを変えた場合、解決済み Case の SHA-256 がない場合、別の Case の外部参照を組み合わせた場合も拒否した。
- 取得後に外部参照の末尾に空白を追加した。既に取得した内容は引き続き照合できた。改めて同じ場所から取得すると、ファイルと辞書の両方で外部参照の SHA-256 の不一致を検出した。

Python の `json` と `hashlib` でも試験が作成したファイルを読み、元 Case の全文、321 件の変換要求、元の記録と 7 種類の変更後の SHA-256 を照合した。各変更は一つの欄に限られ、下位語を変更した場合は変更前後のビット列の排他的論理和が 1 になった。

再生成した文書の SHA-256 との比較を取り除く変異では、ホスト側の絶対係数の変更を見落とし、試験が失敗した。結果文書の再生成に必要なバイト数より上限が 1 バイト小さい場合は `ResourceExceeded`、処理開始前に取り消した場合は `Cancelled` を返した。

## 実行環境

Linux x86_64、GCC 14.2 Release で次の 7 件が通った。Windows は未実行。

```sh
ctest --preset linux-release -j2 -R '^(io.(saved_static_case|result_documents|resolved_case_document)|cli.inspect|python.(case_file_operations|ownership)|coupling.case_pg_flat_quadrature.recovery-launch)$'
```
