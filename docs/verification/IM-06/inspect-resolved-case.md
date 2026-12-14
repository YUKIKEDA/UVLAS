# 保存した解決済み Case を CLI と Python から取得する

[IO4-01・IO4-02・IO4-05](../../specs/foundation/io-execution-adoption-specification.md) の結果確認で、`uvlas inspect result-dir --resolved-case` と `_uvlas.inspect_result(directory, resolved_case=True)` から、[解決済み Case](resolved-case-document.md) の原本を取得できる。CLI は標準出力へ書き出し、Python は所有する `bytes` を返す。

[来歴の取得](inspect-provenance.md) と同じ処理で、状態と来歴を照合してから、来歴に記録した SHA-256 と解決済み Case の SHA-256 を照合する。検査後にファイルを開き直さず、取得済みのバイト列を返す。ここで確認するのは保存した文書間の整合性である。元の Case と SI 変換要求を使った[入力の再生成](saved-static-case.md) や計算の再開は行わない。

## 原本の一致と変更の検出

- 日本語と末尾の空白、CRLF を含む原本で、CLI と Python の出力が保存したバイト列と一致した。状態、来歴、解決済み Case を一つずつ書き換えると、CLI は標準出力を空に保って終了コード 6 を返し、Python は `InvalidInput` を返した。既に取得した `bytes` の内容は変わらなかった。
- 来歴に SHA-256 がない場合は、結果ディレクトリに同名のファイルが残っていてもその内容を返さなかった。状態と来歴は引き続き取得できた。
- 解決済み Case の SHA-256 を照合しない変異では、末尾に空白を足した文書が検査を通った。CLI の終了コードが 6 から 0 に変わり、試験が失敗した。
- `io.saved_static_case` が出力した R-05 の文書も別のディレクトリで検査した。比較参照は `none` で、Gmsh は 266 数量、136,445 バイト、Nastran は 264 数量、135,445 バイトだった。Python の `hashlib` で文書間の SHA-256 と元 Case の SHA-256 を確認し、両方の入口で原本とバイト単位で一致した。

Linux x86_64、GCC 14.2、CPython 3.12.14 の Release 構成で次の 13 件が通った。Windows は未実行。

```sh
ctest --preset linux-release -j2 -R '^(cli\..*|python\.case_file_operations|python\.ownership|io\.(saved_static_case|result_documents|resolved_case_document))$'
```

## 通常実行の結果と読込みの上限

`run` と `resume` では解決済み Case を最大 256 MiB まで書き出せるが、`inspect` の読込み上限は 64 MiB だった。書出しと読込みに同じ上限を適用した。状態と来歴の上限は各 1 MiB のままとし、文書やパスの取得に使う領域を含めた C++ 側の累積確保上限を 128 MiB から 320 MiB に変更した。Python が返す `bytes` の容量は別に必要となる。

[CLI と Python の試験](../../../tests/python/test_static_run.py)では、総反復上限が 0 回の平板を計算し、終了コード 5 が記録された結果を使う。照合に成功すると、`inspect` は 0 を返す。
状態、来歴、解決済み Case のそれぞれを指定して、保存ファイルとバイト単位で比較する。来歴か解決済み Case の末尾に空白を 1 バイト加えると、どの出力を指定しても CLI は終了コード 6、Python は `InvalidInput` を返す。

容量の試験では、実際の出力に JSON の末尾の空白を加えて 256 MiB にし、文書間の SHA-256 を Python の `hashlib` で計算し直す。変更前の CLI はこれを拒否した。終了コードは 5 だった。

空白で増やしたのはファイルの長さだけである。計算対象のモデルの規模は変えていない。

```sh
ctest --test-dir out/build/linux-release -j2 --output-on-failure -R '^(cli[.]inspect|python[.](case_file_operations|ownership|static_run_inputs|static_inspection_capacity)|io[.]saved_static_case)$'
```

`ab572004` では 256 MiB の原本を CLI と Python の両方から取得でき、長さと SHA-256 が一致した。さらに 1 バイト加えると、CLI は終了コード 5、Python は `ResourceExceeded` を返した。変更前に Python で取得したバイト列は変わらなかった。解決済み Case の SHA-256 の比較を省く変異と、上限を 1 バイト広げる変異を別々に検出した。Linux Release、GCC 14.2、CPython 3.12.14 で 6 試験が通った。Windows は未実行。
