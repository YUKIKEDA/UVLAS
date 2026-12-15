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
