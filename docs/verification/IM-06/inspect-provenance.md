# 保存した結果の来歴を CLI と Python から取得する

[IO4-01・IO4-02・IO4-05](../../specs/foundation/io-execution-adoption-specification.md) の結果確認で、[状態と来歴の照合](result-document-inspection.md) に使った来歴の原本を返せるようにした。
`uvlas inspect result-dir --provenance` と `_uvlas.inspect_result(directory, provenance=True)` は同じ C++ 処理を使う。
どちらも照合後にファイルを開き直さず、取得済みのバイト列から返す。来歴を指定しなければ従来どおり状態を返す。

## 保存時の情報と原本の確認

- Python 試験では、実行中のビルドと異なるコミットを来歴に記録し、末尾に空白と CRLF を付けた。CLI の標準出力と Python が返した `bytes` は、保存した来歴と完全に一致した。Python の `hashlib.sha256` で計算したダイジェストも状態の記録と一致した。
- 状態、来歴、解決済み Case の各ファイルを一つずつ空の JSON オブジェクトで置き換えた。CLI は終了コード 6 で標準出力を空に保ち、Python は `InvalidInput` を返した。先に取得した来歴のバイト列は変わらなかった。
- CLI では解析が未収束で終わった場合の来歴も確認した。照合前に来歴を返す変異を加えると、末尾に空白を足した来歴を受け入れて終了コードが 6 から 0 になり、試験が失敗した。

Linux x86_64、GCC 14.2、CPython 3.12.14 の Release 構成で次の 12 件が通った。

```sh
ctest --preset linux-release -j3 -R '^(cli\..*|python.case_file_operations|python.ownership|io.result_documents|io.resolved_case_document)$'
```

この照合で確認するのは、保存済みの各ファイルが記録した内容の整合性である。計算を再開できるかどうかの環境判定は IM06-0 に残る。
