# Python の辞書から作った Case の出力先を検証する

Linux でインストールした検証用 wheel を使う。外部参照を含む辞書を読み、平板の静的平衡を求め、移設した結果を Python と CLI から読む。対象は V-USE、IO4-02、FD-08、FD-11 のうち、Case が保持する入力と出力先である。

## 入力と期待値

[検査コード](check-wheel-owned-output.py)は外力をゼロとした一辺 1 m の正方形の平板を使う。参照配置で変形がなく、変位の世界座標 3 成分はすべて 0 m である。外部参照にはこの 3 成分を記録する。変位の上位語、下位語、半径をそれぞれゼロと照合する。

1. 辞書に出力先 `nested/report` と参照ファイル `observations.json` を指定する。`case_from_dict` に渡す `reference_root` は `source` とする。
2. 取得後に辞書を空にし、`source` を `moved` へ改名する。参照ファイルを無効な内容で上書きする。元の場所と作業ディレクトリの直下にも空の `nested` を用意する。
3. 作業ディレクトリに置いた SI 変換条件を相対パスで指定し、取得済みの Case を `run` に渡す。結果は `moved/nested/report` にでき、ほかの二つの `nested` は空のままである。保存した入力の内容と SHA-256 を確かめる。
4. 結果を `detached` へ移動する。`uvlas inspect` と `inspect_result` が返す状態は、実行直後の `status.json` とバイト単位で一致する。

外部参照がない辞書で基点を省く場合は、[既存の試験](../../../tests/python/test_static_run.py)で `prepare` の成功と `run` の拒否を確認する。出力先には作業ディレクトリを補わない。

## 再現手順

[静変位の検査手順](wheel-static-observations.md#再現手順)のうち、Linux Release のビルドから `pip check` までを実行する。必要なビルド対象は `uvlas_runtime_artifact_manifest` のみで、`UVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED` は使わない。同じシェルで次を実行する。

```sh
cli="$w/transport/cli/bin/uvlas"
site=$("$e/bin/python" -I -c 'import sysconfig; print(sysconfig.get_path("platlib"))')
"$e/bin/python" -I tests/python/test_static_run.py "$site" "$cli" -v \
  StaticRun.test_owned_prepare_inputs StaticRun.test_owned_run_roots \
  StaticRun.test_owned_prepare_without_root
"$e/bin/python" -I "$m/check-wheel-owned-output.py" "$cli" "$w/owned"
```

`check-wheel-owned-output.py` の起動時に CLI と拡張の SHA-256 を wheel の製造記録と照合する。辞書から取得した Case を `run` に渡せなかった旧版 `a23c8759` では、製造記録の照合は通るが、実行時に `TypeError` になった。

## 検証環境と負対照

Linux x86-64、GCC 14.2、CPython 3.12.14、NumPy 2.3.5 を使用した。ローカルで #611〜#626 を合わせた `6ed577ef7497d8f53bf110d6812c92932965bfab` から Release 用の CLI と拡張をビルドした。検証用 wheel の SHA-256 は `ab6d36229396cbf92908387b3dd3e8f101a71e799fa81248deb653dee0e3eb7e` である。別のコミットをビルドすると製造記録も変わる。

CLI だけを旧版 `a23c8759` のものに取り替えると、検査コードはビルド情報の違いを検出し、作業ディレクトリを作る前に停止した。

## 結果

上記の 3 試験が通った。基点を省いたときの準備と実行拒否は 480.934 秒で確認した。基点を明示した平衡計算では、改名したディレクトリだけに結果ができた。保存された元の Case は取得時の内容と一致し、3 成分の変位はすべて 0 m だった。移設後も両入口で状態が一致した。`observations.csv` の SHA-256 は `12c391e378b572a7f1842725d44da196924eac77fafd98a43f13647eea378098` だった。

追加の検査では、移設した結果を一時ディレクトリへ複製した。`provenance.json` と `resolved-case.json` の末尾に一方ずつ空白 1 バイトを加えると、CLI は終了コード 6 で標準出力が空になり、Python は `InvalidInput` を返した。どちらも元のバイト列に戻すと再び同じ状態を読み出せた。
