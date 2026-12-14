# 検査済み Case からのチェックポイント読出し

[互換性の契約](../../specs/foundation/case-checkpoint-compatibility-contract.md) に従い、復元側が準備したレコードから七つの指紋を計算し、Case が指定した保存先から読み出した指紋と照合した。
対象は内部関数 `read_case_checkpoint_envelope` が、検証済みのチャンクを所有して返すまでとした。
SI 変換元の Case と実際の容器から、次の二項目を取り込んだ。値は単位のない区分名を表す ASCII で、末尾の NUL を含めない。

| 群 | 版 | キー | 値の取得元 |
| --- | --- | --- | --- |
| `model` | 1 | `analysis.kind` | 型検査済みの解析種別 `static`、`transient`、`flutter` |
| `version` | 1 | `container.schema` | 読出しと書込みに使う `uvlas.checkpoint/1` |

幾何、基底、材料、拘束、解法、精度方針、実状態のコーデックについては、実行が消費する各値の順序と表現を定めた版付きの表が必要になる。
これらのレコード生成、ソルバーの状態復元、CLI と Python での計算再開は IM-06 に残る。

## 独立した期待値

`tests/io/checkpoint_directory_test.cpp` のマニフェストには次の Python コードで得た値を固定した。
各群の版は 1 とした。上の二項目に加え、各群にキーが `test`、値が群の通し番号を表す 1 バイトの試験用レコードを置いた。照合するバイト列は七群合わせて 705 バイトで、全ての比較に完全一致を求めた。

```python
import hashlib
import struct


def word(n):
    return struct.pack("<Q", n)


def frame(payload):
    return word(len(payload)) + payload


for i, name in enumerate(b"model basis material constraint algorithm precision version".split()):
    data = frame(b"uvlas.checkpoint.fingerprint") + frame(name)
    records = {b"test": bytes([i])}
    if name == b"model":
        records[b"analysis.kind"] = b"static"
    if name == b"version":
        records[b"container.schema"] = b"uvlas.checkpoint/1"
    data += word(1) + word(len(records))
    data += b"".join(frame(key) + frame(records[key]) for key in sorted(records))
    print(name, hashlib.sha256(data).hexdigest())
```

## 検証結果

Linux の GCC 14、Release 構成で次の試験が全て通った。

```sh
ctest --preset linux-release -R '^(cli.validate|python.case_file_operations|python.ownership|io.checkpoint_(chunk|manifest|directory|publication))$'
```

- ファイル入力と参照ルートを指定したメモリ入力で、検査後に作業ディレクトリを移した。移動先にも同名の保存先を置いた。どちらの入力も元の保存先から第 12 世代のチャンクを二つ読み出した。
- 七群の値を一つずつ変えると、全ての群で `CheckpointIncompatible` を返した。比較を `model` だけに変えた実行ファイルでは、両入力とも `basis` の不一致を見逃し、試験が失敗した。
- 静解析の Case から再開指定を取り除き、最上位のキーを逆順に並べても七群の指紋は一致した。過渡解析とフラッター解析の Case で静解析の保存先を指定すると、どちらも `CheckpointIncompatible` を返した。解析種別を常に `static` として計算すると、過渡解析が静解析の保存物を受け入れ、試験が失敗した。
- 表の二項目と同じキーを追加すると `InvalidInput` を返した。
- 指紋の上限を 704 バイトまたは 8 件に下げた場合と、メモリ計画が Case の上限を 1 バイト超えた場合に `ResourceExceeded` を返した。別の入力に由来する SI データは `StaleGeneration`、事前の取消しは `Cancelled` で拒否した。
- 保存済みのチャンクを同じ長さの別の値に書き換えると、再読出しは `CheckpointCorrupt` で失敗した。最初の読出し結果からは引き続き節点 ID 42 を復号できた。
