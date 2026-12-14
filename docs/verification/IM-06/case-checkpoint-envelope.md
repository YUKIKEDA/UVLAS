# 検査済み Case からのチェックポイント読出し

[互換性の契約](../../specs/foundation/case-checkpoint-compatibility-contract.md) に従い、復元側が準備したレコードから七つの指紋を計算し、Case が指定した保存先から読み出した指紋と照合した。
対象は内部関数 `read_case_checkpoint_envelope` が、検証済みのチャンクを所有して返すまでとした。
試験では各群に1件のレコードを用いた。物理モデルごとのレコード生成、ソルバーの状態復元、CLI と Python での計算再開は IM-06 に残る。

## 独立した期待値

`tests/io/checkpoint_directory_test.cpp` のマニフェストには次の Python コードで得た値を固定した。
各群の版は 1、キーは `test`、値は群の通し番号を表す1バイトとした。照合するバイト列は七群合わせて 620 バイトで、全ての比較に完全一致を求めた。

```python
import hashlib
import struct


def word(n):
    return struct.pack("<Q", n)


def frame(payload):
    return word(len(payload)) + payload


for i, name in enumerate(b"model basis material constraint algorithm precision version".split()):
    data = frame(b"uvlas.checkpoint.fingerprint") + frame(name)
    data += word(1) + word(1) + frame(b"test") + frame(bytes([i]))
    print(name, hashlib.sha256(data).hexdigest())
```

## 検証結果

Linux の GCC 14、Release 構成で次の試験が全て通った。

```sh
ctest --preset linux-release -R '^(cli.validate|python.case_file_operations|python.ownership|io.checkpoint_(chunk|manifest|directory|publication))$'
```

- ファイル入力と参照ルートを指定したメモリ入力で、検査後に作業ディレクトリを移した。移動先にも同名の保存先を置いた。どちらの入力も元の保存先から第 12 世代のチャンクを二つ読み出した。
- 七群の値を一つずつ変えると、全ての群で `CheckpointIncompatible` を返した。比較を `model` だけに変えた実行ファイルでは、両入力とも `basis` の不一致を見逃し、試験が失敗した。
- 指紋の上限を 619 バイトに下げた場合と、メモリ計画が Case の上限を 1 バイト超えた場合に `ResourceExceeded` を返した。別の入力に由来する SI データは `StaleGeneration`、事前の取消しは `Cancelled` で拒否した。
- 保存済みのチャンクを同じ長さの別の値に書き換えると、再読出しは `CheckpointCorrupt` で失敗した。最初の読出し結果からは引き続き節点 ID 42 を復号できた。
