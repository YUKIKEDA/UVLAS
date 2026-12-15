# 元の Case と SI 変換の要求を引き継いで平板の補正を求める

[再開の互換性契約](../../specs/foundation/case-checkpoint-compatibility-contract.md) と [SI 変換の契約](../../specs/foundation/si-precision-conversion-contract.md) に従い、固定した静的構造の Case を使って、[縮約右辺の復元](flat-projected-rhs.md)から Newton 補正を 1 回求めるところまで確認した。

## 受け渡す情報

- CLI と Python に共通の入力検査で取得した Case と参照先のルートを保持する。再開先は元の Case から取得し、Case ファイルを開き直さない。
- 呼出し側は SI 変換の前に、数量ごとのキーと次元、正の SI 尺度、無次元の絶対係数と相対係数を指定する。試験側は尺度を 1、両係数をそれぞれ `1e-25` とした。製品にはこの値を設定していない。
- 取得後のメモリ上限は Case と呼出し側の小さい方とする。同じ資源計画で変換、チャートの準備、縮約、復元を行う。経過時間は SI 変換の前から測る。変換中は呼出し側の時間上限を適用し、変換後は Case の上限も適用する。各処理の境界で時間を確認し、期限を過ぎた結果は返さない。
- 復元した右辺の数値世代と、求解に渡す右辺の識別用の世代を区別する。試験では再計算した右辺の数値世代を 71、復元先を 72、右辺の識別用の世代を 73、補正結果の数値世代を 74 とした。

## 検証

- `coupling.case_pg_flat_quadrature.recovery-launch` で、1.0000009 ms は 1,000,000 ns、0.0000005 ms は 0 ns に切り下げた。呼出し側が 100 ns に制限した場合はそちらを使った。Case の上限が 67,108,864 B の場合、呼出し側の指定が 67,108,865 B なら 67,108,864 B、32,000,000 B なら 32,000,000 B になった。
- 再開宣言、辞書の参照ルート、SI 変換の要求のいずれかが欠けた場合、資源上限を超えた場合、取り消された場合は復元に進まなかった。
- `coupling.case_pg_flat_quadrature.recovery` ではCase を取得した後、試験用の Case ファイルの内容を空のオブジェクトに置き換えた。ファイルと辞書の両方で、取得済みの Case から復元できた。復元した右辺を使って Newton 補正を求めた。再計算した右辺から求めた補正と、上位語・下位語が全成分でビット単位で一致した。求解記録の数値世代が 72、右辺の識別用の世代が 73 であることも確認した。

## 公開前に決めること

独立の `uvlas resume checkpoint-dir` で、元の Case、参照先のルート、保存時の SI 変換の要求をどこから取得し、原本との対応をどう保証するかは未確定である。実行に使う各数量への誤差予算の配分も必要になる。異環境の認定や J1 の状態と履歴の復元、静的平衡の受理、CLI と Python からの計算再開は、この検証では扱っていない。

## 実行結果

Linux x86_64、GCC 14.2 Release で次の 6 件が通った。Windows は未実行。

```sh
ctest --preset linux-release -j2 -R '^coupling.case_pg_flat_quadrature.(recovery|recovery-launch|convergence)$'
ctest --preset linux-release -j2 -R '^(cli.validate|python.case_file_operations|python.ownership)$'
```

呼出し側のメモリ上限を無視する変異では、上限 0 B を指定しても準備が成功し、試験が失敗した。最初の実行では試験用 Case の線形解法が `dense_lu` だったため、平板の補正に対応しない解法として拒否された。再試験では既存の収束試験と同じ `sparse_llt` を明示した。
