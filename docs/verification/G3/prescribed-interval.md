# G3　指定後流を引き継ぐ過渡Case

[WBS 3.4h](../../plans/active-package-progress.md) ｜ [初期状態と端点荷重](../../specs/coupled/j1-initialization-output-derivative-addendum.md)

## 両入口での結果

迎角0度の片持ち翼で、静的平衡から初期状態を構築し、指定移流で1秒まで進めた。
初期後流は0.25秒の区間を2つ持つ。物理時刻の刻みも0.25秒とし、初期の物質点には実在しない前時刻の位置を補わず、初回に台形則を使う。2回目からBDF2に移る。
後流の行数上限6と時間刻み数上限4は別々に検査した。

| 時刻（s） | 確定番号 | 保持する後流の区間数 | 後流の物質点数 |
|---:|---:|---:|---:|
| 0 | 0 | 2 | 6 |
| 0.25 | 1 | 3 | 9 |
| 0.50 | 2 | 4 | 12 |
| 0.75 | 3 | 5 | 15 |
| 1 | 4 | 6 | 18 |

[内部試験](../../../core/io/test_static_plate.cpp)で全時刻の物質点数と終端の位置・速度を確認した。[CLIとPythonの試験](../../../core/app/test_run.py)では各時刻に7観測量24成分を出力し、時刻、確定番号、区間番号と合計120成分のCSVを照合した。Linux、GCC 14 Releaseの初回照合で両入口のバイト列が一致した。変位、空力、支持反力は各成分の誤差幅内でゼロとなった。

| ファイル | SHA-256 |
|---|---|
| solve-start-zero.json | `68be103d8cec1ce2984bd5ab56aadf28d954e640e7c42515619062873c9424b1` |
| solve-start-zero.si | `30e47f857e0b8369ff0511802c9be290d25ae16e2b093de5849fe1a25b87abe8` |
| observations.csv | `83f5fe8d2dc5698481186c3a6a91d3a8b0d1ff6cc4f9184130d18929ceebc70c` |

## 再実行

[静的連成と同じビルド](../G1/public-input.md)で次を実行する。観測ファイルはCaseの隣に出力するため、新しいディレクトリを使う。

```sh
cmake --build "$build" --target uvlas_cli uvlas_python static_plate
work=$(mktemp -d)
cp "$build/plate-inputs/solve-start-zero.json" "$build/plate-inputs/solve-start-zero.si" "$work/"
"$build/uvlas" run "$work/solve-start-zero.json" --si-requirements "$work/solve-start-zero.si" \
    --wake-age-step-seconds 0.25 --wake-age-intervals 2 >"$work/stdout.csv"
cmp "$work/stdout.csv" "$work/results/observations.csv"
ctest --test-dir "$build" -R '^(static_plate|run_parity)$' --output-on-failure
```

## 第2刻みからの再開

[別プロセス試験](../../../core/io/prescribed_process.py)では、0.50秒で保存した118チャンクとマニフェストを読み取り、第4刻みまで進める。比較対象は連続実行で得た構造と全後流の二つのバイナリで、両方とも全バイトが一致した。

[公開入口の試験](../../../core/app/test_run.py)では、同じ迎角0度のCaseで `output.checkpoint` を次のように指定し、Case原文に合わせてSI条件ファイルの長さとハッシュを更新する。

```json
{"kind":"on","every_steps":2,"directory":"history","retain":2}
```

CLIでは元のCaseを `--case` で指定する。初回実行で生成した `history/checkpoint-2` を使い、第2刻みで中断した状態から続ける例を示す。

```sh
uvlas resume history/checkpoint-2 --case case.json --si-requirements case.si \
    --wake-age-step-seconds 0.25 --wake-age-intervals 2
```

Pythonでも元のCaseファイルと同じSI条件を指定する。

```python
import uvlas

answer = uvlas.resume(
    "history/checkpoint-2", case="case.json", si_requirements="case.si",
    wake_age_step_seconds="0.25", wake_age_intervals=2,
)
assert answer.ok, answer.failure.operation
```

CLIとPythonでは、Caseファイルを別々の作業ディレクトリに置く。どちらも最初の実行が第2刻みで止まった状態を用意し、第4刻みの保存先と結果の出力先がまだ存在しないことを確認する。元のCaseは初期条件を含む。保存前の経過時間と反復数を引き継ぎ、再構築時間も計上する。後続の0.75秒と1秒の48成分だけをCSVに書き、Linuxでは両入口とも連続実行の同じ時刻の行とバイト単位で一致した。第4刻みで次の保存先を確定する。既存の結果や確定済みの番号は上書きしない。

保存先のディレクトリ名はCaseファイルのあるディレクトリを基準に指定する。英小文字、数字、ハイフン、下線からなる64文字以内の単一名に限る。初回は新しいディレクトリを作る。再開時には既存の保存先も使える。全保存回数が `retain` を超える入力は、古い保存先の削除が必要になるため受け付けない。終端で残りの刻みがない場合も再開の対象外とする。

## 判定範囲

初期後流と物理時刻の刻みが異なると入力不正で停止する。後流上限を5、または刻み数上限を3にした場合は、出力を始める前に資源超過で停止し、観測CSVを残さない。

この結果は平衡を保つ場合の時間進行を検証している。迎角を与えた応答の精度、自由移流、保存世代の削除、複数区間と不連続イベント、全体のメモリ上限、Windowsでの再現性は未認定である。
