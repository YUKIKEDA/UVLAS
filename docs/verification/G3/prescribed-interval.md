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

## 判定範囲

迎角1度の内部試験の結果は[過渡応答と保存に必要な容量](loaded-interval.md)に記録した。

初期後流と物理時刻の刻みが異なると入力不正で停止する。後流上限を5、または刻み数上限を3にした場合は、出力を始める前に資源超過で停止し、観測CSVを残さない。

この結果は平衡を保つ場合の時間進行を検証している。迎角を与えた応答の精度、自由移流、公開入口での保存・再開、複数区間と不連続イベント、全体のメモリ上限、Windowsでの再現性は未認定である。
