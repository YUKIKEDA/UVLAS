# G4　6 m/sで抽出範囲と初期ベクトルを変える

## 比較前に固定した条件

[J1 の離散平衡契約](../../specs/coupled/j1-discrete-equilibrium-and-chart-contract.md)に従い、
同じ風速で抽出数、探索空間、初期ベクトルのうち一つずつを変える。
[実行済みの2行の入力](refinement/README.md)を別のディレクトリに複製する。
迎角+1度、6 m/s、時間刻み0.25秒、保持時間0.5秒、自由後流、全履歴908成分。
Case と SI 条件の SHA-256 は順に
`3625b410b9e7a029ad2aa70b02fa3d5db815dfa047a54f9cec90837009503ba2`、
`b690a2e731ee243676be35b14534ff7df2f40aedad1525ce7d9187f31b5742f8`。

| 試行 | 要求数 nev | 探索空間 ncv | 無次元の初期ベクトル |
|---|---:|---:|---|
| 基準 | 1 | 16 | 全て1 |
| 抽出数 | 4 | 16 | 全て1 |
| 探索空間 | 1 | 24 | 全て1 |
| 初期方向 | 1 | 16 | 現在位置の先頭自由列の z 成分だけ1、他は0 |

実作用の絶対値順の抽出で、抽出許容差は $10^{-14}$、反復上限8、順作用上限1,000、
抽出器のメモリ見積もり上限1 MiB、試行ごとの時間上限10,800秒を維持する。
各試行は独立した Case として1スレッドで実行し、同時に使うのは最大2コアとする。
追加試行を一つの製品探索の予算内で実行できたとは扱わない。

[単点診断](../../../core/io/test_static_plate.cpp)で平衡を毎回求め、正則性を確認する。
[固有抽出契約](../../specs/foundation/eigen-extraction-contract.md)の EIG-08 に沿い、
共役を補った候補にも実部と虚部の元作用を適用する。各乗数と、物理残差の上界が最大の行、
中心・半幅・上界と許容値を組にして記録する。物理残差と正規化の許容値はともに $10^{-12}$。
非零で物理残差の検査を通った候補について、現在と前時刻の非貫通も製品と同じ方法で検査する。
抽出不足や一部の候補の棄却があれば、その試行を成功扱いしない。
根の差は数値で示し、番号、複素共役、近さだけで独立なモード数や同一性を決めない。
この診断では物理的な適格性、成長率の符号、速度域や全スペクトルの被覆は認定しない。

## 入力の再作成

[入力の作成手順](refinement/README.md)の `inputs.py` で作った2行のディレクトリを
`base` とする。`work` は空の作業ディレクトリ、`target` は Release 版の `static_plate`、
`scripts` はこの文書のディレクトリで、いずれも絶対パスで指定する。

[作成用スクリプト](extraction_range.py)は指定した一条件だけを変更する。
初期方向を変えるときは、初期値の実部・虚部の SI 条件を同じ尺度・許容差で908成分に展開する。
Case のバイト数と SHA-256 を SI 条件に書き直す。元のディレクトリに書き込む処理はない。

~~~sh
for name in count space reference; do
    python3 -I -B "$scripts/extraction_range.py" "$base" "$work/$name" "$name"
done
run_trial() (
    cd "$work/$1" || exit 1
    cp "$target" static_plate || exit 1
    /usr/bin/time -v taskset -c "$2" ./static_plate '[.wide-target]' -c 6 --abort -d yes >log 2>&1
)
run_trial count 1 &
count_pid=$!
run_trial space 4 &
space_pid=$!
wait "$space_pid"
layout=$(sed -n 's/^layout=\([0-9a-f]*\) .*/\1/p' "$work/space/log")
python3 -I -B "$scripts/extraction_range.py" "$base" "$work/seed" seed --layout "$layout"
run_trial seed 4 &
seed_pid=$!
wait "$count_pid"
run_trial reference 1
wait "$seed_pid"
~~~

試験用の列配置の照合には、初期値とは独立に、準備した平衡から
[履歴の列順](../../../core/coupled/history_vector.cpp)で求めた SHA-256 を使う。
各成分に対し、次の4個の符号なし64ビット整数を下位バイトから並べる。

| 区分番号 | 自由列・面・点・辺の番号 | 世代 | 成分番号 |
|---|---|---|---|
| 0、1、2、3（現在の位置・速度、前時刻の位置・速度） | 自由列 | 0 | x、y、z の順に0〜2 |
| 4、5（現在と前時刻の束縛循環） | 面 | 0 | 0 |
| 6（物質点） | 点 | 放出世代 | 現在の位置に0〜2、前時刻の位置に3〜5 |
| 7（放出済みの強度） | 後縁の辺 | 放出世代 | 0 |

試験専用の識別値を抽出器へ渡し、実行時に初期ベクトルの列配置と一致しなければ拒否する。
製品の CLI でこの列配置の指定を受け付けるようにしたわけではない。
`start_candidate` は絶対値順の抽出後の乗数で、ここでは乗数の尺度が1である。
`accepted` は各右固有対の物理残差などの検査結果、`normal_candidate` の `valid` は
非貫通の検査結果を示す。診断試験の終了値だけで各候補の採否を決めない。

## 基準として使う既存の記録

保存時の版 `2e729da4` のライブラリに `76917adc` の `refinement/export.cpp` をリンクし、
`./export "$base" checkpoint-1 --duration` で第1世代を取り出した。
乗数は $0.8268083221029088 \pm 0.5217466700162274i$、両方の物理残差の上界は
$3.386434617652665 \times 10^{-14}$ だった。この記録の SHA-256 は
`9633bd9d0bf22ca55ffd68a8d7ebc4d4291bcfd4ce3a3e2acfa58b1e2f1d49d5`。
今回の単点診断の実測とは区別する。
