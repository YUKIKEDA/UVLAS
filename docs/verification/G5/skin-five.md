# G5　第2候補の単一Caseから外板115区画の独立列を確認した

[主翼16×5、尾翼7×5](../../requirements/practical-acceptance-mesh.md)の外板、前桁16要素、溶接15か所と縦材の材料を一つのCaseにまとめた。**C++のPG辞書で独立な列は1方向で主翼25,520本、尾翼11,165本だった。** 3成分で110,055本となる。これらは外板を接続する前の列であり、[接着面補正を試作した全機](aircraft-five-retain-rd/README.md)の98,937自由度とは数える段階が異なる。

## 入力と検査

[外板の生成器](../../../core/io/static_plate_fixtures.py)に翼弦5分割を加えた。第1候補の4分割も生成し、外板だけのCaseとSI条件、[桁と材料を加えたCase](spar_case.py)とSI条件の4ファイルが変更前とバイト単位で一致した。第2候補ではSI条件が52,449件あるため、[試験](../../../core/io/test_static_plate.cpp)の数量の上限をこの候補だけ60,000件にした。第1候補は50,000件のままである。

| ファイル | バイト数 | SHA-256 |
|---|---:|---|
| five/box.json | 662,352 | b0554e476927e3f5c1faefe5039a0e3860bbb907c55de01a5f421d1082860136 |
| five/box.si | 6,730,478 | abab71d98c8626bf16cbd20055dd117538d7d93537447623340d70ad6fcc34a5 |

[入力の独立検査](check_five_case.py)では各区画の翼幅と翼弦の両端と中点を組み合わせた9点を使った。基準位置からの相対座標は、設計寸法のまま有理数で計算すると全点で一致した。Caseの有限小数の原点と参照長を用いたときの座標の最大絶対差は主翼8.31e−17 m以下、尾翼1.57e−16 m以下であった。せん断係数の分子を変え、SI条件の照合用ハッシュも更新した入力では、座標の不一致を検出した。全920層の向きと厚さ方向の区間、翼根10辺の指定も確認した。

[構造の読み取り](../../../core/io/pg_patch.cpp)では、各外板の位置をIDで指定した。前桁の断面と接続、後桁とリブの密度と弾性定数を照合した。リブと両桁が接する12面、翼根で固定する端面は第1候補と同じ位置、運動、反力の検査を使った。縦材の曲線境界と切断位置は今回もCase外の配置情報から与えた。製品の全体の拘束、弾性体の釣合いと分割候補の決定は今回の試験には含めない。

## 局所準備と容量の入力

C++で読み取った各区画の形状からPG辞書と独立な体積の列を生成した。[主翼](aircraft-five-rd/volume0.csv)と[尾翼](aircraft-second-rd/local1-0.csv)で別に整数消去した記録と全115区画で本数が一致した。前縁は295本、他は325本である。[各区画の記録](skin-five-linux.csv)には順にシェルID、係数表の行数、独立な列数、独立列の項数、独立化で数えた処理回数を載せた。

| 外板 | 行数 | 列数 | 項数 | 処理回数 |
|---|---:|---:|---:|---:|
| 主翼 | 165,376 | 25,520 | 4,682,493 | 684,032,974,725 |
| 尾翼 | 72,352 | 11,165 | 2,048,423 | 195,975,938,523 |

項は列番号と有理数を持ち、有理数の追加領域は値によって異なる。この試験では区画ごとに辞書と独立列を破棄した。全てを同時に保持するときの量や[行列と因子の格納案](aircraft-five-storage-rd/README.md)を含む最大メモリは測っていない。

## Linuxでの再現

Ryzen 7 8845HS、GCC 14.2.0、Release、Python 3.12.3で実行した。同じソースからビルド済みの演算ライブラリに試験を再コンパイルしてリンクした。第1候補を含む読取りと接続の回帰5件15,852項目、独立列の検査5件430項目が通った。後者は翼弦方向の列ごとに5プロセスで並列に実行した。各プロセスが同じCaseとSI条件を読み、23区画ずつ処理した。最も長い列は418.69秒、最大常駐量は1プロセスあたり129,356 KiB以下だった。他のジョブと同時にCPUを固定せずに1回測った。入力生成やビルドは含まない。

[構成手順](web-contact.md#実行記録)のビルド先を使う。大きな入力は明示的に生成してから試験を選ぶ。

~~~sh
set -e
cmake --build "$build" --target static_plate -j3
python3 -B core/io/static_plate_fixtures.py "$build/plate-inputs" --five
python3 -B docs/verification/G5/spar_case.py "$build/plate-inputs/five"
"$build/static_plate" "A5 box*,A5 second Case*,A5 mass*,A5 welded*,A single Case*" -d yes
jobs=()
for j in 0 1 2 3 4;do
  /usr/bin/time -o "$build/column$j.time" -f '%e %U %S %M' timeout 1800 "$build/static_plate" "A5 second column $j" > "$build/column$j.log" 2>&1 &
  jobs+=($!)
done
for pid in "${jobs[@]}";do wait "$pid";done
python3 -B docs/verification/G5/check_five_case.py "$build/plate-inputs/five" "$build"
cmp "$build/five.csv" docs/verification/G5/skin-five-linux.csv
~~~
