# V-MULTI の水平二翼で翼弦と翼幅の格子感度を調べる

水平二翼の理想核で M8/N32 から各軸を細分化した。翼弦だけを細分化すると位相が最大 1.51430°、翼幅だけを細分化すると振幅が最大 1.52987% 変わった。両軸を細分化した M16/N64 では振幅が最大 2.50130%、位相が最大 1.60349° 変わった。主翼・尾翼の鉛直力とピッチングモーメントを四つの駆動で比較した16観測の結果である。 [全16観測の集計](axis-deltas-with-joint.json)

## 直線後流と励振を固定して一軸ずつ変えた

[凍結した二翼調和問題の規約](../../../../../rd/aero/multi-surface/records/multiple-surface-harmonic-protocol.md) と同じ上反角 0°、理想核、閉端距離 128 m、流速 20 m/s、密度 1.2 kg/m³、角周波数約 7.17949 rad/s を用いた。モーメントの原点は世界座標 $(0.375,0,0)$ m。駆動は主翼と尾翼それぞれの上下動とピッチで、各格子で二翼の全非貫通行を同時に解いた。既存の [有限正コアの製品照合](../product.md) と同じ観測を使い、この追加計算は理想核の独立コードで行った。

翼弦は M4/N32、M8/N32、M16/N32、翼幅は M8/N16、M8/N32、M8/N64 の各3段階とした。M16/N64 を加えると、両軸が変わる影響から一軸ずつ変えた影響の和を引ける。振幅差の割合は比較先の細格子の振幅で割る。位相差は二つの複素値のなす角とし、1% と 0.6° を超える件数は保存した Binary64 値から有理数で判定した。ここで使う閾値は [A5-01 の総数値予算](../../../../requirements/practical-acceptance-plan.md#a5-01-判定単位) である。

| M8/N32 からの変更 | 最大振幅差 | 最大位相差 | 振幅が 1% 超 | 位相が 0.6° 超 |
| --- | ---: | ---: | ---: | ---: |
| 翼弦のみ M16/N32 | 0.99488% | 1.51430° | 0/16 | 13/16 |
| 翼幅のみ M8/N64 | 1.52987% | 0.19405° | 5/16 | 0/16 |
| 両軸 M16/N64 | 2.50130% | 1.60349° | 14/16 | 12/16 |

複素増分の大きさから求めた見かけの次数は翼弦で 0.752〜0.816、翼幅で 0.490〜0.822 だった。連続する増分の方向余弦は全観測で翼弦 0.9949、翼幅 0.9874 以上。最細の4格子で求めた混合差は M16/N64 の複素荷重の大きさに対して最大 0.05709% だった。粗い4格子での混合差は 0.16139%。粗い組の M4/N16 は凍結参照の値を使った。最細の混合差は $Q_{16,64}-Q_{16,32}-Q_{8,64}+Q_{8,32}$ で求めた。 [粗い4格子の混合差](coarse-mixed.json)

## 独立計算を凍結参照と元の非貫通行で確認した

[既存の独立生成器](../reference.py) の座標生成、理想核の閉輪郭積分、元頂点からの荷重集計を再利用した。[格子細分化の実行スクリプト](refine_grid.py) は、元の行順を保って受け側を最大64行ずつ組み立てる。固定端までの年齢積分を Gauss24・各基準区間2分割と、Gauss48・4分割の二通りで行い、全係数行と全循環、16観測を比較した。Gauss48 の元の行列へ Gauss24 で解いた循環を入れた残差も保存した。同じ格子での比較には既採用の相対許容差 $10^{-9}$ を使い、各規則で解いた全元行の相対 $L_2$ 残差は $10^{-11}$ 未満を要求した。

M8/N32 の16観測は凍結した理想核の値と最大相対 $2.301\times10^{-13}$ で一致した。M16/N64 では水平翼の法線成分に限って、隣接帯に現れる流れ方向の辺を後縁頂点ごとに評価し、閉端の横辺を年齢積分の外へ出した。[水平翼の積分スクリプト](horizontal_wake.py) と直接閉輪郭の比較は M8/N32 の全荷重で最大相対 $9.44\times 10^{-16}$、M16/N64 の事前選定した6受け行で最大相対 $1.00\times10^{-13}$。M16/N64 の元行残差は四駆動・両規則で最大 $1.644\times10^{-14}$、両規則の荷重差は最大相対 $5.77\times10^{-16}$ だった。規則間の差は求積感度の観測値である。 [中間格子](d0-m8-n32.json)・[水平積分の同格子照合](reduced-anchor.json)・[最細格子](d0-m16-n64.json)

## 連続極限の上限と上反角5°の確認が残る

この結果は水平翼の固定後流で、翼弦を細分化すると主に位相、翼幅を細分化すると主に振幅が動くことを示す。見かけの次数と混合差は今回の格子範囲で得た値であり、その先の残差や連続極限までの距離を囲うには、さらに細かい格子で同じ傾向を確認し、参照の不確かさを評価する必要がある。上反角5°の同じ軸別照合、後流長・コアの誤差と空間誤差の同時評価、自由後流の退役が観測へ与える誤差の評価が正式受入に残る。 [精度認定手順](../../../../requirements/acceptance-criteria.md)・[実務受入計画](../../../../requirements/practical-acceptance-plan.md)

## 別ディレクトリで再現する

基準版は `94b3fc65e9fb897e1935466711953c3279aa0ce0`。Python 3.12.3 と NumPy 2.3.5 を使い、BLAS は1スレッドとする。[ハッシュ索引](manifest.json) は既存参照、ここで使った生成・集計コード、保存結果の SHA-256 を保持する。作業ツリーのルートで実行する。

```bash
repo=$(pwd)
record=docs/verification/IM-03/vmulti-harmonic-v1/grid-axes-v1
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 "$record/refine_grid.py" --root "$repo" --output "$out/d0-m8-n32.json" 8 32
python3 "$record/refine_grid.py" --root "$repo" --output "$out/d0-m16-n32.json" 16 32
python3 "$record/refine_grid.py" --root "$repo" --output "$out/d0-m8-n64.json" 8 64
python3 "$record/refine_grid.py" --root "$repo" --output "$out/d0-m4-n32.json" 4 32
python3 "$record/refine_grid.py" --root "$repo" --output "$out/d0-m8-n16.json" 8 16
python3 "$record/horizontal_wake.py" --root "$repo" --output "$out/reduced-anchor.json" 8 32
python3 "$record/horizontal_wake.py" --root "$repo" --output "$out/d0-m16-n64.json" 16 64
python3 "$record/axis_deltas.py" "$out" > "$out/axis-deltas-with-joint.json"
python3 "$record/coarse_mixed.py" "$out" \
  tests/aero/fixtures/vmulti-harmonic-ideal-v1.json > "$out/coarse-mixed.json"
for file in d0-m4-n32.json d0-m8-n16.json d0-m8-n32.json d0-m8-n64.json \
  d0-m16-n32.json d0-m16-n64.json reduced-anchor.json \
  axis-deltas-with-joint.json coarse-mixed.json; do
  cmp "$out/$file" "$record/$file" || exit 1
done
```

`cmp` は同じ数値環境でバイト単位の再現を確かめる場合に使う。生成器は凍結原本と既存の独立生成器のハッシュを先に照合し、出力がすでにある場合は書き込まない。
