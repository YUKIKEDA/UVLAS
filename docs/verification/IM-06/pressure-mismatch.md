# I38　Case の圧力指定と初期連立の右辺が一致しない条件

これは修正前の `d26574b06` の記録である。修正後の照合と再現手順は [I40](pressure-check.md) に記す。

**Case の圧力を上面から下面へ変えても、倍率を 2 倍にしても、手入力の積分点列が同じなら J1 の構造側の初期右辺は 327 行全て同じだった。** 圧力の方向微分も同様だった。逆に Case を固定して点列だけを変えると、力と方向微分は点列に従って変わった。9 通りのうち、指定と点列が異なる 6 通り全てで Case から求めた値と一致しなかった。

## どこで指定と異なる値が使われるか

[I30 の調査](load-paths.md)を基に内部 C++ の [初期連立](../../../src/coupling/case_pg_bare_j1.cpp)を調べた。`qualify_case_scope` は圧力宣言があるときに点列がない場合を `Unsupported` とする。実際に 3 入力でこの拒否を確認した。一方、下記の点列があれば、領域と倍率が異なっても組立は成功した。[構造力の計算](../../../src/coupling/case_pg_j1_structure.cpp)は、渡された点列の圧力と重みをそのまま使う。Case の宣言から面と圧力値を選び、点列との対応を保証する処理が欠けている。

[試験](../../../tests/coupling/case_pg_support_motion_test.cpp)の `Bare startup known forcing includes prescribed acceleration` に、解析側の圧力荷重 75 を追加した。対象はシェル 1、形状 1、面境界 0 である。空間場は一定の 2 Pa。基準は上面・倍率 1 とし、領域の表裏だけを変えた入力と、定数倍率だけを 2 にした入力を作った。各 Case で別に、上面 2 Pa、下面 2 Pa、上面 4 Pa の点列を与えた。各面の三角形は 8 枚で、重心を 1 点ずつ使い、三角形座標での重みを 1/2 とした。

時刻は区間の始めの 0 秒、右側である。初期連立を組み立てて得た `rows().force` から、同じ状態で圧力を含めずに評価した構造力と循環力を差し引いた。各行について、この差と[圧力の評価関数](../../../src/coupling/case_pg_prescribed_pressure.cpp)の出力との区間の重なりを確認した。方向微分は同じ状態・点列でこの関数に方向を明示して取得した。初期連立は配置が既知なので、この微分を要求しない。初期加速度の求解、後続ステップの接線、公開 CLI での挙動は今回の対象外である。

## 独立計算と測定値

平板は 2 m 四方。無次元の変数 $s$ で位置を $(x,y,z+sx)$ に変える。上面の外向き面積ベクトルは $4(-s,0,1)$ m²、下面はその逆である。[正圧は圧縮側](../../specs/structure/structural-adopted-specification.md)なので、上面に $p$ Pa を与えた場合、$s=0$ で合力は $(0,0,-4p)$ N、方向微分は $(4p,0,0)$ N となる。下面では両方の符号が反転する。

表は各組の「合力の鉛直成分、方向微分の x 成分」を N で示す。各列の測定値は、剛体並進の係数と元の 327 行との内積から求めた。太字の 3 組では指定と点列が一致する。

| Case の指定 | 指定による独立解 | 点列が上面 2 Pa | 点列が下面 2 Pa | 点列が上面 4 Pa |
|---|---|---|---|---|
| 上面、倍率 1 | −8、8 | **−8、8** | 8、−8 | −16、16 |
| 下面、倍率 1 | 8、−8 | −8、8 | **8、−8** | −16、16 |
| 上面、倍率 2 | −16、16 | −8、8 | 8、−8 | **−16、16** |

[集計](inspect_i38.py)では行の中心値と半径を有理数のまま扱った。初期配置の 2 語表現と理想平板の差を含め、点列に従う独立解との差の絶対値に区間半径を加えた値が、各 3 成分で $10^{-9}$ N 未満であることを検査した。この値は診断用である。点列を固定したときの一致は、[結果](i38-results.json)にある初期右辺と方向微分それぞれの中心・半径の列の SHA-256 で確認した。

## 再現手順

Linux x86-64、GCC 14.2 Release、Python 3.12.3 で確認した。既存のライブラリに試験の複製だけを再コンパイルしてリンクした。[診断差分](i38.patch)は対象の試験を組立直後に終了させるため、次の手順は `d26574b06` の複製で実行する。各実行が成功するのは測定が終了したという意味であり、6 通りの不一致は残っている。

```sh
set -eu
dir="$PWD/docs/verification/IM-06"
work=$(mktemp -d)
git apply "$dir/i38.patch"
B=out/build/linux-release
cmake --build "$B" --target uvlas_test_coupling_case_pg_support_motion
for mode in upper lower twice
do
  PRESSURE_CASE="$mode" "$B/tests/uvlas_test_coupling_case_pg_support_motion" \
    '[mixed-startup]' --rng-seed 19 -c 'Bare startup known forcing includes prescribed acceleration' > "$work/$mode.log"
done
(cd "$work" && python3 -B "$dir/inspect_i38.py" "$work")
cmp "$dir/i38-results.json" "$work/i38-results.json"
```
