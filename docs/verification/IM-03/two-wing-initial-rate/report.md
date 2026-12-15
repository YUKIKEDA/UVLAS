# A42　指定移流の初期循環微分と2翼の荷重

[初回放出の試験](../two-wing-first-row/report.md)と同じ等速並進で、時刻0の右側の循環微分を32面について独立に求めた。この値を製品の `solve_discrete_circulation_loads` に渡し、68辺と64三角形の作用点と力、合力と原点まわりのモーメントを照合した。

**製品は循環の求解と荷重の評価を行った。初期の循環微分は試験側で計算した。** 製品は親の識別子が異なる入力を拒否した。ただし、親の識別子が正しければ、後流が生まれるときの寄与を省いた微分も受理した。その場合、合力の鉛直成分は約25.54 N変わった。

## 指定移流で生まれる後流の寄与

主翼は $+z$ 方向へ $1/16$ m/sで並進し、尾翼は静止する。一様流と指定移流はともに $+x$ 方向へ20 m/s、空気密度は1.2 kg/m³、渦核半径は $10^{-5}$ mとした。各翼の後縁8帯で、現在の後縁と、時刻0の後縁を指定移流で動かした下流端を結ぶ。自由後流の誘導速度は移流速度に加えない。

[独立計算](check.py)では、時刻 $t$ の束縛面32面と後流16面の単位強度の渦輪が各照合位置に誘起する法線速度を、それぞれ行列 $A(t), W(t)$ で表す。後縁16面の循環を取り出す写像を $T$ とする。この配置では16帯とも転写の符号は正である。時刻0で後流の長さはゼロなので $W(0)=0$。前端と下流端の強度はともに $T\Gamma_0$ から始まる。両端の強度の差も後流の長さも $O(t)$ なので、強度の差による項は初期の1階微分に残らない。法線と面速度は一定である。

$$
A(0)\Gamma_0=b,\qquad
A(0)\dot\Gamma_0=-A'(0)\Gamma_0-W'(0)T\Gamma_0 .
$$

右辺の第1項は照合位置と束縛面の運動、第2項は後流の誕生による寄与である。各項で絶対値が最大の成分はそれぞれ約 $7.86\times10^{-6}$ m/s² と13.19 m/s²だった。この2項から[初期循環微分](rates.json)を求めた。

微分には複素ステップ法を使い、時刻に $10^{-20}i$ sを代入した。線分の両端から照合位置へのベクトルを $u,v$、線分を $d=u-v$ とする。長さゼロの線分でも計算できるよう、$a=\sqrt{u\cdot u+\epsilon^2}$、$c=\sqrt{v\cdot v+\epsilon^2}$ として正則化した誘導速度を次式で評価した。$\epsilon$ は渦核半径で、内積では複素共役を取らない。

$$
\frac{(d\times u)(1/a+1/c)}{4\pi(ac+u\cdot v+\epsilon^2)} .
$$

別に、[既存の線分積分](../vmulti-harmonic-v1/reference.py)を用い、[初回放出](../two-wing-first-row/report.md)と同様に強度が線形に変わる後流の寄与を12点のガウス・ルジャンドル求積で求めた。各刻み $h$ で $0,h,\ldots,5h$ の6点から5次精度の前進差分を計算した。正の時刻はいずれも時刻0からその時刻までに放出した1行を使い、循環を解き直した。両方法で形状と照合位置は共有する。

| $h$（s） | 複素ステップ法との最大絶対差の上限（m²/s²） |
|---|---:|
| $2^{-14}$ | $1.21\times10^{-7}$ |
| $2^{-15}$ | $4.18\times10^{-9}$ |
| $2^{-16}$ | $1.37\times10^{-10}$ |
| $2^{-17}$ | $3.91\times10^{-11}$ |

最後の2刻みで差が $10^{-8}$ m²/s² 未満となり、最後の差は最初の差の1/100未満だった。これは差分との比較であり、真値からの誤差を保証するものではない。

## 製品の荷重と親の検査

[試験の差分](observe.patch)は初期時刻の過渡Caseで、求めた32個の微分を倍精度で各面に割り当てる。親の識別子を2から99に変えた場合、製品は `StaleGeneration` で拒否した。その直後に親を2へ戻し、同じ流れの入力から[荷重](loads.json)を取得した。

独立照合では[荷重の式](../../../specs/aero/uvlm-wake-adopted-specification.md)に従い、渦輪を構成する各辺の強度を向きに合わせて合計した。後縁を力の対象から除き、残る68辺ではその辺自身を除く全辺による誘導速度を中点で評価した。64三角形では面積ベクトルに密度と初期循環微分を掛け、重心に力を置いた。辺の力、次に三角形の力を並べて合力と原点まわりのモーメントを計算した。

| 比較 | 最大絶対差の上限 | 許容差 |
|---|---:|---:|
| 初期循環 | $1.32\times10^{-16}$ m²/s | $10^{-12}$ m²/s |
| 中点と重心の座標 | $8.89\times10^{-16}$ m | $10^{-12}$ m |
| 辺の力 | $4.00\times10^{-15}$ N | $10^{-10}$ N |
| 三角形の力 | $1.12\times10^{-15}$ N | $10^{-10}$ N |
| 合力 | $1.43\times10^{-14}$ N | $10^{-10}$ N |
| 原点まわりのモーメント | $2.14\times10^{-14}$ N m | $10^{-10}$ N m |

表は[照合結果](metrics.json)を上に丸めた。各ベクトルは直交3成分を照合し、製品の中心値と独立計算との差の絶対値に製品の誤差半径を足した。循環は製品の上位語と下位語を倍精度で足した値を使った。

## 誕生項を省いた対照

親を2のままにして $W'(0)T\Gamma_0$ を省いた微分を渡すと、製品は[この入力でも荷重を返した](omitted-loads.json)。循環と辺の力は元の出力と一致した。鉛直力は−33.78190 Nから−8.24252 Nに、原点まわりの $y$ 軸モーメントは60.22447 N mから9.84605 N mに変わった。出力全体をこの対照に置き換えた場合も、三角形の出力だけを置き換えた場合も、誕生項を含めた独立照合で不一致を検出した。

[製品の入力](../../../../src/coupling/discrete_nonpenetration.hpp)の `BoundCirculationRate` は面IDと値だけを持つ。微分の計算に使った親や移流条件をこの入力から確認できない。指定移流での誕生項を製品で計算し、正しい親と結び付けて荷重に渡す部分が残る。

| 次の作業 | 先行 | 見積もり | 完了条件 |
|---|---|---:|---|
| A44　指定移流の誕生項と初期循環微分を製品で計算する | A42 | 4h | 過渡Caseから指定移流速度、後縁の速度と転写元を取得する。誕生項の16帯分を含む32行を組み、32面の初期微分を今回の独立解と $10^{-8}$ m²/s² 未満で照合する。初期方程式の元残差も再評価する |
| A45　初期微分を同じ親の荷重に結び付ける | A44 | 4h | 製品試験で親を変えた場合と誕生項を落とした場合をともに検出する。正しい親に戻すと再計算でき、68辺、64三角形、合力とモーメントが今回の許容差を満たす |

## 再現手順

Linux x86_64、GCC 14.2.0のRelease版の製品を使った。試験を `-O0` と `-O3` でコンパイルし、各203項目が通り、誕生項を含む出力はバイト単位で一致した。誕生項を省いた対照は `-O3` で取得した。C++の試験だけでは微分の誤りを検出できないので、必ず独立照合まで実行する。

リポジトリのルートの絶対パスを `ROOT` とし、この記録のディレクトリで実行する。

```bash
here="$PWD"
work=$(mktemp -d)
uv venv --python 3.11.18 "$work/venv"
py="$work/venv/bin/python"
uv pip install --python "$py" numpy==1.26.4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" -B check.py "$ROOT" > "$work/rates.json"
"$py" -B check.py "$ROOT" --omit-birth > "$work/omitted.json"
"$py" -B check.py "$ROOT" loads.json omitted-loads.json > "$work/metrics.json"
cmp rates.json "$work/rates.json"
cmp metrics.json "$work/metrics.json"
```

製品出力を再取得するには `5ad8c2113087713fbed37e5d97491bf608bf2991` の作業用複製の絶対パスを `COPY` に設定する。A40やA41の試験用の差分は重ねて適用しない。

```bash
cd "$COPY"
patch -p1 < "$here/observe.patch"
cmake --preset linux-release
name=uvlas_test_coupling_case_wing_geometry
cmake --build --preset linux-release --target "$name" -j2
for mode in rates omitted; do
    "out/build/linux-release/tests/$name" 'Transient two-wing*' \
        < "$work/$mode.json" > "$work/$mode.log" || exit 1
    sed -n 's/^A42 //p' "$work/$mode.log" > "$work/$mode-loads.json"
done
"$py" -B "$here/check.py" "$ROOT" "$work/rates-loads.json" \
    "$work/omitted-loads.json" > "$work/replayed.json"
cmp "$here/loads.json" "$work/rates-loads.json"
cmp "$here/omitted-loads.json" "$work/omitted-loads.json"
cmp "$here/metrics.json" "$work/replayed.json"
```
