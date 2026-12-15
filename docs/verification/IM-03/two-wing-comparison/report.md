# A16・A39　UVLASの2翼の周波数解とSHARPyの荷重履歴を比較する

**A16の時間刻み半減は未達である。** UVLASの製品試験で得たのは4入力、各4出力の周波数解である。A39ではこの16応答を[SHARPyの荷重履歴](../two-wing-response/report.md)と同時刻で比較した。SHARPyの刻みを半減すると全16応答で位相の遅れが小さくなったが、振幅差は残った。

## A16　製品で実行できた範囲

[2翼の製品試験](../vmulti-harmonic-v1/product.md)で上反角0度、各翼M2/N8、後流長128 m、渦半径 $10^{-5}$ mを選んだ。[試験への追加](observe.patch)により、`solve_case_wing_harmonic` が返す全32面の循環4組と16応答、求解に渡した4組の右辺を[保存](product.jsonl)した。製品の計算コードは変えていない。

- `src/coupling/case_wing_harmonic.hpp` の入力は角周波数、後流の年齢区間、求積の標本数を指定する。時刻を進める刻みはない。製品で後流年齢を60区間から120区間へ細分し、それぞれ16点則で求めた。全右辺で元の相対残差は $1.34\times10^{-13}$ 以下だった。
- 2解の表示値の差をSHARPyの各時刻で荷重に直した。最大絶対差は鉛直力で $5.09\times10^{-16}$ N以下、モーメントで $3.75\times10^{-15}$ N m以下だった。表示には丸めがある。これは後流年齢の求積への感度であり、時間積分の誤差を表さない。
- `tests/coupling/case_wing_geometry_test.cpp` にある4時刻の試験も実行した。指定運動面と固定面の配置を更新する経路がある一方、M2/N8の有限直線後流を付けた配置を `CaseWingGeometry::evaluate_stage` に渡すと、後縁の処理で `Unsupported` を返した。試験では元の配置がそのまま使えることも検査する。
- `case_pg_support_motion_test.cpp` のV-MULTI試験は材料面や突風時の混在Case、`multiple_surface_steady_test.cpp` は定常の2翼を扱う。確認した製品入口と試験には、今回の2翼の規定運動を時間積分して16応答を得る経路は見つからなかった。

A16を満たすには、各翼の後縁から実際に放出した後流の配置と強度、過去の循環を次の時刻に渡し、同じ4入力を製品で1周期64刻みと128刻みで解く必要がある。両方で周期差を記録した上で、共通の64時点で16応答を比較する。周波数解からの波形の復元だけではこの条件を満たさない。

## A39　4入力と各翼の鉛直力・モーメント

上下動は1 mm、ピッチは1 mrad。主翼と尾翼を個別に動かし、上下動は+z、ピッチは+y軸の右手回りを正とする。ピッチ軸はそれぞれ翼の基準面内の $x=0.375$ mと $x=5.25$ mである。モーメントはどちらも $(0.375,0,0)$ m回りの+y成分を使った。位相0は正の変位または回転角が最大の時刻である。角周波数は $\omega=7.179487179487181$ rad/s。UVLASに渡した全128成分の右辺が、上下動で $\mathrm{i}\omega n_z$、ピッチで $-(20+\mathrm{i}\omega(x-x_{\rm axis}))n_z$、固定側でゼロになることを各単位で絶対差 $10^{-12}$ 以内で確認した。$n_z$ は面の単位法線の鉛直成分である。

[全32件の比較表](comparison.csv)では、UVLASの60区間の複素応答を $U$、SHARPyの最終周期の荷重を $f_j$、その基本波を $S$、入力振幅を $a$、1周期の刻み数を $N$ とした。最終周期の終端は含めない。

$$
S=\frac{2}{Na}\sum_{j=0}^{N-1} f_j\exp(-\mathrm{i}\omega t_j),\qquad
\Delta_{\max}=\max_j |f_j-a\operatorname{Re}(U\exp(\mathrm{i}\omega t_j))|.
$$

$U,S$ は変位1 mまたは回転1 radあたりのNまたはN m。振幅差は $100(|S/U|-1)$ %、位相差は $\arg(S/U)$ の主値で示す。全件で両者の振幅がゼロでないことを確認した。$\Delta_{\max}$ は入力振幅で割る前の荷重の差で、SHARPyの基本波以外の成分も含む。

| SHARPyの刻み数 | 振幅差の範囲 | 位相差の範囲 | 鉛直力の最大差 | モーメントの最大差 |
|---:|---:|---:|---:|---:|
| 64 | −27.16〜−10.66% | −11.30〜−3.97度 | 1.60219 N | 2.94869 N m |
| 128 | −27.19〜−10.73% | −9.99〜−3.28度 | 1.57022 N | 2.82029 N m |

両刻み数で、振幅差と位相差の絶対値が最も大きいのは尾翼のピッチに対する主翼のモーメントだった。同時刻の鉛直力の最大差は主翼のピッチに対する主翼の応答、モーメントの最大差は尾翼のピッチに対する尾翼の応答で生じた。

### 照合位置と荷重の集計を分ける

[比較コード](compare.py)では、製品とSHARPyの直接比較とは別に、既存の独立参照 `vmulti-harmonic-v1/reference.py` で次の対照を計算した。各列の振幅差と位相差は、比較先を比較元で割った値を使う。割合は足し合わせない。

| 列の接頭辞 | 比較元 | 比較先 |
|---|---|---|
| `location` | UVLASの照合点で解いた独立参照 | 渦輪の四隅平均に照合点を移し、ピッチの法線速度も新しい点で評価して解いた独立参照 |
| `circulation` | 照合点を移した独立参照 | SHARPyの循環の基本波を独立参照の荷重式で集計した結果 |
| `load` | SHARPyの循環を独立参照の式で集計した結果 | SHARPyの荷重の基本波 |

最初に元の照合点の独立参照と製品出力を比較した。次に製品の循環を独立参照の式で再集計した。どちらも複素応答の絶対差が各単位で $10^{-8}$ 以内だった。SHARPyからは[単位正方形で確認した向き](../heave-diagnostics/report.md)に従い、循環の符号を反転して渡した。

照合点だけを変えると、全16応答で振幅は7.55〜20.12%小さくなり、位相は逆に1.68〜8.01度進んだ。128刻みで同じSHARPyの循環を使った集計を比べると、SHARPyの荷重の位相は独立参照の式より2.76〜6.28度遅れた。ここには循環の微分方法、面の運動と荷重配分の違いが含まれる。循環を入れ替えた比較には後流の形と強度、渦核、時間離散化などの違いが残る。これらの差は各方式の真値に対する誤差とは区別する。

## 再現

Linux x86_64、GCC 14.2.0 Releaseで、`5ad8c2113087713fbed37e5d97491bf608bf2991` のライブラリに試験の複製をリンクした。調和解の試験は67,032項目、時刻更新の試験は495項目が通った。後流年齢の2通りの分割を含む調和解の試験の実時間は2回で0.889秒と0.885秒。ビルド、SHARPyの実行、比較は含まない。製品の2回のJSON出力はバイト単位で一致した。

リポジトリのルートの絶対パスを環境変数 `ROOT` に設定し、この記録のディレクトリから実行する。最初の手順は保存済みの製品出力とA38の8条件の履歴を使う。

```bash
here="$PWD"
work=$(mktemp -d)
uv venv --python 3.11.18 "$work/venv"
py="$work/venv/bin/python"
uv pip install --python "$py" numpy==1.26.4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" -B compare.py "$ROOT" > "$work/comparison.csv"
cmp comparison.csv "$work/comparison.csv"
```

製品出力を再取得する場合は、上記のコミットの作業用複製の絶対パスを変数 `COPY` に設定する。比較コードとA38のデータは引き続き `ROOT` から読む。

```bash
cd "$COPY"
patch -p1 < "$here/observe.patch"
cmake --preset linux-release
name=uvlas_test_coupling_case_wing_geometry
cmake --build --preset linux-release --target "$name" -j2
exe="out/build/linux-release/tests/$name"
"$exe" 'Four Case wing clock stages share a checked reference topology and trailing rows'
"$exe" 'Typed two-wing Case solves all four finite-core harmonic drives' > "$work/test.log"
sed -n 's/^V-MULTI //p' "$work/test.log" > "$work/product.jsonl"
"$py" -B "$here/compare.py" "$ROOT" "$work/product.jsonl" > "$work/replay.csv"
cmp "$here/comparison.csv" "$work/replay.csv"
```

別のPython環境でも比較表がバイト単位で一致した。製品出力の複製で右辺の符号反転、主翼・尾翼の出力の交換、力の実部だけを1/1,000倍にする変更を別々に試し、いずれも検査で失敗した。各成分の中心は表示用の倍精度値で、`product.jsonl` の誤差半径には表示の丸めを含まない。

再検査でスレッド数を固定しなかった場合、照合位置と循環を入れ替えた対照の4列に、最大で振幅差約 $4.45\times10^{-14}$ ポイント、位相差約 $1.16\times10^{-14}$ 度の差が出た。製品とSHARPyを直接比較した列は同じだった。上記の手順で両方のスレッド数を1に固定すると、保存した比較表とバイト単位で一致した。
