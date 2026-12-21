# A44・A45　指定移流の初期循環微分から2翼の荷重を求める

[製品の初期計算](../../../../src/coupling/case_wing_start.hpp)で、時刻0の右側の循環微分を32面について求め、同じ求解の中で68辺と64三角形の荷重を組み立てた。周囲の流速を20 m/sのまま、後流の指定移流速度だけを20 m/sから10 m/sへ変えると、鉛直力は−33.78 Nから−21.01 Nへ変わった。初期の後流は長さがゼロでも、伸び始める速度が荷重に影響する。

## 計算と入力の照合

[UW-D03・UW-D06](../../../specs/aero/uvlm-wake-adopted-specification.md)に従い、[初期微分の式](../two-wing-initial-rate/report.md)を[離散非貫通条件](../../../../src/coupling/discrete_nonpenetration.cpp)に適用した。対象は一定の一様流、固定または等速並進の翼、正の渦核半径、指定移流で開始する過渡Caseである。後縁16帯について、直後の後流の上流側と下流側はともに同じ後縁面の循環を持つ。後縁から見た下流端の相対速度を $s$ とする。

各帯で、向きをそろえた両端から照合点へ向かうベクトルを $u,v$、核半径を $r$、$a=\sqrt{u\cdot u+r^2}, b=\sqrt{v\cdot v+r^2}$、
$K=(1/a+1/b)/(ab+u\cdot v+r^2)$ とする。$K'$ は $u,v$ がともに速度 $-s$ で変わるときの微分である。渦輪の単位強度あたりの速度微分は次式になる。

$$
\frac{1}{4\pi}\left[
s\times\left(\frac{v}{b^3}-\frac{u}{a^3}\right)
+(u-v)\times(s K-u K')
\right].
$$

第1項は伸び始める2辺、第2項は後縁と逆向きの下流辺に由来する。この値の法線成分に向きを含む後縁の循環を掛け、束縛面と照合点の運動による残差微分に加えた。初期の非貫通条件の行列を再利用して残差微分の負値を右辺として解いた。接線の摂動は1秒分に規格化した。循環微分の単位は m²/s² である。

新しい入口は速度と密度を同じCaseから取り出す。外から循環微分を渡す引数はない。親IDの不一致、主解と微分解の世代の使い回しは `StaleGeneration`、演算予算0は `ResourceExceeded`、取消済みは `Cancelled`、加速する並進は `Unsupported` となる。失敗後と別の条件の求解後にも、先に所有した結果を照合した。[A42](../two-wing-initial-rate/report.md)で外から微分を与えた低水準の入口自体は変更していない。自由後流と後続時刻、連続した周期応答の計算は今回の検証範囲に含まない。

## 独立計算と試験

[A42の条件](../two-wing-initial-rate/report.md)を用い、[独立計算](reference.py)で微小な虚数の時刻に渦輪を作って循環微分を算出した。複素ステップ幅は $10^{-20}$ sである。上記の解析微分の式は独立計算には使わない。各辺の力を中点に、各三角形の力を重心に置いて原点まわりのモーメントを求めた。

| 指定移流速度 (m/s) | 独立計算の鉛直力 (N) | 独立計算の原点まわりの $M_y$ (N m) |
|---:|---:|---:|
| 20 | −33.781904683766946 | 60.22446716389005 |
| 10 | −21.012199394356795 | 35.0351800196038 |

[常設試験](../../../../tests/coupling/case_wing_geometry_test.cpp)は、各速度で循環微分32成分を $10^{-12}$ m²/s²、合力3成分と合モーメント3成分をそれぞれ $10^{-10}$ N、$10^{-10}$ N m未満の絶対差で照合した。力とモーメントには製品の誤差半径を加えた。閾値はA42から引き継いだ計算間の比較用である。実験との一致や、投影前の連続解に対する誤差の保証には使わない。

Linux x86-64、GCC 14.2、Releaseで製品と試験の変更箇所をコンパイルし、既存のライブラリにリンクした。追加試験230項目、既存13試験102,888項目が通った。誕生項を加える `add_prescribed_birth` の呼び出しを無効にした複製では両速度で循環微分32成分、鉛直力と $M_y$ の計68項目が失敗した。

## 試験の分割

既存の `coupling.case_wing_geometry` の制限は60秒である。指定移流の試験は2条件それぞれで初期循環と初期微分を解く。既存の13試験を既定のまま実行し、追加分だけを `[.wing-start]` で選ぶ `coupling.case_wing_start` に分けた。新設した試験の制限は600秒とし、既存の制限は変更していない。これはCIの制限であり、実務の性能基準には使わない。

同じRelease実行ファイルを試験登録の確認用CMakeプロジェクトからCTestで実行した。既存13試験は3.24秒、追加1試験は10.15秒で、重複も漏れもなかった。Ninja Multi-ConfigのDebug・Releaseで両試験が登録されることも確認した。Debugやサニタイザでの経過時間は測っていないため、両構成で60秒以内に終わるとは判断していない。

## 再現

リポジトリの直下で[A42と同じPython環境](../two-wing-initial-rate/report.md)を用いる。出力の各行は20、10 m/sの順で、常設試験の期待値に対応する。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B docs/verification/IM-03/two-wing-startup-loads/reference.py "$PWD"
cmake --preset linux-release
cmake --build --preset linux-release --target uvlas_test_coupling_case_wing_geometry -j2
ctest --test-dir out/build/linux-release -R '^coupling\.case_wing_(geometry|start)$' --output-on-failure
```
