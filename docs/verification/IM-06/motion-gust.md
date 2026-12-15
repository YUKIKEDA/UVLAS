# I29　支持運動と突風を同じ時計で評価する

1秒で区間を切り替え、左側の終点と右側の始点を別々に評価した。[運動の補間](../IM-03/case-motion-time-series.md)は0、1、2秒で並進量が0、1、3 mとなるPCHIPである。1秒では両側とも速度は4/3 m/s、加速度は左が1/3、右が5/3 m/s²となる。

## 支持運動

[支持の試験](../../../tests/coupling/case_pg_support_motion_test.cpp)では、固定座標系の回転によって局所の第1軸が世界座標の第2軸を向く。1秒で移動原点は $(1,3,3)$ m、速度は $(0,4/3,0)$ m/s となる。鉛直突風を次式で与えた。位置はm、時間は秒で表す。

$$
w=5\sin\left(\frac{\pi}{2}(y-3)-\frac{\pi}{2}(t-1)\right).
$$

移動原点では $w=0$、時間偏微分は $-5\pi/2$、空間偏微分は $5\pi/2$ となる。移動点に沿った全微分は $-5\pi/2+(4/3)(5\pi/2)=5\pi/6$ m/s² である。左右とも計算した偏微分の区間から全微分を求め、独立式と照合した。突風を加えた前後で、拘束式の全行について位置・速度・加速度の右辺の中心と半径がそれぞれ一致した。支持反力の一致を求める試験ではない。

## 指定運動と時刻の対照

[指定運動の試験](../../../tests/coupling/case_motion_time_series_test.cpp)では、位相を $3(x-1)-2(t-1)$、振幅を $(0,3,4)$ m/s、一様流を $(1+3t,0,0)$ m/s とした。1秒の移動点で位相の時間変化率は2 rad/sとなり、全微分は $(3,6,8)$ m/s² である。位置を固定して時刻だけを0.5秒にすると位相は1 radとなる。第2成分の値、時間偏微分、空間偏微分をそれぞれ $3\sin(1),-6\cos(1),9\cos(1)$ と照合した。

Linux、GCC 14 Releaseの既存ライブラリに試験をリンクし、乱数シード19で実行した。指定運動の全9件で1,510項目、支持の対象1件で9,837項目が通った。試験の複製で左側の終点の問い合わせを右側の値に置き換え、0.5秒の問い合わせも1秒に変えたところ、加速度と左右で2項目、時刻と突風で4項目が失敗した。

```sh
B=out/build/linux-release
cmake --build "$B" --target uvlas_test_coupling_case_motion_time_series uvlas_test_coupling_case_pg_support_motion
"$B/tests/uvlas_test_coupling_case_motion_time_series" --rng-seed 19
"$B/tests/uvlas_test_coupling_case_pg_support_motion" 'Clocked rigid PG supports*' --rng-seed 19
```
