# 面荷重に使った循環の時間微分を保存値から再計算する

[時間積分の仕様](../../specs/coupled/j1-discrete-equilibrium-and-chart-contract.md)のJ1-D01、J1-D03に従い、荷重に使った2次後退差分の値と入力を、荷重の結果が所有する。
[状態の仕様](../../specs/coupled/coupled-state-search-contract.md)では次の計算に必要な履歴と、現在の微分を照合するために必要な履歴を区別している。
この検査は後者のうち束縛循環を対象とする。[受理後の荷重の規約](../../specs/coupled/j1-initialization-output-derivative-addendum.md)に沿って、端点の微分を初期連立から求めた別の値には置き換えない。物理状態全体の確定、ファイルからの再開、J1-D08全体の判定には使わない。

通常の時刻では、各面の現在と過去2時刻の循環を保存する。
初回の放出では、現在の循環に加え、初期状態の循環とその微分を保存する。始動用の式から作った過去値を物理状態として扱わないよう、初期微分には過去の循環とは異なる型を使う。

$h$ を秒単位の正の刻み幅、$\Gamma_n$ を現在の束縛循環（m²/s）とする。
面荷重に使う時間微分（m²/s²）は、元の計算でも照合でも次の順序で求める。

$$
d_1=\Gamma_n-\Gamma_{n-1},\qquad
d_2=\begin{cases}
h\dot\Gamma_0 & \text{初回},\\
\Gamma_{n-1}-\Gamma_{n-2} & \text{通常},
\end{cases}\qquad
D_h\Gamma_n=\frac{3d_1-d_2}{2h}.
$$

刻み幅の分子と分母は、全ての面に共通の整数配列として1組だけ保存する。
面ごとに、物理面ID、各入力の語、初期微分と過去値の区別、時間微分の中心と誤差半径、指数を照合する。
全ての入力が合っていても、保存した時間微分を同じ精度で再現できなければ検査を通さない。

独立の確認では分子を $3\Gamma_n-4\Gamma_{n-1}+\Gamma_{n-2}$ と展開する。
初回はこの式の $\Gamma_{-1}$ に限って $\Gamma_0-h\dot\Gamma_0$ を代入する。


## 照合の範囲

| 対象 | 刻み幅 | 照合する量 |
|---|---:|---|
| 一様流の固定格子 | 0.1 s | 1面の3時刻の循環と、荷重に使った微分 |
| 突風の固定格子 | 0.25 s | 2面の3時刻の循環、値・接線・転置の各計算で使った微分 |
| 物質後流の移流 | 0.125 s | 1面の3時刻の循環、放出後の荷重に使った微分 |
| 混在Caseの初回と次の放出 | 1.25 s | 2面の始動時の初期微分、放出後の循環と荷重に使った循環の微分 |

固定格子の突風では、過去2回の循環解と時間差分の準備に使ったオブジェクトを破棄してから荷重を照合する。
独立に解いた2元連立方程式の循環との差を $10^{-11}$ m²/s未満とする。保存した3時刻の循環を使い、展開した式を十進50桁で計算する。荷重に使った循環の微分との差には誤差半径を加え、$10^{-24}$ m²/s²以下とする。
一様流、物質後流、混在Caseでは循環の上位語と下位語を有理数で足し、元の解から得た値と保存値の一致を確かめる。

検査に渡す各時刻の循環の下位語を一つずつ、表現できる次に大きい値へ変える。
面のID、刻み幅、別の面の微分、初期微分と過去循環の区別も一つずつ変える。
いずれも `StaleGeneration` で拒否し、元の入力では再び検査が通ることを確かめる。
必要な演算回数より1回少ない上限、刻み幅の分母4を表せない2ビットの上限では `ResourceExceeded`、中止の要求では `Cancelled` を確認する。

## 試験の実行

[Linuxのビルド手順](../../build.md)に従って構成した後、リポジトリ直下で次を実行する。

```bash
cmake --build --preset linux-release --target \
  uvlas_test_coupling_case_known_bdf2_loads \
  uvlas_test_coupling_case_uniform_flow \
  uvlas_test_coupling_case_pg_support_motion
ctest --test-dir out/build/linux-release --output-on-failure \
  -R '^coupling\.(case_known_bdf2_loads|case_uniform_flow|case_pg_support_motion|mixed_startup|mixed_step_inputs)$'
```
