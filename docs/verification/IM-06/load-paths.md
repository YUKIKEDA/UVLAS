# I30　Case の構造荷重 6 種は J1 のどこまで届くか

**初期連立では、重力と参照側面に与える世界座標の表面力に加え、[I40](pressure-check.md) で Case と照合した圧力も構造側の右辺に入る。** 圧力の積分点列は呼出し側が用意する。集中力、偶力、体積力はこの初期連立の入口で拒否される。初回放出以降の固定支持平板の経路は 6 種とも未接続である。

[入力の棚卸し](input-coverage.md)に続き、[FD-05 の荷重](../../specs/foundation/case-schema-fields.md)、[構造の採用仕様 §3](../../specs/structure/structural-adopted-specification.md)、[シェルの採用仕様](../../specs/structure/main-shell-adopted-specification.md)と実装・試験を読み合わせた。対象は内部 C++ の PG シェルと空力の連成経路である。I30 では既存試験の内容を調査した。圧力については [I38 の再現](pressure-mismatch.md) と I40 の修正後の試験結果を反映した。

## 時刻と残差の読み方

[共通時計](../../../src/coupling/case_flow_clock.cpp)の `TimeSeriesEventCheck::check_loads` は解析、シェル、梁の荷重を走査し、時系列の節点や式のイベントを検査する。ここでイベントの検査を通っても、荷重値を計算したことにはならない。時系列には定数、多項式、PCHIP、限定式があり、参照空間場には定数、多項式、限定式がある。

[初期連立の組立](../../../src/coupling/case_pg_bare_j1.cpp)の `assemble_case_pg_bare_j1` は `qualify_case_scope` で過渡解析、PG シェル 1 枚、梁・接合・付加質量なしに限定する。シェルの `loads` と解析の `loads` をともに検査する。[構造側の力](../../../src/coupling/case_pg_j1_structure.cpp)を `evaluate_case_pg_j1_shell_force` で求め、循環による力を加えて `CasePgBareJ1System::rows` の `force` に渡す。[初期系](../../../src/coupling/j1_initial_system.cpp)の `coefficient` と `right` から、構造行の残差は次のとおり。

$$
r=M a-H\dot\Gamma+G^T\lambda
 -(f_L-f_e-f_d+f_{\rm circ}).
$$

$H$ は非循環荷重の係数、$G$ は拘束行列、$f_L$ は構造外力、$f_e,f_d$ は弾性力と粘性力である。初期位置と速度は既知で、未知量は加速度、循環の時間微分、拘束乗数である。以下の「接線」は後続の Newton 法で試行配置を変えたときの外力の方向微分を指す。時刻を固定するので、時系列の時間微分をこの接線に足さない。構造残差には外力の方向微分を負符号で入れる。

## 入力ごとの到達点

| 荷重と Case 入力 | 時刻・座標系と必要な微分 | 最初の未接続箇所と試験 |
|---|---|---|
| 集中力 `point_force`。物質点 `target`、`frame`、3 成分の `series`（N） | 試行時刻の力を点の変位に引き戻す。点の位置が配置の非線形関数ならその二階微分が要る。物体座標では力の回転も微分する。 | シェルの点力は `qualify_case_scope` の許可対象外。梁を含むと荷重検査前に拒否される。梁単独の試験 B1、周期の検査 C1 を参照。 |
| 偶力 `couple`。回転を持つ物質点、`frame`、3 成分の `series`（N m） | 試行時刻の偶力と仮想回転の仕事を使う。世界・物体座標を区別し、姿勢と増分座標への引戻し、物体座標の偶力の回転を微分する。 | `qualify_case_scope` は梁を含むモデルと偶力を許さない。回転を持つ梁の試験 B2 は別経路。 |
| 重力 `gravity`。3 成分の `acceleration`（m/s²） | `gravity_at` が `trial.known_flow_time()` で世界座標の加速度を合算する。一定質量の直交座標シェルでは一様並進に質量行列を作用させ、配置微分はゼロ。偏心剛体にはこの結論を使えない。 | [時系列の準備](../../../src/coupling/case_uniform_flow.cpp)の `prepare_acceleration_series` と `evaluate_case_uniform_flow` は定数・多項式・PCHIP に対応。限定式は未対応。試験 L1 では区間開始時刻の右側の合計を照合。後続は下記の平板準備で止まる。 |
| 表面力 `traction`。領域、`area`、`frame`、3 成分の `spatial`（Pa）と無次元の `multiplier` | [側面力](../../../src/coupling/case_pg_lateral_traction.cpp)の `CasePgLateralTraction::evaluate_startup` が区間開始の第 0 ステップ、右側と時刻の一致を検査する。世界座標・参照面積の指定なら配置微分はゼロ。現在面積では面積の変分、物体座標では方向の変分も要る。 | `prepare_at` は `edge` かつ `interior` の側面に限定。`world_traction` は世界座標・参照面積・空間一定のみ。[共通処理](../../../src/coupling/case_pg_load_private.hpp)の `multiplier` は定数と定義域の下端を含み上端を除く多項式を扱い、PCHIP・限定式は拒否。試験 L1 と T1 を参照。 |
| 圧力 `pressure`。領域、1 成分の `spatial`（Pa）と無次元の `multiplier` | 正圧は圧縮側。外向き面積ベクトル $A=a\times b$ に対し指定圧力の作用は $-pA$。試行時刻で $p$ を固定し、$-p(\delta a\times b+a\times\delta b)$ を使う。現位置に依存する別の式荷重なら $-\delta p A$ も要る。 | `qualify_case_scope` は圧力指定があれば非空の `CasePgJ1PressureRule` を要求する。`evaluate_case_pg_startup_pressure` が開始時刻の右側で領域、空間一定の圧力、倍率と三角形ごとの積分点列を照合する。[圧力評価](../../../src/coupling/case_pg_prescribed_pressure.cpp)の `evaluate_case_pg_prescribed_pressure` は渡された圧力値と重みを使う。組立時は方向に `std::nullopt` を渡し、力だけを加える。試験 L2 と C1 を参照。 |
| 体積力 `body_force`。領域、3 成分の `spatial`（N/m³）と無次元の `multiplier` | 試行時刻の倍率を掛けて参照体積で積分する。入力に `frame` や現体積の選択はない。参照場を固定し変位が座標に線形なら配置微分はゼロ。 | `qualify_case_scope` で拒否。領域選択、時系列の評価、体積積分から構造行への加算まで未接続。試験 I1 は SI 変換まで。 |

## 確認した試験と限界

以下の記号はこの表の参照用である。

- **L1、L2**　[case_pg_support_motion_test.cpp](../../../tests/coupling/case_pg_support_motion_test.cpp) の `A bare mixed Case retains directed motion and assembles its initial aerodynamic rows` 内の `Bare startup known forcing includes prescribed acceleration`。L1 では $t=0$ の右側で、シェルの定数重力と解析の多項式・PCHIP 重力の和 $(3,-4,5)$ m/s² を質量作用と照合する。表面力は倍率 $9/2$、参照面積 $1/2$ m² から合力 $(9/2,-9,27/2)$ N を確認する。L2 では上面 3 Pa、下面 1 Pa、側面 2 Pa の点列を手で渡し、伸長比 $s$ で合力 $(1,0,-8s)$ N と指定方向への変化 $(8,0,0)$ N を照合する。この点列は圧力の計算単体で評価する。Case に圧力宣言がないときに J1 の構造力に点列を渡すと、I40 の修正後は `InvalidInput` となる。
- **B1、B2**　[case_beam_reference_test.cpp](../../../tests/coupling/case_beam_reference_test.cpp) の `Welded members bend under a transverse step force` と `A welded shaft recovers the two sides of a load event`。[梁の実装](../../../src/coupling/case_beam_inertia_newton.cpp)の `qualify_loads` は `load_series` で定数・多項式・PCHIP を読み、`qualify_point_load` で中心線上の点を検査する。梁とシェルを含む J1 の試験には数えない。
- **C1**　[case_uniform_flow_test.cpp](../../../tests/coupling/case_uniform_flow_test.cpp) の `The known-flow clock checks periodic model events without a prescribed attachment`。シェルの圧力倍率と梁の集中力を別々に周期系列とする。検査対象はイベントの時刻である。
- **I1**　[si_case_fragments_test.cpp](../../../tests/io/si_case_fragments_test.cpp) の `Frozen dictionary numeric leaves share the production SI scalar kernel`。対象の 6 種を含む[辞書断片](../../../tests/io/case_schema_corpus.hpp)を調べる。体積力の例は全成分ゼロであり、非零の仕事を検出できない。
- **T1**　[case_pg_flat_quadrature_test.cpp](../../../tests/coupling/case_pg_flat_quadrature_test.cpp) の `Fixed transient Case keeps the structural inertia separate from aerodynamic loads`。解析側とシェル側に表面力を一方ずつ宣言して拒否を確認する。

## 初回放出以降

[初回放出の試験](../IM-02/pg-case-j1-first-newton.md)で使う固定支持平板は、[CasePgFlatPreparedPatch::prepare_unloaded_transient](../../../src/coupling/case_pg_flat_trial.cpp) で解析またはシェルの荷重が 1 件でもあれば `Unsupported` を返す。このため初期の重力・表面力も後続の残差や接線まで届かない。[混在系の Newton 法](../../../src/coupling/case_pg_mixed_newton.cpp)の `sample` が読む `original` と `original_direction` は空力の荷重とその方向微分である。構造荷重の時系列を評価した証拠にはならない。
