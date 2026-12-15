# A40　2翼の過渡計算で初期循環と後縁をどう引き渡すか

**後流をまだ放出していない初期配置から始める。** 製品の `CaseWingGeometry::prepare` に過渡Caseと開始時刻の右側を渡し、初期循環を求める。次の時刻は同じ配置の `evaluate_stage` で束縛面を更新する。[周波数解](../two-wing-comparison/report.md)で使った有限直線後流をここで指定すると `Unsupported` になる。

今回、製品で初期の32面の循環、1刻み後の束縛面と後縁の配置、両時刻の指定移流速度を取得した。初回の後流に渡す18点と16帯の候補は試験側で組み立てた。**後流を含む1刻み後の循環と荷重、周期応答は未検証である。**

## 接続を確認した試験

[試験の差分](observe.patch)は、既存の過渡Caseに `d0-m2-n8.json` の2翼の形状、一様流と指定移流の設定を与える。各翼を翼弦方向に2分割、翼幅方向に8分割した。時刻0から1秒の区間で刻みは1/64秒。主翼だけを+z方向へ1/16 m/sで並進させ、尾翼を固定した。変位が2進数で正確に表せる等速運動を選んだ。[A38の規定運動](../two-wing-response/report.md)とは運動も周期も異なる。

1. 初期の後流面と強度履歴を空にし、`DiscreteNonpenetrationInput::wake_extent` を `InitialUnreleased` とした。製品の `solve_discrete_circulation` で主翼と尾翼の計32面を同時に解いた。後流面がないまま種別だけを `Complete` に変えると `InvalidInput` で拒否した。
2. 同じ過渡Caseの次の時刻に、主翼が1/1024 m上がり、尾翼が動かないことを確認した。翼根の重複を含む60頂点で元のID、共有後のID、位置、速度を調べた。後縁の16帯で対応する辺、束縛面、符号が保たれた。初期と次の時刻のどちらにも、後流面は自動で付かない。
3. `evaluate_case_clocked_flows` で両時刻の指定移流速度が $(20,0,0)$ m/sと一致した。前の後縁から切り離す点の候補は、両端速度の平均に刻みを掛け、初期位置から+x方向に5/16 m進めた。半翼ごとに数えた後縁20点は、主翼と尾翼の翼根でそれぞれ1点を共有し、合計18点になる。
4. 新しく切り離す側の強度には、各帯に対応する初期の後縁面の循環と `TrailingEdgeRow::coefficient` の積を使った。16帯ともこのCaseでは符号が+1で、上位語と非ゼロの下位語が一致した。現在の後縁に付く側の強度は次の循環求解で決まる。初期の値を両端に複製しない。

[製品出力と試験側の転写結果](stage.json)の `gamma` は、主翼・尾翼の順に各16面を前縁側から並べ、各面の上位語、下位語、元残差の中心の絶対値と誤差半径の和を収めた。後縁面の番号はゼロから数えて8〜15と24〜31である。`signed_history` は2語を保って試験側で転写した値である。[初回の候補](first-row.json)の `id` は出所を確認する後縁点のIDであり、切り離した物質点のIDはまだ発行していない。

### 独立照合

[検査](check.py)は[既存の独立参照](../vmulti-harmonic-v1/reference.py)の平面形と正則化線分の積分を使い、直線後流を追加せずに32行32列の渦輪の行列を作り直した。コア半径は $10^{-5}$ m、法線速度の右辺は主翼1/16 m/s、尾翼ゼロである。製品出力の2語の和を倍精度で評価した循環と独立解を比較した。強度の転写は各語を別々に照合した。

| 検査 | 最大絶対値の上限 |
|---|---:|
| 製品による初期の元残差の評価（誤差半径を含む） | $1.41\times10^{-17}$ m/s |
| 独立行列に製品の初期循環を代入した残差 | $1.95\times10^{-16}$ m/s |
| 初期循環と独立解との差 | $8.33\times10^{-17}$ m²/s |

独立行列での許容差は各単位で $10^{-12}$。独立照合には製品の誤差半径を足していない。主翼の後縁面を尾翼に替える、下位語をゼロにする、移流方向を+xから+zに替える、主翼の翼根に尾翼の翼根のIDを使うという4通りの変更を別々に試し、全て検査で拒否した。

## 後流を加える入口と次の検査

初期循環だけを渡しても時間積分は始められない。`src/coupling/wake_strength_transition.hpp` の `derive_wake_strength_transition` は前時刻の `DiscreteKnownLoads` と、新しい後流面を含む試行配置を受け取る。この試験で取得した `DiscreteCirculation` とは型が異なる。また `FixedBdf2Circulation::prepare_bare_start` は構造を含む `CasePgBareJ1State` を要求する。規定運動だけの2翼で使うには、初期微分を求め、その由来を照合できる入口が要る。

初回の移流には両時刻の指定速度を使い、3時刻の履歴を要求する `evaluate_fixed_prescribed_wake_transport` は履歴がそろった保持点に使う。初期微分から作るTaylor補助値を実際の過去の循環として保存しない。次の表は未実施の検査単位である。時間は検査の見積もりで、欠けている製品機能の実装時間は含まない。

| ID | 先行 | 予定 | 完了条件 |
|---|---|---:|---|
| A41 | A40 | 4h | 初回の後流16面を含む試行配置を作り、切り離す18点に放出時刻と物質IDを付ける。この試験の候補を使い、帯の対応、共有点の重複、向きと強度を検査する。 |
| A42 | A40 | 4h | 規定運動の初期循環微分を物質後流の誕生項を含めて照合する。既知流れの荷重に初期の解と微分を結び付け、異なる親からの流用を拒否する。 |
| A43 | A41・A42 | 4h | 初回と2回目の放出を通し、初回の補助値から実履歴への切替と両翼の荷重を照合する。短い窓で退役を確認し、時刻ごとの計算時間とメモリ使用量を記録する。 |

A16では、この接続が通ってから規定運動4入力を各64・128刻みで解く。短い窓の結果から周期応答の精度は判断しない。

## 再現

Linux x86_64、GCC 14.2.0 Releaseで確認した。製品試験の追加分は691項目が通った。リポジトリのルートの絶対パスを `ROOT` とし、この記録のディレクトリで実行する。

```bash
here="$PWD"
work=$(mktemp -d)
uv venv --python 3.11.18 "$work/venv"
py="$work/venv/bin/python"
uv pip install --python "$py" numpy==1.26.4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" -B check.py "$ROOT" > "$work/first-row.json"
cmp first-row.json "$work/first-row.json"
```

製品出力を再取得するには `5ad8c2113087713fbed37e5d97491bf608bf2991` の作業用複製の絶対パスを `COPY` に設定する。計測時はビルド済みのライブラリに外部でコンパイルした試験をリンクした。

```bash
cd "$COPY"
patch -p1 < "$here/observe.patch"
cmake --preset linux-release
name=uvlas_test_coupling_case_wing_geometry
cmake --build --preset linux-release --target "$name" -j2
"out/build/linux-release/tests/$name" 'Transient two-wing*' > "$work/test.log"
sed -n 's/^A40 //p' "$work/test.log" > "$work/stage.json"
"$py" -B "$here/check.py" "$ROOT" "$work/stage.json" > "$work/replayed.json"
cmp "$here/stage.json" "$work/stage.json"
cmp "$here/first-row.json" "$work/replayed.json"
```

同じ環境で製品出力を2回取得し、バイト単位で一致した。別のPython環境で独立照合も再実行し、候補のJSONが一致した。
