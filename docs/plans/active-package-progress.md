# 実装フェーズのWBS

**161件中102件完了、残り59件。** 実施中9件、着手可20件、先行待ち30件。2026年12月21日、提出分を含む。終了審査の合格は **0 / 3**。

| 作業 | 全件 | 完了 | 残り | 着手可 | 先行待ち | 残りの予定工数 |
|---|---:|---:|---:|---:|---:|---:|
| [構造](#構造) | 46 | 27 | 19 | 4 | 8 | 54時間 |
| [空力](#空力) | 48 | 26 | 22 | 10 | 10 | 68時間 |
| [入出力](#入出力) | 44 | 29 | 15 | 6 | 9 | 32時間 |
| [資源計測](#資源計測) | 17 | 16 | 1 | 0 | 1 | 2時間 |
| [独立検証](#独立検証) | 6 | 4 | 2 | 0 | 2 | 4時間 |
| **合計** | **161** | **102** | **59** | **20** | **30** | **160時間** |

残りは具体的な作業36件と分解のための調査・判断23件。160時間はこの表の延べ見積もりで、さらに追加する実装や再試験、計算待ちは含まない。[初回の比較と見積もりの前提](../verification/solver-comparison/report.md)に沿い、判断ごとに後続の作業量を見直す。

## 終了審査に向けて次に確かめること

| 分野 | 現在の結果 | 次に合否を判定する単位 |
|---|---|---|
| 構造・資源 | [R-05の3入力](../verification/IM-06/r05-resources/report.md)は全て反復前に停止。現行形式で[全点を保持する費用](../verification/IM-06/r05-resources/admission.md)だけでも生成前と合わせて80 MBを超える | S22で点の保持方法と演算の精度を一緒に見直す。3入力それぞれで64 MiB・10秒以内に9観測を返せるかを測る |
| 空力 | [2翼の2刻み](../verification/IM-03/two-wing-march/report.md)は荷重が一致し、試験に460.54秒。長い後流での周期試験は未実施 | A47で同じ2刻みの荷重と誤差幅を保った短縮を測る。A48で後流を伸ばして費用を確認後、A16の4入力で16応答を比べる |
| 入出力 | [内部C++で参照配置を再利用](../verification/IM-06/prepare-reuse/i42.md)。CLI・Pythonでの再利用は未検証 | I43・I44で両入口から連結梁と平板を再実行し、構築回数、観測値、来歴を照合する |

件数は分解で増減する。各分野の前進は同じ入力で完走できた範囲、精度、総時間と資源上限で判断する。単一工程の短縮だけでは目標に届かない場合は[方式を再審査する](solver-redesign.md#採用を決める順序)。

## 並行作業と先行条件

[前回](https://github.com/YUKIKEDA/UVLAS/pull/694)から4件を終えた。曲面シェル32配置の照合を5件、[2翼の周期試験](../verification/IM-03/two-wing-response/report.md)の準備を3件に分けたため、残りは55件から59件に増えた。周期試験は4入力×11周期×（64＋128）で8,448刻み。

| 分野 | 確認した範囲 | 次の作業 |
|---|---|---|
| 構造 | [先端剛体の3軸回転](../verification/IM-02/beam-tip-spin.md)と[支持モーメントの差](../verification/IM-02/grid-study/report.md)を照合 | S36・S37 接合、S39・S40 格子と求積、S42・S43 荷重対応 |
| 空力 | [2翼の後流と荷重](../verification/IM-03/two-wing-march/report.md)を2刻み照合。試験は460.54秒 | A46 周期入力、A47 計算時間の短縮、A48 長い後流の試行 |
| 入出力 | [参照配置](../verification/IM-06/prepare-reuse/i42.md)を同じプロセスで再利用し、取消後の再試行を確認 | I43 CLI・Pythonでの受け渡し、I44 公開入口の試験 |
| 資源計測 | [24回の計測](../verification/solver-comparison/report.md)で板の引張と曲げが延べ時間の97%を占めた | A22 5,000パネルの内訳、V06 再設計の採否 |

[再設計の判断基準](solver-redesign.md)に沿い、精度と費用を比較してから実装方式を選ぶ。[過去の検証日誌とPR一覧](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md)は統合時点の履歴に保存した。

## 更新方法

- 1行は成果物1つ、予定は担当者の作業時間で2時間か4時間。着手時に「実施中」と開始時刻を記す。予定を超える前に、または改善しない試行が2回続いた時点で止める。計算待ちなら実行先と次の確認時刻を残し、別の行へ移る。
- **分解**の行は、判断の根拠と後続のID・先行条件・予定・完了条件を同じ更新に書いて完了とする。条件が未確定なら不足する資料と取得作業を具体化する。実装を省く場合は採否の根拠を残す。
- 途中で大きすぎると分かった行はその日のうちに子行へ置き換え、親を集計から除く。判断そのものを完了した行は残す。新しいIDを使い、増減の理由と件数を記録する。
- 成果を確認したら根拠へのリンクを付けて完了欄へ移し、後続の状態と冒頭の集計を同時に更新する。PR数は数えない。「是正分」は各分野で分解や審査を経て追加した全行を指す。先行欄の「指定採用」は初回保存方法の承認、「保存実装」は配布版の両入口で保存できることを指す。判断待ちの時間は工数に含めない。

## 構造

[IM-02 #18](https://github.com/YUKIKEDA/UVLAS/issues/18)

| ID | 状態 | 先行 | 予定 | 完了条件 |
|---|---|---|---:|---|
| S17 | 着手可 | — | 2h | **分解**　梁とシェルの接続端、偏心の座標系、断面力の観測を図と入力例で決める |
| S18 | 待ち | S17 | 2h | 第1端点の反復履歴を1例で記録し、確定前後の反力と仕事を比較 |
| S19 | 待ち | S36・S37 | 2h | **分解**　独立行の検査結果から未確認8条件の連立求解を割り当て、反力6成分・拘束仕事の最初の不一致か全一致を記録する手順を決める |
| S20 | 待ち | S19 | 2h | **分解**　支持・非線形接続・圧力・粘性の同一状態での作用と転置に必要な試験を特定 |
| S22 | 実施中 12/21 23:14 | S10・S13・R08 | 2h | **分解**　R-05の64 MiB・10秒に届く方式を費用内訳から選び、3入力各9観測の再試験を割り当てる |
| S23 | 待ち | S01〜S22・S24〜S46・R08・V06・是正分 | 2h | #18の全条件と照合し、終了審査の採否と未達理由を記録 |
| S24 | 着手可 | S15 | 4h | 凍結3材料で初期ひずみの有無を変え、エネルギー・内力・接線を独立照合 |
| S25 | 待ち | S24 | 4h | 層間の剛性比を2と1で変え、両側の応力と曲げ仕事を比較 |
| S27 | 待ち | S24 | 4h | 材料軸を回転し、粘性行列の零空間と正の方向で散逸率を照合 |
| S31 | 待ち | S17・S30 | 2h | 切断面の向きと時刻をそろえたCLI・Pythonの観測例を作る |
| S36 | 実施中 12/21 23:01 | — | 4h | 直交接合の面内分割2・4層で両厚さの独立行数、因子の項数と記憶量を記録し、1層用の期待値と区別 |
| S37 | 実施中 12/21 23:01 | — | 4h | 直交接合の面内分割4・1層で両厚さの独立行数と因子を照合し、2層・4層の検査に必要な上限を見積もる |
| S39 | 実施中 12/21 23:04 | S10 | 4h | 厚さ3種の単層板でPGの分割1・2・4の変位と支持反力を比較し、資源不足なら最初に上限を超える処理を特定 |
| S40 | 実施中 12/21 23:04 | S10 | 4h | 同材3層と中央層の剛性を倍にした板で厚さ求積を9点から11点へ変え、同じ面内格子で変位・反力の差を記録 |
| S42 | 実施中 12/21 23:12 | S21 | 2h | **分解**　R4の84右辺と独立荷重4例の共通条件を照合し、追加の参照が必要な配置を特定 |
| S43 | 実施中 12/21 23:12 | S21 | 2h | R5第2版の12右辺で体積力と6面力の観測、積分点、尺度を照合し、旧版の混入を検出 |
| S44 | 待ち | S42・S43 | 4h | **分解**　R4・R5各1件で支持を含む原系に独立荷重を渡し、平衡と応答の比較から残りの検証を配置別に整理 |
| S45 | 着手可 | S21 | 2h | **分解**　固有対と支持、正規化、対応判定を確認し、独立参照が必要な配置を特定 |
| S46 | 着手可 | S21 | 2h | **分解**　層側・測度・切断面法線・基準点をそろえ、単層・複層・実二曲面で追加すべき対照を特定 |

<details>
<summary>完了 27件と根拠</summary>

| ID | 状態 | 確認した成果 | 根拠 |
|---|---|---|---|
| S01 | 完了 | Caseの積層材料をシェルの局所作用に接続 | [#388](https://github.com/YUKIKEDA/UVLAS/pull/388) |
| S02 | 完了 | 連結梁の断面力を照合 | [#544](https://github.com/YUKIKEDA/UVLAS/pull/544) |
| S03 | 完了 | 取付面の拘束と反力を照合 | [#556](https://github.com/YUKIKEDA/UVLAS/pull/556) |
| S04 | 完了 | 固定平板の平衡・応力・質量・固有振動を同じ状態で照合 | [#427](https://github.com/YUKIKEDA/UVLAS/pull/427) |
| S05 | 完了 | R-05の3入力で64 MiB超過を再現し、工程別の費用を記録 | [#667](https://github.com/YUKIKEDA/UVLAS/pull/667) |
| S06 | 完了 | Chronoと比較できる荷重・観測量と定式化の差を整理 | [構造資料](solver-comparison-structure.md) |
| S07 | 完了 | Chrono 10.0.0で4×4要素の引張を実行 | [引張](../verification/IM-02/chrono-axial/report.md) |
| S08 | 完了 | 指定点の軸変位をUVLAS・Chrono・解析解で照合 | [引張](../verification/IM-02/chrono-axial/report.md) |
| S09 | 完了 | 同じ分布荷重で両コードの変位・反力・時間を比較。Chronoの格子5段階で差の変化を確認 | [片持ち板](../verification/IM-02/chrono-bending/report.md) |
| S10 | 完了 | 厚さ3種と積層3種で格子と観測量を決定。Chronoの36条件中35条件で釣り合いを確認 | [格子比較](../verification/IM-02/grid-study/report.md) |
| S11 | 完了 | 初期と最初の試行から勾配を採取し、先頭点のひずみ・内力・接線を有理数で再構成 | [積分点](../verification/IM-02/r05-point/report.md) |
| S12 | 完了 | 先頭点のFP64の内力・接線を有理数と比較し、方向差分と負対照を確認 | [積分点](../verification/IM-02/r05-point/report.md) |
| S13 | 完了 | 先頭点で区間検査と厳密計算の費用を比較し、全体への適用判断をS32〜S35に分解 | [精度](../verification/IM-02/material-guard/report.md) |
| S14 | 完了 | 初期ひずみ・密度・層界面の検証済み範囲を材料別に整理 | [材料・梁](../verification/IM-02/material-beam-coverage.md) |
| S15 | 完了 | シェルの独立参照式と入力をS24〜S27へ分解 | [材料・梁](../verification/IM-02/material-beam-coverage.md) |
| S16 | 完了 | V-BEAMの端点・剛体・断面力をS28〜S31へ分解 | [材料・梁](../verification/IM-02/material-beam-coverage.md) |
| S21 | 完了 | R4・R5の32配置で基底の照合と載荷後の未照合量を区別し、96右辺を確認 | [回復量の一覧](../verification/IM-02/vpg-recovery/report.md) |
| S26 | 完了 | 二層の質量仕事で密度の逆転と厚さ方向の項の欠落を検出 | [精度](../verification/IM-02/material-guard/report.md) |
| S28 | 完了 | 2本目の端点・軸・荷重点を反転して4端の力と仕事を照合。反転した静的求解は未対応 | [梁の反転](../verification/IM-02/beam-reversal/report.md) |
| S29 | 完了 | 連結梁先端の剛体に3軸の初期角速度を与え、刻み変更の前後で反力と慣性仕事を照合 | [先端の回転](../verification/IM-02/beam-tip-spin.md) |
| S30 | 完了 | 接続点で左右の軸力差と慣性力の和が集中力2 Nに一致し、曲げ・ねじりはゼロ | [左右の断面](../verification/IM-02/beam-junction-jump/report.md) |
| S32 | 完了 | 初期と試行の288値を厳密値と照合。合算前に二次項の欠落を36成分で検出 | [厚さ9点](../verification/IM-02/depth-guard/report.md) |
| S33 | 完了 | C++で4経路の費用を測り、誤差予算の境界と非有限時の再評価を確認 | [点計測](../verification/IM-02/guard-cost/report.md) |
| S34 | 完了 | 先頭体積12,654点の和を厳密積分と比較し、予算別の再評価点数と費用を計測 | [体積積分](../verification/IM-02/volume-guard/report.md) |
| S35 | 完了 | 全点検査の費用と観測誤差の上界が得られないことから、点ごとの再評価案の導入を見送り | [体積積分](../verification/IM-02/volume-guard/report.md) |
| S38 | 完了 | 静的求解で端の向きと材料順を分離。反転した梁で軸力と2軸の曲げを独立照合 | [反転梁](../verification/IM-02/beam-reversal/solve.md) |
| S41 | 完了 | 支持モーメントの差を自由節点で再現し、該当する32分割の条件を除外 | [節点別の残差](../verification/IM-02/grid-study/report.md) |

</details>

## 空力

[IM-03 #19](https://github.com/YUKIKEDA/UVLAS/issues/19)

| ID | 状態 | 先行 | 予定 | 完了条件 |
|---|---|---|---:|---|
| A16 | 待ち | A48 | 4h | 製品で2翼の4入力を64・128刻みで時間積分し、周期差と共通64時点の16応答差を記録 |
| A17 | 待ち | A16 | 2h | **分解**　空間極限と非定常の誤差を判別する次の格子と刻みを決める |
| A19 | 着手可 | — | 2h | **分解**　有限後流の打切り距離と観測別のSI尺度を決め、必要な保持長を列挙 |
| A21 | 待ち | A18・A19・A20 | 2h | **分解**　BDF2・新生台形・支持応答・一括確定の境界をIM-04と照合し、再開に必要な履歴を決める |
| A22 | 着手可 | — | 4h | 5,000パネルで影響係数の組立・分解・追加右辺の時間とピークを別々に記録 |
| A23 | 待ち | A22 | 4h | 自由後流1ステップで作用と転置の費用、内積の差を測る |
| A24 | 待ち | A23 | 2h | **分解**　全列計算と必要な作用だけの費用を比べ、全履歴・並列一致・分解再利用の試験条件を選ぶ |
| A25 | 待ち | A01〜A24・A26〜A48・V06・是正分 | 2h | #19の全条件と照合し、終了審査の採否と未達理由を記録 |
| A26 | 着手可 | A18 | 4h | 曲面共有点の摂動を循環まで伝え、刻み3段階の差分と転置を照合 |
| A27 | 着手可 | A18 | 4h | 自由後流で保持点・旧強度を変え、次の循環と移流残差の微分を照合 |
| A28 | 着手可 | A18 | 2h | 指定移流の位置・時間微分を照合し、時間項の欠落を検出 |
| A29 | 着手可 | A18 | 2h | 接触の許容側の差分と交差・旧作用の拒否を同じ点列で確認 |
| A30 | 着手可 | A18 | 4h | 2翼の複素作用と双対を実部・虚部の独立連立で照合 |
| A31 | 着手可 | A20 | 4h | 2.5秒の試行で循環微分と面別の仕事率・合力・モーメントを照合 |
| A32 | 着手可 | A20 | 2h | 初回補助値と実履歴の取り違えを検出し、新生項の独立入力を保存 |
| A33 | 待ち | A21・A31 | 4h | 同じ端点荷重で加速度・反力を独立に求め、速度差分と比較 |
| A34 | 待ち | A21・A32・A33 | 2h | 状態・微分根拠・物質ID・品質を所有先と照合し、IM-04へ渡す項目を記録 |
| A35 | 着手可 | A15 | 2h | 定常2翼48面の頂点・照合点・法線・後流端と誘導速度を照合 |
| A36 | 待ち | A35 | 4h | 迎角2幅で後流の残差と2翼・単独翼の荷重の傾斜を比較 |
| A46 | 実施中 12/21 23:09 | A43 | 4h | 上下動とピッチの4入力で両翼の位置・速度・加速度を位相0と周期境界で照合 |
| A47 | 実施中 12/21 23:08 | A43 | 4h | 誘導速度と荷重の費用を分け、計算量を減らす候補で既存2刻みの全荷重と誤差幅を照合 |
| A48 | 待ち | A46・A47 | 4h | 後流の保持長469行と937行で時間・記憶量を見積もり、先頭区間の状態・循環・荷重を検査 |

<details>
<summary>完了 26件と根拠</summary>

| ID | 状態 | 確認した成果 | 根拠 |
|---|---|---|---|
| A01 | 完了 | 退化・内外・距離の厳密判定を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A02 | 完了 | 幾何とIDの保持、物質位置の照会を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A03 | 完了 | 位置と幾何の包絡、局所の適格性を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A04 | 完了 | P1誘導核と13変数の微分を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A05 | 完了 | 共有辺と四辺形の全作用を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A06 | 完了 | 大域接触と後縁での放出の所属を検証 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A07 | 完了 | 既知流れと指定運動の評価時刻を統一 | [空力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L779-L793) |
| A08 | 完了 | V-MULTIの16観測で格子・コア・後流長・計算法の寄与を分離 | [#619](https://github.com/YUKIKEDA/UVLAS/pull/619) |
| A09 | 完了 | 3回放出し、最古の後流を除いて2行を保持 | [#624](https://github.com/YUKIKEDA/UVLAS/pull/624) |
| A10 | 完了 | VortexLattice.jlとSHARPyの比較条件を整理 | [空力資料](solver-comparison-aero.md) |
| A11 | 完了 | VortexLattice.jl 1.0.3で単翼の5迎角を計算 | [単翼](../verification/IM-03/steady-vortexlattice/report.md) |
| A12 | 完了 | 8パネルで揚力・抗力・ピッチモーメントの差を記録 | [単翼](../verification/IM-03/steady-vortexlattice/report.md) |
| A13 | 完了 | SHARPy 2.4の規定上下動を32・64・128刻みで計算 | [上下動](../verification/IM-03/sharpy-heave/report.md) |
| A14 | 完了 | 単翼の鉛直力とピッチモーメントの振幅・位相をUVLASと比較 | [上下動](../verification/IM-03/sharpy-heave/report.md) |
| A15 | 完了 | 単翼の振幅差を調べ、2翼の共通条件と定常・非定常の比較をA35〜A39に分解 | [単翼差](../verification/IM-03/heave-diagnostics/report.md) |
| A18 | 完了 | 全微分の未検査項をA26〜A30へ分解 | [循環・荷重](../verification/IM-03/circulation-load-coverage.md) |
| A20 | 完了 | 荷重と受理履歴の不足を特定し、A31〜A34に分解 | [循環・荷重](../verification/IM-03/circulation-load-coverage.md) |
| A37 | 完了 | 2翼の32面と4入力を照合し、後縁側の照合点と後流強度の更新式の違いを特定 | [二翼](../verification/IM-03/two-wing-response/report.md) |
| A38 | 完了 | SHARPyで4入力の16応答を64・128刻みで計算し、終端後流と循環を保存 | [二翼](../verification/IM-03/two-wing-response/report.md) |
| A39 | 完了 | UVLASの周波数解とSHARPyの16応答を同時刻で比較し、照合位置・循環・荷重式の影響を分離 | [応答差](../verification/IM-03/two-wing-comparison/report.md) |
| A40 | 完了 | 後流なしの初期32面の循環と次時刻の両翼の後縁を照合し、A41〜A43に分解 | [初期循環](../verification/IM-03/two-wing-start/report.md) |
| A41 | 完了 | 2翼の初回後流16面と放出18点の時刻・物質ID・共有・向き・強度を検査し、循環32面を独立照合 | [初回後流](../verification/IM-03/two-wing-first-row/report.md) |
| A42 | 完了 | 指定移流の誕生項を含む独立微分で荷重を照合。親ID違いの拒否と誕生項欠落の受理を確認 | [初期微分](../verification/IM-03/two-wing-initial-rate/report.md) |
| A43 | 完了 | 初回と2回目の後流放出で両翼の荷重・履歴切替・16帯の退役を照合し、時間とメモリを記録 | [循環と荷重](../verification/IM-03/two-wing-march/report.md) |
| A44 | 完了 | 2翼の指定移流の誕生項と初期循環微分を製品で計算し、32面で独立照合 | [初期微分の計算](../verification/IM-03/two-wing-startup-loads/report.md) |
| A45 | 完了 | 同一の求解で得た微分を荷重に渡し、親IDの違いと誕生項の欠落を試験で検出 | [初期荷重](../verification/IM-03/two-wing-startup-loads/report.md) |

</details>

## 入出力

[IM-06 #22](https://github.com/YUKIKEDA/UVLAS/issues/22)

| ID | 状態 | 先行 | 予定 | 完了条件 |
|---|---|---|---:|---|
| I12 | 着手可 | — | 2h | **分解**　パラメトリック入力から共通モデルを準備する際の未対応の物理量を一覧化 |
| I16 | 待ち | I12・I14・I15 | 2h | **分解**　共通参照への変換前後で比べる参照グラフと物理応答を決める |
| I17 | 着手可 | — | 2h | **分解**　過渡標本の時刻と成分別の許容差を決め、結果と診断の未検証項目を抽出 |
| I18 | 着手可 | — | 2h | **分解**　初回補正前の保存指定と続行の候補をFD-11の例で比較し、採用判断を求める |
| I20 | 待ち | I18・指定採用 | 2h | CLIで配布版から初回保存を指定する正常例と拒否例を作る |
| I21 | 待ち | I18・指定採用 | 2h | Pythonで同じ保存指定と辞書入力の出力基点を試す例を作る |
| I22 | 待ち | A21 | 2h | **分解**　IM-04・05が渡す受理状態と探索状態を保存項目に対応付け、未確定の型を明示 |
| I23 | 待ち | I22 | 2h | **分解**　全履歴の再開でビット一致を求める環境対と非互換の拒否例を確定 |
| I24 | 着手可 | — | 2h | Windowsの新規環境で配布候補のABI・導入手順・最初の失敗箇所を記録 |
| I25 | 待ち | I20・I21・I23・I24 | 2h | **分解**　V-USEとV-STATEの3入力×2入口×2 OSで導入・中断・再開の未検証欄を抽出 |
| I26 | 待ち | I01〜I25・I27〜I44・R08・R09・V06・是正分 | 2h | #22の全条件と照合し、終了審査の採否と未達理由を記録 |
| I28 | 待ち | I27・I22 | 2h | **分解**　外部参照3役割で子参照の宣言・基点・ID・上限・履歴の提供元を仕様と照合 |
| I39 | 着手可 | I30 | 2h | **分解**　初回放出以降に6種の構造荷重を渡すため、既存の入力・積分・接線を再利用できる範囲を決める |
| I43 | 着手可 | I19 | 2h | **分解**　CLIとPythonで準備結果を渡す方法、有効期間、不一致・破損時の扱いを決める |
| I44 | 待ち | I42・I43 | 4h | 連結梁と平板で公開入口から準備結果を再利用し、構築回数、観測値、今回の入力の来歴を照合 |

<details>
<summary>完了 29件と根拠</summary>

| ID | 状態 | 確認した成果 | 根拠 |
|---|---|---|---|
| I01 | 完了 | IDと添字の範囲を検査して数値を変換 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I02 | 完了 | JSON解析の資源見積もりと例外処理を検証 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I03 | 完了 | 元バイト列・ハッシュ・型・十進表現を保持 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I04 | 完了 | Caseの型・入れ子・参照・相互条件を検査 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I05 | 完了 | SI換算と成分別の精度管理を検証 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I06 | 完了 | チェックポイントの容器と互換性指紋を検証 | [入出力記録](https://github.com/YUKIKEDA/UVLAS/blob/d0fc859a189c0b16f296b774b644c0a91a03216d/docs/plans/active-package-progress.md#L974-L993) |
| I07 | 完了 | GmshとNastranの一様引張を移設後にCLIとPythonから再開 | [#618](https://github.com/YUKIKEDA/UVLAS/pull/618) |
| I08 | 完了 | 平板の静解析と再開後に指定層の標本を出力 | [#656](https://github.com/YUKIKEDA/UVLAS/pull/656) |
| I09 | 完了 | Pythonで結果読込み中の中断、再読込みとハッシュの境界値を検証 | [#667](https://github.com/YUKIKEDA/UVLAS/pull/667) |
| I10 | 完了 | 外部参照8役割の対応状況と未対応3役割を特定 | [参照](../verification/IM-06/weld-reference-audit.md) |
| I11 | 完了 | 励振別の微分と時刻の不足をI29・I30へ分解 | [入力](../verification/IM-06/input-coverage.md) |
| I13 | 完了 | 4本の連結梁の断面量と端点をNastranとCaseで照合 | [参照](../verification/IM-06/weld-reference-audit.md) |
| I14 | 完了 | Nastranの曲面・材料軸・接続をI31〜I33へ分解 | [入力](../verification/IM-06/input-coverage.md) |
| I15 | 完了 | Gmshの正常例と拒否例をI34〜I36へ分解 | [入力](../verification/IM-06/input-coverage.md) |
| I19 | 完了 | 所有Caseと毎回読む入力を比較し、IO4-01の照合・保持・受け渡し・公開試験をI41〜I44に分解 | [準備の再利用](../verification/IM-06/prepare-reuse/report.md) |
| I27 | 完了 | 未対応3役割でハッシュ検査の優先順を18通りで確認 | [参照](../verification/IM-06/weld-reference-audit.md) |
| I29 | 完了 | 1秒の左右で支持右辺・突風の全微分を照合し、時刻と左右の取り違えを検出 | [支持と突風](../verification/IM-06/motion-gust.md) |
| I30 | 完了 | 6種の初期右辺と後続接線を調べ、圧力の点列とCaseの対応が未検査と確認 | [荷重経路](../verification/IM-06/load-paths.md) |
| I31 | 完了 | 曲面で中央距離、変厚平板で体積と重心を独立積分と照合 | [角別厚さ](../verification/IM-06/nastran-pg-taper-integrals.md) |
| I32 | 完了 | 直交異方性2層の0度・90度と上層の軸交換を検査 | [材料軸](../verification/IM-06/material-frame-sidecar/report.md) |
| I33 | 完了 | RBE2の偏心モーメントと仕事率36 Wを照合。別カード間で従属成分が重複する例を保存 | [取付点](../verification/IM-06/rbe2-points/report.md) |
| I34 | 完了 | Gmsh対応表でIDだけを変更し、CLI・Pythonの拒否位置と復元後の成功を確認 | [材料軸](../verification/IM-06/material-frame-sidecar/report.md) |
| I35 | 完了 | 離隔・交差の両例で面702の向きが原因で停止。交差の検出はI37へ | [外部面](../verification/IM-06/mesh-coverage/report.md) |
| I36 | 完了 | 区分一次厚さと矛盾する全厚を面701で検出 | [外部面](../verification/IM-06/mesh-coverage/report.md) |
| I37 | 完了 | 同じ連結成分で節点を共有しない平面凸面の交差を検出し、元面701・703を特定 | [交差判定](../verification/IM-06/source-intersections/report.md) |
| I38 | 完了 | 領域・倍率と積分点列を変えた9組で、指定と異なる6組の力と方向微分の不一致を再現 | [圧力差](../verification/IM-06/pressure-mismatch.md) |
| I40 | 完了 | 初期連立でCaseと一致する3組を通し、指定と異なる6組の組立を拒否 | [圧力照合](../verification/IM-06/pressure-check.md) |
| I41 | 完了 | 準備した入力と今回のCase、全参照の依存関係、数量別SI条件を照合 | [入力の同一性](../verification/IM-06/prepare-reuse/i41.md) |
| I42 | 完了 | 連結梁と平板の参照配置を保持し、取消と資源不足の後に再利用 | [再試行と出力](../verification/IM-06/prepare-reuse/i42.md) |

</details>

## 資源計測

| ID | 状態 | 先行 | 予定 | 完了条件 |
|---|---|---|---:|---|
| R09 | 待ち | I20・I21・保存実装 | 2h | 保存から移設再開までの時間・メモリ・残り時間を1例で照合 |

<details>
<summary>完了 16件と根拠</summary>

| ID | 状態 | 確認した成果 | 根拠 |
|---|---|---|---|
| R01 | 完了 | 旧PR56件と未提出4件を統合し、比較の基準版を固定 | [#667](https://github.com/YUKIKEDA/UVLAS/pull/667) |
| R02 | 完了 | 累積確保・同時使用・常駐量・事前見積もりの範囲を図示 | [計測](../verification/IM-06/r05-resources/report.md) |
| R03 | 完了 | NastranでCLIの3回分の時間と停止点を記録 | [計測](../verification/IM-06/r05-resources/report.md) |
| R04 | 完了 | Pythonでも3回計測し、外部見積もりと起動を含む時間を区別 | [計測](../verification/IM-06/r05-resources/report.md) |
| R05 | 完了 | Gmshで両入口の各3回を比較 | [計測](../verification/IM-06/r05-resources/report.md) |
| R06 | 完了 | パラメトリック入力で両入口の各3回を比較 | [計測](../verification/IM-06/r05-resources/report.md) |
| R07 | 完了 | 整列用の配列を共用し、3形式で43,264 B削減。単独採用は見送り | [計測](../verification/IM-06/r05-resources/report.md) |
| R08 | 完了 | 配列共用後の予算不足を確認し、上界と境界の試験をR14〜R16へ分解 | [計測](../verification/IM-06/r05-resources/report.md) |
| R10 | 完了 | 領域分割の見積もりを項別に再計算し、R11・R12へ分解 | [計測](../verification/IM-06/r05-resources/report.md) |
| R11 | 完了 | 交点の共通分母で面積和を評価し、入力分母だけの上界を棄却 | [計測](../verification/IM-06/r05-resources/report.md) |
| R12 | 完了 | 3形式でGram行列の準備時に外部見積もりが上限を超える条件を確認 | [計測](../verification/IM-06/r05-resources/report.md) |
| R13 | 完了 | 保持する整数の個数と桁数からGram行列の外部見積もりを再計算 | [計測](../verification/IM-06/r05-resources/report.md) |
| R14 | 完了 | 交点の同次座標と面積和の上界、1ビット不足時の停止を確認 | [予算](../verification/IM-06/r05-resources/admission.md) |
| R15 | 完了 | 求積点と区間・演算の桁数を分け、規則の共有による確保量の差を計測 | [予算](../verification/IM-06/r05-resources/admission.md) |
| R16 | 完了 | 規則の生成で上限ちょうど、1 B不足、途中取消後の再実行と全点一致を確認 | [予算](../verification/IM-06/r05-resources/admission.md) |
| R17 | 完了 | 全点を所有する現行表現では3入力とも64 MiBを超えるため、共有後に展開する案を棄却 | [予算](../verification/IM-06/r05-resources/admission.md) |

</details>

## 独立検証

| ID | 状態 | 先行 | 予定 | 完了条件 |
|---|---|---|---:|---|
| V04 | 待ち | S18 | 2h | 接合の片側の符号を変え、仮想仕事の不一致を検出 |
| V06 | 待ち | V05・S35・A24・R17・V02・V04 | 2h | **分解**　誤差予算と短縮可能な総時間から再設計候補を絞り、実装・独立試験・ADRの要否を決める |

<details>
<summary>完了 4件と根拠</summary>

| ID | 状態 | 確認した成果 | 根拠 |
|---|---|---|---|
| V01 | 完了 | 解析解で変位・支持反力・モーメントを照合し非零4成分の符号誤りを検出 | [引張](../verification/IM-02/chrono-axial/report.md) |
| V02 | 完了 | 厚さ方向の独立な有理数求積を照合し、二次項の次数誤りを検出 | [積分点](../verification/IM-02/r05-point/report.md) |
| V03 | 完了 | 荷重履歴を前後に1点ずらし、振幅を保った5.625度の位相差を検出 | [上下動](../verification/IM-03/sharpy-heave/report.md) |
| V05 | 完了 | 4題を各コード3回計測し、精度・費用と残工数を比較 | [24回の計測](../verification/solver-comparison/report.md) |

</details>

## フェーズの終了条件

[各パッケージの必須範囲](next-package-work-breakdown.md)を維持する。S23・A25・I26の審査で未達があれば、是正と再審査を追加する。3件の合格をもって終了する。全状態の再開にはIM-04・05が受理した状態が必要で、I22で受け渡し条件を先に決める。

連成後のGoland翼の照合と実務規模の12時間・48 GiBの判定は[後続工程](implementation-start-review.md#3-後続パッケージと依存)で行う。今回の件数には含めない。
