# UVLAS 製品実装のWBS

**完了 17 / 77 件、残り60件。作業中47件、未着手13件。作業中の内訳はCI未合格25件、実装・検証中22件。** 製品の到達点は0 / 6。採用済みのR&Dは維持する。旧集計の11 / 18件は別の離散系を使った試作のため撤回した。[監査結果](theory-audit.md)と[設計](solver-redesign.md)を参照。

**最初に完走させる解析**　同じCaseとSI条件をCLIとPythonで読み、静的平衡、過渡・再開、フラッタ探索の順に結果まで出す。Linuxで両入口の完走を確認した段階は **2 / 3**。下表は既存行の通過条件で、件数に加算しない。

| 順番 | 到達条件 | 現在の差 |
|---|---|---|
| 1 静的連成（1.11） | 迎角0度・±1度で7観測量と停止理由が一致 | [Linuxで完走](../verification/G1/public-input.md)。指定後流1区間の3条件と[2区間の迎角+1度](https://github.com/YUKIKEDA/UVLAS/pull/891)で24成分がバイト単位で一致。[自由移流の迎角0度と+1度](../verification/G3/free-interval-linux.md)も両入口で一致。Windowsと精度認定が残る |
| 2 過渡・再開（3.3〜3.5） | 片持ち翼の平衡から過渡へ移り、保存後に別プロセスで復元。指定・自由後流の連続実行と全履歴を照合 | [迎角0度の指定移流](https://github.com/YUKIKEDA/UVLAS/pull/909)はCLI・Pythonで5時刻120成分が一致。[両入口での再開](https://github.com/YUKIKEDA/UVLAS/pull/917)も残り2時刻48成分が一致。[迎角+1度](../verification/G3/loaded-interval-linux.md)も両入口で4刻み・12反復、CSV全324,733バイトが一致。迎角+1度の再開も両入口で48成分と終端の構造・後流が一致。[自由移流の迎角0度](../verification/G3/free-interval-linux.md)で両入口の4刻みと再開後の48成分、終端の履歴10ファイルが一致。+1度も両入口で120成分と再開後の48成分、終端の116ファイルが一致 |
| 3 フラッタ（4.2〜4.4） | 同じ翼で速度を掃引し、臨界区間、周波数、モード、未解決域を出力 | [6、7、8 m/sの3点で各2候補を保存](https://github.com/YUKIKEDA/UVLAS/blob/4e00fe7a54794bf6461162094436822b740bd851/docs/verification/G4/flutter-directory.md)。CLIとPythonで別々に開始した連続実行と、2か所からの再開で最終出力が一致。6〜8 m/s全域が未解決。物理モードの対応と臨界速度の判定が残る |

**Linuxの統合試験**　[自由移流の開始と再開を含む統合版](../verification/G3/free-interval-linux.md#統合試験)はGCC 14 Releaseで104件全て合格（2,237.26秒）。[軸別の許容差を組み込んだ別の版](https://github.com/YUKIKEDA/UVLAS/pull/954)はReleaseで89件全て合格（1,859.27秒）。Debugも初回の77件、再試験の2件、別に実行した6件の計85件が合格。試験が重なるため件数は合算しない。

**並行作業**　精度認定（1.12、2.7、3.6、4.5）、性能実測（5.1a〜5.3）、Windowsの停止原因の調査（6.2a）は独立に進める。完走に影響しない誤差調査は認定行に記録し、統合を続ける。不適合を成功扱いしない。

**製品ゴール**　PG-ANCFとUVLMをJ1で連成するC++23本体を新規に構築し、WindowsとLinuxのCLI・Pythonから、同じ実務モデルの静的平衡、過渡、再開、フラッタ探索を再現する。独立比較、実験、全探索の時間・メモリを含む[実務受入](../requirements/practical-acceptance-plan.md)を全て満たす。

| 到達点 | 完了 / 件数 | 残り | CI未合格 | 実装・検証中 | 未着手 | 利用者が確認できる結果 |
|---|---:|---:|---:|---:|---:|---|
| G1 静的連成 | 11 / 26 | 15 | 9 | 5 | 1 | 片持ち翼の変位、荷重、反力と数値誤差 |
| G2 実構造 | 2 / 7 | 5 | 0 | 1 | 4 | 曲面積層翼、桁、リブ、支持の応力と振動 |
| G3 過渡と再開 | 1 / 21 | 20 | 12 | 7 | 1 | 二翼の指定・自由後流と連続実行に一致する再開 |
| G4 フラッタ | 1 / 5 | 4 | 0 | 3 | 1 | 臨界区間、周波数、モード、未解決区間と過渡照合 |
| G5 実務性能 | 1 / 13 | 12 | 4 | 5 | 3 | 精度を固定した全探索の実測 |
| G6 配布と受入 | 1 / 5 | 4 | 0 | 1 | 3 | 両OSの導入、実験比較、全要求の判定 |

残りは「CI未合格」「実装・検証中」「未着手」の合計。GitHubの `ci` は手動で無効になっている。CI未合格には未実行・実行待ち・実行中・時間切れも含む。Linuxの局所試験は継続する。先行行がCI未合格でも、依存する機能の局所試験が通れば後続を着手できる。各行は独立参照、負対照、対象CIと証拠へのリンクが揃ってから完了にする。試験条件と許容差は[採用仕様](../engineering/uvlas-review-profile.md)と[受入精度](../requirements/acceptance-criteria.md)に従う。半日で最初の判定が出ない行は、その時点で入力・観測・不足情報を記録し、次の判定単位へ分ける。調査行は成果が出た日に後続を具体化する。親子は二重計上せず、件数の増減と理由をこのページに残す。

**次の判定**

- G4は4行後流で6〜8 m/sの3点すべてをCLIとPythonで照合した。8行後流の旧版CLIは7 m/sで3時間の上限に達した。6 m/sの保存まで旧版CLIで約127分、更新版Pythonで約58分。保存した数値は一致。更新版の両入口で残りの風速を計算中。保持時間を変えた試験は3風速とも終了。各風速で候補をつなぐ8通り全てで成長率の変化が逆転した。6 m/sで抽出数を4に増やすと約0.791 Hzの共役対が加わった。初期方向だけを変えてもこの共役対は得られず、抽出範囲を変えて比較中。
- G5は全機98,937成分で線形応答を5通り求めた。線形応答を有限変形の式で検査すると両翼とも力が釣り合わない。尾翼では重力と法線圧力を全荷重の3/32まで増やし、2通りの予測から同じ変位を得た（差は最大4.90×10⁻²¹ m）。1/32の点で[仮数113ビットで全7区間の力を再計算](https://github.com/YUKIKEDA/UVLAS/blob/96a33284abc5f13151818126e90cf53e32b9f342/docs/verification/G5/aircraft-five-jet-chain-rd/README.md)した相対残差は3.91×10⁻²²。全荷重まで追跡中。主翼と全機の釣合いは未確認。

**見通しを更新する条件**　現時点で製品完了日の根拠は不足している。1.11の両入口の比較試験は112.61秒。5.2の構造準備、5.3の全履歴での再計測、6.2aの再試験時間が揃ったら、残りの実装日数と計算待ちを別々に見積もる。各行は半日以内に最初の結果を記録し、予定を超えたら未解決点と次に判定できる作業へ分ける。完了率を残り日数へ比例換算しない。

## 物質後流の始動と再開

3.4hと3.5のうち、片持ち翼で解析経路を確認する順序を示す。各欄はLinuxでの検証結果で、上の77件に重ねて加算しない。

| 検証する順序 | 指定移流 | 自由移流 |
|---|---|---|
| ① 構造・循環・後流が同時に平衡になる | [両入口で照合](https://github.com/YUKIKEDA/UVLAS/pull/891) | [残差](https://github.com/YUKIKEDA/UVLAS/pull/926)と[同時微分](https://github.com/YUKIKEDA/UVLAS/pull/928)を検査し、[迎角0度・±1度で収束](https://github.com/YUKIKEDA/UVLAS/pull/932) |
| ② 平衡から後流点と循環を引き継ぐ | [初期後流を保持](https://github.com/YUKIKEDA/UVLAS/pull/893) | [迎角±1度の全座標と循環が一致](https://github.com/YUKIKEDA/UVLAS/pull/934) |
| ③ 初期加速度と循環の時間微分を求める | [過渡Caseで支持反力まで照合](https://github.com/YUKIKEDA/UVLAS/pull/895) | [初期の誘導速度](https://github.com/YUKIKEDA/UVLAS/pull/937)を全6点で平衡と照合。右微分の独立比較が残る |
| ④ 第1刻みを受理し、後流の強度を保持する | [第1刻みを保存](https://github.com/YUKIKEDA/UVLAS/pull/899) | [空力単独で2列から4列へ成長](https://github.com/YUKIKEDA/UVLAS/pull/935)。[揚力のある翼との連成](https://github.com/YUKIKEDA/UVLAS/pull/941)で0.5秒後の全6点を確認 |
| ⑤ CLIとPythonで4刻みを完走する | [迎角+1度の120成分が一致](../verification/G3/loaded-interval-linux.md) | [迎角0度の両入口](../verification/G3/free-interval-linux.md)で120成分、44,091バイトが一致。+1度も両入口で12反復、324,734バイトが一致 |
| ⑥ 第2刻みから別プロセスで再開する | [両入口で残り48成分が一致](../verification/G3/loaded-interval-linux.md) | [内部試験](https://github.com/YUKIKEDA/UVLAS/pull/938)で迎角0度の初期・第1・第2刻みの保存と復元を確認。両入口で残り48成分と構造・後流履歴10ファイルも一致。[+1度](../verification/G3/free-interval-linux.md)も両入口で後半104,723バイトと終端の116ファイルが一致 |

## 現在の作業

| 対象 | 検証できたこと | 次の判定 |
|---|---|---|
| G1 入力 | [R-05の3形式](../../core/io/test_traction_plate.cpp)で単層矩形板の変位・反力・モーメント、層内応力、質量・重心・慣性を照合。[試験用の逆反復](../../core/io/test_traction_mode.cpp)で第1軸モードが独立解の631.867089 Hzと一致 | [両入口で変位・反力・モーメント9成分が一致](https://github.com/YUKIKEDA/UVLAS/pull/913)。Windowsと曲面・積層、時変荷重の照合が残る |
| G1 静的平衡 | [片持ち板](../../core/io/test_static_plate.cpp)の迎角0度・±1度で7観測量を計算。[両入口](../../core/app/test_run.py)で停止理由と全観測成分を照合。Linux Releaseの比較試験は112.61秒 | [同じ平衡から過渡を開始](../verification/G3/free-interval-linux.md)。1.12で誤差を認定する |
| G2 積層 | [放物筒面の2層板](../../core/structure/test_pg_laminate.cpp)で576点の物理Gramを構成。内力・接線・質量の666成分を別の基底と照合 | [曲面全域の反転検査](https://github.com/YUKIKEDA/UVLAS/pull/873)をCaseからの組立へ接続 |
| G3 過渡 | [空後流の初期求解](https://github.com/YUKIKEDA/UVLAS/pull/847)で加速度と循環微分を照合。[法線方向の突風](https://github.com/YUKIKEDA/UVLAS/pull/849)でPG平板と自由後流の連成反復が収束 | [物理加速度と支持反力](https://github.com/YUKIKEDA/UVLAS/pull/850)の回復まで確認。次はイベント前後の履歴と出力 |
| G3 初期摂動 | [Caseの変位・速度](../../core/io/initial_shell.cpp)を別々にSI換算し、大域多項式と半セル入力から同じPG係数を復元。[曲面の有効な半セル](../../core/structure/test_pg_transform.cpp)で必須場30種と並進3種を照合 | [4パッチの接合と固定支持](https://github.com/YUKIKEDA/UVLAS/pull/867)と[表裏・層境界の指定点](../../core/structure/test_pg_chart.cpp)を検証。[1区間の指定後流](../../core/coupled/test_static_newton.cpp)で平衡の循環と下流端を保ち、摂動後の非貫通を照合。指定後流の初期微分は3.4g、物質後流は3.4hで検証 |
| G3 再開 | [初期状態](../../core/coupled/test_initial_history.cpp)と[受理時の荷重・反力](../../core/coupled/test_endpoint_history.cpp)を照合。[別プロセスでの復元](https://github.com/YUKIKEDA/UVLAS/pull/852)後、次の受理時刻の内部記録が連続実行とバイト単位で一致。Linux上で[118チャンク](../specs/foundation/j1-fixed-fingerprint-fields.md)を確定し、第2時刻も[別の番号で保存・復元](../../core/io/j1_checkpoint.cpp) | [自由移流の迎角0度・+1度](../verification/G3/free-interval-linux.md)でも両入口の再開が一致。Windowsの確定操作、異環境間の認定が残る |

G2では梁の独立検証を終えた。G4では既知の全根と照合し、[揚力ありの全履歴892成分](https://github.com/YUKIKEDA/UVLAS/pull/952)で一歩の応答を検査した。G5では単独の定常空力と過渡の代表点を測定した。全探索と実験の判定は5.4、6.3に残る。

5.2eの全面接着で前桁の曲げとねじりが失われた。接着面の補正案を採用できるか判定する5.2fを追加し、76件から77件に更新した。採用済みの理論と接着条件は維持する。

ウェブ・リブの中央面と実下面に差があるため、5.2cを位置の対応、切断と体積、接合拘束の3件に分けた。74件から76件に更新し、5.2は全ての接続を待つ。

構造の第1候補が止まった箇所を5.2a〜5.2cに、過渡空力で重い処理を5.3a〜5.3bに分け、69件から74件に更新した。5.2は全体の拘束と因子容量、5.3は全履歴での反復計測に限る。

旧実装との資源比較とWindowsの停止調査を独立に追跡するため、5.1aと6.2aを加えて67件から69件に更新した。

3.4からシェル初期場、摂動後の非貫通、[輸送方式別の初期微分](../specs/coupled/j1-initialization-output-derivative-addendum.md)2件を分け、63件から67件に更新した。3.4にはモデル全体と再開の統合判定を残し、完了数は据え置いた。

過渡の初期求解、強連成反復、物理加速度の回復、受理済み出力の保存を独立に検証できるため、59件から63件に分けた。分割による完了の加算はない。

## G1　静的連成

数量の読取り、PGの基底と積分、誘導速度の検証条件が具体化したため、1.1、1.3、1.7を分けて40件から50件に更新した。元のIDには統合判定だけを残した。分割で増えた完了3件は単位表記、アンカー、全域接触の対象CI合格分。

[#713](https://github.com/YUKIKEDA/UVLAS/issues/713) で1.1からSI誤差判定、1.7から所有と運動学を分け、38件から40件に更新した。1.1a、1.2、1.5、1.7aは[独立検証](../verification/G1/adopted-operators.md)と対象CIの4構成（[Linux Debug](https://github.com/YUKIKEDA/UVLAS/actions/runs/50856127567/job/156974456155)、[Linux Release](https://github.com/YUKIKEDA/UVLAS/actions/runs/50856127567/job/156974456117)、[Windows Debug](https://github.com/YUKIKEDA/UVLAS/actions/runs/50856127567/job/156974456108)、[Windows Release](https://github.com/YUKIKEDA/UVLAS/actions/runs/50856127567/job/156974456188)）に合格。[#714](https://github.com/YUKIKEDA/UVLAS/pull/714) の個別機能を数えた。製品への統合と受入は別に判定する。

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 1.1a | — | [完了 #714](../verification/G1/adopted-operators.md) | 数量別のSI誤差と有理数の零幅判定を独立値と照合 |
| 1.1b | 1.1a | [完了 #719](https://github.com/YUKIKEDA/UVLAS/actions/runs/50844406856) | [単位表記・有理倍率・πの累乗](../verification/G1/unit-recipes.md)を独立値と照合 |
| 1.1c | 1.1b | [完了 #756](https://github.com/YUKIKEDA/UVLAS/actions/runs/50853477664) | Caseと別ファイルの[原文](../../core/io/test_document.cpp)、[数量の対応](../../core/io/test_si_map.cpp)、[SI換算](../../core/io/test_si_value.cpp)を検証 |
| 1.1d | 1.1c | [作業中 #752](https://github.com/YUKIKEDA/UVLAS/issues/752) | [196分岐・822欄の型別辞書](../../core/io/test_schema.cpp)で数量を列挙。独立参照821数量をSI変換し、[定常平板の290数量](../../core/io/test_static_plate.cpp)を照合。CI未合格 |
| 1.1e | 1.1d | [作業中 #841](https://github.com/YUKIKEDA/UVLAS/pull/841) | [直接参照8種](../../core/io/test_references.cpp)と[対応表](../../core/io/test_checked_case.cpp)を検査。CLIとPythonで参照先を保持し、不正な12例を拒否。CI未合格 |
| 1.1f | 1.1e | [作業中 #752](https://github.com/YUKIKEDA/UVLAS/issues/752) | [矩形板の3入力](../../core/io/test_traction_plate.cpp)で全域被覆、材料、全厚、面力、9成分、層内応力と質量特性を照合。曲面、積層、時変荷重と履歴の照合が残る |
| 1.1 | 1.1f | [作業中 #810](https://github.com/YUKIKEDA/UVLAS/issues/810) | [入力とSI別ファイル](../../core/io/test_static_input.cpp)、[成分別SI尺度](../../core/io/test_static_numerics.cpp)、[辞書の原文変換](../../core/app/test_python_snapshot.py)、[両入口での平板の準備](../../core/app/test_prepare.py)を照合。外部入力の物理モデルを両入口の `prepare` に渡す作業が残る |
| 1.2 | — | [完了 #714](../verification/G1/adopted-operators.md) | PGの両方向の直接持上げと基本場を独立な係数表と照合 |
| 1.3a | 1.2 | [完了 #721](https://github.com/YUKIKEDA/UVLAS/actions/runs/50846516496) | アンカーと30必須場、並進3列を全背景で照合 |
| 1.3b | 1.3a | [完了 #731](https://github.com/YUKIKEDA/UVLAS/actions/runs/50850676034) | [有理階数、全活動行の復元と包含](../../core/structure/test_pg_rank.cpp)を独立消去と照合 |
| 1.3c | 1.3b | [完了 #753](https://github.com/YUKIKEDA/UVLAS/actions/runs/50853444522) | [条件付け](../../core/structure/test_pg_transform.cpp)と[一定厚平板の積分](../../core/structure/test_pg_plate.cpp)を接続。分割数1・2・4で33列を復元 |
| 1.3d | 1.3b | [作業中 #750](https://github.com/YUKIKEDA/UVLAS/issues/750) | 切断、厚さ、層と側面を同じ分割に対応付け、[面積と体積](../../core/structure/test_pg_partition.cpp)を検証。Linuxで4・16・64セルの分割を照合し、[体積と外面の積分則](../../core/structure/test_pg_quadrature.cpp)を検証 |
| 1.3e | 1.3c、1.3d | [作業中 #759](https://github.com/YUKIKEDA/UVLAS/issues/759) | [体積点の全列](../../core/structure/test_pg_reference.cpp)で位置、勾配、片側と重複を照合。[切断曲面の内積と条件付け](../../core/structure/test_pg_volume_gram.cpp)を接続し、変形勾配が厳密に単位行列になることを確認。CI未合格 |
| 1.3 | 1.3e | [作業中 #765](https://github.com/YUKIKEDA/UVLAS/issues/765) | [共通外周の全厚位置トレース](../../core/structure/test_pg_trace.cpp)、部分接合と転置力の仕事を検証。CI未合格 |
| 1.4 | 1.3 | [作業中 #770](https://github.com/YUKIKEDA/UVLAS/issues/770) | [積層シェルの質量・内力・接線](../../core/structure/test_pg_material.cpp)を指定点で解析解と差分に照合。[一定厚の矩形板](../../core/structure/test_pg_positive.cpp)で全セルの変形勾配の行列式を検査。[応力の体積積分](../../core/structure/test_pg_plate_action.cpp)で曲率16場を重ね、全行の接線とエネルギー微分を照合。曲面・積層での積分の収束と反転検出が残る |
| 1.5 | — | [完了 #714](../verification/G1/adopted-operators.md) | N4の精度保持、原残差、失敗時の親状態不変を小系で検査 |
| 1.6 | 1.4、1.5 | [作業中 #773](https://github.com/YUKIKEDA/UVLAS/issues/773) | [4パッチ閉路の疎チャート](../../core/structure/test_pg_chart.cpp)と拘束仕事を検証。[片持ち板の独立KKT](../../core/structure/test_pg_plate_action.cpp)で厚さ1/8・1/64の純曲げと反力を照合。[一様引張](../../core/structure/test_pg_equilibrium.cpp)で216自由行の非線形平衡を照合。[全216自由行の接線](../../core/structure/test_pg_stiffness.cpp)を原作用と照合。[主則・独立則のモーメント](../../core/structure/test_pg_plate_integration.cpp)を照合。CI未合格 |
| 1.7a | — | [完了 #714](../verification/G1/adopted-operators.md) | 有向辺、別名、後縁所有、速度と全微分を独立に照合 |
| 1.7b | 1.7a | [完了 #720](https://github.com/YUKIKEDA/UVLAS/actions/runs/50844782774) | 参照・現在配置とも全域で交差と接触を独立幾何と照合 |
| 1.7c | 1.7b | 完了 | [正半径の近接核](../../core/aero/test_induction.cpp)、[遠方12次・8次求積](../../core/aero/test_gauss.cpp)、[理想核と照会](../../core/aero/test_query.cpp)を検査。[両OSのCI](https://github.com/YUKIKEDA/UVLAS/pull/746/checks)に合格 |
| 1.7 | 1.7c | [作業中 #757](https://github.com/YUKIKEDA/UVLAS/issues/757) | [12種の幾何量の誤差上限と世代](../../core/aero/test_packet.cpp)を照合し、[共有点への微分の散布](../../core/aero/test_scatter.cpp)を独立に検証 |
| 1.8 | 1.7 | [作業中 #760](https://github.com/YUKIKEDA/UVLAS/issues/760) | P1の全呼出しの資源上限を検査し、W-P1先頭を含む非貫通、循環と定常全荷重を独立翼計算と比較。[矩形小系](../../core/aero/test_steady.cpp)は検証済み。[有限翼の同格子6条件132量](../../core/aero/test_wing.cpp)で外部計算との最大相対差は0.00446%。[P1核の経路別予算](../../core/aero/test_packet.cpp)と定常小系の全呼出しを検査。CI未合格 |
| 1.9 | 1.3、1.7 | [作業中 #777](https://github.com/YUKIKEDA/UVLAS/issues/777) | [非一致格子の固定物質点](../../core/coupled/test_pg_transfer.cpp)で位置・法線の微分、転置の仮想仕事・合力・モーメントを照合。[平板から有限翼への2語変換](../../core/coupled/test_pg_wing.cpp)を独立な矩形翼と比較。切断曲面で根号の誤差上限と局所変形を検証。CI未合格 |
| 1.10 | 1.6、1.8、1.9 | [作業中 #795](https://github.com/YUKIKEDA/UVLAS/issues/795) | [J1の同一試行点](../../core/coupled/test_static_j1.cpp)で迎角0度と±1度の残差・仮想仕事と棄却後の再試行を検証。[全翼の陰的循環と空力接線](../../core/aero/test_wing_tangent.cpp)を独立に検証。構造と空力の接線を結合し、循環2列を明示した小系、216自由行と反力の両側差分を照合。[再始動GMRES](../../core/numeric/test_gmres.cpp)は2語で補正を保持し原残差で検証。CI未合格 |
| 1.11 | 1.1、1.10 | [作業中 #807](https://github.com/YUKIKEDA/UVLAS/issues/807) | [内部の静的平衡](../../core/coupled/test_static_newton.cpp)で支持反力と翼端変位を検証。[厚さ20 mmの平板](../../core/io/test_static_plate.cpp)で迎角0度・±1度の変位、支持反力、合力、モーメントを検証。[Linuxの統合試験](https://github.com/YUKIKEDA/UVLAS/pull/823)で±1度の揚力は±1.45942 N、翼端変位は±2.10010 mm。[共通の実行処理](../../core/io/static_execution.cpp)で成分別の尺度と停止条件、計時と外反復上限を適用。後流刻み0.5秒を明示し、[CLIとPython](../verification/G1/public-input.md)で全3条件の観測・停止理由が一致。対象CI未合格 |
| 1.12 | 1.11、2.1 | 待ち | 構造、空力、求積、後流を個別に細分し、独立比較と合算誤差を判定 |

## G2　実構造

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 2.1 | — | [完了 #722](https://github.com/YUKIKEDA/UVLAS/actions/runs/50845532131) | [独立FEM・空力ソルバーの比較条件](../verification/G2/comparison/README.md)を固定。構造9条件、有限翼6条件を再計算。幅方向の細分で帯別揚力に最大12.13%の差があり、粗格子は精度認定に使わない |
| 2.2 | — | [完了 #729](https://github.com/YUKIKEDA/UVLAS/pull/729) | SE(3)梁の剛体運動、曲げ・ねじり、偏心慣性を[独立解](../../core/structure/test_beam.cpp)と照合。[両OSの4構成](https://github.com/YUKIKEDA/UVLAS/actions/runs/50847893002)で合格 |
| 2.3 | 1.4 | [作業中 #752](https://github.com/YUKIKEDA/UVLAS/issues/752) | [切断した曲面テーパ板](https://github.com/YUKIKEDA/UVLAS/pull/854)で物理Gramから74列を変換し、初期ひずみを持つ2層の応力と4積分量を独立解に照合。[求積点の間と表面の反転](https://github.com/YUKIKEDA/UVLAS/pull/873)を検出し、細分不足と区別。一般の変形場の積分誤差が残る |
| 2.4 | 2.2、2.3 | 待ち | 梁両側の端指定、部分接合、剛体・弾性支持で過拘束と誤接続を検出 |
| 2.5 | 1.1 | 待ち | 3入力形式から同じ曲面、材料、接続を復元し、属性不足を拒否 |
| 2.6 | 1.6、2.4 | 待ち | 組立翼の断面応力積分と力の収支、負・零・正の固有対を検査 |
| 2.7 | 2.1、2.5、2.6 | 待ち | 単体と組立翼の変形、反力、振動、応力を独立FEMと比較 |

## G3　過渡と再開

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 3.1 | — | [完了 #740](https://github.com/YUKIKEDA/UVLAS/actions/runs/50853407468) | 指定・自由輸送別に初期微分と付加質量の小系を独立に解く。[3種の後流の検証](../../core/coupled/test_startup.cpp)で独立消去解と照合 |
| 3.2 | 1.8、3.1 | [作業中 #801](https://github.com/YUKIKEDA/UVLAS/issues/801) | [二翼の放出と物質履歴](../../core/aero/test_wake.cpp)で指定・自由移流、新生点の台形と既存点のBDF2残差を照合。CI未合格 |
| 3.3a | 3.2 | [作業中 #832](https://github.com/YUKIKEDA/UVLAS/pull/832) | [二翼の過渡空力](../../core/aero/test_unsteady.cpp)、[全履歴の変分](../../core/aero/test_unsteady_tangent.cpp)、[構造を固定した自由後流](../../core/aero/test_free_wake.cpp)を検証。CI未合格 |
| 3.3b | 3.1、1.10 | [作業中 #839](https://github.com/YUKIKEDA/UVLAS/pull/839) | [固定端のPG平板](../../core/structure/test_pg_dynamics.cpp)で整合質量、物理速度の2時刻履歴、初期加速度候補と原反力の変分を照合。CI未合格 |
| 3.3c | 3.3a、3.3b | [作業中 #811](https://github.com/YUKIKEDA/UVLAS/issues/811) | [移動格子と荷重](../../core/coupled/test_pg_motion.cpp)で位置・速度、仮想仕事、荷重の方向微分を検証。CI未合格 |
| 3.3d | 3.3c | [作業中 #844](https://github.com/YUKIKEDA/UVLAS/pull/844) | [連成残差と方向微分](../../core/coupled/test_transient_j1.cpp)で自由後流の同時摂動、指定後流の2刻みを検証。CI未合格 |
| 3.3e | 3.3c、3.1 | [作業中 #847](https://github.com/YUKIKEDA/UVLAS/pull/847) | 初期循環ゼロの空後流で付加質量を含む439未知量の加速度・循環微分・反力を独立積分と照合。CI未合格 |
| 3.3f | 3.3d | [作業中 #811](https://github.com/YUKIKEDA/UVLAS/issues/811) | [強連成Newton反復](../../core/coupled/transient_newton.cpp)で変位・後流位置を同時に更新。微小突風、後流2刻み、予算切れ後の再試行、厳密な内力・接線と射影誤差上限を照合。[軸別の輸送残差](https://github.com/YUKIKEDA/UVLAS/pull/945)を放出直後と後続の点で判定。関連試験10件が合格。[輸送尺度を一軸ずつ変更](https://github.com/YUKIKEDA/UVLAS/pull/954)すると両入口で全6通りの再開を拒否。CI未合格 |
| 3.3g | 3.3d、3.3e | [作業中 #811](https://github.com/YUKIKEDA/UVLAS/issues/811) | [端点の物理加速度と支持反力](../../core/coupled/test_recovery_j1.cpp)を回復。3時刻の循環微分、支持反力の符号と速度の離散微分との差を照合。CI未合格 |
| 3.3 | 3.3e、3.3f、3.3g | [作業中 #811](https://github.com/YUKIKEDA/UVLAS/issues/811) | [予測から反復・受理まで](https://github.com/YUKIKEDA/UVLAS/pull/853)を指定・自由後流で2刻み実行。突風の符号を変え、未収束時の親の不変性と再試行を検証。規定運動と不連続イベントの照合が残る |
| 3.4a | 1.5 | [作業中 #831](https://github.com/YUKIKEDA/UVLAS/pull/831) | [保存前後の消費時間と総反復数](../../core/numeric/test_execution.cpp)を検証。[Newton反復](../../core/coupled/test_advance_j1.cpp)では失敗した補正も通算。CI未合格 |
| 3.4b | 1.1d | [作業中 #825](https://github.com/YUKIKEDA/UVLAS/issues/825) | [共通形式と3レコード](../../core/io/test_checkpoint_fields.cpp)を検証。[固定刻みJ1の7群](../specs/foundation/j1-fixed-fingerprint-fields.md)を実入力から計算。[別プロセス](../../core/coupled/endpoint_process.py)で原本の空白1バイトと将来の荷重変更を拒否。初期摂動の有無に応じて303数量と279数量の[SI変換条件](../../core/io/checkpoint_fields.cpp)を照合。外部参照、観測とイベントの検証が残る |
| 3.4c | 3.3d | [作業中 #825](https://github.com/YUKIKEDA/UVLAS/issues/825) | [構造](../../core/structure/test_pg_dynamics.cpp)と[後流](../../core/aero/test_unsteady.cpp)から[次の試行に必要な連成履歴](../../core/coupled/test_parent_replay.cpp)を復元。異なる履歴の混在を拒否。CI未合格 |
| 3.4d | 3.3g、3.4b、3.4c | [作業中 #825](https://github.com/YUKIKEDA/UVLAS/issues/825) | [履歴と強制入力10件](../../core/io/stencil_chunks.cpp)、[物理出力105件](../../core/io/test_endpoint_chunks.cpp)、[実行予算と端点との対応2件](../../core/io/execution_chunk.cpp)、[実行環境1件](../../core/io/environment_chunk.cpp)を保存。[別プロセス](../../core/coupled/endpoint_process.py)で第2時刻の全記録を比較。[同時保存、途中失敗、最新番号の選択](../../core/io/test_checkpoint_manifest.cpp)をLinuxで検証。丸めやランタイムの違いを復元前に検出。Windowsでの検証が残る |
| 3.4e | 1.1d、1.6 | [作業中 #865](https://github.com/YUKIKEDA/UVLAS/issues/865) | [シェル初期場](../../core/structure/test_pg_initial.cpp)の全係数、[固定支持と接合](../../core/structure/test_pg_chart.cpp)、[指定点](https://github.com/YUKIKEDA/UVLAS/pull/868)を照合。2シェルの順序変更、欠落、重複を検査。CI未合格 |
| 3.4f | 1.11、3.4e | [作業中 #869](https://github.com/YUKIKEDA/UVLAS/issues/869) | [指定後流1区間](../../core/coupled/test_static_newton.cpp)で迎角0度・±1度の平衡から循環を引き継ぐ。後縁と下流端の位置、摂動後の非貫通、判定不能と入力矛盾の区別を照合。CI未合格 |
| 3.4g | 3.3e、3.4f | 作業中 | [指定後流の2区間](../../core/coupled/test_static_j1.cpp)で全長を保った分割後の合力と方向微分を照合。[3区間](../../core/coupled/test_static_newton.cpp)で定常時の速度ゼロ、摂動後の付着点速度と年齢差分を検証。[先頭区間の微分](https://github.com/YUKIKEDA/UVLAS/pull/879)と[継承した循環による荷重](https://github.com/YUKIKEDA/UVLAS/pull/884)を照合。[2区間の初期加速度・循環微分・反力](https://github.com/YUKIKEDA/UVLAS/pull/886)を独立積分と照合。静荷重時の循環と支持反力も確認。始動誤差、Caseへの接続が残る |
| 3.4h | 3.2、3.3e、3.4e | 作業中 | [指定・自由移流の始動と再開](#物質後流の始動と再開)。指定移流は両入口の再開まで一致。[自由移流](https://github.com/YUKIKEDA/UVLAS/pull/943)は迎角0度で両入口の連続実行と再開が一致。+1度は両入口で4刻みを完走し、第2・第4刻みとも116ファイルが一致 |
| 3.4 | 1.1、3.4a、3.4d、3.4g、3.4h | [作業中 #825](https://github.com/YUKIKEDA/UVLAS/issues/825) | [ファイルCase](../../core/io/test_case_restart.cpp)と[Python辞書](../../core/app/test_case_restart.py)で取得時の根から指定番号を読み、宣言とチャンクを照合。[過渡Caseの残り時間・反復数と環境](../../core/io/j1_checkpoint.cpp)を照合し、別に準備した連成入力から再開。[元のCaseと移動した保存先](../../core/coupled/test_endpoint_history.cpp)でも次の時刻が連続実行と一致。[2列の翼の過渡Case](https://github.com/YUKIKEDA/UVLAS/pull/912)を別プロセスで第2刻みから再開。第4刻みの構造と後流が連続実行とバイト単位で一致。保存世代の削除と異環境の検証が残る |
| 3.5 | 3.3、3.4 | 作業中 | [Linuxの再開](https://github.com/YUKIKEDA/UVLAS/pull/917)で第2刻み以降のCSVを連続実行と照合。迎角+1度の初回GMRESは[構造計算の再利用](https://github.com/YUKIKEDA/UVLAS/pull/911)で500.03秒から70.90秒に短縮（並行負荷あり）。[慣性の有理数演算](https://github.com/YUKIKEDA/UVLAS/pull/915)は初回109行が一致しCPU時間22.77秒から1.61秒に短縮。[非ゼロ応答の保存量](https://github.com/YUKIKEDA/UVLAS/pull/925)は第2刻みで最低36,938,455バイト。1 MiBの一時領域には収まらず、[上限と復元処理の修正後](https://github.com/YUKIKEDA/UVLAS/pull/922)に別試験で512 MiBを与え、第2・第4刻みを保存。[128 MiBのCase](https://github.com/YUKIKEDA/UVLAS/pull/930)でも第1刻みを保存。16 MiBでの最大常駐量は[構造準備前の判定](https://github.com/YUKIKEDA/UVLAS/pull/933)で42,016 KiBから6,092 KiB以下に低下。[迎角+1度の再開](../verification/G3/loaded-interval-linux.md)で両入口のCSVは104,713バイト一致。[自由移流の迎角+1度](../verification/G3/free-interval-linux.md)では104,723バイトが一致。試行棄却時の全履歴・出力は未照合 |
| 3.6 | 2.7、3.5 | 待ち | 時間、空間、後流長を独立に細分し、散逸・仕事と時系列誤差を判定 |

## G4　フラッタ

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 4.1 | — | [完了 #739](https://github.com/YUKIKEDA/UVLAS/actions/runs/50853397885) | 既知スペクトルで近接モード、静的分岐、探索漏れを検出。[既知の全根との比較](../../core/numeric/test_known_spectrum.cpp)で96根中24根しか返さない例を拒否 |
| 4.2 | 3.3d、3.3f | 作業中 | [固定年齢窓の全履歴と固有対](#固定年齢窓の全履歴と固有対)で、非ゼロ揚力の一歩を中央差分と照合。[現在と前時刻の位置・速度](https://github.com/YUKIKEDA/UVLAS/blob/32ac61dc3b30f2f65e8cd4737bb6dc2d0cc66dfc/docs/verification/G4/mass-mac.md)で元のPG拘束式を照合。[両時刻の非貫通条件](https://github.com/YUKIKEDA/UVLAS/blob/5eb81de29387e72a81262cc33b8e428f57c30120/core/io/flutter_mode.cpp)の上限を新規探索と[全試行の復元](https://github.com/YUKIKEDA/UVLAS/blob/d66d6e3d75760fc87f6ce5abd7d4125761ade2b7/docs/verification/G4/flutter-directory.md)に適用。合成候補で現在・前時刻の循環の違反を個別に拒否。[迎角+1度、6 m/sの2候補](https://github.com/YUKIKEDA/UVLAS/blob/76917adc0cacaf8239dbdd4d3f7a535e80308c66/docs/verification/G4/mass-mac.md)は検査追加前後で数値記録が一致。残り2風速の検証、寄生根の除外、物理モードの認定が残る |
| 4.3 | 3.3、4.1、4.2 | 作業中 | [探索順序](https://github.com/YUKIKEDA/UVLAS/pull/998)と[接線予測](https://github.com/YUKIKEDA/UVLAS/pull/1003)を[専用Caseで統合](https://github.com/YUKIKEDA/UVLAS/pull/1006)。迎角0度で上端8 m/s、1度で6→7 m/sの平衡を確認。[弧長方程式を加えた試験](https://github.com/YUKIKEDA/UVLAS/pull/1009)では迎角1度で4反復、7.000001469 m/sに補正。[指定風速で再補正](https://github.com/YUKIKEDA/UVLAS/pull/1012)し、迎角1度でも6→7→8 m/sの平衡と履歴を通算16反復で確認。[揚力がある1面の平衡](https://github.com/YUKIKEDA/UVLAS/pull/1015)は状態微分の229行が独立。限界点の自動検出は未確認。[質量内積による対応](https://github.com/YUKIKEDA/UVLAS/pull/1000)は複素2モードで検査。[平衡の正則性、モード対応と部分空間角を探索に組み込んだ](https://github.com/YUKIKEDA/UVLAS/pull/1017)。2面・後流2年齢の6 m/sで状態微分の行ランク236を確認。[端点荷重と符号が確定した区間を保持](https://github.com/YUKIKEDA/UVLAS/pull/1022)。既知の2モードで9〜12、12〜15 m/sの両区間を確認。実翼のモード対応と成長率の不確かさは未認定 |
| 4.4 | 3.5、4.3 | 作業中 | [キュー](https://github.com/YUKIKEDA/UVLAS/pull/1022)は全中断位置から、[既知の2モード](https://github.com/YUKIKEDA/UVLAS/pull/1023)は14か所から再開。迎角+1度の平衡は通算16反復で連続実行と全バイト一致。[実際の固有対で3点を保存](https://github.com/YUKIKEDA/UVLAS/blob/4e00fe7a54794bf6461162094436822b740bd851/docs/verification/G4/flutter-directory.md)。6 m/sからのPython再開、7 m/sからのCLI再開、CLIとPythonの連続実行で8 m/sまでの出力が一致。[既知の共役対を群として追う試験](https://github.com/YUKIKEDA/UVLAS/blob/6247ec704d5955b15ea7b1bff4adde71759def3e/docs/verification/G4/critical-intervals.md)は連続実行と3通りの復元で6〜7 m/sの区間が一致。[個別モードの保存と復元](https://github.com/YUKIKEDA/UVLAS/blob/2616643e9e8866a63de9ad147135b5f8c9fbfb06/docs/verification/G4/flutter-scan-chunk.md)で適格性と総不確かさを再照合。実翼は全域が未解決で、臨界区間を含む再開の検証が残る |
| 4.5 | 3.6、4.4 | 待ち | 臨界速度、周波数、成長率を過渡で照合し、精度認定条件を固定 |

### 固定年齢窓の全履歴と固有対

4.2の検証を分けて示す。表の各行は上の77件に重ねて加算しない。

| 確認すること | 到達点 | 残り |
|---|---|---|
| ① 後流の履歴を含む一歩を微分できるか | [成長する後流](https://github.com/YUKIKEDA/UVLAS/pull/882)を直接摂動と照合。循環の絶対差は6.521×10⁻⁷、変位・速度の相対差は1.430×10⁻⁶と1.792×10⁻⁶ | 過渡精度の認定は3.6 |
| ② 同じ定常点で繰り返し作用させられるか | [閉端の退役と履歴の移動](https://github.com/YUKIKEDA/UVLAS/pull/929)、[全履歴の二歩](https://github.com/YUKIKEDA/UVLAS/pull/946)、[移動前後で異なる尺度](https://github.com/YUKIKEDA/UVLAS/pull/951)を検査 | 速度ごとの定常枝を接続 |
| ③ 揚力のある翼で非線形計算と一致するか | [鉛直力0.314 N](https://github.com/YUKIKEDA/UVLAS/pull/948)の[全892成分](https://github.com/YUKIKEDA/UVLAS/pull/952)のうち一方向で、[中央差分](https://github.com/YUKIKEDA/UVLAS/pull/956)との変位差は約8.21×10⁻¹⁵ m。[尺度変換](https://github.com/YUKIKEDA/UVLAS/pull/955)を含めた[211項目](https://github.com/YUKIKEDA/UVLAS/pull/958)も合格 | 速度・刻みと方向を広げ、作用全体の成分別誤差を評価 |
| ④ 固有対を元の物理量で検査できるか | [既知の小行列で左右の候補を検査](https://github.com/YUKIKEDA/UVLAS/pull/959)。5ケース94項目が合格。[既知の8次系](https://github.com/YUKIKEDA/UVLAS/pull/960)で絶対値の大きい共役対を抽出。[J1を候補抽出器に渡す実作用](https://github.com/YUKIKEDA/UVLAS/pull/961)で892成分を照合。[物理単位への復元と再検査](https://github.com/YUKIKEDA/UVLAS/pull/968)は既知の系で共役の両方を確認 | J1の随伴作用、元残差と非貫通条件、モードの識別と探索範囲の認定 |
| ⑤ 揚力のある翼で候補を抽出できるか | [反復上限1](https://github.com/YUKIKEDA/UVLAS/pull/963)では探索空間3、8とも収束0件。[探索空間8、上限6](https://github.com/YUKIKEDA/UVLAS/pull/971)で5反復24作用により1候補を抽出し、共役を補った。元の作用を実部と虚部に各1回適用。観測残差1.22×10⁻¹⁴（再抽出と検査で660.523秒）。構造側を初期方向にしても近い候補を確認（残差5.67×10⁻¹³） | 正規化、位相、探索範囲を認定 |
| ⑥ 製品Caseから候補まで進めるか | [過渡Caseの2面・2区間](https://github.com/YUKIKEDA/UVLAS/pull/972)で平衡5反復、全908成分を照合。[元の式で履歴と端点を同時に評価](https://github.com/YUKIKEDA/UVLAS/pull/987)し、6反復29作用で1候補と共役を取得（1,092.079秒）。[6、8 m/sの2点](https://github.com/YUKIKEDA/UVLAS/pull/995)とも6反復、合計58作用 | 平衡枝の継続とモードの対応付け |
| ⑦ 作用自体の誤差を全成分で抑えられるか | [1面で原系229列](https://github.com/YUKIKEDA/UVLAS/pull/988)、[2面で236列](https://github.com/YUKIKEDA/UVLAS/pull/997)を照合。[1列ずつ取り込む方式](https://github.com/YUKIKEDA/UVLAS/pull/1010)で[最大常駐量が295,504から114,128 KiBに減少](https://github.com/YUKIKEDA/UVLAS/pull/1014)。[固定した空力解を再利用](https://github.com/YUKIKEDA/UVLAS/pull/1020)し、236列で正負2方向の全908成分の誤差を検査（969.373秒、111,508 KiB） | 誤った固有対を実部・虚部の検査後に棄却。抽出した候補の原固有残差と、成長率・角周波数の主値を確認する。 |
| ⑧ CLIとPythonでどこまで進むか | [グラム行列の上下限で角度を判定](https://github.com/YUKIKEDA/UVLAS/blob/f930de25945b541f732a653004908995f7a04e64/docs/verification/G4/subspace-angle.md)し、7 m/sでの停止を解消。[8 m/sまでの累計](https://github.com/YUKIKEDA/UVLAS/blob/4e00fe7a54794bf6461162094436822b740bd851/docs/verification/G4/flutter-directory.md)はCLI連続3,558秒、Python連続4,080秒、Python再開3,537秒、CLI再開3,558秒。8ファイルと7指紋、通算14反復、最終出力が一致。[6個の乗数と12区間を独立に照合](https://github.com/YUKIKEDA/UVLAS/blob/bb0e368f2a6f69f36a4b1161cf92b6af9e076b5e/docs/verification/G4/refinement/README.md) | 保持時間0.5秒。後流を切り捨てない例が残る。[6 m/sの2候補の検査](https://github.com/YUKIKEDA/UVLAS/blob/f930de25945b541f732a653004908995f7a04e64/docs/verification/G4/saved-pair-check.md)は586.71→395.36 CPU秒（各1回）。全探索の短縮率は未測定 |
| ⑨ フラッタ専用Caseの指定を使えるか | [8 m/sの平衡と一作用](https://github.com/YUKIKEDA/UVLAS/pull/985)を過渡Caseと照合。[抽出条件](https://github.com/YUKIKEDA/UVLAS/pull/989)と[11種類の物理尺度](https://github.com/YUKIKEDA/UVLAS/pull/991)を全908成分に展開。作用上限と再試行の19項目、未認定の成分がある場合の停止など11項目に合格。[専用Caseの8 m/s](https://github.com/YUKIKEDA/UVLAS/pull/999)で7反復32作用、1候補と共役を取得（1,368.095秒） | 全成分の誤差を含めた物理残差を確認 |
| ⑩ 刻みを半分にしても同じモードを追えるか | [6 m/sで保持時間0.5秒を固定](https://github.com/YUKIKEDA/UVLAS/blob/0a063435ac8241f2a08a25ae31deaea94bccea35/docs/verification/G4/refinement/README.md)。刻み0.25秒と0.125秒で各2候補を保存。主値の周波数の絶対値は0.35837→0.38309 Hz、成長率差は+0.05746毎秒。製品の復元処理と取り出し後の比較が一致。荷重48端点と周波数など16区間を独立計算で照合 | [通常刻みの6→7 m/s](https://github.com/YUKIKEDA/UVLAS/blob/af9ec45379c9ab3131647306f9cadf12ca247602/docs/verification/G4/refinement/README.md)でも荷重48端点を照合。粗密間でも速度間でも4組とも変位MACの下限を満たし、対応は未確定。[位相の折り返し](https://github.com/YUKIKEDA/UVLAS/blob/f930de25945b541f732a653004908995f7a04e64/docs/verification/G4/multiplier-rates.md)を4,096通りと格子外の2例で検査。[7 m/sの2行と4行](https://github.com/YUKIKEDA/UVLAS/blob/8b9dc5817278ebd0aaa1669dbf1da0ac7dd893eb/docs/verification/G4/refinement/README.md)でも復元と別々の取り出しが一致。候補0どうしで周波数差0.02475 Hz、成長率差+0.05695毎秒。[8 m/s](https://github.com/YUKIKEDA/UVLAS/blob/76917adc0cacaf8239dbdd4d3f7a535e80308c66/docs/verification/G4/refinement/README.md)でも差は0.02478 Hz、+0.05644毎秒。8行での収束と絶対周波数の判定が残る |
| ⑪ 後流8行で計算できるか | 保持時間0.5秒を固定し、[6 m/sの静的な正則性](https://github.com/YUKIKEDA/UVLAS/blob/7bb18f0e341242f684c0b5bac4efc72f03a25cb7/docs/verification/G4/history-rank.md)は平衡と履歴の準備を含め、4行（0.125秒刻み）で304秒、8行（0.0625秒刻み）で706秒かけて確認した。各条件で1回測定した。8行の[全履歴1,028成分のうち1方向](https://github.com/YUKIKEDA/UVLAS/blob/807f6ba1ff7f51dd6c7102d4484d62022ed3fe3f/docs/verification/G4/mapping-radii.md)で元の方程式506行を確認した。[遠方の求積結果を優先して保持](https://github.com/YUKIKEDA/UVLAS/blob/0a063435ac8241f2a08a25ae31deaea94bccea35/docs/verification/G4/station-terms.md)し、同じ1方向で1,559行が一致。準備込み249秒から178秒（各1回） | [4行と8行の次数上限を1,028に統一](https://github.com/YUKIKEDA/UVLAS/blob/0a063435ac8241f2a08a25ae31deaea94bccea35/docs/verification/G4/refinement/inputs.py)して計算中。[全件保持の単点試験](https://github.com/YUKIKEDA/UVLAS/blob/f2a42b97b489ded8d9a6318a006bb47674530eb0/docs/verification/G4/quarter-history.md)では6 m/sの共役対の物理残差上界がともに5.23×10⁻¹⁵以下。4,166秒のうち候補抽出が2,666秒。3点を同じ時間で解くと上限10,800秒を1,698秒超える。[製品CLIの6 m/s](https://github.com/YUKIKEDA/UVLAS/blob/da34df7a233801c647749c65dfd851a8ba84f383/docs/verification/G4/refinement/README.md)は5反復、7,648.633秒。4行との照合は直接復元と別々の取り出しで626,604バイトが一致。[後流の係数を再利用](https://github.com/YUKIKEDA/UVLAS/blob/8281be1d37c9655ba29973a63503bfd4e7c77110/docs/verification/G4/history-rank.md)し、静的な10列の計算は17.968から8.038 CPU秒に短縮。中心と半幅が2,900項で一致。[単点の再測定](https://github.com/YUKIKEDA/UVLAS/blob/ab4f971289177ccb740851738b410541bd413b57/docs/verification/G4/quarter-history.md)では3,091.776秒。[保存を含む更新版Python](https://github.com/YUKIKEDA/UVLAS/blob/ab4f971289177ccb740851738b410541bd413b57/docs/verification/G4/refinement/README.md)は6 m/sまで3,452.295秒で、旧版CLIと7指紋と数値記録が一致した。残り7,347.705秒で7、8 m/sを試す |
| ⑫ 刻みと保持時間の影響を分けられるか | [6 m/sで0.25秒刻みを固定](https://github.com/YUKIKEDA/UVLAS/blob/4b7005c488587d964bef0556aaf191d0764928c4/docs/verification/G4/refinement/README.md)。保持時間0.5→0.75→1秒で周波数差は+3.50×10⁻⁶、+1.59×10⁻⁶ Hz。成長率差は毎秒−1.41×10⁻⁵、+5.35×10⁻⁸と逆転。3組とも独立計算で照合し、入力や出力を変えた81例を拒否 | [7 m/sでも3組を照合](https://github.com/YUKIKEDA/UVLAS/blob/691c541f5d428fb4f794da78315ded4a8c0af3f6/docs/verification/G4/refinement/README.md)。[8 m/sまで照合](https://github.com/YUKIKEDA/UVLAS/blob/8281be1d37c9655ba29973a63503bfd4e7c77110/docs/verification/G4/refinement/README.md)。成長率差は毎秒−1.05×10⁻⁵、+4.17×10⁻⁷。全3風速で各8通りの成長率差の符号が反転した。物理モードの対応が残る |

[刻みを2回半減した6 m/sの結果](https://github.com/YUKIKEDA/UVLAS/blob/da34df7a233801c647749c65dfd851a8ba84f383/docs/verification/G4/refinement/README.md)では、2、4、8行で成長率の差が毎秒+0.05746から+0.01156へ縮んだ。
最後の差も8行の成長率の絶対値の約54%ある。安定性は未認定である。
[6 m/sの抽出数を1から4へ増やす](https://github.com/YUKIKEDA/UVLAS/blob/b55a3f7a15e416b69f991f8f542aa9980d66a654/docs/verification/G4/extraction-range.md)と、約0.358 Hzに加え約0.791 Hzの共役対が得られた。
4候補とも物理残差と非貫通の検査に合格した。再検査を含め49作用、1,718.865秒。探索空間だけを16から24へ広げた場合は2候補、41作用、1,669.942秒。
[抽出停止時の診断](https://github.com/YUKIKEDA/UVLAS/blob/9a68cb92c2ec76c2ec4ee4f8f869ef371b6cd32d/docs/verification/G4/flutter-extraction.md)はCLIとPythonの初回と再開で照合した。
[翼と後流で保存量の上限を共有](https://github.com/YUKIKEDA/UVLAS/blob/3fb2fa19599c1784827e6e56545c4b692cd07a57/docs/verification/G4/history-rank.md)し、後流8行の静的な全291列を平衡の準備を含め300.855秒で検査した。
[後流の輸送](https://github.com/YUKIKEDA/UVLAS/blob/fa6294fbd809a6668845bf195c3648a59f5af6b4/docs/verification/G4/p1-interval-product.md)は4作用4,112成分が変更前と一致。後半3作用の輸送は13.138から12.389 CPU秒に短縮したが、初回の作用全体は101.952から104.955 CPU秒に増えた。
[初期方向だけを変更](https://github.com/YUKIKEDA/UVLAS/blob/ab4f971289177ccb740851738b410541bd413b57/docs/verification/G4/extraction-range.md)したときの乗数差は約3.33×10⁻¹⁵。4条件で計10候補が物理残差と非貫通の検査を通過した。
[既知の4候補から2候補を選ぶ6通り](https://github.com/YUKIKEDA/UVLAS/blob/ab4f971289177ccb740851738b410541bd413b57/docs/verification/G4/refinement/README.md)のうち、共役を確認した2組から主角で1組を識別できた。[風速間の照合](https://github.com/YUKIKEDA/UVLAS/blob/06c04d0d48b820d3f13598214d0777018cbfa4bb/docs/verification/G4/refinement/extraction.md)は既知の2候補と4候補で各4通りと16通りの荷重を確認した。実翼の保存点で検査中。追加の共役対が物理モードか寄生根かは未判定。

[後流8行の6 m/s](https://github.com/YUKIKEDA/UVLAS/blob/691c541f5d428fb4f794da78315ded4a8c0af3f6/docs/verification/G4/quarter-history.md)は再利用表の部分保持で7,459秒、全件保持で4,166秒だった。
さらに空力の輸送とPGの拘束式の積和を変更し、最初の4作用で4,112成分が変更前とバイト単位で一致した。残る69作用と製品での所要時間を確認する。

[共役関係の検査](https://github.com/YUKIKEDA/UVLAS/blob/691c541f5d428fb4f794da78315ded4a8c0af3f6/docs/verification/G4/conjugates.md)では、2、3、4行の各6、7 m/sで乗数と全履歴の右固有ベクトルの方向が共役だった。
各点の2候補を独立な2モードとしては数えない。2行では非貫通の検査を増やした後も8 m/sまで通算14反復で、全3世代の7指紋と数値記録が一致した。

[2枝の群の再開](https://github.com/YUKIKEDA/UVLAS/blob/f2a42b97b489ded8d9a6318a006bb47674530eb0/docs/verification/G4/flutter-scan-chunk.md)では、全4世代のそれぞれから残り3、2、1、0点だけを計算した。群の臨界区間と追加した延べ6世代の数値記録が連続実行と一致した。固有対と適格性の根拠は試験用である。
[CLIとPythonの停止時の出力](https://github.com/YUKIKEDA/UVLAS/blob/f2a42b97b489ded8d9a6318a006bb47674530eb0/docs/verification/G4/flutter-directory.md)で平衡枝の到達点と安定性の未解決理由を区別した。

2行と4行の試験と、4行と8行の試験に共通する[4行の結果](https://github.com/YUKIKEDA/UVLAS/blob/f2a42b97b489ded8d9a6318a006bb47674530eb0/docs/verification/G4/refinement/README.md)を照合した。
6、7、8 m/sでCLIとPythonの平衡・固有対・キュー・臨界区間が一致した。8 m/sまで通算13反復。最終世代の8ファイルはバイト単位で一致し、出力に加わった荷重72成分も保存値と一致した。抽出の次数上限が異なるため、算法の指紋は異なる。

同じ平衡で[右前処理の分解とPGの接線を再利用](https://github.com/YUKIKEDA/UVLAS/pull/965)した。論理CPUを固定し、同じ方向の正負を与えた3巡の最短時間は、統合前36.3683秒、G3の高速化を統合後24.4449秒、再利用後16.5447秒だった。892成分は3版で一致した。[荷重下の統合試験](https://github.com/YUKIKEDA/UVLAS/pull/966)では探索空間3で6作用、175.658秒、収束0件だった。別の混合方向では[PGの双対変換と反力の再構成を短縮](https://github.com/YUKIKEDA/UVLAS/pull/970)し、3巡の最短が20.2445秒から16.0965秒になった。全892成分が各巡で一致した。

[固定した後流窓で空力の値と分解を再利用](https://github.com/YUKIKEDA/UVLAS/pull/974)すると、4作用での分解が31回から1回に減った。混合入力3巡の最短が16.6439秒から12.8175秒になり、物理量と無次元量の全892成分で両語が一致した。別々に測った短縮率は合算しない。この変更だけによる速度掃引の短縮率は未計測である。

## G5　実務性能

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 5.1 | — | [完了 #738](https://github.com/YUKIKEDA/UVLAS/actions/runs/50849361101) | A5固定分割列の入力を生成し、必要な配列、同時生存量、計測点を列挙。[初版の11候補と29項目](../verification/G5/README.md)を再生成し一致。[第2版の12候補](https://github.com/YUKIKEDA/UVLAS/pull/1013)はLinuxで2回生成して一致。追加した16×5は切断前の153区画と前桁16要素。改版後のCIは未確認 |
| 5.1a | 1.1c | 作業中 | R-05の旧版は3形式とも反復前に停止し、速度比は算出不可。新実装は[外部見積もり](https://github.com/YUKIKEDA/UVLAS/pull/907)最大40,381,912 Bと[所有配列の累積](https://github.com/YUKIKEDA/UVLAS/pull/913)最大47,658,417 Bをそれぞれ64 MiB以内に制限。Linuxの両入口で18回とも5反復、5.305〜9.806秒、最大常駐量42,008 KiB。9成分のCSVが一致。1 B不足を拒否。Windows実測が残る |
| 5.2a | 5.1 | 作業中 | [最初の主翼外板](https://github.com/YUKIKEDA/UVLAS/pull/883)で128桁と8,192ビットの上限を維持し、3,120バイトの追加領域で295列の独立性を証明。CI未合格 |
| 5.2b | 5.2a | 作業中 | [主翼64枚・尾翼28枚](https://github.com/YUKIKEDA/UVLAS/pull/885)のうち初回は80枚で成功。誤った復元候補を早期に棄却し、4並列196.36秒で全92枚を検証。外板だけで拘束前に29,210列、3成分で87,630列。[各外板のCaseとSI条件](https://github.com/YUKIKEDA/UVLAS/pull/888)からせん断・高さ・8層と独立列数を全92枚で照合。4並列382.05秒。CI未合格 |
| 5.2c | 5.1、1.4 | 作業中 | [ウェブ17枚とリブ16枚](https://github.com/YUKIKEDA/UVLAS/pull/892)で外板の実下面と端面の位置・面積・幅を照合。中央面との鉛直差は0.368〜0.623 mm。CI未合格 |
| 5.2d | 5.2b、5.2c | 作業中 | [実下面を起点とする切断](https://github.com/YUKIKEDA/UVLAS/pull/896)で前後の桁を連続させリブを切り欠く。[外板92枚のCaseと偏心前桁](https://github.com/YUKIKEDA/UVLAS/pull/904)で合計1.087608045300396 kg。重心・慣性を含む22成分が独立積分とSI絶対差10⁻¹⁶未満で一致。[前桁16区間](https://github.com/YUKIKEDA/UVLAS/pull/908)の質量行列と接続候補144点を照合。[単一の構造Case](https://github.com/YUKIKEDA/UVLAS/pull/910)で外板92枚・736層を読み取り、総質量・重心・慣性テンソルが分割入力と厳密に一致。[前桁16要素と溶接15か所](https://github.com/YUKIKEDA/UVLAS/pull/914)を同じCaseから読み取った。[前桁の接着面](https://github.com/YUKIKEDA/UVLAS/pull/916)で偏心と反力を照合。[材料の照合](https://github.com/YUKIKEDA/UVLAS/pull/919)でウェブとリブ4部材の質量が独立積分と一致。曲線境界の入力が残る |
| 5.2f | 5.2b、5.2c | 作業中 | [前桁接着の補正案](#前桁接着の補正案)は実寸75 mmで4項目とも5%以内。主翼全体で境界の468本を先に選ぶ変換と、前桁自体を加えた指定運動の照合に合格。接合部を含む平衡・過渡の検査まで製品採否は保留 |
| 5.2e | 5.2d、5.2f、2.4 | 作業中 | [リブ12面と翼根の両端面](https://github.com/YUKIKEDA/UVLAS/pull/975)で位置、運動と反力の対応を検査。全厚の接合面で独立な拘束を組み、組立後の剛体運動、仮想仕事と反力を照合する |
| 5.2 | 1.6、2.4、5.2b、5.2e | 待ち | [16×5の試作](https://github.com/YUKIKEDA/UVLAS/pull/1021)は全機98,937自由度。指定変位1組での内力差は相対8.06×10⁻¹²。基準10⁻¹²に未達。[積分の比較](#全機の指定変位での比較)を経て分割を選定し、平衡の数値分解と時間・メモリを測る |
| 5.3a | 3.3a、5.1 | 作業中 | [5,000面の定常空力](https://github.com/YUKIKEDA/UVLAS/pull/875)は157.40秒、最大常駐量423,824 KiB。後流2区間で非貫通点を再計測し、53.24秒のうち遠方の後流567面が43.44秒。[遠方求積の再利用](https://github.com/YUKIKEDA/UVLAS/pull/923)で1点の最短照会は58.143秒から47.169秒、出力7,163,570バイトは一致。別計測で準備込みは115.683秒から115.938秒となり総時間の短縮は未確認 |
| 5.3b | 3.3a、5.1 | 作業中 | [3軸の評価を共用](https://github.com/YUKIKEDA/UVLAS/pull/881)し、単軸3回の出力と7,163,570バイトすべてが一致。単発測定で246.23秒から80.11秒、最大常駐量は52,568 KiBから70,996 KiB。別CPUで一部同時に実行したため時間は参考値。CI未合格 |
| 5.3 | 3.3、5.3a、5.3b | 待ち | A5-05で認定した保持時間の全後流で、全点の速度更新、線形化、反復と再試行を測定し、時間とメモリの支配項を判定 |
| 5.4 | 2.7、4.5、5.1a、5.2、5.3 | 待ち | PERF-FL-01全探索を12時間・48 GiB以内で完走し、精度と並列再現性を確認 |

### 前桁接着の補正案

5.2fの判定を分けて示す。幅4 mmの上面を主翼の前桁全長で接着し、剛な断面が梁の曲げとねじりに追従する条件を維持する。下表は77件の内数である。

| 判定 | 結果 | 根拠と次の作業 |
|---|---|---|
| ① 現行の接合で曲げとねじりを保てるか | 不可 | [支持前に102自由度から22自由度へ減少](https://github.com/YUKIKEDA/UVLAS/pull/918)。全16要素で曲げとねじりを拘束 |
| ② 補正した接着面で質量・仕事・接線が整合するか | 局所試験で一致 | [平板](https://github.com/YUKIKEDA/UVLAS/pull/921)と[曲面8層](https://github.com/YUKIKEDA/UVLAS/pull/924)を検査。初回の求積差は許容の23.48倍。幅方向12点で4状態・3方向を照合 |
| ③ 補正の幅を固定できるか | 見送り | [外板32区画と前桁17節点](https://github.com/YUKIKEDA/UVLAS/pull/927)で9,920列と102増分を保持。[支持後29,919自由度](https://github.com/YUKIKEDA/UVLAS/pull/931)。外板を144方向で緩和すると、補正幅によりねじり剛性が16.9%変化 |
| ④ 変分延長で自由度と連成項を保てるか | 部分確認 | [重複48列](https://github.com/YUKIKEDA/UVLAS/pull/936)を特定。翼根固定時は18,831〜20,556自由度。[前桁全102方向](https://github.com/YUKIKEDA/UVLAS/pull/939)と[306自由度で全6組](https://github.com/YUKIKEDA/UVLAS/pull/942)の仕事・接線を照合 |
| ⑤ 小片の独立参照が収束するか | 分割変更で1%以内 | [初回](https://github.com/YUKIKEDA/UVLAS/pull/944)は変位が未収束。面内分割は[最大89,472自由度](https://github.com/YUKIKEDA/UVLAS/pull/947)。中間の面内分割で各層の厚さ方向を一次から二次へ変更 |
| ⑥ PGと補助場を併用して剛性・変位が参照と5%以内で一致するか | 小片で4項目が基準内 | [初回](https://github.com/YUKIKEDA/UVLAS/pull/947)の曲げ剛性差7.79%は、[8条件の比較](https://github.com/YUKIKEDA/UVLAS/pull/949)後に[接着域の内部で翼弦方向の変形を許す](https://github.com/YUKIKEDA/UVLAS/pull/950)と6.16%。[両方向の二分](https://github.com/YUKIKEDA/UVLAS/pull/953)で3,321自由度。剛性差・変位差はねじり1.19%・0.19%、曲げ3.25%・0.66% |
| ⑦ 全翼で補正を採用できるか | 検証中 | 主翼外板と前桁で密行列1枚18.0〜19.3 GiBの試算。補助場同士の疎なブロックは数値部分だけで最大約107 MiB。[主翼16区間で37,728自由度](https://github.com/YUKIKEDA/UVLAS/pull/957)の組立15.99秒。質量・仕事・接線を投影して照合。この試験のPGは48成分。全列と数値変換の判定は次の表に示す |

#### 主翼64区画の検証範囲

[全PGの作用と拘束](https://github.com/YUKIKEDA/UVLAS/pull/962)は、拘束を課す前と後で対象が異なる。以下の成分数は同じ主翼の異なる検査に使ったもので、互いに加算しない。

| 対象 | 成分数 | 確認したこと |
|---|---:|---|
| 拘束前のPG全列を含む局所作用 | 98,640 | 2,138,112点で質量・仕事・接線・対流慣性を直接計算と照合し、意図的な欠落9件を検出。独立列の抽出692.79秒、局所作用と比較43.45秒 |
| 拘束に適合する指定運動 | 37,920 | PGは240成分。運動エネルギーの時間微分と慣性力の仕事率が一致。対流項を省くと差が許容値の121,867倍 |
| 翼根固定後の独立自由度 | 50,892 | 整数消去で全64区画の拘束ランク15,916を確定。PG 13,212、補助場37,584、前桁96。数値変換の採否は次の行を参照 |
| 局所的な変形をつなぐ数値変換 | 50,892 | 変換の条件数57.59、元の拘束の最大絶対残差1.25×10⁻¹²。質量・仕事・接線を照合できたが、拘束式の行順序を逆にすると全体の変形空間が変わった。最大主角の正弦が少なくとも約0.20となり、[この変換は不採用](https://github.com/YUKIKEDA/UVLAS/pull/964) |
| 共通の多項式で区間をつなぐ数値変換 | 50,892 | 局所では行順を逆にしても最大主角の正弦が9.75×10⁻¹⁰以下。全翼では下限が5.17×10⁻⁶で基準の約5.17倍。直交化後の拘束残差も3.07×10⁻⁷で上限10⁻⁹を超え、[この変換も不採用](https://github.com/YUKIKEDA/UVLAS/pull/967) |
| 境界で独立な468本を全翼で先に選ぶ数値変換 | 50,892 | [並べ替えと指定運動3群の照合に合格](https://github.com/YUKIKEDA/UVLAS/pull/969)。最大主角の正弦は2.27×10⁻⁹以下、拘束残差は9.39×10⁻¹²以下。質量・仕事・接線などの差は許容値の最大0.00768倍。変換の格納量は116,159,232バイト |

[前桁16要素の弾性と慣性](https://github.com/YUKIKEDA/UVLAS/pull/973)は、前桁単独と外板との合算の両方で指定運動の照合に合格した。前桁は0.340617 kg、外板を加えると0.917380 kg。A5-04の4×25 mm矩形前桁に限り、2方向の有効せん断面積を各 $5A/6$（約83.333 mm²）とする。

#### ウェブ・リブと外板の接合

5.2eの検査を分けて示す。すべての接合面で変位を一致させ、接する部材の内部まで拘束が及ばないことを確認する。

| 判定 | 結果 | 根拠と次の作業 |
|---|---|---|
| 接合する位置と固定範囲 | [対応を確認](https://github.com/YUKIKEDA/UVLAS/pull/975) | 前桁とリブの切り欠き両側計6面はリブ厚0.8 mm、全深さ25 mmで接着し、上縁と同じ翼幅位置の梁断面に偏心を保ってつなぐ。後桁ウェブの翼根は両端面を全面固定する |
| 外板実下面への直接接続 | [不採用](https://github.com/YUKIKEDA/UVLAS/pull/978) | 平面のPGで上端を外板実下面に直接つなぐと、接するセル内部まで変形が決まる |
| 中央リブの三面の補正 | [検証中](https://github.com/YUKIKEDA/UVLAS/pull/980) | 直接接着で3本に減った内部変形を224本保持。指定運動で質量・仕事・接線を照合。面内6点則では質量の正定値を確認できず、11点則でも条件数は約4.3×10¹⁶。両者の接線の差は約2% |
| 前桁の回転と後桁の固定 | [指定運動で両立](https://github.com/YUKIKEDA/UVLAS/pull/986) | [全翼弦へ梁の運動を延ばす試作](https://github.com/YUKIKEDA/UVLAS/pull/983)では前桁の第1要素が回転できない。第1区間だけ延長方法を変え、固定と曲げ・ねじりを両立 |
| 翼根の固定線で増える拘束数 | [201本](https://github.com/YUKIKEDA/UVLAS/pull/990) | 各方向でPG43本と補助場28本から重複4本を除く。外板と前桁は50,892自由度から50,691自由度へ減る。ウェブとリブの内部は含まない |
| 後桁ウェブとリブ内部の変形 | [主翼70,809自由度](https://github.com/YUKIKEDA/UVLAS/pull/1001) | 縦材39区画、29継ぎ目で内部20,118自由度を追加。主翼質量1.022325953 kg。[縦材内部の質量、仕事と接線](https://github.com/YUKIKEDA/UVLAS/pull/1004)を照合。前桁直後の短い区画で質量行列の条件数に課題が残る |
| 三部材の接続と全体の釣り合い | 未認定 | [固定後の外板64区画](https://github.com/YUKIKEDA/UVLAS/pull/992)で処理順を変えて変換を検査。[前桁16要素を加えた試作](https://github.com/YUKIKEDA/UVLAS/pull/996)は合計0.917380 kg。指定運動で質量、仕事と接線が基準内。外板の再計算で1,392領域中19領域にビット差が残る。[ウェブ・リブを含む主翼](https://github.com/YUKIKEDA/UVLAS/pull/1007)で指定運動の質量、仕事と接線を照合。平衡解と過渡解を確認してから採否を決める |

局所作用の成分数を実務モデルの自由度とみなさない。

### 全機の指定変位での比較

5.2の分割候補は主翼16×5、全機質量1.087608 kg。面内8点での質量と接線は求積不足のため認定に使わない。
尾翼の3方向は16点と18点で合格。[主翼80区画の局所24列](https://github.com/YUKIKEDA/UVLAS/blob/344772f342993772f3adca7edd29cdd8342966d9/docs/verification/G5/aircraft-five-jets-rd/README.md)と[前桁の96列](https://github.com/YUKIKEDA/UVLAS/blob/344772f342993772f3adca7edd29cdd8342966d9/docs/verification/G5/aircraft-five-jet-spar-rd/README.md)を照合し、[後桁前面で4領域を分割](https://github.com/YUKIKEDA/UVLAS/blob/344772f342993772f3adca7edd29cdd8342966d9/docs/verification/G5/aircraft-five-jet-bond-rd/README.md)した。
[ウェブとリブを含む主翼84,051成分](https://github.com/YUKIKEDA/UVLAS/blob/344772f342993772f3adca7edd29cdd8342966d9/docs/verification/G5/aircraft-five-jet-web-rd/README.md)での内力の相対差は1.23×10⁻¹⁶だったが、縦材には同じ求積点を使った。

| 全機で求積点数を変えた試験 | 内力の相対差 | ひずみエネルギーの相対差 | 判定と費用 |
|---|---:|---:|---|
| [尾翼を加えた全機の指定変位1組](https://github.com/YUKIKEDA/UVLAS/blob/a5c80c6035672f4e19e568eb20849d406cdd2c83/docs/verification/G5/aircraft-five-jet-tail-rd/README.md) | 2.50% | 0.232% | 基準は両方とも10⁻¹² |
| [外板のセル境界で積分領域を分割](https://github.com/YUKIKEDA/UVLAS/blob/bc5f5a64858081eae97ec6f20c8f339152cafd66/docs/verification/G5/aircraft-five-jet-partition-rd/README.md) | 2.95% | 0.291% | リブ単独の内力差は6.60%。[分割後の5項目の経過時間の合計](https://github.com/YUKIKEDA/UVLAS/blob/bc5f5a64858081eae97ec6f20c8f339152cafd66/docs/verification/G5/aircraft-five-jet-partition-rd/cost.md)の約74%をウェブとリブが占めた |
| [縦材44区画の積分を分離し、区分を見直した](https://github.com/YUKIKEDA/UVLAS/blob/2e16a093f03b5fd4c88f7105f20a4fd2694f10e6/docs/verification/G5/aircraft-five-jet-moment-rd/README.md) | 2.27×10⁻⁷ | 4.75×10⁻⁹ | 両方とも未達。縦材の各過程の経過時間の合計は前回1,899秒（勾配の照合を含む）、今回599秒。全機の平衡計算は未測定 |
| [ウェブの翼根で固定条件が変わる位置とリブ内部の区切りを反映](https://github.com/YUKIKEDA/UVLAS/blob/d894bcc0c5b2bd7c9fa523bc6c96beb71f57cb25/docs/verification/G5/aircraft-five-jet-span-rd/README.md) | 8.06×10⁻¹² | 3.39×10⁻¹³ | エネルギーは基準内。リブの内力と仕事は未達。[平衡計算の準備](https://github.com/YUKIKEDA/UVLAS/blob/d894bcc0c5b2bd7c9fa523bc6c96beb71f57cb25/docs/verification/G5/aircraft-five-jet-span-rd/equilibrium.md)へ進む |

[外板の線形作用の再利用](https://github.com/YUKIKEDA/UVLAS/blob/d6ea76bd2c84f10cfe972be1ce1c2f00b11ca345/docs/verification/G5/aircraft-five-jet-reuse-rd/README.md)では、両翼553,984点の保持量は計1.24 GiB。区間ごとに処理した。
尾翼14,886成分の分解に2.58秒、荷重2本の求解に0.092秒を要した。既知変位の復元誤差は補正後、組立行列から作った荷重で1.01×10⁻¹⁰、
求積点から集めた荷重で9.56×10⁻⁸と1.15×10⁻⁷だった。後者は試作の目標1×10⁻⁸に届いていない。

[主翼の外板と前桁](https://github.com/YUKIKEDA/UVLAS/blob/85c6e4921ff589143544c17cbb877f19b08893bd/docs/verification/G5/aircraft-five-jet-border-rd/README.md)では、61,623成分のうち全区間に共通する3,507成分を最後に解いた。
消去と分解に45.97秒、荷重2本の求解と復元に0.47秒を要した。指定変位での内力の相対差は最大8.86×10⁻¹⁶だった。
一方、係数の復元誤差は16点で0.223、18点で0.195と目標1×10⁻⁸を超えた。16点の荷重ではPGと補助場の誤差が互いに打ち消し合い、
実上面の変位の相対差は3.89×10⁻⁹に収まった。応力や接合力の精度は未確認。ウェブとリブを含む全機の平衡はまだ解いていない。

[後桁ウェブとリブの内部22,428成分](https://github.com/YUKIKEDA/UVLAS/blob/4df3d62ea5f98aa591695f32e56822b3b4e43551/docs/verification/G5/aircraft-five-jet-inner-rd/README.md)も正定値分解に成功した。
荷重に対する相対残差は6.98×10⁻¹⁶以下。係数の復元誤差は16点で1.36×10⁻⁶、18点で0.00322となり、両方とも目標を超えた。
リブ内部の内力は18点との相対差が1.71×10⁻¹²で未達。外板と前桁につながる境界の寄与は含まない。

[主翼84,051成分の接続](https://github.com/YUKIKEDA/UVLAS/blob/6347fa38518f07cd50edb7948c294843fc7772b9/docs/verification/G5/aircraft-five-jet-junction-rd/README.md)では、
16点同士の内力差は4.67×10⁻¹⁶、18点との内力差は8.06×10⁻¹²だった。
18点との仕事の差は主翼全体で3.44×10⁻¹³だが、リブの交差項では1.24×10⁻⁸に達する。
リブの171組のうち43組は、外板とは別の区間の前桁節点も使う。

[主翼と尾翼の全98,937成分](https://github.com/YUKIKEDA/UVLAS/blob/93d4cf74daea8c26b6309d3049c4ebe9bc7f07c7/docs/verification/G5/aircraft-five-jet-front-rd/README.md)を、基準配置の剛性と既知の変位から求めた荷重で照合した。
主翼の求解は残差検査を含め245.53秒、最大常駐量1,226,292 KiB。尾翼の求解と変位の評価は14.40秒。
全機の相対残差は7.97×10⁻¹⁶以下だが、係数の復元誤差は16点で0.115、18点で0.0915と目標1×10⁻⁸に未達。
外板の観測点を面ごとにまとめた変位の相対差は主翼で最大1.21×10⁻⁹、尾翼で最大5.92×10⁻⁷。
この試作には実荷重での非線形平衡や空力との連成を含めていない。

### 全機の実荷重に対する線形応答

[両翼の実上面](https://github.com/YUKIKEDA/UVLAS/blob/5959271e17c7e188db06038a888322d1016b5f3b/docs/requirements/practical-acceptance-loads.md)を対象に、
[基準配置での5通り](https://github.com/YUKIKEDA/UVLAS/blob/5959271e17c7e188db06038a888322d1016b5f3b/docs/verification/G5/aircraft-five-jet-gravity-rd/README.md)を比較した。
全機の重力は鉛直方向に−10.66579 N。上向きの固定面力は主翼3.60554 N、尾翼0.68006 N。
荷重を組み立てる試験に合格した一方、求解後の全機の相対残差は5通りとも目標1×10⁻¹²を超えた。

| 荷重 | 全機の相対残差 | 主翼の最大変位（mm） | 尾翼の最大変位（mm） |
|---|---:|---:|---:|
| 重力 | 5.91×10⁻⁷ | 2.321 | 25.268 |
| 固定面力 | 7.84×10⁻⁶ | 0.955 | 26.841 |
| 法線圧力 | 8.20×10⁻⁶ | 0.955 | 26.840 |
| 重力と固定面力 | 2.44×10⁻⁷ | 1.367 | 1.573 |
| 重力と法線圧力 | 9.28×10⁻⁷ | 3.277 | 52.108 |

最大変位は実上面の観測点での試算。尾翼では翼幅の約10%に達した。圧力は変形前の法線と面積で計算しており、非線形平衡は未確認。

[荷重残差の内訳](https://github.com/YUKIKEDA/UVLAS/blob/8923e0bc17ba51869b58d5d0195d19c259a99d30/docs/verification/G5/aircraft-five-jet-residual-rd/README.md)では、主にウェブとリブの内部に残差が集中した。
拡張精度での行列積で測った最大残差は、反復改良1回で6.91×10⁻⁶から4.54×10⁻⁷に下がった。
初回の解には部材から区間に行列を組み立てる段階でも最大3.50×10⁻⁶の差があり、両方の改善が必要である。

[実上面の圧力と接線](https://github.com/YUKIKEDA/UVLAS/blob/81a23268c727de404b05f3b9a2de918b477a783d/docs/verification/G5/aircraft-five-jet-pressure-rd/README.md)を重力と法線圧力の線形応答で更新した。
拘束後の圧力荷重は主翼で0.213%、尾翼で10.48%変化した。重力応答の方向で複素数による微分と比較し、
圧力の接線の相対差は主翼2.86×10⁻¹⁴、尾翼2.42×10⁻¹⁶。内力との釣合いは未確認。

[主翼と尾翼の外板の内力](https://github.com/YUKIKEDA/UVLAS/blob/1b507761869efef2db93ea49e99d902f7a7f0b47/docs/verification/G5/aircraft-five-jet-nonlinear-rd/README.md)を全8層で計算した。
指定方向の接線、内力、仮想仕事の相対差は最大4.17×10⁻¹⁰。線形解の位置で尾翼のひずみエネルギーが75.46 Jになった。
全機の非線形平衡はまだ求めていない。

[後桁ウェブ17区画とリブ27区画](https://github.com/YUKIKEDA/UVLAS/blob/6136c7774056c82db2fd46c4f32f2584dc868c3e/docs/verification/G5/aircraft-five-jet-vertical-rd/README.md)では、全21,995,904点で内力と指定方向の接線を計算した。
部材別の寄与を含め、照合側との相対差は最大1.25×10⁻¹⁰。4プロセスのうち最長は555.29秒で、区画ごとの所要時間の合計の88%をリブが占めた。
全方向の接線を組み立てる際は、同じ鉛直線上で共通の係数を再利用する。

[全機の内力と外力](https://github.com/YUKIKEDA/UVLAS/blob/4f34113788ce92204da7ce0b09f2005aff749109/docs/verification/G5/aircraft-five-jet-balance-rd/README.md)には前桁16要素の内力と重力も含めた。
線形解の位置で残差のノルムを外力のノルムで割ると、主翼では54,109、尾翼では5,354,741だった。
[尾翼で4回補正](https://github.com/YUKIKEDA/UVLAS/blob/b198040652e557e00aaf54649ec9f13cbd5073d4/docs/verification/G5/aircraft-five-jet-newton-rd/README.md)すると7,129まで下がったが、非線形平衡には至っていない。
2回目の補正で線形残差も1.41×10⁻¹²になり、目標の10⁻¹²を超えた。以後の試行を平衡枝の確定点には使わない。

[無荷重からの3次予測と4段階の荷重](https://github.com/YUKIKEDA/UVLAS/blob/f297f286f3d03a0a5191b6549c65dcb70ffa7369/docs/verification/G5/aircraft-five-jet-predict-rd/README.md)を組み合わせ、各段階で1回ずつ補正した。
各補正の線形残差は目標以内だったが、次の荷重の予測で非線形残差が増えた。全荷重での比は26,066,819で、同じ4回の補正で7,129だった方法より大きい。
この予測を使って未収束のまま次の荷重へ進む方法は採用しない。

[尾翼の荷重を1/4に保った試験](https://github.com/YUKIKEDA/UVLAS/blob/596f7850d1bfbce21a7cca55c83ae8b7fe1036b7/docs/verification/G5/aircraft-five-jet-parent-rd/README.md)では、初回補正後の残差と外力の比は1,167だった。
2回目の補正を全量加えると67,640に増えた。2〜4回目の補正を各1/64に縮めても1,152までしか下がらなかった。
各補正で線形方程式の解法誤差がこの比に与えた寄与は3×10⁻⁸以下だった。次の荷重に進める平衡点はまだない。

[尾翼の線探索で内力の3次式を使った試験](https://github.com/YUKIKEDA/UVLAS/blob/ca750055bbbd28dcdf525265bbc4061b52446bc6/docs/verification/G5/aircraft-five-jet-cubic-rd/README.md)では、1/4荷重の26位置で直接積分と照合し、4回とも同じ補正倍率を選んだ。
2〜4回目の各8位置の評価は直接積分で61.3〜64.6秒、3次式で11.0〜11.2秒。後者には選んだ位置での再積分を含めていない。
前桁の有限回転を含む主翼には適用しない。

[最初の荷重を半減した試験](https://github.com/YUKIKEDA/UVLAS/blob/416fc22c2cb141536a3d5cdb88c35cc7278eb2df/docs/verification/G5/aircraft-five-jet-reduce-rd/README.md)では、1/8、1/16、1/32の各倍率で、最後の残差と外力の比は278、90.8、4.07×10⁻⁵だった。
1/32の最後の補正では3次式と直接積分による残差の相対差が7.03%に増えた。以後の釣合いは元の式で判定する。
[残差の尺度を変えても](https://github.com/YUKIKEDA/UVLAS/blob/b8a15410ff9c7731e13657f0ebec90032ec6d6be/docs/verification/G5/aircraft-five-jet-dual-rd/README.md)1/4での補正倍率は4回とも変わらなかった。尺度の調整はここで終えた。

[1/32の荷重でさらに3回補正](https://github.com/YUKIKEDA/UVLAS/blob/1d85775ea7ae52aacce7dd0e6d3764e0e85d529b/docs/verification/G5/aircraft-five-jet-direct-rd/README.md)すると、仮数64ビットでは残差と外力の比が1.07×10⁻⁹まで下がった。
変位だけを倍精度に丸めると2.09×10⁻⁷、力の計算も倍精度にすると1.83×10⁻⁶だった。
[同じ変位で積和の順序だけを変えたとき](https://github.com/YUKIKEDA/UVLAS/blob/610cccb680ba72393a046a7613145bcecc330231/docs/verification/G5/aircraft-five-jet-dot-rd/README.md)も、残差の差は外力の7.00×10⁻¹⁰に達した。変位を保持する精度と力を計算する精度の両方が影響する。

**尾翼の荷重を段階的に増やしている。** [1/32の荷重で変位と力を二語で保持](https://github.com/YUKIKEDA/UVLAS/blob/46f50beb16d69448d6b98a35faa4ec86b11867ff/docs/verification/G5/aircraft-five-jet-pair-rd/README.md)し、14,886成分を1回補正した。
線形残差の比は4.13×10⁻¹³、非線形残差の比は4.22×10⁻²²で、別プロセスでも再現した。変位を仮数64ビットに丸めると1.06×10⁻¹⁰に戻る。
[1/16の荷重への試行](https://github.com/YUKIKEDA/UVLAS/blob/68fd1a38a4794870230ff2cafb298ac68726f840/docs/verification/G5/aircraft-five-jet-chain-rd/continuation.md)は8補正後に相対残差2.89×10⁻⁵で棄却し、増分を半減した。
[3/64の荷重](https://github.com/YUKIKEDA/UVLAS/blob/a381a5870279058cad56dd2dac33527081c541cf/docs/verification/G5/aircraft-five-jet-chain-rd/accepted-6.md)は6補正で相対残差1.15×10⁻¹⁵となり、次の予測を含め449.76秒だった。
[3/64を経由して1/16に到達](https://github.com/YUKIKEDA/UVLAS/blob/df9d36ac15887084cfda497937695c80d5a1cc84/docs/verification/G5/aircraft-five-jet-chain-rd/accepted-8.json)。7補正で相対残差8.75×10⁻¹⁶、次の予測を含め592.63秒だった。
尾翼の1次予測では[5/64](https://github.com/YUKIKEDA/UVLAS/blob/8abc96db2b9661e3bed03634038fb8f951d4ffa2/docs/verification/G5/aircraft-five-jet-chain-rd/accepted-10.json)に8補正で到達した。相対残差は1.99×10⁻¹⁵、次の予測を含め608.50秒。[3/32](https://github.com/YUKIKEDA/UVLAS/blob/8abc96db2b9661e3bed03634038fb8f951d4ffa2/docs/verification/G5/aircraft-five-jet-chain-rd/rejected-12.json)では8補正後も相対残差が0.670で棄却し、増分を1/128に半減した。
この時点で残り118段階。12時間以内に収めるには平均約341秒以内が必要で、直近3段階はいずれも超えた。
半減後の[11/128](https://github.com/YUKIKEDA/UVLAS/blob/8abc96db2b9661e3bed03634038fb8f951d4ffa2/docs/verification/G5/aircraft-five-jet-chain-rd/accepted-11.json)は5補正、相対残差3.33×10⁻¹⁸で受理した。次の予測を含め327.58秒。
[2次予測](https://github.com/YUKIKEDA/UVLAS/blob/0283720fa061ae66ca6e4970da13a9575f3c6284/docs/verification/G5/aircraft-five-jet-curve-rd/README.md)では初期残差の比が91,533から5,740に下がった。[2次予測から5補正で1/16に直接到達](https://github.com/YUKIKEDA/UVLAS/blob/312c566d50e5ca217199681cd4a7f2fd624ca2b0/docs/verification/G5/aircraft-five-jet-curve-rd/correction.md)した。1次予測は棄却分を含め21補正、受理分だけで13補正だった。
実上面143,360点で両経路の変位差は最大3.09×10⁻²¹ m。並列度が異なるため、全荷重までの時間短縮は未確認。
[1/16から3/32までの両経路](https://github.com/YUKIKEDA/UVLAS/blob/b40b12715ca8904c2f691563416ede1beeb298e2/docs/verification/G5/aircraft-five-jet-adaptive-rd/README.md)で、尾翼実上面の最大変位は5.342 mm。1次予測は棄却分を含め26補正、2次予測は6補正。最大変位差は4.90×10⁻²¹ mだった。
1次予測の残り116段階は、直近2段階の平均330秒が続けば約10.6時間。2次予測で増分1/32を維持すると残り29段階。12時間以内に収めるには平均1,438秒以内が必要で、初回は1,505秒だった。両者の並列度と計時範囲は異なる。
幾何と求積の精度、主翼への適用、全機での受入は残る。

## G6　配布と受入

| ID | 先行 | 状態 | 完了の証拠 |
|---|---|---|---|
| 6.1 | — | [完了 #737](https://github.com/YUKIKEDA/UVLAS/actions/runs/50849339547) | S10の測定、同期、校正、入力不確かさを審査し、不足資料と取得作業を特定。[5候補21行](../verification/G6/README.md)を照合し、実験認定は保留 |
| 6.2a | 1.7c | 作業中 | [Windows Debugの6時間超過](https://github.com/YUKIKEDA/UVLAS/actions/runs/50854517911/job/156966014237)はgeometry_packet開始後。[別の実行](https://github.com/YUKIKEDA/UVLAS/actions/runs/50869489325/job/157018660141)では直前のinductionとp1_queryがスタック不足で停止。MSVC Debugの実行ファイルで16 MiBを予約し、geometry_packetは11件に分離。Linux Releaseは11件合格。[Windowsの再試験](https://github.com/YUKIKEDA/UVLAS/actions/runs/50941062914/job/157452812309)ではコンパイルで停止。名前の衝突6か所を修正し、Linuxで関連6群が合格。Windowsのビルドと両障害の再現確認が残る |
| 6.2 | 1.12、4.4、6.2a | 待ち | Windows・Linuxの新規環境でCLI・wheel・ソース導入と再開を確認し、ライセンス通知を照合 |
| 6.3 | 4.5、6.1 | 待ち | [実験参照](https://github.com/YUKIKEDA/UVLAS/pull/737)は0/5件認定。[Run 4110](https://github.com/YUKIKEDA/UVLAS/blob/826dc4242e0bfcd922560ba9ca636a4c87e53f95/docs/verification/G6/README.md)の2系列は名目時刻をそろえた995組で風速に最大0.0040112 m/sの差があり、解放時刻、支持、初期条件が不明。測定の不確かさを含む製品との照合が残る |
| 6.4 | 5.4、6.2、6.3 | 待ち | 37要求とA5全19ケースを証拠に結び、QA-09の審査結果と適用限界を記録 |
