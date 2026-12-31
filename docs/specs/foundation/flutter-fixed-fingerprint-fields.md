# 固定窓フラッタの平衡と探索待ち行列を再開するときの互換条件

対象は固定支持の単層等方矩形PG板1枚と空力格子1枚を使い、自由移流の後流を一定の時間窓で切る解析である。
[指紋の計算](../../../core/io/flutter_fingerprints.cpp)には、Caseの検査、SI変換、PG基底と支持の準備を終えた速度点を渡す。
一様流には、各点の速度に合わせる前のCaseの値を使う。現在の枝と風速、弧長補正中の探索範囲、残り時間と反復数は実行状態に属する。
解析全体の風速区間、継続条件、探索の点数上限は照合する。

## 版とフィールドの順序

[共通規則](case-checkpoint-compatibility-contract.md)の外枠と[J1の基本レコード](j1-fixed-fingerprint-fields.md)の符号化を使う。
基本レコードの値は、長さを付けないキーのASCII列と次表の値を順に連結したバイト列のSHA-256である。
群の版はprecisionが2、versionが4、他が1。precisionには基本レコードの後に[数量別SI要求](public-si-requirements-contract.md)の `si-requirements-v1` を置く。
整数はリトルエンディアンの符号なし64ビット、真偽は偽0・真1。IDのうちダイジェストは32バイト。
有理数は既約分子と正の分母を十進ASCIIで別々に長さ付きで書く。倍精度は符号付きゼロを保つ。成分はXYZ順、行列は行優先とする。

| 群と基本レコードのキー | 格納順 |
|---|---|
| model `flutter-fixed-model-v1` | 板、幾何、空力面、根元境界のID、分割ID。回転9成分、原点3成分（m）、長さ（m）は有理数。弦・翼幅方向の分割数、参照形状の自由列数、3、各列の座標（m、有理数）。下記の形式で `flow`、続いて核半径（m、有理数）、下記の形式で `analysis.loads` |
| basis `j1-pg-basis-v1` | J1と同じ物理ID、開始列、列数、基底ID。基底IDは条件付けを含めて再計算し、支持の準備時と照合する |
| material `flutter-isotropic-v1` | 板、材料、層のID。層の下端と上端の無次元座標、密度（kg/m³）、ヤング率（Pa）、ポアソン比は有理数。さらに後二者の多倍長値をJ1と同じ指数と仮数で書き、層の材料軸の direction を下記の形式で続ける。角度と初期ひずみと粘性はゼロに限る |
| constraint `flutter-affine-chart-v1` | 支持ID、原拘束ID、固定ピボットを含むチャートID、自由列数と自由列番号列 |
| algorithm `flutter-fixed-algorithm-v2` | 下記の探索と解法の設定、後流の区間数、局所ランク検査の有無、弧長補正の有無と、有効な場合だけ許容差（有理数）。静的Newtonの反復上限、直線探索上限、最小歩幅（有理数）、行列式の分割上限。静的・過渡の順でGMRES再始動長と作用上限。過渡Newtonの反復上限、直線探索上限、力の許容差（N）と線形補正の配分（ともに倍精度）、行列式の分割上限と空力の探索上限 |
| precision `flutter-retained-v1` | 下記の尺度と観測、静的写像と空力の精度、J1の過渡端点の精度条件。続いて軸別輸送許容差の有無と、指定があれば台形則の位置（m）、BDF2の速度（m/s）の各3成分を倍精度で書く |
| version `flutter-fixed-version-v1` | 長さ付きASCIIの `uvlas.checkpoint/1`、`flutter_anchor_v1_`、`flutter_queue_v1`、`flutter_regular_v1_`、`flutter_point_v1_`、`flutter_scan_v1_`、`resume-budget-v1`、`execution_binding_v1`、`execution_environment_v1` |

探索と解法の設定は、`analysis` の kind、physics、intervals、step、search、branches、`analysis.wake` の model、mapping、convection、retention、`numerics` の patch、quadrature、linear、newton、eigen、wake_rows の順に書く。
尺度と観測は `numerics` の precision、scales、error_groups、続いて `observations` を書く。
これらの設定、流れ、荷重は検査済みのCaseに従い、各値を次の型番号と内容で表す。

1. 数量はSI変換後の有理数を使う。最初に円周率の指数を符号付き64ビットで書き、次に有理数を書く。度で指定した角度だけは指数1と度の有理数値を保存し、評価時に $\pi/180$ を掛ける。
2. 文字列は長さ付きUTF-8。
3. 真偽は0または1。
4. 数量以外の非負整数はその値。
5. 配列は要素数と、各要素を型番号から順に書いた列。枝、区間、尺度、観測の順を保つ。
6. オブジェクトは項目数の後にキーのASCII昇順で長さ付きキーと値を置く。説明の reason、provenance、description と記憶上限の maximum_bytes は数にも列にも含めない。

静的写像では位置、速度、接線、係数の幅を有理数で書く。P1精度は倍精度0・2語1とする。
以降は倍精度で、基底と微分の幅、速度と方向微分の幅、点・強度・半径への転置作用の幅、行列の絶対許容差、速度尺度、荷重幅、接線残差の尺度と出力幅、力と長さの尺度、力・補正・観測の相対許容差を置く。

## 照合範囲

CaseとSIの原本ダイジェストは各回の入力の組を検査するために使う。
原本ダイジェスト、ファイルの場所、出力設定、実行資源の上限は七指紋に含めない。実行予算は[単独再開の契約](standalone-resume-contract.md)に従い別に検査する。
固定窓の速度掃引では、七指紋の照合後に実行環境、残り予算、待ち行列、受理済みの全点の平衡・固有対、モードの対応、未解決の成長率の符号と臨界区間の記録を検査する。
[全点の記録](../../verification/G4/flutter-directory.md)は受理済みの点数が現在の `every_steps` の倍数になったときに保存する。再開前の受理点も数える。
既存の世代は削除せず、受理済みの点数を `every_steps` で割った商が `retain` を超えるときは `flutter.retain` で停止する。
単独再開では CLI の `--case` と `--si-requirements`、Python の `case` と `si_requirements` を明示する。
固定窓の条件は入力から読む。保存した探索の復元だけでは成長率の誤差や臨界速度を認定しない。
