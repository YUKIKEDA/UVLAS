# I13 連結梁の対応、I10 外部参照の棚卸しと I27 未対応の役割の検査

2026年12月15日。対象は統合版 #667 の入力と実装。製品の変更はない。

## I13　Nastran の断面量と接続端

`tests/io/fixtures/nastran-weld-v1/` の `chain.json` は要素番号の降順に並ぶ。表は要素番号と梁 ID で照合し、始端から終端へ並べ直した。位置の単位は m。GRID の y、z はすべて 0。梁の局所 x は始端から終端へ、局所 y は CBEAM の指定方向 (0, 1, 0) で、Case の両端の回転は単位行列である。

| CBEAM | PBEAM | MAT1 | Case 梁 | 始端 GRID と x | 終端 GRID と x | EA、GA、GA（N） | GJ、EI₁、EI₂（N m²） |
|---|---|---|---|---|---|---|---|
| 101 | 21 | 6 | 1 | 11、0 | 12、0.25 | 20000、8000、8000 | 12、20、20 |
| 102 | 21 | 6 | 2 | 12、0.25 | 13、0.50 | 20000、8000、8000 | 12、20、20 |
| 103 | 21 | 6 | 3 | 13、0.50 | 14、0.75 | 20000、8000、8000 | 12、20、20 |
| 104 | 22 | 7 | 4 | 14、0.75 | 15、1.00 | 40000、16000、16000 | 24、40、40 |

各断面の面積は 0.02 m²、断面二次モーメントは両軸とも 0.00002 m⁴、ねじり定数は 0.00003 m⁴。材料 6 の E、G は 1、0.4 MPa、材料 7 は 2、0.8 MPa。両材料ともポアソン比は 0.25、密度は 2.3 kg/m³ である。線密度は 0.046 kg/m。単位長さ当たりの慣性の対角成分は ρ(I₁+I₂)、ρI₁、ρI₂ の順に 0.000092、0.000046、0.000046 kg m。ねじり剛性に使う J と極断面二次モーメントを区別した。慣性と断面剛性の非対角成分はすべて 0。

GRID 12、13、14 はそれぞれ Case の接続 1、2、3 に対応する。いずれも左の梁の `first_end=end` と右の梁の `second_end=start` を結び、相対並進は 0、相対回転は単位行列。支持と荷重は Case 側の指定である。梁 1 の始端を固定し、梁 2、4 の終端を世界 x 方向へ 10、20 N で引く。軸力は順に 30、30、20、20 N。長さ 0.25 m の各梁の伸びを足した先端変位は 0.001125 m、支持反力は −30 N となる。

独立照合では、Nastran の省略指数を含む十進数を Python の Fraction で読み、両端の位置・姿勢、弧長、線密度、慣性 9 成分、剛性 36 成分、3 接続の端と相対変換を照合した。4 本とも一致した。後続 I14 は I13 完了後の 2 時間で、曲面、変厚、材料軸、剛体接続の検査に必要な独立参照と対象入力を選ぶ。

## I10　参照ファイルの役割と子参照

[取得契約](../../specs/foundation/reference-snapshot-start-contract.md)の8役割を、`src/io/reference_resolution.cpp` の `extract` と各検査関数、`src/app/validate_case.cpp` の公開入口で確認した。

| 役割 | 判定と子参照の扱い |
|---|---|
| nastran-deck | `verify_nastran_bulk_leaf` で採用カードを検査。INCLUDE は範囲外であり、参照先を開かない。 |
| nastran-sidecar | `read_mesh_sidecar` で対応表と宣言元の幾何 ID を照合。対応表内にファイル参照は置けない。 |
| gmsh-msh4.1-ascii | `prove_gmsh_mesh_leaf` を通ったメッシュは子参照なし。 |
| gmsh-sidecar | 対応表と幾何 ID を照合。別に供給する参照幾何は Case の直接参照である。 |
| observation-reference | 静的な世界座標でのシェル変位と反力の対象、瞬時値、右側の指定と観測ファイルを検査。対象外は Unsupported。 |
| reference-geometry | 外部供給の参照幾何。専用抽出器がなく Unsupported。 |
| preparation-history | 準備時の履歴。専用抽出器がなく Unsupported。 |
| initial-history | 初期履歴。専用抽出器がなく Unsupported。 |

上の 5 役割が子参照なしとなるのは書式検査に成功した場合だけである。下の 3 役割は SHA-256 を照合できても成功にしない。汎用の子参照の登録、循環、重複の検査は、試験用の抽出器が宣言を返す条件で確認した。実ファイルから子参照を取り出す製品経路は今回確認した 8 役割にはない。未対応の 3 役割は I27 で個別に試験した。

| 後続案 | 先行 | 予定 | 完了条件 |
|---|---|---|---|
| I11（既存） | I10 | 2時間 | 励振ごとに値・微分・共通時計を J1 へ渡す際の不足を特定する。 |
| I28（分解） | I27・I22 | 2時間 | 3 役割ごとに書式、子宣言の有無、パスの基点、識別子、上限、履歴の提供元を採用仕様と照合する。未決事項と次の実装・拒否試験の ID、予定、合格条件を記録する。 |

## 実行した検査

Linux Release の既存 CLI と Python 拡張で `test_static_run.py` の `test_static_chain_preparation`、`test_static_chain_run`、`test_static_chain_rejection`、`test_static_chain_frames` が合格した。静解析の試験では元の過渡入力から初期状態と時間区間を外し、静的な比較時刻と解析種別を設定する。剛性 20000 を 20001 に変えた例と、接続位置を 1 mm 変えた例は準備で拒否した。

`test_case_file_operations.py` の `test_reference_digest_precedes_role_validation`、`test_sidecar_roles_are_read_at_the_shared_case_entry`、`test_static_observation_references_across_input_routes`、`test_nastran_chain_section_dimensions_and_sources` も合格。既存の `uvlas_test_io_reference_input --rng-seed 19` は 17 例、3111 検査に合格した。CLI のビルド識別子は 3270b037d。C++ 単体試験は既存実行ファイルによる確認であり、統合版の全試験を再ビルドした結果ではない。

## I27　参照先のハッシュ不一致と未対応の役割を分ける

I10 の後続として、未対応の役割を一つずつ過渡連成 Case に指定した。Gmsh の例ではメッシュと対応表に既存の正常な入力を使った。参照先の 3 バイト `abc` の SHA-256 を Case に固定し、末尾だけを変えた `abd` と比較した。CLI の `validate`、Python の `load_case` と `case_from_dict` の 3 経路で、各条件の診断が次の宣言位置を指すことを確認した。

| 役割 | 宣言位置 | 元の内容 | 末尾を変えた内容 |
|---|---|---|---|
| reference-geometry | `/model/geometry/1/reference/file` | Unsupported | InvalidInput |
| preparation-history | `/analysis/branch/seed/history` | Unsupported | InvalidInput |
| initial-history | `/initial/file` | Unsupported | InvalidInput |

表の失敗種別は Python の値である。CLI は両条件とも終了コード 2、標準出力は空だった。元の内容では依存関係の検査が未対応であることを、末尾を変えた例ではハッシュ不一致を標準エラーで確認した。3 役割 × 2 条件 × 3 経路の全 18 通りが期待と一致した。ハッシュが合うときの拒否は、未採用のファイル形式の妥当性を保証しない。

`tests/python/test_case_file_operations.py` に試験を 1 件追加した複製を使い、Linux Release の同じ CLI と Python 拡張で全 17 件が通った。改変例でも元のバイト列を書き込むように試験側を変えると、全 3 役割でハッシュ不一致の診断を求める検査が失敗した。I28 は I22 も完了してから着手する。
