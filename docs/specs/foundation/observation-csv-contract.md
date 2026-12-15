# 観測CSVの内部出力契約

[IO4-05](io-execution-adoption-specification.md#io4-05-結果)に従い、検査済みの観測値を、確定済みの試料ごとにCSVへ変換する。
`encode_observation_csv`には観測成分の定義と確定済み試料を渡す。
観測の物理評価と精度認定は呼び出し側が担う。
試料は、確定番号が厳密に増える順で渡す。
各試料には、渡した観測成分と同じ数・順序の値を含める。
試料があれば、観測成分を一つ以上渡す。

CSVはBOMなしのUTF-8とし、ヘッダーと各レコードをCRLFで終える。
確定番号の順に、各試料の観測成分を渡された順で一行ずつ書く。
空の履歴でもヘッダーを出す。
カンマ、引用符、改行を含む欄は二重引用符で囲み、欄内の二重引用符は二つ重ねる。

| 欄 | 内容 |
|---|---|
| `time_hi_s`, `time_lo_s` | 秒で表した物理時刻の二つの浮動小数点語 |
| `checkpoint`, `segment` | 確定番号と区間番号。ともに符号なし64ビット整数 |
| `observation`, `component` | 観測IDと成分番号。ともに符号なし64ビット整数 |
| `quantity`, `unit`, `basis`, `reference_point` | 観測の物理量、単位、基底、参照点。適用外の欄にも呼び出し側がその旨を表す記述を渡す |
| `layer`, `side` | 層IDと層内・層下側・層上側を表す `interior`、`lower`、`upper`。層が適用外なら層IDは空欄、`side` は `none` とする |
| `representation`, `value_hi`, `value_lo`, `radius`, `exponent2` | `binary64` または `two_word` の中心語、外向き誤差半径、2の冪の指数。`binary64` の低位語の欄は空欄とする |

整数は十進で出し、浮動小数点各語は同じbinary64値へ読み戻せる十進表現で出す。
観測値の中心は $(\mathrm{value\_hi}+\mathrm{value\_lo})\,2^{\mathrm{exponent2}}$ とし、`binary64` では高位語だけを使う。
誤差半径は $\mathrm{radius}\,2^{\mathrm{exponent2}}$ とする。
一つの界面の両側を観測する場合は、別々の層ID／面側の組を渡す。
層と面側の組、観測ID、成分番号が同じ成分定義は重複として受け付けない。

件数、ラベル長、生成するCSV全体のバイト数、共有の確保予算を検査する。
不正な入力、非有限の数値、上限超過、中断には `WriteResults` の失敗を返す。
生成に成功した場合にCSVのバイト列を返す。
ファイルへの公開やCLIからの呼び出しは、実行経路の接続時に扱う。

## 静的平板の確定値

`encode_flat_observations` は収束した静的平板の観測を、[FD-11](case-schema-fields.md#fd-11-資源出力保存) の `output.observations.observations` に並ぶ ID の順に書く。
指定した ID だけを出力し、一覧が空なら CSV ファイルを作らない。
静的平板の単独再開では `every_steps` が 1 の場合だけを扱い、他の間隔は `Unsupported` とする。
時刻と区間番号は 0 とし、確定番号は呼び出し側が指定する。
基底は世界座標系とし、参照点は元の Case の `point` または `origin` を指す JSON Pointer で識別する。
各観測の成分番号は 0 から始める。

| 観測 | 成分番号 | 軸の順序 | 物理量 | 単位 |
|---|---|---|---|---|
| 変位 | 0～2 | x、y、z | `displacement` | `m` |
| 支持反力 | 0～2 | x、y、z | `reaction_force` | `N` |
| 指定した原点まわりの反力モーメント | 3～5 | x、y、z | `reaction_moment` | `N*m` |

観測値の区間の中点を二語で表し、その二語の和を中心として両端を含む最小の binary64 半径を求める。
成分ごとに、成分全体の予算と `algebra` 群に配分した予算の両方を検査する。
`algebra` 群を別の群がまとめて扱う場合は、その代表群の予算を使う。
いずれの予算も、[FD-09](case-schema-fields.md#fd-09-観測誤差配分) の絶対項に相対項と尺度の積を加えた値とする。
半径がいずれかの予算を超えた場合は `PrecisionUnresolved` とし、CSV を返さない。
他の誤差源を含む観測精度は、この検査だけでは認定しない。
