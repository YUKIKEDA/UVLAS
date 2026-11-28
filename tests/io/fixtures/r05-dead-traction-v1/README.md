# R-05の矩形載荷

同じ固定支持・一定面力の矩形を、パラメトリック、認証済みGmsh、認証済みNastranの3入力から準備する。形状は2 m四方、全厚は2.54 mm。世界Y方向に伸長し、参照側面の面積は0.00508 m²。材料はポアソン比0、ヤング率200 GPa、密度7,850 kg/m³の等方StVKとする。

解析参照は伸長比 $\lambda=1025/1024$ から求める。先端変位は $2(\lambda-1)$ m、面力は $P_{YY}=E\lambda(\lambda^2-1)/2$。側面積を掛けた外力は $4167633984375/4194304$ N。支持レンチは外力の反対符号とし、世界原点ではなくCaseの指定点 $(2,1,3)$ mまわりで取る。観測参照の9成分は、製品が計算した平衡結果から生成せず、この式と有理数の面積・モーメントから求める。

| 入力 | Case条件のSHA-256 | 観測参照ファイルのSHA-256 |
|---|---|---|
| パラメトリック | `6fa84166fd5f118d074422be5b3d5faf8dcbd9f4545e071bbed26cf8316a7f5c` | `550a2aea43ccdf62a5ed9d20f343202cbc01d6f8297b839ae1bb75a62501f2d3` |
| Gmsh | `4d5dabd2a30b8db18b0f023f3a976223b05c19ef7e96eb32f4b81841b95433bb` | `854d119abb8b6c57235c9f248cf664b1f71862c7da8bff61f73e4d7fe97f1408` |
| Nastran | `b60f8f48b115059cd381cb005ce209b945cd4e4cab1830002234104809c82416` | `bcc474a365dc1f71e2dc1df77a1858456e54bd48b79746856d48bb962612a54d` |

CMakeで `UVLAS_VERIFY_R05_DEAD_TRACTION=ON` を指定し、`uvlas_test_io_external_shell_cross_format` をビルドする。`io.r05_dead_traction.fixture` は各Caseの認証と独立式による9成分の照合を行う。`io.r05_dead_traction.parametric`、`io.r05_dead_traction.gmsh`、`io.r05_dead_traction.nastran` は参照配置から求解し、受理した平衡と同じ状態で変位、支持レンチ、各体積内点の応力、質量、軸モードを照合する。
