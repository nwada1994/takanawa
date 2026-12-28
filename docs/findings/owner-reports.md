# 持ち主の入力が止まった件（残基名付きの命令、AFIX 66）

2026-12-13。issue #6。結晶スポンジ法の構造（同じゲストや溶媒が `RESI 1 TOL`、`RESI 2 TOL` … と何個も入り、PART で乱れ、芳香環は AFIX 66 で固める）を精密化する入力が、確かめていないという理由で止まっていた。SHELXL 2025/1、`-t1`、`SHELXL_MEM=2g`。入力はすべて合成（`scripts/dev/probe_same_order.py` の鎖・環など）か COD（`tests/data/cod`）で、CCDC の構造の値は書かない。

## A1. SAME の残基番号・class・`*`

`SAME_n`、`SAME_class`、`SAME_*` を受け付けるようにした。規則は `same-order.md` の「残基の切り分けと候補の一般化」のもので、`scripts/dev/same_order_saved.py` の `read_meta` を `restraints.same_correspondences` に移した。

- 番号（`SAME_2`）と接尾辞なしは、命令の後に続く H・D 以外の原子と対応させる。
- class と `*` は、名前の付く残基を、その残基の最初の H・D 以外の原子の**ファイルでの位置**の順に並べ（残基の番号の順ではない）、後ろの残基 j を参照、前の残基 i を対象とする全対を作る。対象は i の最初の H・D 以外の原子から続く原子。命令の物理的な位置に依らない。`*` は残基 0 を含まない。
- 残基が 1 つしかない class、名前が無い残基は何も作らない（shelxl も同じ）。H・D しか持たない残基は、最初の原子が決まらないので止める。
- 結合の 1,2 と 1,3 の集合は、グラフ全体の分を 1 度だけ作ってグラフに置く（対応が多いときの速さ）。

shelxl の保存出力（`out/same-order` の class・`*`・番号接尾辞のまとまり: class-equal 8、class-four 9、suffix 9、class-holdout 20、train の番号接尾辞 3）と製品を比べた。Disagreeable restraints の表と Summary（σ の節の群の順、代表の 2 距離、`etc.`）と restraint の数は、結合表の境界の既知の差（I-14、D-22。branch4 の 1.98 Å 前後）が出た 1 件を除いて文字どおり一致した。Restrained GooF の末桁が 1 ずれるのは 4 例あり、いずれも R1 0.6 以上の合成データで、wR2 は 4 桁で同じ。tests は `tests/shelxl/test_same_residues.py`（8 入力を shelxl と回す）、`tests/unit/test_same_residue_pairs.py`。

## A2. FLAT の class・`*` が複数の残基

shelxl は、4 つの残基（番号 30、10、40、20 の順にファイルにある）に `FLAT_LIG C1 > C6` を使うと、**ファイルの順**（30、10、40、20）に 1 残基 1 枚の面を作る。命令を最初の残基の前に書いても、最後の残基の中に書いても、`FLAT_*` でも同じ。class の残基が 3 つなら 3 枚（別の class の残基は入らない）。restraint の数は枚数 × (原子数 − 3)。原子名に残基番号を書く（`C1_10`）と、shelxl は番号を無視してそれぞれの残基の名前を使う。takanawa はこの形を止めたまま（SAME の `_1` とは扱いが違う）。

製品は番号の順でなくファイルの順に面を作るようにし、表と Summary と restraint の数が 6 入力で一致した。`FLAT_LIG 0.05 C2 > C6` の 1 行で 0.2005 と 0.2004（表示の末桁）の差が出た。表示の桁の境界で、記録して受け入れる。tests は `tests/shelxl/test_flat_residues.py`、`tests/unit/test_same_residue_pairs.py`。

## A3. CHIV の class・`*` と PART

- class・`*` は、残基をファイルの順に並べ、**名前を順に取る**（`CHIV_CHI 2.5 C1 C2` は、全残基の C1、次に全残基の C2）。FLAT は 1 残基 1 面なので残基の順だけ。
- PART: 構造のどこかに PART があるだけで止める制限を外した。shelxl は、中心か相手が PART n にいるとき、その PART ごとに体積を 1 つ作る（相手は PART 0 の原子とその PART の原子）。中心が PART 0 で相手が PART 1 と PART 2 に 1 つずつあれば 2 つの体積（相手は 3 つずつ）。名前は `C1^a C2^a …`（PART 0 の原子には付かない）。負の PART も、一般位置の合成入力では同じ。PART に入った相手が 3 つにならない形（2 や 4）は止めたまま。
- 合成 13 入力（`tests/shelxl/test_chiv_residues.py`）で表・Summary・restraint 数が一致。表示の 4 桁目が 1 つ違う例が 1 つ（2.6513 と 2.6514）あり、記録して受け入れる。
- COD 2023249（PART あり）・2243787・2243994 に `CHIV 2.4 .05 C?..` を足して 10 サイクル比べた。2243787 の BR1 z su と 2243994 の CU1 z は既知の D127（極性軸）。2023249 は 25 サイクルで C6A U11 su 0.0092 対 0.009299（差 0.0001）のみ。

## A4. 残基と PART の組み合わせ

乱れたゲストの合成入力（`tests/shelxl/residue_synth.py`。トルエンの環 + AFIX 43 の水素、P-1、異方性、PART 1 は sof 21、PART 2 は sof -21、成分の間は 0.8 Å で向きが 25 度違う）を、40 サイクルまで shelxl と比べた（`tests/shelxl/test_residue_restraints.py`、8 入力）。

| 配置 | 命令 | 結果 |
|---|---|---|
| 2 残基・2 PART | SAME（class、`*`、番号、名前）、SADI・DFIX・DANG（class、`*`）、FLAT、SIMU、RIGU、DELU、ISOR（class）、EADP | 一致（wR2 の末桁 1 だけ違う例がある） |
| 2 残基・PART -1/-2 | 同じ | 一致 |
| 1 残基に PART 1・2 | `_TOL` 付き、`^a` `^b` 付きの名前 | 一致 |
| 残基なしの PART 1・2 | 名前（`C1`、`C1^a`） | 一致 |

- 止めていた PART の制限を外した: FLAT（PART ごとに 1 つの面。名前が 2 つの PART にあれば 2 面）と DELU（PART のある選択）。FLAT で、範囲 `C1 > C6` の端の名前が 2 つの PART にあるときは、shelxl が範囲の中の原子を独自の順（先の PART の C6 が途中に入り、範囲の後の原子が続く）で並べるので、止めたまま。PART の原子が特殊位置にあるとき、PART と EQIV の組み合わせも止めたまま。
- RIGU の σ が既定（0.004）以外のとき（`RIGU 0.003`、`RIGU 0.01`）、残基・PART の無い 1 つのゲストでも shelxl と座標・su が違う（例: σ 0.003 で 6 項目、0.001 で 61 項目が基準外）。既存の RIGU の σ（`rigu.md` の「σ の規則は未決定」）のままで、この件では追わない。
- 同じ命令の組を COD の 5 構造（1566848、1571068、2243994、2244034、2243787）の 2 つのフェニル環を RESI 1 PH・RESI 2 PH（と、それぞれを PART 1・PART 2 に入れた形）に書き換えて、`SAME_PH`、`FLAT_PH`、`SADI_PH`、`DFIX_PH`、`DANG_PH`、`SIMU_PH`、`RIGU_PH`、`DELU_PH`、`ISOR_PH` を足して 25 サイクル比べた。restraint 数（266〜269）とパラメータ数が全部一致し、基準外は既知の D127（極性軸の su）だけだった。

## A5. CONN・BIND・FREE と riding の水素

（2026-12-28: 今は編集した結合表で H を置く。以下の止め方は外した。`BIND` が無視されるというのは、足した結合が要らないときの形だった。今の規則は `cif-inputs.md` §2.7。）

shelxl は riding の水素を CONN・BIND・FREE で編集した結合表で置く。`FREE C2 C3` で親の結合を切ると `TERMINATING BECAUSE OF BAD HFIX/AFIX` で止まり、`BIND C2 C5` で結合を足すと `Bond(s) to C5 ignored in idealizing H-atoms` と言って無視する。takanawa は smtbx の表で置くので、**編集が親の隣の原子の結合を変えない**ときだけ受け付ける。親と、AFIX m が 3・8・9 と m = 0（回転軸）の群では親の隣の原子も、編集した表と編集しない表で隣が同じかを比べる。違うときは止めたまま（原子名を言う）。

合成入力（`BIND C7_1 C7_2`、`FREE C7_1 C1_1`、`BIND C7_2 C1_1`、`CONN 1 C7_2` と SIMU・RIGU・DELU・ISOR）は shelxl と一致（`tests/shelxl/test_residue_restraints.py` の `controls_with_riding_hydrogen`）。

## B. AFIX 66（56、59、69、65）の制限を外す

`policy._check_afix` が環（m = 5, 6、n = 6, 9）を受け付けるのは「PART 無し、restraint 無し、ほかの AFIX 群無し、水素は 1 つまで、等方、占有率固定」の形だけだった。これを `_fitted_ring_problems` に替え、次の形だけを止める: m = 7、10、11、環の原子の数が m と違う、n = 6 で d を書いた形（既知）、座標が固定か 0 の原子、環の巡回順・大きさが外れた形、AFIX 行に d・sof・U の 3 つより多く書いた形、環に乗る水素の座標が固定の形。

合成のゲスト（トルエンの環か Cp 環と置換基、水素は環の原子の間に `AFIX 43` / `AFIX 65`、PART 1 と 2、sof 21 と -21、異方性、P-1。`tests/shelxl/residue_synth.py`）で 40 サイクル、shelxl と比べた。パラメータ数・restraint 数は全部一致。

| 形 | 結果 |
|---|---|
| 環 1 つ（水素が環の原子の間、メチル付き、環の途中から始まる形、AFIX 69 に d、AFIX 56・59） | 座標 ≦ 0.0001 Å、水素 ≦ 0.0002 Å |
| 環 2 つ、2 残基・2 PART（SAME、SIMU、RIGU、DELU、ISOR、SADI、DFIX、DANG、FLAT、EADP、PART -1/-2、1 残基に 2 PART、残基なし） | 成分が 2 Å 離れると座標 ≦ 0.0007 Å、水素 ≦ 0.0012 Å、U ≦ 0.0004。1 Å（原子が重なる）だと座標 ≦ 0.001 Å、水素 ≦ 0.0022 Å、U ≦ 0.0004 |
| 環の原子に restraint（環の中の DFIX・SADI・DANG・FLAT・SAME。値が定数の行も） | restraint 数が一致 |
| AFIX 66 の行の `0 21 0.06`（d、sof、U。等方性の環） | 一致 |
| EADP が環の原子 | 一致（同じ大きさの差） |
| `HFIX 43 C2 …` が環の中（`.res` に `AFIX 43`・`AFIX 65` と書く形） | 一致。.ins の HFIX の水素を環の原子の間に入れるとき、環が全部そろうまで `AFIX 65`（m5）で続ける（shelxl の .res と同じ）ようにした |
| 自由原子（AFIX 無し）の同じ入力 | 座標 ≦ 0.00004 Å で、環だけが大きい |

環が付くと座標が 0.0001〜0.001 Å 違う理由は調べた範囲では見つからない。仮説と結果: (1) 収束していない → 100 サイクルでも同じ差、(2) 環の形が違う → shelxl と takanawa の最終の C–C は 1.38999〜1.39003 Å で同じ、(3) PART や占有率の自由変数の結合 → 1 つの環に自由変数の占有率（21）を付けても差 ≦ 0.00007 Å、(4) 水素・メチルの扱い → メチル付き・無しで同じ、(5) 条件数 → 成分を離すほど小さい（5.6 Å 離すと 0.00034 Å、1 つの環は 0.00007 Å）。条件の悪さを拡大する小さい差が原因と考えられるが特定していない。持ち主の取り決め（約 0.0003 Å の差は受け入れる、2026-11-02）に近いが、成分が重なる乱れでは 0.001 Å まで出るので、数字を spec に書く案を報告に添える。

COD の 5 構造（1566848、1571068、2243994、2244034、2243787）のフェニル環 1 つと 2 つを `AFIX 66` / `AFIX 65`（水素の間）にして 25 サイクル比べた（元の水素は `AFIX 43`）。パラメータ数が全部一致し、座標の差は 4 倍の許容（0.0002 Å 程度）までで、残りは既知の D127（極性軸の su）。

zero 座標（0 0 0 の環の原子）、`AFIX 66` の n = 6 で d、m = 7・10・11 は止めたまま。

## 修正 1. PART をまたぐ範囲 `A > B`（2026-12-13）

main にも前からあった誤り。`restraints.Resolver` は、範囲の始端と終端の PART が違う（0 以外で異なる）と組を捨て、**命令が警告なしに消えた**（COD 2023025 の `SIMU .01 C15 > C21a`、`DELU .01 C15 > C21a` は shelxl の 300 行に対して takanawa が 0 行。`afix-shapes.md`）。途中に別の PART の原子があれば、それも落ちた。

合成の鎖（`tests/shelxl/residue_synth.py` の `disordered_chain`。PART 0 の A1〜A3、PART 1 の B1〜B4、PART 2 の C1〜C4、PART 0 の D1〜D3。ファイルの順を入れ替えた鎖と、B1〜B4 の名前が両方の PART にある鎖）を shelxl（L.S. 0、MORE 3）に回して、選ばれる原子を ISOR の行（1 原子ずつ）で読んだ。

- **ISOR・SIMU・DELU・RIGU・EADP: 最初の始端から最後の終端までの、ファイルにある H 以外の原子すべて。PART に関係しない。** 端の PART の組は 0/n、n/0、1/2、2/0、0/0、途中に別の PART（`B1 > B4` の間に C1、C2）、始端か終端の名前が 2 つの PART にある形（`B1 > B4`、`A1 > B2`、`B2 > D2`）のどれも同じ。`B1^a > B4^b` のようにタグを付けると端はそのタグの PART の原子で、間の原子はやはり全部入る。名前が 2 つの PART にある端は、ファイルで最初の始端から最後の終端まで（始端が終端より後ろなら `INCORRECT USE OF > OR <` で、takanawa は `BAD ATOM RANGE`）。
- **FLAT: 同じ名前が範囲（または名前の並び）の中の 2 つの PART にある形だけ PART ごとの面（PART 0 は全部の面に入る。別の PART の原子は自分の面だけ）、ない形は 1 つの面にファイルの順で全部。** `FLAT B1 > C2`（B は PART 1、C は PART 2。名前は重ならない）は 6 原子の 1 つの面（3 行）、`FLAT A1 > D3`（B1〜B4 が両方の PART にある）は 2 つの面（各 10 原子、計 14 行）。名前の並びでも同じ（`FLAT B1 B2 B3 B4 C1 C2` は 1 つの面。以前の製品は PART で割って 1 行にしていた）。面の最初の 3 原子が基準で、それ以後の順は行の集合に影響しない。**始端か終端の名前が 2 つの PART にある範囲**（`FLAT B1 > B4`）だけ、shelxl は基準の原子を独自の順（先の PART の終端が 2 番目に来て、行が 1 つ重複する）に並べ、規則を特定できなかったので止めたまま。メッセージは名前を挙げ、`C1^a > C6^a` と書くことを案内する。
- 名前（`B2`）が 2 つの PART にあるときの `CONN`：shelxl は最初の原子だけに適用する（2 つ目の PART の原子の ISOR の σ は変わらない）。takanawa は両方に適用していた（範囲の両端も同じ）。最初の原子だけにした。
- SAME: 範囲が 2 つ以上の PART の原子を含む形は、前から `SAME across disorder parts is not supported` で名前を挙げて止める。始端が PART 0 で終端が PART n の形と、参照が PART 0 と n で対象がほかの PART の形は、shelxl と一致した（6 入力）。範囲の端が PART n と −n で別のとき、範囲を静かに落としていた所を、止めるようにした。
- **CHIV の範囲 `CHIV 2.5 C1 > C2` は shelxl が `INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION` で止める**（PART の有無に関係なく 4 入力）。takanawa は受け付けて体積を作っていたので、同じ文で止めるようにした。
- class・`*`・残基番号を付けた範囲は残基ごとに解決する（変更なし）。クラスにも残基にも名前が無い形は、shelxl も 0 行にする（`ISOR_NOPE`、`SIMU_NOPE`、`FLAT_NOPE`、`DELU_NOPE`、`SAME_NOPE`、`DFIX_NOPE`、`EADP_NOPE` で確かめた。takanawa も同じ）ので、そのまま。

比べ合わせ（`tests/shelxl/test_part_ranges.py`、L.S. 0 の restraint の表と Summary、restraint の数。EADP は 8 サイクル後の全項目）: 3 つの鎖 × 範囲 31 通り × 命令（最初の 4 通りは ISOR、SIMU、DELU、RIGU、FLAT の全部、残りは FLAT・ISOR・SIMU）が全部一致。SIMU・DELU・RIGU は、組が 2 つ以上のときの表の行の順が shelxl と違う既知の差（`restraint-table.md`）があるので、行の集合（名前、値は表示の最後の桁まで）と Summary で比べる。

## 修正 2. AFIX 66 の行の sof・U（`AFIX 66 0 21 0.07`）と HFIX、AFIX 65（2026-12-13）

原子の行は sof 11、U 0.06 で書き、`AFIX 66 0 21 0.07` の行にだけ 21 と 0.07 を書いた入力を、shelxl の .res（L.S. 0）が書く各原子の sof と U で比べた（環は C1〜C6、環の原子の間に水素）。

| 形 | shelxl | 以前の製品 |
|---|---|---|
| 水素なし | 環の 6 原子すべてが 21 と 0.07 | 同じ |
| 入力に `AFIX 43` と `AFIX 65` の行がある | 最初の `AFIX 43` の前の原子（C1、C2）だけ 21 と 0.07。`AFIX 65` の後の原子は原子の行の 11 と 0.06 | 同じ（一般の AFIX の「次の AFIX の行まで」） |
| `HFIX 43 C2 C3 C4 C5 C6`（水素は入力に無い） | 環の 6 原子すべてが 21 と 0.07、水素も 21 | C3〜C6 が 11 と 0.06、水素が 11（**違った**） |

HFIX が環の途中に作る `AFIX 65` は入力の行ではなく、shelxl は環の `AFIX 66` の行の sof と U を環の最後まで使う。takanawa は HFIX が作る `AFIX 5n`・`6n` の行では、環の AFIX の行の sof と U をそのまま続けるようにした。行に d だけ、d と sof、d と U の形も（`0 21`、`0 11 0.07`）shelxl と合う。試験: `tests/unit/test_afix_line_sof_u.py`、`tests/shelxl/test_afix_rings_owner.py` の `sof_and_u_on_the_afix_line*`・`sof_on_the_afix_line`・`u_on_the_afix_line`（前の試験は原子の行も 21 で書いていて、AFIX の行が効いているか分からなかった。環の原子すべてが同じ自由変数の占有率の入力は全部の原子が 1 つの自由変数と全体の尺度に縮退するので、環の外の原子は固定の 11 にした）。

## 修正 3. takanawa が書いた .res の読み直し、AFIX 6・9（m = 0）の EADP と途中の HFIX（2026-12-13）

takanawa は AFIX 69 と 59 を `AFIX 9 d` に書き換えて .res に書く（shelxl と同じ。AFIX 66 と 56 はそのまま）。その .res を読み直すと、環の原子が m = 0、n = 9 の剛体群になり、EADP が `takanawa does not support EADP for an atom of an AFIX group` で止まった（`policy._check_shared` が EADP を許す環を m = 5、6 だけにしていた）。

- m = 0、n = 6・9 の剛体群（環の原子の間に `AFIX 43` / `AFIX 5` の水素）の原子の EADP、restraint（SIMU・RIGU・DELU・ISOR）を shelxl と 40 サイクル比べた（2 残基・2 PART、2 Å 離れた 2 成分、`tests/shelxl/test_afix_rings_owner.py` の `afix_9_with_eadp`・`afix_6_with_eadp`）。パラメータ数・restraint 数が一致し、座標は 0.0011 Å、水素 0.0021 Å、U 0.0009 までで、EADP の有無に関係なく（`afix_9_hfix_in_the_middle` も同じ大きさ）AFIX 66 の 2 成分（0.0007 Å）より少し大きい。120 サイクルでも同じで、収束の差ではない。環 1 つなら 0.0005 Å（AFIX 9 は 0.0002 Å）。原因は特定していない（AFIX 66 の環と同じ種類の、環に特有の差）。m = 0 の許容は `TOLERANCES` に別に置いた。EADP の受け付けを m = 0、n = 6・9 に広げた。
- **書いた .res を読み直す試験**（`tests/unit/test_res_reread.py`）: 2 残基 2 PART の AFIX 66 + メチル + EADP + SIMU・RIGU・DELU・ISOR、AFIX 69（d あり・なし）+ EADP + SAME、56・59 の Cp 環 + EADP、PART −1/−2、1 残基に 2 PART、残基なしの 2 PART、環でない原子の AFIX 43 の水素。書いた .res を `L.S. 0` で読み直し、wR2・GooF・restraint の数・パラメータ数が最後のサイクルの値と同じで、原子の行（座標 3e-6、U 2e-5 まで。環は丸めた座標からもう一度当てはめる）が戻ることを確かめる。以前の製品で止まったのは AFIX 69・59 と EADP の組（3 入力）だけだった。
- **m = 0 の群の途中の HFIX**: `AFIX 9 1.41` / C1〜C6 に `HFIX 43 C3 C5` を付けると、shelxl は環を剛体のまま続ける（パラメータ数は HFIX なしの環と同じ 106）。takanawa は HFIX が作る `AFIX 0` で群を閉じ、残りの環の原子を黙って自由にしていた（124）。HFIX が作る行の終わりを、m = 5・6 の環と同じく、m = 0 で n = 6・9 の群でも `AFIX 5` にして環を続けるようにした。パラメータ数が一致（`afix_9_hfix_in_the_middle`、`afix_6_hfix_in_the_middle`、`afix_9_hfix_on_every_atom`）。試験は `tests/unit/test_hfix_in_rigid_group.py`。

## 修正 5. `test_afix_rings_owner.py` の許容幅（2026-12-13）

環 1 つの入力は座標 0.0003 Å に絞った（測った最大は 0.00014 Å。su 0.0002、水素 0.0005、U 0.0001）。2 成分が 2 Å 離れた入力は 0.0008 Å（測った最大 0.00073 Å）。成分が 1 Å 未満で重なる入力だけ、いまの幅（0.0012 Å、水素 0.003 Å、U 0.0006）を残す。理由: 差の原因は特定していないが、正規方程式の条件が悪いほど大きくなり（成分を離すと小さくなる）、原子が重なる 2 成分が一番条件が悪い。許容を測った値と一緒に `TOLERANCES` の上に書いた。m = 0 の剛体（AFIX 6・9）は上の通り別の許容。

続けて 2 つの試験を直した（前の作業者の「最後の直し」が shelxl で回し直されていなかった）。`two_residues_ring_start_in_the_middle` は環を C3 から C2 まで書くのに `SAME_TOL C1 > C6` と逆向きの範囲を書いていて shelxl が `INCORRECT USE OF > OR <` で止まった（範囲を `C3 > C2` に）。`controls_with_the_riding_hydrogen_atoms` はメチルと環の結合を `FREE C7_1 C1_1` で切っていて shelxl が `TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS` で止まった（切る組を外した。takanawa は同じ入力を `CONN/BIND/FREE ... changes the bonds of C7_1` で止めることを `tests/unit/test_controls_with_methyl.py` で確かめる）。

## 修正 6. 小さい直し（2026-12-13）

- **`HFIX 43 C6` があると AFIX 0 の書き忘れが止まらなかった。** AFIX 66 の環の 6 番目の原子 C6 に HFIX が `AFIX 43`・H・`AFIX 0` を作り、その `AFIX 0` が環を閉じるので、AFIX 0 を書き忘れた 7 番目の原子 C7 が自由原子として読まれた。shelxl は HFIX の有無に関係なく `MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM C7` で止まる（HFIX ありと HFIX なし、AFIX 0 ありと無しの 4 入力で確かめた。HFIX なしは takanawa も別の文で止まる）。環の原子がそろった後の HFIX の `AFIX 0` は入力の行でないとして、次の原子で shelxl と同じ文で止めるようにした。AFIX 9・6（m = 0）の群は原子の数が決まらないので、HFIX が作る行は `AFIX 5` で続ける（修正 3）。
- **`CONN 1 C7`（C7 が CH3）、`FREE C7 H7A` など:** shelxl の CONN の上限は H を数えない。`CONN 1 C7`、`CONN 2 C7`、`CONN 3 C7`、`CONN 4 C7`、`CONN 1 H7A`、`FREE C7 H7A`、`FREE C2 H2`、`BIND C7 H2`、`CONN 1 C1`、`CONN 2 C2` はどれも shelxl が止めず、15 サイクルの結果が takanawa と一致した（`CONN 0 C7` は shelxl が止まり、takanawa も止まる）。メチルと環の結合を切る `FREE C7_1 C1_1` は shelxl が `TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS` で止まり、takanawa も原子名を挙げて止める。試験: `tests/shelxl/test_afix_rings_owner.py` の `conn_and_free_on_the_methyl_group`、`tests/unit/test_controls_with_methyl.py`。
- **環が対称心にまたがるときの文**（`build.py`）: 「shelxl cannot fit such a group」は言いすぎだったので、「shelxl が何をするかは確かめていない（環が対称心に載った 1 入力では `GROUP STARTING WITH ... CANNOT BE FITTED` で止まり、少し傾けた環は当てはめた）」にした。
- **エラーの文に原子の名前を足した:** AFIX の環を当てはめない理由（固定の座標・0 の座標の原子、固定・自由変数・riding の U の原子、固定の座標で環に乗る原子）、CHIV の相手の数（原子名と PART。負の PART は `(PART -1)`）と相手の並び、`SAME` の曖昧な名前（`C1^a`、`C1^a > C6^a` と書く案内）、FLAT の範囲の端（`C1^a > C6^a`）。

## 修正 4. 本物の AFIX 66 の構造（COD 2023025、2026-12-13）

COD 2023025（C2/c、AFIX 66 の 2 つの環が PART 1・2 で重なる乱れ。`SIMU .01 C15 > C21a`、`DELU .01 C15 > C21a` は PART 1 から PART 2 にまたがる範囲）を、**ACTA だけを除いたそのままの入力**（DELU も `SIMU`・`HTAB`・`BOND $H`・`CONF` もそのまま）で shelxl と比べた。直す前の `afix-shapes.md` では restraint が shelxl 322 対 40、基準外 635/695 項目だった。

| 入力 | 比べた項目 | 基準外 | restraint | パラメータ |
|---|---|---|---|---|
| L.S. 0 | 530 | 3（座標の 5 桁目 1 つ違い。0.00006 Å 以下） | 361 対 361 | 332 対 332 |
| L.S. 25、60 | 629（su の 1% を調べられない 108 を除く） | 12（下） | 361 対 361 | 332 対 332 |

R1・wR2・GooF・Restrained GooF・反射の数・FVAR 2 は一致（wR2 0.1864 の同じ桁）。L.S. 25 と 60 で最後の最大 shift/su は 0.0。**基準外の 12 項目は全部、AFIX 66 の環の原子の座標**（PART 1 の C15・C16・C19・C20 の z、PART 2 の C15A〜C20A の x・z）で、差は 0.0002〜0.0005 Å（最大 0.00052 Å）。su の項目に基準外は無い。環が 1 Å 未満で重なる 2 成分の差（`test_afix_rings_owner.py` の `overlapping_parts`、最大 0.0009 Å）と同じ種類と大きさ。

調整に使っていない別の COD の構造で、範囲が PART をまたぐ命令（`SIMU 0.02 0.04 C3 > O1A`、`ISOR 0.02 0.04 C3 > O1A`）を持つ 2023091（HKLF 5。`tests/data/cod/hklf5`）は、L.S. 0 と 10 で restraint 197 対 197、パラメータ 188 対 188、基準外 0。同じように範囲を持つ 2022954 は、`SAME N13 > C22`（PART をまたぐ SAME）で `SAME across disorder parts is not supported`、SAME を外すと `Unverified SIMU special position for N13`（特殊位置）と、どちらも名前を挙げて止まる（比べられない）。2020000 の `SAME C11 > C169`、2020017 の RIGU の範囲は PART をまたがない。

## 修正 7. 2 回目のレビュー（Opus、2026-12-13）の直し
- **CONN の `$C` に残基を付けた形**（`CONN_LIG 0 $C`、`CONN 0 $C_1`）: 「名前が 2 つの PART にあれば最初の原子だけ」の直しが `$元素` にも掛かり、残基の C の先頭 1 個にしか効かなかった（この作業で入った退行。リリース前）。`$元素` は残基の全部の原子にした。
- **環の中で、入力の `AFIX 65` と HFIX が混ざる形**: `AFIX 66 0 21 0.07`、C2 のあとに `AFIX 43`・H2・`AFIX 65`、C4 に `HFIX 43`。shelxl（L.S. 0 の .res）は、入力の `AFIX 65` から後の原子（C3〜C6）が自分の sof・U（または `AFIX 65 0 11 0.04` の行の値）を取り、HFIX の水素のあとも変わらない。takanawa は C5・C6 だけ `AFIX 66` の行の値に戻していた。9 通り（HFIX の相手 3 通り × `AFIX 65` の数 3 通り）で shelxl と一致するように直した。
- shelxl は、環の 6 原子の z がすべて同じ（完全に平らで軸に垂直）だと `GROUP STARTING WITH C1 CANNOT BE FITTED` で止まる。takanawa は当てはめる。本物の構造には無い形なので、そのままにした。
- DELU で特殊位置の原子が PART にいる形と、環の 6 原子に H・D が数えられる形を、名前を挙げて止めるようにした。
