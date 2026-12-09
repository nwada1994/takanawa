# EXYZ だけで EADP が無い群（step 29 の残り、R31）

基準: main `ec63831f`、SHELXL 2025/1。点検は `silent-input-audit-3.md` の R31。持ち主の決定（2026-11-15、decisions D106 の 1）は「shelxl の規則を調べて合わせる」。再現器は `scripts/dev/probe_exyz_without_eadp.py`、入力と結果は git 管理外の `out/exyz29/`（各入力のディレクトリに `result.json`、`takanawa/`、`shelxl/`）。

## 0 結論

**持ち主の決定（2026-11-15 18:39 ごろ）: 選択肢 (a)。** EXYZ の群の原子が、群のファイルの順で最初の原子と同じ EADP の群に入っていなければエラーにする。shelxl の規則に合わせること（OSF を最小二乗のパラメータに持つ別の道、200 行以上）はしない。調べた規則は下に残す。製品は `policy.py` の `_check_shared` に検査を足した（6 に書く）。

- 公開の資料（マニュアル、2015 年の論文）に、EXYZ だけで EADP が無い群の U の扱いは書かれていない。
- 動かない原子が**原子の並びの最後**にあるときは、規則 R（5 に書く）が 13 入力（と点検の 2 入力）すべてで、どの原子の U が動かないかを当てた（O6 などの U は 6 個とも入力のまま。パラメータの数にも su にも入る。1 つ目の原子の U には、O6 の U の列も入れた全体の解の shift が当たる）。OSF を同じ解のパラメータにした試作（joint）の §2 の基準外は、保存した 15 入力のうち 11 入力で 0〜6 項目（現状の takanawa は、動かない U が無い 1 入力を除き 12〜97 項目）。残る 4 入力（`e_file_rev`、`e_isor_later`、`e_simu_later`、`e_isor_first`）は 14〜46 項目。
- **動かない原子の後ろに原子があると、shelxl は壊れる**: 後ろの原子（C2 など）が 1 サイクル目に 0.1〜0.2 Å 動き、wR2 が 0.09〜0.11 → 0.20〜0.32 → 0.35 → 0.52 → 0.81 と増えて `** REFINEMENT UNSTABLE **` で止まる（2 入力、どちらも同じ）。動かないはずの U の shift が後ろの原子のパラメータに入っているように見える。前の調べの「shelxl が終わらない」は、この UNSTABLE で止まる形に当たると思われる（終わらない形は再現できなかった）。
- 動かない原子への restraint（`ISOR`、`SIMU`）があると、R の予想（takanawa の試作）は外れる（ISOR の 1 入力で、restraint の影響が shelxl では R の予想の 4 割ほど）。理由は分かっていない。
- 合わせるには、OSF を最小二乗の 1 つのパラメータとして持ち、動かない原子の shift だけを捨てる別の最小二乗の道（takanawa は OSF を別に解く）が要る。試作は動くが、製品にすると `refine.py`、統計、su、`.res` に及び、100 行を大きく超える。しかも shelxl が誤った番号で shift を当てているように見える形（後ろに原子があるとき）までは合わせられない。
- 試験（8）: 単体の試験は 2799 件から 2811 件になり、すべて通った。既存の試験は、EXYZ だけの入力に新しいエラーが出るものを 5 件直した（8 に理由）。全体の試験と slow の全部も回し、結果を 8 に書いた。
- 規則 R（5）の形の入力のうち、EADP で 1 つ目の原子と結ばれていない原子は、shelxl が U を精密化しない。新しい検査はその形を受け付けない（確かめた形は、EADP で 1 つ目の原子と同じ群に入る形だけ）。

## 1 公開の資料で分かったこと

読んだもの: SHELXL のマニュアル（https://shelx.uni-goettingen.de/shelxl_html.php、EXYZ、EADP、PART と sof、FVAR、SUMP の各項）と、公開の SHELXL の手引き（Glasgow の WinGX の help、Rennes の SHELXL の解説、Kentucky の混合席の手引き）の検索の結果。Sheldrick の 2015 年の論文（Acta Cryst. C71、3-8、PMC4294323）には EXYZ、EADP、同じ席の原子の記述が無い（restraint の説明だけ）。2008 年の論文（Acta Cryst. A64、112-122）は IUCr の頁が 403 で読めず、読んでいない。

- EXYZ: 「The same x, y and z parameters are used for all the named atoms」「The coordinates and possible free variable references are taken from the EXYZ atom that comes first in the atom list」。同じ席に別の元素が乗るときに使い、EADP も併用するだろう、と書いてある。
- EADP: 「The same isotropic or anisotropic displacement parameters are used for all the named atoms」「taken from the first atom in the atom list」「EADP applies an (exact) constraint」。
- 混合席の例（PART と sof、SUMP の項）は、EXYZ と EADP を併せて書いている。
- **EXYZ だけで EADP が無いときの U の扱いは、どこにも書いていない。** EXYZ の項は x y z だけを述べ、変位パラメータの共有は EADP の項だけが述べている。
- 公開の手引きは、EXYZ だけなら座標だけがつながり、各原子の U は別々に精密化される、と読める書き方をしている（検索の要約は「推定」と断っている）。Kentucky の手引きは、原子がほぼ重なると shelxl が別々の U を精密化できないことがあり、EADP か強い restraint で U を固定する、と書いている。

つまり shelxl が 2 つ目以降の原子の U を動かさないふるまい（R31）は、公開の資料には書かれていない。

## 2 点検で分かっていたこと

`out/silent-input-audit-3/x_exyz_fix`、`x_exyz_fv`（shelxl の .lst と .res が残っている。新しい shelxl の実行ではない）:

- 入力: 微小構造（P-1、C1〜C4 は一般位置、C5 と O6 が同じ座標）。EXYZ C5 O6、EADP は無い。占有率は固定の 10.5 と 10.5（`x_exyz_fix`）、または自由変数 21 と −21（`x_exyz_fv`）。8 サイクル。データは入力のモデルそのものから作ったので、入力の U が真値。
- shelxl の .res では O6 の U が 6 個とも入力のまま（0.04000 0.04500 0.03500 0.00700 −0.00200 0.00400）で、C5 の U は物理的でない値（0.04206 0.02153 0.00868 −0.00509 −0.01729 0.01634）に動く。
- shelxl の .lst は、O6 の U にも su を書く（0.01052 0.01078 0.00851 0.00722 0.00648 0.00789。C5 は 0.01605 …）。パラメータは 53 で、takanawa が O6 の U を独立に精密化したときと同じ数。shift の表と「Mean shift/esd」には O6 の U が出ない（Mean shift/esd は 8 サイクル目で 0.002）。「Largest correlation matrix elements」は C5 の U どうし（−0.99）と OSF だけ。
- 警告やエラーは出ない。

## 3 実験の表

### 規則 R（点検の出力を見て作った作業仮説）

R: **EXYZ の群の、ファイルの順で 2 つ目以降の原子の U（異方性 6 個、等方性 1 個）は、正規方程式に入る（パラメータに数え、su も出る）が、shift を当てない。** 1 つ目の原子の U には、全体の解（O6 の U の列も入れたもの）の shift を当てる。

takanawa の `Refinement` に「2 つ目以降の原子の U の shift を 0 にする」処理を試作で足し（製品のコードは変えていない）、既存の 2 入力の takanawa の出力と比べた（shelxl を新しく回していない）:

| 入力 | 基準外（§2 の 120 項目） | wR2 | 備考 |
|---|---|---|---|
| `x_exyz_fix` の現状 | 82 | 0.0950（shelxl 0.1118） | |
| `x_exyz_fix` の R の試作 | 17 | 0.1118 | O6 の U は入力のまま。C5 の U は shelxl と §2 の基準で合う。基準外は R1、GooF（0.801 対 0.810）と、C5・O6・C3 の U の su |
| `x_exyz_fv` の現状 | 81 | 0.0950（shelxl 0.1062） | |
| `x_exyz_fv` の R の試作 | 19 | 0.1062 | 同じ |

### 仮説（4 つ）と実験

shelxl は、各入力で 1 回ずつ回す（`probe_exyz_without_eadp.py --shelxl`）。ほかは `x_exyz_fix` と同じ微小構造で、変えたところだけを書く。「予想」は R の試作（takanawa、後ろの原子の U の shift だけ 0）が出した値で、shelxl を回す前に計算した。

- **H1 どの原子が動かないか**: 2 つ目以降は、命令の中の順ではなく**ファイルの順**で決まる。3 原子の群では 2 つ目と 3 つ目の両方が動かない。
- **H2 EADP との関係**: EADP で群の 1 つ目の原子と U を共有する原子は動く。EADP が別の原子と共有しているときは、EADP を優先する。
- **H3 U の種類**: 等方性の U、異方性と等方性の混在でも同じ。
- **H4 占有率・PART・restraint**: 自由変数の占有率、PART、後ろの原子だけの自由変数、後ろの原子への restraint があっても同じ。restraint の行は正規方程式に入り、C5 の U を動かすが、後ろの原子の U は動かない。

| 入力 | 仮説 | 内容 | 予想（R） | 試作の値（wR2、GooF） |
|---|---|---|---|---|
| `e_cmd_rev` | H1 | EXYZ O6 C5（命令の順が逆。ファイルは C5、O6） | O6 の U は入力のまま。`x_exyz_fix` と同じ結果 | 0.1118、0.801。C5 の U 0.04198 0.02090 0.00831 −0.00486 −0.01729 0.01639 |
| `e_file_rev` | H1 | ファイルの順が O6、C5。EXYZ C5 O6 | C5 の U が入力のまま、O6 の U が動く | 0.1159、0.822。O6 の U 0.03387 0.05925 0.05635 0.01397 0.01851 −0.00822 |
| `e_three` | H1 | 3 原子（C5、O6、N7、占有率 10.34・10.33・10.33）、EXYZ C5 O6 N7 | O6 と N7 の U が入力のまま、C5 が動く。パラメータ 59 | 0.1055、0.753 |
| `e_eadp_partial` | H2 | `e_three` に EADP C5 O6 を足す（N7 は EADP の外） | C5 と O6 の U が同じ値で動く。N7 の U は入力のまま。パラメータ 53 | 0.1058、0.751。C5 と O6 の U 0.03632 0.04070 0.04663 0.02444 −0.00126 0.00691 |
| `e_eadp_later` | H2 | EXYZ C5 O6 と EADP C4 O6（O6 が別の原子と U を共有） | 動かない U は無い。C4 と O6 の U が共有のまま動く（R の試作は EADP を優先する書き方） | 0.0951、0.675。C4 と O6 の U が同じ |
| `e_iso` | H3 | C5 と O6 が等方性（0.030、0.045） | O6 の Uiso が入力のまま、C5 が動く | 0.0962、0.685。C5 の U 0.02421 |
| `e_mixed_kind` | H3 | C5 が異方性、O6 が等方性（0.045） | O6 の Uiso が入力のまま | 0.1010、0.718 |
| `e_part_fv` | H4 | PART 1、PART 2、占有率 21 と −21（FVAR 2 = .5） | O6 の U が入力のまま。FVAR 2 は動く | 0.1062、0.758。FVAR 2 = 0.51073（`x_exyz_fv` の shelxl は 0.51072） |
| `e_sof_own` | H4 | C5 は固定 10.6、O6 は自分だけの自由変数 21（FVAR 2 = .4） | O6 の U が入力のまま。FVAR 2 は動く | 0.1106、0.783。FVAR 2 = 0.39655 |
| `e_isor_later` | H4 | `ISOR .01 .02 O6`（動かない原子への restraint） | O6 の U が入力のまま。C5 の U が `x_exyz_fix` と違う。restraint 6 | 0.1076、0.771。C5 の U 0.02781 0.02651 0.01114 0.00685 −0.00975 0.01175 |
| `e_simu_later` | H4 | `SIMU .04 .08 1.7 O6 C3` | O6 の U が入力のまま。restraint 6 | 0.1100、0.787 |
| `e_isor_first` | H4 | `ISOR .01 .02 C5`（動く原子への restraint） | O6 の U が入力のまま。C5 の U が入力に近い。restraint 6 | 0.1062、0.761。C5 の U 0.02517 0.02028 0.01585 −0.00082 −0.00346 0.00495 |
| `e_synth_mixed` | 前の調べの形 | `eadp-exyz.md` 77 行の形: P 1 21/c 1 の鎖（`eadp_synth`、seed 2）の C1 と N99 が同じ席で、占有率 21 と −21、EXYZ だけ、40 サイクル | shelxl が終わる（N99 の U が入力のまま）か、戻らない（120 秒で止める） | 0.1087、0.796。N99 の U は入力のまま |

試作が正しいかを測る基準: 各入力で、(1) 動かないと予想した原子の U が shelxl の .res で入力と一致する（小数 5 けた）、(2) 動く原子の U と座標が §2 の基準内で試作と合う、(3) wR2 が試作と 0.0005 以内。(3) が合わない入力は、R の細部（OSF の扱い）の違いとして記録する。

### 1 回目の 13 回のあとに足した 2 入力（H1 の続き）

1 回目の 13 回（`e_cmd_rev` から `e_synth_mixed`）を回した結果、動かない原子が**ファイルの最後**にある 12 入力は R の予想どおりだった（結果は 4）。`e_synth_mixed` は shelxl が終わらないのではなく、2 サイクル目で `** REFINEMENT UNSTABLE **` と書いて止まった（サイクル 1 で C2 が 0.19 Å 動く。データは入力のモデルそのものから作ったので、本来は動かない）。この入力では動かない原子 N99 が 2 つ目の原子で、後ろに原子が続く。1 回目の 12 入力は、動かない原子がどれもファイルの最後（後ろに原子が無い）だった。

そこで次の仮説を足す。**H1'**: 動かない原子の U の shift は「捨てられる」のではなく、後ろに原子があるとその原子のパラメータに足されている（パラメータの番号が飛んで、U の欄の shift が次の原子の x y z U に入る、など）。R（捨てる）なら、後ろに原子があっても何も起きない。H1' なら、後ろの原子が動く。shelxl を回す前の予想は次のとおり（`probe_exyz_without_eadp.py`）。

| 入力 | 仮説 | 内容 | 予想 R | 予想 H1' |
|---|---|---|---|---|
| `e_middle` | H1' | 原子の順が C1 C5 O6 C2 C3 C4（共有する 2 原子が真ん中）。EXYZ C5 O6 | 収束し、O6 の U は入力のまま、C2〜C4 は普通に精密化される（試作 R で wR2 0.1118 前後） | C2 の座標か U が大きく動く、または REFINEMENT UNSTABLE |
| `e_synth_last` | H1' | `e_synth_mixed` の N99（2 行）を最後の原子の後ろに移す | 収束し、N99 の U は入力のまま | R と同じ（動かない原子が最後なら影響しない） |

`e_synth_mixed` の takanawa 側（`R` の試作）は収束する。H1' なら `e_synth_last` は収束し、`e_synth_mixed` と `e_middle` だけが乱れるはず。

実験の結果は 4 に書く。

## 4 結果

shelxl は 2 つの束で回した（1 回目の 13 入力、2 回目の 2 入力。合計 15 回）。2 回目の 2 入力は、1 回目の結果を見て足し、回す前にコミットした（`26b6a1f9`）。表の「U が入力のまま」は、shelxl の .res で動かない原子の U 6 個（等方性は 1 個）が入力と 1e-6 以内で一致したこと。

試作が正しいかを測る基準（3 の最後）の結果: (1) 動かないと予想した原子の U は、完了した 13 入力すべてで shelxl の .res の値が入力と一致した。(3) wR2 が簡単な試作（simple）と 0.0005 以内だったのは、予想を出した 12 入力のうち 10 入力。外れたのは `e_isor_later`（shelxl 0.1100、試作 0.1076）と `e_simu_later`（0.1113 対 0.1100）で、どちらも動かない原子への restraint。(2) は下の §2 の比べで確かめた。

| 入力 | 仮説 | shelxl | 予想（R）との比べ |
|---|---|---|---|
| `e_cmd_rev` | H1 | O6 の U が入力のまま。パラメータ 53、wR2 0.1118、GooF 0.810（`x_exyz_fix` と同じ値） | 合う。命令の順は関係ない |
| `e_file_rev` | H1 | C5 の U が入力のまま（C5 がファイルの後ろ）。O6 が動く。パラメータ 53、wR2 0.1156、GooF 0.815 | 合う。**ファイルの順**で決まる |
| `e_three` | H1 | O6 と N7 の U が入力のまま、C5 が動く。パラメータ 59、wR2 0.1058、GooF 0.763 | 合う。3 原子の群では 2 つ目と 3 つ目の両方 |
| `e_eadp_partial` | H2 | C5 と O6 の U が同じ値で動く、N7 の U が入力のまま。パラメータ 53、wR2 0.1058 | 合う。EADP で 1 つ目と共有した原子は動く |
| `e_eadp_later` | H2 | 動かない U は無い。C4 と O6 の U が共有で動く。パラメータ 47、wR2 0.0950（EADP を使った普通の精密化と同じ） | 合う。EADP の共有が優先される |
| `e_iso` | H3 | O6 の Uiso が入力のまま（0.045）、C5 が動く。パラメータ 43、wR2 0.0962 | 合う |
| `e_mixed_kind` | H3 | O6（等方性）が入力のまま、C5（異方性）が動く。パラメータ 48、wR2 0.1007 | 合う。混在でもエラーにならない |
| `e_part_fv` | H4 | O6 が入力のまま、FVAR 2 は 0.51072（動く）。パラメータ 53、wR2 0.1062 | 合う。PART と自由変数の占有率は関係ない |
| `e_sof_own` | H4 | O6 が入力のまま、FVAR 2 が動く。パラメータ 53、wR2 0.1106 | 合う。自分だけの自由変数の占有率は動く |
| `e_isor_later` | H4 | O6 が入力のまま。restraint 6。wR2 0.1100、C5 の U11 0.03679（`x_exyz_fix` は 0.04206）。O6 の su は 0.01031（restraint が無いと 0.01052） | **U は動かない点は合う。値は合わない**（試作は wR2 0.1077、C5 の U11 0.0284、O6 の su 0.00916） |
| `e_simu_later` | H4 | O6 が入力のまま。restraint 6。wR2 0.1113、C5 の U11 0.04241 | 動かない点は合う。試作の値とは少し違う（wR2 0.1102 対 0.1113、C5 の U11 0.04327 対 0.04241） |
| `e_isor_first` | H4 | O6 が入力のまま。restraint 6。wR2 0.1061、C5 の U11 0.02561 | 動かない点は合う。C5 の U は試作と合う（U11 0.02558 対 0.02561）。wR2 は 0.1063 対 0.1061 |
| `e_synth_mixed` | 前の調べ | **サイクル 2 の後に `** REFINEMENT UNSTABLE **` で止まる**（80 パラメータ。サイクル 1 で C2 が 0.190 Å、サイクル 2 で 0.233 Å 動く。wR2 0.1063 → 0.3202）。120 秒の上限には当たらなかった | R は外れ（試作は収束する）。N99 が 2 つ目の原子で、後ろに C2 などが続く |
| `e_middle` | H1' | **サイクル 5 で UNSTABLE で止まる**（サイクル 1 で C2 が 0.107 Å、サイクル 4 で 0.499 Å、サイクル 5 で 8.0 Å。wR2 0.0875 → 0.198 → 0.346 → 0.523 → 0.806）。O6 の後ろの C2、C3、C4 が壊れる | **R は外れ**（試作は収束し wR2 0.1119） |
| `e_synth_last` | H1' | 収束。N99（最後の原子）の U が入力のまま。パラメータ 80、wR2 0.1088、GooF 0.798 | 合う（試作 §2 の基準外 1 項目 / 174） |

### 試作との §2 の比べ

`scripts/dev/proto_exyz_frozen_u.py`（takanawa の製品は変えず、プロセスの中だけで `refine` を差し替える）。保存した shelxl の出力（新しく shelxl を回していない）と `takanawa.dev.compare` で比べた。数は §2 の基準外の項目数。

| 入力 | 項目数 | 現状の takanawa | simple（U の shift を 0 にするだけ。OSF は別に解く） | joint（OSF も同じ解の 1 つのパラメータ） |
|---|---|---|---|---|
| `x_exyz_fix`（点検の入力） | 120 | 82 | 17 | 5 |
| `x_exyz_fv`（点検の入力） | 120 | 81 | 19 | 5 |
| `e_cmd_rev` | 120 | 82 | 17 | 5 |
| `e_file_rev` | 120 | 95 | 19 | 14 |
| `e_three` | 138 | 87 | 32 | 1 |
| `e_eadp_partial` | 138 | 97 | 19 | 5 |
| `e_eadp_later`（動かない U が無い） | 120 | 0 | 0 | 0 |
| `e_iso` | 100 | 12 | 6 | 0 |
| `e_mixed_kind` | 110 | 57 | 13 | 5 |
| `e_part_fv` | 120 | 81 | 19 | 5 |
| `e_sof_own` | 120 | 87 | 18 | 6 |
| `e_isor_later` | 120 | 78 | 55 | 46 |
| `e_simu_later` | 120 | 82 | 15 | 19 |
| `e_isor_first` | 120 | 84 | 6 | 17 |
| `e_synth_last`（P 1 21/c 1、N、8 原子） | 174 | 96 | 15 | 1 |

- simple は、座標と U の値は shelxl と §2 の基準で合う（基準外の行は R1・GooF と、C5・O6・C3 の U の su）。GooF は 0.801 対 0.810、R1 は 0.0444 対 0.0450、C5 と O6 の U の su は 6〜10% 大きい。
- joint は、OSF（1.07188 対 shelxl 1.07181）、C5 の U（`x_exyz_fix` で 0.04203 0.02126 0.00861 −0.00498 −0.01729 0.01637 対 0.04206 0.02153 0.00868 −0.00509 −0.01729 0.01634）、su（C5 と O6 の U の su は 1% 以内）、統計（`statistics_at_osf` の規約。wR2 0.1119 対 0.1118、GooF 0.8115 対 0.810）が合い、残るのは R1 と GooF の最後の桁（shelxl は 8 サイクルでも収束せず、最後の状態が途中の道に依る。takanawa の OSF の道は 1.0707、1.0718、1.0719… と単調、shelxl は 1.07117、1.07066、1.07001、1.07148、…、1.07181 と一度下がる）。
- joint で §2 の基準外が多い 4 入力のうち、`e_isor_first` は C5 の U の値が shelxl と合い（基準外は su と R1・GooF の最後の桁）、`e_file_rev` は R1 と su の最後の桁（O6 が 1 つ目の原子で U の su が大きい）。`e_isor_later`、`e_simu_later` は動かない原子への restraint で、値が合わない（restraint が効く強さが shelxl のほうが弱い。上の表の O6 の su）。理由は調べていない。

## 5 規則（分かったこと）

R（動かない原子が原子の並びの最後にあるとき）:

1. EXYZ の群で、ファイルの順で 2 つ目以降の原子の U は、**その原子が 1 つ目の原子と同じ EADP の群に入っていなければ**、精密化されない（命令の中の順ではない。3 原子の群では 2 つ目と 3 つ目の両方。異方性の 6 個も等方性の 1 個も）。
2. その U はパラメータの数に入り（EXYZ で xyz の 3 つが減るだけ）、su も書かれる（正規方程式に列が入る）。shift だけが当たらない。
3. 1 つ目の原子の U には、動かない U の列も入れた全体の解の shift が当たる。その結果は最小二乗の最小ではない（wR2 は takanawa の独立な精密化より大きい。0.1118 対 0.0950）。
4. OSF は、同じ解の 1 つのパラメータで、動かない U の shift を捨てたあとでも解のとおりに動く。最小のときの OSF（takanawa が別に解く値）とは違う（1.0718 対 1.0578）。統計は L.S. 0 の osf を入力のまま使うときの規約（wR2 は重みに最適な K、R1 は OSF そのまま、GooF は k_res/K を掛ける）で出る。
5. EADP が 1 つ目の原子と共有する群に入れば、動く（EADP の規則のとおり）。EADP が別の原子と共有する原子（`e_eadp_later`）は、動かない扱いにならない。
6. PART、自由変数の占有率、自分だけの自由変数、等方性と異方性の混在は関係しない。

R が成り立たない形:

- **動かない原子の後ろに原子があるとき**: 後ろの原子が壊れて UNSTABLE で止まる（`e_middle`、`e_synth_mixed`）。shelxl が動かない原子の U の shift を捨てずに、後ろの原子の番号のずれたパラメータ（C2 の座標など）に当てているように見える。どのパラメータに何が入るかは調べていない（2 入力しかない）。
- 動かない原子への restraint（ISOR、SIMU）: 動かない点は同じだが、restraint が効く強さが R の予想より弱い。

公開の資料にない shelxl のふるまいで、壊れた形（後ろに原子がある）を含み、誤りに見える。

## 6 製品の変更

`src/takanawa/shelx/policy.py` の `_check_shared` の末尾（持ち主の決定 (a)、c1b14320）。変えたのはこの関数と docstring だけ。`shared.py`（群の作り）、`refine.py`、`build.py`（モデル）は変えていない。

- 対象は EXYZ の群（`ins.shared_sites`）。群の原子のうち番号が一番小さい原子（ファイルの順で最初。命令の順ではない）を 1 つ目とし、ほかの原子が 1 つ目と同じ EADP の群に入っていなければ、その原子ごとにエラーを出す。
- EADP の群は `ins.shared_u` と、拒んだ EADP の群（`ins.shared_refused` の EADP。riding U や負の自由変数の U で別のエラーになる群）。拒んだ群も数えるのは、入力がその U を EADP で結んでいるから。入れないと「EADP で共有していない」という誤った文言が出る。判定の結果は変わらない（拒んだ群は別のエラーで止まる）。
- 文言（既存の形に合わせた）: `takanawa does not support EXYZ for an atom whose U is not shared with the first atom of the group by EADP (O6, line 12): shelxl does not refine that U`。名前と行は `insfile.display_name` と `_at`。
- 等方性・異方性・混在も同じ（H3）。EADP が別の原子とだけ結ぶ形（`e_eadp_later`）もエラー（H2。持ち主の文「1 つ目の原子と同じ EADP の群」のとおり）。
- 拒むのは `policy.check` を通る経路（`refine_files(strict=True)`。takanawa の command と、厳密な比べ）。開発用の既定（`strict=False`）は、spec §5 の既存の検査と同じく policy を通さない。モデル（`build.py`、`refine.py`）は今のまま。このため、モデルを直接作って回す試験（`refinement()`）の EXYZ だけの形は変えていない（8）。

## 7 調整外の手順

製品を変えていないので、製品の調整外の入力は登録していない。試作の確かめには、規則を作ったときに使っていない入力が 1 つある: `e_synth_last`（空間群 P 1 21/c 1、元素 C・O・N、8 原子の鎖、`eadp_synth` の seed 2）は、1 回目の 13 入力の結果から R を作ったあとに足した入力で、joint の試作の §2 の基準外は 174 項目中 1（FVAR 2 の su 0.0286 対 0.02947）だった。

## 8 試験

**単体（`tests/unit`）**: `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q tests/unit`: **2811 passed、failed 0**（65 秒）。製品の検査を足す前は 2799 件（調べの時点の記録）。

**追加した単体の試験（`tests/unit/test_shared.py`、12 件）**:
- 拒む形（6 件）: `EXYZ C1 C2`（EADP なし）、`EXYZ C1 C2 C3`（3 原子、どれも結ばれない）、`EXYZ C1 C2 C3` と `EADP C1 C2`（3 つ目が結ばれない）、`EXYZ C1 C2` と `EADP C2 C3`（EADP が別の原子とだけ結ぶ）、`EXYZ C1 C3` と `EADP C1 C2`（1 つ目は結ばれているが C3 が群の外）、`EXYZ C3 C2 C1` と `EADP C1 C2`（命令の順とファイルの順が違う。エラーは C3 だけ。命令の順で判断すると C1 と C2 が出る）。
- 通る形（4 件）: `EXYZ C1 C2` と `EADP C1 C2`、`EXYZ C3 C2 C1` と `EADP C1 C2 C3`（命令の順は関係ない）、`EXYZ C1 C2 C3` と鎖の `EADP C1 C2`・`EADP C2 C3`、群の外の別の `EADP C3 C4` があっても通る。
- 等方性と混在（1 件）: 等方性の `EXYZ C1 C2` は拒み、`EADP C1 C2` を足すと通る。異方性と等方性の混在の `EXYZ C1 C2` も拒む。
- 拒んだ EADP の群（1 件）: riding U の `EADP C6 H6` と `EXYZ C6 H6` は、riding U の 1 件だけ（入力は U を EADP で結んでいるので、同じ U に 2 件目を出さない）。

**変えた既存の試験（EXYZ だけの入力に新しいエラーが出たもの、5 件）**:

| 試験 | 変えたこと | 理由 |
|---|---|---|
| `test_shared.py::test_the_instructions_are_accepted` | `EADP C1 C2` と `EXYZ C2 C3` → `EADP C2 C3` を足した | 目的は EADP と EXYZ の組が通ること。EXYZ の C3 を EADP で結んだ（EXYZ だけの形ではない） |
| `test_policy.py::test_partly_fixed_coordinate_with_exyz_of_other_atoms_is_refused`（通る側の対照） | `EXYZ C3 C4` → `EXYZ C3 C4` と `EADP C3 C4` | 目的は、一部だけ固定の座標が無いとき、ほかの原子の EXYZ で誤りにならないこと。対照の形を EADP のあるものにした。固定の側（`_refused`）は `any` の判定なので変えていない |
| `test_shared.py::test_riding_u_and_afix_atoms_are_refused`（`EXYZ H6 C5`） | 件数を 1 → 2（AFIX の群の件と、新しい件） | 目的は EXYZ の AFIX 原子の拒否。EADP を足すと AFIX の件が EADP にも出て形が変わるので、両方の件を確かめた |
| `test_shared.py::test_the_parent_of_an_afix_group_may_not_share_its_site`（`EXYZ C6 C5`） | 件数 1 → 2（親の件と、新しい件） | 同上。目的は AFIX 群の親の拒否 |
| `test_shared.py::test_exyz_with_no_cycles_is_refused_because_shelxl_does_not_finish`（L.S. 0） | 件数 1 → 2（L.S. 0 の件と、新しい件） | 同上。目的は L.S. 0 の拒否 |

**変えなかった試験**: モデルを直接作って回す試験（`test_shared.py` の `refinement()` を通すもの、例 `EADP C1 C2 C3` と `EXYZ C4 C5`、`EADP C1 C2` と `EXYZ C4 C5`。`test_the_model_ties_u_and_sites_once` は `build.build` だけ）は policy を通らないので、EXYZ だけの形のまま残した。`tests/shelxl/test_eadp_exyz_shelxl.py` と `scripts/dev/compare_eadp_exyz.py` の EXYZ の入力は、すべて `EADP` で同じ組を結んでいるので変えていない（結果は下）。`scripts/dev/` の再現器・試作は変えていない。

**全体の試験（`PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`、既定の `-m 'not slow'`）**: 4556 passed、failed 0、xfailed 2、skipped 18（`tests/data/cod` に寄託データが無いときに skip する試験の一部と推定。内訳は確かめていない）。`-m 'not slow'` の 603 件は slow の試験で、下の slow の回で回した。警告 5 件は `refine.py:1384` の RuntimeWarning（`np.sqrt` の除算。`refine.py` は変えていない）。時間 4063 秒（1 時間 8 分）、終了コード 0。shelxl の comparison（`tests/shelxl/test_eadp_exyz_shelxl.py` の QUICK の 16 件）は、skip の条件（shelxl が無い）に当たらず、すべて回った。。shelxl を使う試験も含む。

**slow の全部（`-m slow`）**: 587 passed、failed 0、xfailed 16、skipped 0。`-m slow` で選ばれた 603 件（上の全体の回で deselected の 603 件と同じ）のうち、587 件が通り、16 件は xfail（内訳は確かめていない）。警告 2 件は Q peak の既知の差の注意（`fourier_check.py`。この変更とは無関係）。時間 1245 秒（20 分 45 秒）、終了コード 0。EADP・EXYZ の slow の comparison（`h_cod_1566848_eadp`、`h_cod_2023204_eadp`、`h_cod_2243923_eadp`、`h_cod_2020000` の riding の試験）は、この回で通った。。

## 9 確かめていないこと

- 動かない原子の後ろに原子があるとき、shelxl がどのパラメータに何を当てているか（2 入力、どちらも UNSTABLE で止まった）。
- 動かない原子への restraint の重みが R と違う理由（ISOR 1 入力、SIMU 1 入力）。DELU・RIGU は、EXYZ の群の 2 原子の間では takanawa が距離 0 の対としてエラーにしているので、動かない原子とほかの原子の間の形は確かめていない。
- 前の調べの「終わらない」形。`eadp-exyz.md` の 77 行の入力そのものは残っていない。同じ形（P 1 21/c 1 の鎖、C1 と N99 が同じ席、占有率 21 と −21、EXYZ だけ）を作って 1 回回したが、shelxl は終わった（UNSTABLE と書いて止まる）。120 秒の上限に当たる形は見つかっていない。
- 動かない原子が 1 つ目の原子と同じ PART の別の残基にあるとき、AFIX 群の原子、riding の H、特殊位置、TWIN・EXTI・SWAT との組。takanawa はこれらをすでにエラーにしているか、EXYZ との組を確かめていない。
- joint の試作の道（OSF の単調な動き）が shelxl の道（一度下がる）と違う理由。shelxl の最後の状態（C5 の U22 0.02153 対 0.02126、OSF の差 7e-5）の差は、収束していない最小二乗の道の違い。

## 10 shelxl の実行回数

**15 回**（上限 25）。1 回目 13 回（`e_cmd_rev`、`e_file_rev`、`e_three`、`e_eadp_partial`、`e_eadp_later`、`e_iso`、`e_mixed_kind`、`e_part_fv`、`e_sof_own`、`e_isor_later`、`e_simu_later`、`e_isor_first`、`e_synth_mixed`）、2 回目 2 回（`e_middle`、`e_synth_last`）。鍵付き、`-t1`、`SHELXL_MEM=2g`、1 回 120 秒の上限（どれも数秒で終わった）。点検の出力（`x_exyz_fix`、`x_exyz_fv` と、それらの EADP つきの対照）は保存したものを使い、新しく回していない。バイナリの解析、内部の表や定数の取り出しはしていない。製品の検査を足したあとの試験（全体と slow）の中の shelxl の実行は、この数に入れていない（8）。

## 11 選択肢と持ち主の決定

| 選択肢 | 内容 | 大きさ・長所と短所 |
|---|---|---|
| (a) **確かめた形以外はエラーにする**（おすすめ） | EXYZ の群の原子が、群のファイルの順で 1 つ目の原子と同じ EADP の群に入っていなければエラー。文言は `EXYZ ... without EADP: shelxl does not refine the U of the later atoms of the group ...` 程度 | 小（`policy.py` の `_check_shared` に数行と試験。spec の EADP・EXYZ の行に 1 文）。害のある入力は止まる。shelxl が壊れる形にも合わせなくてよい。EXYZ だけで使う入力は使えなくなるが、shelxl 自身がその U を動かさず後ろの原子を壊すので、使われる形ではない |
| (b) 規則 R（動かない原子が最後で restraint が無い形）だけ合わせ、それ以外はエラー | joint の試作を製品にする（OSF を最小二乗のパラメータにする別の道）。後ろに原子がある形、動かない原子への restraint はエラー | 大（`refine.py`、統計、su、`.res`、`.lst`。200 行以上の見込み）。§2 の基準外は 1〜6 項目に減るが 0 にならない（R1 と GooF の最後の桁。shelxl が収束しない道に依る）。誤りに見えるふるまいを再現する。使われない形のために大きい変更をする |
| (c) 単純な規則だけ（U の shift を 0 にする。simple） | OSF は今のまま別に解く。座標と U は §2 の基準で合う | 小〜中（30〜50 行）。§2 の基準外が 15〜30 項目（R1、GooF、su）残るので、「shelxl と §2 で合う」にならない。後ろに原子がある形は合わない（エラーにするか、合わないまま受け付ける） |
| (d) 記録だけ | 今のまま（独立に精密化。shelxl と違う値を黙って出す） | なし。R31 のまま残る |

持ち主は (a) を選んだ（2026-11-15 18:39 ごろ）。製品の変更は 6、試験は 8。

### spec の文案

spec の `EADP, EXYZ` の行に、「次はエラー（確かめていない）」の一覧のあとに足す文（一覧の項目の並びに合わせて、確かめていない形ではなく、持ち主の決定でエラーにする形として書く）:

> EXYZ の群の原子で、群のファイルの順で最初の原子と同じ EADP の群に入らないもの（EADP の無い EXYZ を含む）はエラー。shelxl はその原子の U を精密化せず、動かない原子の後ろに原子があると `REFINEMENT UNSTABLE` で止まる（`findings/exyz-without-eadp.md`）。

decisions に足す（番号は決めない。持ち主の決定、2026-11-15）:

> EXYZ だけで EADP が無い群（群の原子が、群のファイルの順で最初の原子と同じ EADP の群に入らない形）はエラーにする。shelxl は 2 つ目以降の原子の U を精密化せず、動かない原子の後ろに原子があると壊れる。規則は、動かない原子が最後で restraint が無い形について分かった（OSF を最小二乗のパラメータに持つ別の道の試作は、保存した 15 入力のうち 11 入力で基準外が 0〜6 項目まで合った）が、製品にするには大きく、誤りに見えるふるまいなので合わせない。
