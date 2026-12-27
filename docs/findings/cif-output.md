# CIF 出力（ACTA）（2026-12-27、issue #11、D-162、D-168）

ACTA のある .ins では、精密化のあとに `name.cif` を書く。ACTA が無ければ書かず、前からある `name.cif` には触らない。項目の順、loop の列、桁位置、空行、su の丸めは SHELXL 2025/1 に合わせ、説明の文は takanawa の言葉で書く。名乗りは `takanawa-<版>`（`_audit_creation_method`、`_computing_structure_refinement`、`_refine_ls_extinction_method`）。`_shelx_SHELXL_version_number` は書かない。

書き出しは `src/takanawa/cif_writer.py`（1 項目 1 か所。値は `.lst`・`.res`・`.fcf` を作るオブジェクトから取る）。確かでない値は `?` にし、SHELXL が埋める項目なら、画面と `.lst` に 1 行で項目名を挙げる（`Warning: x.cif has '?' for items that takanawa does not make: ...`）。

## 1. 調べ方

- 比べる道具は `scripts/dev/compare_cif.py`。SHELXL の `name.cif` と、その隣の `.ins`（`.hkl`・`.fab` は隣か、CIF の埋め込みから）で takanawa を回し、項目ごと、loop の行ごと（原子のラベルと対称の記号が鍵）に比べる。f'・f'' は SHELXL の CIF の値を DISP で与える（mu は takanawa の値）。名乗りと文言は比べない。ただし双晶、completeness、`.fab`、併合、絶対構造の文は、何を言っているか（成分の数、inversion か、perfect か、どの成分か、どの方法か）を比べる（`meaning`）。
- 正解は、手元に残っていた SHELXL 2025/1 の出力: COD の 86 構造と、命令を変えた 514 本の実行。CCDC 2333601（手元の 2025/1 の出力と比べた）と 2506278（2025/1 の出力は無い。deposit は Olex2 を通った 2018/3 の CIF なので、行の過不足だけを見た）。
- 分からない決まりは、COD の小さい構造と合成の入力で SHELXL を回して調べた（空間群 230 の標準の設定とその他の設定、波長、WGHT、TEMP、`.hkl` の後ろの行、`;` で始まる行、ASCII でない文字、NOHKL、PLATON の形の `.fab`、SWAT、restraint の flag、固定の U）。

## 2. 決まり

### 見出し、化学、空間群

- データブロックは `data_` + 名前（空白は `_`）。
- `_atom_type_scat_source`: 係数を書いた SFAC の元素では、SHELXL は（2018/3 の公開された CIF で）International Tables と書く。takanawa は入力の SFAC と書く（わざと違える所）。
- `_chemical_formula_sum` は UNIT / Z。C、H、ほかはアルファベット順（C が無ければ全部アルファベット順）。整数は `I2`、端数は 2 桁（`C20.50`）。1 は数を書かない。
- `_chemical_formula_weight` は `.lst` の cell weight / Z。`_chemical_formula_moiety` は `?`。
- 空間群の 4 項目は、各番号の標準の設定（230 全部を SHELXL で確かめた）と、SHELXL が名前を出すその他の設定（P 1 n 1、P 1 21/n 1、I 1 a 1、P 21 21 2 の並べ替え、R の菱面体の軸など）。それ以外の設定と、原点の違う群は 4 つとも `?`。H-M は単斜晶の `1` を省き、origin choice の `:2` を省く。Hall は、cctbx と SHELXL が違う記号を使う 13 の群を表にした。番号が `?` のときは 1 桁右に書く。
- 対称操作の並びは `.fcf` と同じ順。ただし**並進を 1 未満に戻さない**（centring を足したまま、例 `-x+1, y+1/2, -z+1/2`）。

### 格子、結晶、回折

- 格子は ZERR の su で `7.1234(5)`。su が 0 なら数だけ。体積の su は、対称で同じになる軸と角（正方、三方、六方は a = b。立方と菱面体は a = b = c と 3 つの角）を一緒に動かす。三斜の 1 構造で 0.13（takanawa）と 0.11（SHELXL）で、理由は分からない。
- 温度は TEMP + 273 を整数にして `(2)`（`_cell_measurement_temperature` と `_diffrn_ambient_temperature`）。
- F(000) は整数、密度と mu は 3 桁。SIZE は大きい順に max、mid、min。
- `_shelx_estimated_absorpt_T_min/max` は、SIZE があれば `?`（推定の式が分からない、D-168）。
- 波長は 3 桁で表せれば 3 桁、そうでなければ 5 桁まで。`_diffrn_radiation_type` は 0.71073 `MoK\a`、1.54178 `CuK\a`、0.56086 `AgK\a`、1.34139 `GaK\a` の ±0.001 Å。ほか（Co、Fe、Cr も）は `?`。
- `_diffrn_reflns_number` は読んだ数 − 拒否した数。併合済みのデータ（`Input data appear to be merged`）では `av_R_equivalents` と h, k, l の限界が `?`。
- `theta_min/max` は精密化する独立な反射から（HKLF 5 は測定の行から）。欠けた反射（系統的消滅）は入れない。`theta_full` は `Reflection statistics` の 2 つめの列の d から。割合は、可能な反射が 0 個なら `0.000`（`ACTA 1`）。
- Friedel の 3 項目は、中心対称なら `0.000`、`.`、`.`。

### 精密化

- `Fsqd`、`full`、`calc`。重みの式は `w=1/[\s^2^(Fo^2^)+(aP)^2^+bP...] where P=(Fo^2^+2Fc^2^)/3`（0 の項は書かない。f が 1/3 でなければ `fFo^2^+(1-f)Fc^2^`）。WGHT の c は takanawa が前から受けつけない。
- `_atom_sites_solution_hydrogens` と `_refine_ls_hydrogen_treatment` は H ごとに決めて合わせる: AFIX で毎サイクル置き直すもの（riding、回る基）は `geom`（AFIX n3 などの riding_h）か `difmap`、処理は `constr`（U も refine すれば `refU`、n = 8 は `mixed`）。それ以外は `difmap` で、座標が固定なら `refU`/`constr`/`noref`、自由なら `refall`/`refxyz`。2 種類以上は `mixed`（`refall` と `refxyz` だけなら `refxyz`）。H が無ければ `.` と `undef`。
- extinction は EXTI が無ければ `none` と `.`。
- `_refine_diff_density_*` は差フーリエの値（無ければ `?`）。

### 説明の文（双晶、completeness、併合）

- 双晶の成分の数は、最初の成分も含めた全部。HKLF 4 は TWIN の成分の数、HKLF 5 は領域の数（`.lst` の数と同じ）。サイクルの行からは数えない。
- `_refine_special_details`: SHELXL は「N-component [perfect ][inversion ]twin」と書く。行列式が −1 の則が 1 つでもあれば inversion twin（反転そのものでなくても。takanawa は、対称心のある構造ではこう書かない（反転双晶はありえないので。わざと違える所）。鏡映、4 回回反、n < 0）。BASF が無ければ perfect。TWIN の n = −2 は SHELXL が `PARAMETER OUT OF RANGE`。
- **HKLF 5 で領域が 1 つなら双晶と書かない**（SHELXL は「2-component perfect twin」と書く）。
- completeness: TWIN のある HKLF 4 と HKLF 5 では、`Reflection statistics` が 1 つの成分（TWST、なければ 1）の反射だけを数えたとき、その成分を含む反射だけと書く。全部の成分を数えたとき（BASF が無い、TWIN の n < 0、TWST 0）は書かない。SHELXL は BASF が無くても n < 0 でも「component 1 only」と書くが、`.lst` は `all twin components combined (TWST 0 set)` なので、数えたとおりにする（TWST 0 では SHELXL も書かない）。
- `.fab`（ABIN）があれば、その値を足したと書く。併合した（MERG 0 でなく HKLF 5 でもない）なら結晶類で平均したと書き、MERG 3 では Friedel の対も平均したと書く。

### 絶対構造

対称心の無い構造では、必ず 3 項目（details、Flack、`_chemical_absolute_configuration`）を書く。対称心があれば書かない。上の条件から先に当てる。

| 条件 | details | Flack |
|---|---|---|
| どの元素も f'' が 0 | 決められない | `?` |
| HKLF 5 | `?`（警告） | `?`（SHELXL は商の Flack x） |
| 純粋な反転双晶（TWIN が反転だけ）、BASF あり | inversion twin | BASF と su |
| 同上、BASF なし | perfect inversion twin | 0.5 |
| ほかの双晶で、行列式 −1 の則がある | 反転を含むので決められない | `?` |
| ほかの双晶（行列式 +1 だけ） | `?`（警告） | `?`（SHELXL は商の Flack x） |
| 双晶でない | `.lst` の Flack x と同じ判断（Parsons の商か、su が小さいときの古典の当てはめ。su は 0.999 より大きく書かない） | その値 |

`_chemical_absolute_configuration` はいつも `?`。

### ACTA と MERG 3、4

対称心の無い空間群で MERG が 3 以上の入力は、SHELXL が `** ACTA requires MERG <3 for non-centrosymmetric space group **` で止まるので、takanawa も同じ文で止まる（CGLS、L.S. 0、FMAP 3、HKLF 5 の条件より先）。対称心のある群では書く。

### R_free（L.S. n -m）

`_refine_ls_number_reflns` と R の項目は作業の組のもの。R_free の項目は SHELXL も書かない。

### 値と su の書き方

- su があれば、su が最後の桁で 2〜19 になる桁数（多くても項目ごとの上限。座標 5、U と占有率 3 など）。それより小さい su は `(0)` か `(1)`。`-0.000` は書かない。
- 精密化していないパラメータ（固定、対称で決まる、riding の H の座標）は su なしで決まった桁（座標 6 桁）。

### 原子

- 占有率、`site_symmetry_order`、`calc`（riding_h の AFIX の H）/ `d`。
- posn の flag: `D`（DFIX/DANG/SADI の原子）、`R`（riding、回る基）、`G`（rigid group）、`S`（特殊位置で riding でない）。
- adp の flag: `T`（異方性で、特殊位置の条件がある）、`U`（固定の U、等方で riding の U か free variable の U、SIMU/ISOR/DELU の原子）。**RIGU では `U` を付けない**。FLAT、CHIV では何も付かない。
- `_atom_site_refinement_flags_occupancy` は、sof（`.res` に書く値から 10 を除いたもの。特殊位置の割合を含む）が 1 でなければ `P`。
- disorder の group は PART の番号。assembly は、PART のある原子を次でまとめ、最初の原子の順に A、B…: 互いに結合している。同じ PART 0 の原子に結合している（H どうし、H 以外どうし）。占有率が同じ free variable に従う。27 個目からの assembly は `?`（警告）。

### 幾何

- bond と angle は、BOND の表と同じ結合（**精密化の前の形**で決めた接続。H の行は `BOND $H` のとき。精密化で原子が大きく動く構造では、後の形で決めると行が増える）。
- **角の両端の原子が違う PART（0 でない）なら、その角は書かない**（`.lst` の表には全部ある）。COD 2023004 の 2 行だけは、対称の像が入る組で SHELXL が書いていた（決まりは分からない）。
- torsion は CONF があるときだけ。CONF があって行が無ければ空白の 1 行。
- hbond は `HTAB D A` があるとき。ラベルに PART の印（`^a`）が付くのはこの loop だけ。`publ_flag` は `yes`。行が 1 つも無いと SHELXL は見出しだけの loop を書く（CIF として読めない）ので、takanawa は何も書かない。
- 対称の記号は CIF の操作の番号と並進（`2_655`）。単位の操作は `.`。

### 埋め込み

- `_shelx_res_file`、`_shelx_hkl_file`、`_shelx_fab_file` とその checksum。checksum は埋め込んだ文の 32 より大きいバイトの和 s で `((s mod 714025)×1366+150889) mod 714025 mod 100000`。
- 各行の行末の空白を落とす。`;` で始まる行は `)` にする（SHELXL は `;` だけの行を直し、ほかの `;` で始まる行はそのままで、読めない CIF になる。takanawa は全部直す）。ASCII でない文字はそのまま。
- `ACTA NOHKL` でも SHELXL は `.hkl` を埋め込む（takanawa も）。

### `.hkl` の `0 0 0` の後ろの行

- データの終わりは、読み手と同じく h、k、l の欄が全部 0（空欄も 0）の最初の行。空行もそうで、その後ろの項目も取る。
- `_項目 値` の行は CIF で `?` の所にだけ入る（`?` でない項目、知らない項目は入れない。名前の大文字小文字が違うと入れない）。項目だけの行は、**行頭に空白がある**ときだけ数え、次の行の `;`（または `)`）で挟んだ文か、引用符の値を取る。同じ項目は後のものが勝つ。
- SHELXL は壊れた値もそのまま書き、読めない CIF になる。takanawa は値を CIF の 1 語として読む。素の語が 2 つ以上なら引用符で囲む。次は入れず、項目名と理由を警告する: 閉じない引用符、閉じない `;` の本文、空の本文、値の位置のコメント、`data_` `loop_` `save_` `stop_` `global_` `_` `$` `[` `]` で始まる値、値の後ろに余りがある行（引用符で囲めないもの）、項目名の後ろのタブ、値の無い行。閉じる `;` の後ろに何かあるときは、本文は使い、後ろを使わないと言う。
- 本文の中の `;` は 1 文字も失わない（行頭の `;` だけが本文を閉じる）。

### CIF が書けなかったとき

一時ファイルに書いて置き換える。書けなければ「`name.cif` は書けなかった。残っているのは前の回のもの」と警告し、ほかの出力は残す。

## 3. 速さ

2442 パラメータ（CCDC 2506278）で CIF の書き出しは 0.3〜0.4 秒（全体 22〜26 秒）。

## 4. 比べた結果（COD 86 構造）

86 のうち 81 を比べた（5 つは takanawa が前から扱わない入力で止まる: AFIX の相手が無い、HKLF 5 の波長の列、負の PART の特殊位置、SAME と特殊位置）。下に無い項目は全部一致。`close` は最後の桁か su 程度の差。

| 項目 | 同じ | close | 違う | `?` | 理由 |
|---|---|---|---|---|---|
| `_chemical_formula_weight` | 17 | 50 | 14 | 0 | 原子量の表の違い（差は最大 0.03 %） |
| `_exptl_absorpt_coefficient_mu` | 20 | 37 | 24 | 0 | 質量吸収係数の表の違い（`.lst` と同じ値。差は Ir を含む Cu の 1 構造で 2.8 %、ほかは 0.5 % 以下） |
| `_exptl_crystal_density_diffrn` | 75 | 6 | 0 | 0 | 原子量 |
| `_shelx_estimated_absorpt_T_min/max` | 28 | 0 | 0 | 53 | 式が分からない（D-168） |
| `_cell_volume`、`_cell_length_c`、`_cell_angle_gamma` | 76〜80 | 1〜5 | 0〜1 | 0 | su の丸め、三斜の体積の su |
| `_diffrn_reflns_theta_min` | 80 | 0 | 1 | 0 | 一般の双晶で、SHELXL が消滅する (001) を数える |
| `_reflns_number_gt` | 78 | 3 | 0 | 0 | 2σ の境目 |
| `_exptl_absorpt_process_details` | 80 | 0 | 1 | 0 | SHELXL が値の無い項目を書く形 |
| R、wR、GooF | 63〜79 | 1〜16 | 1〜2 | 0 | 精密化の値の差（`.lst` と同じ） |
| `shift/su_max`、`_mean` | 8、40 | 22、28 | 51、13 | 0 | `.lst` でも違う（前から） |
| `_refine_diff_density_*` | 45〜66 | 9〜14 | 4〜27 | 0 | 差フーリエの格子と値（`.lst` と同じ） |
| 座標（x、y、z） | 約 3090 | 約 270 | 約 90 | 0 | 精密化の差（riding の H は 1e-5 程度） |
| U（iso と aniso） | 1934〜3364 | 39〜85 | 0〜5 | 0 | 同上 |
| 占有率 | 3429 | 25 | 0 | 0 | 同上 |
| bond、angle、torsion の値 | 2493〜6013 | 86〜344 | 3〜7 | 0 | 同上 |

flag の 3 項目、disorder の 2 項目、hbond の行、H の 2 項目、重みの式、空間群の 4 項目は全部一致した。説明の文は、`_reflns_special_details` と `_refine_special_details` の意味が 81 構造全部で一致し、絶対構造は Parsons の商の数が違う 1 構造（835 と 833。`.lst` でも出る）を除いて一致した。項目と行の並び（`shape`）は、上の `process_details` の 1 構造を除いて一致。

### 行の過不足と順

| | 構造 | 行 | 中身 |
|---|---|---|---|
| angle の対称の記号か両端の順だけ違う | 19 | 437 | 特殊位置の同じ像を表す操作の選び方、等距離の隣の並び。SHELXL の選び方に一貫した決まりは見つからなかった |
| angle の原子が違う | 4 | 欠け 263、余り 143 | 接続が違う（下） |
| bond の対称の記号だけ違う | 6 | 36 | 同上 |
| bond の原子が違う | 4 | 欠け 19、余り 11 | K、Rb、B、Au–Au など。takanawa の `.lst` の接続が SHELXL と違う（前から） |
| bond の順だけ違う | 11 | | 等距離の隣の並び（`.lst` の警告と同じ） |
| torsion の行 | 2 | 欠け 19 | 上の接続の違いから |

514 本の実行（495 本を比べた。19 本は takanawa が扱わない入力）でも同じ種類の差だけだった。説明の文は、絶対構造が商の数の違う 16 本と、takanawa が Flack x を作らない 18 本（HKLF 5 10、一般の双晶 8）を除いて一致した。違いが大きく見える項目は、収束していない実行の座標と R 値。書いた CIF は全部 `iotbx.cif` で読め、checksum が合った。

### CCDC

- 2333601（1529 パラメータ）: 2025/1 の出力と比べて、bond、angle、torsion の行は全部一致。違うのは F.W.、mu、推定の透過率（`?`）と、精密化が収束しないことから来る値（R、GooF、shift、差フーリエ、座標、U、幾何の値）。
- 2506278（2442 パラメータ）: 2018/3 の deposit と、bond、angle、torsion の行の過不足は無い。

## 5. ほかの出力

ACTA のある COD の 86 入力で、main と `.res`、`.fcf` は同じ。`.lst` は時刻とメモリの行だけが違う（と、無くなった「CIF は書かない」の警告）。

## 6. していないこと

- PLATON（checkCIF）での確かめ（D-162）。
- 推定の透過率、`_chemical_formula_moiety`、`_chemical_absolute_configuration`。
- 一般の双晶（行列式 +1）と HKLF 5 の Flack x。
- 角度の PART の決まりの例外（2023004 の 2 行）と、金属の周りの torsion を SHELXL が CIF に書かない場合（2023004 の 1 構造。`.lst` には書く。決まりは分からず、takanawa は `.lst` と同じに書く）。
- SWAT の入力: SHELXL の CIF に SWAT だけの項目は増えない。合成の入力では takanawa の SWAT の精密化が `g would become ... below 0` で止まった（SHELXL は通る。CIF とは別の、SWAT の制限）。
- CONF で、結合していない原子を名指しした torsion は SHELXL は書かない。takanawa は `.lst` と同じに書く。
