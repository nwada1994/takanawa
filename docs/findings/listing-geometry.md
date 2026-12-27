# .lst の幾何の表（CONF、RTAB、MPLA、HTAB と .res の HTAB の行）（step L-6d、2026-11-23）

[listing-sections-2.md](listing-sections-2.md)（L-6-0）の §2.5 の 4 つの節（34b CONF、34d RTAB、34e MPLA、34c HTAB）を、共分散を使って shelxl の .lst と同じ見出し・欄の幅・桁・空行・行末の空白で書いた。調べの途中で、**名前つきの `HTAB D A` の表（`Specified hydrogen bonds`）**と、RTAB の DIST・ANGL・CONT の 3 つのコードの表が、過去の出力に多くあることが分かったので、それも書いた（§1）。実装は `src/takanawa/geometry_listing.py`（新規）、`job.py`（`_geometry_tables`、`_htab_for_res`、`Listing.extra_blank`、凡例）、`bond_listing.py`（共分散の元 `CovarianceSource` と AFIX の su の規則 `AfixSu` を BOND と共有）、`shelx/write_res.py`（.res の追記）、`shelx/policy.py`（4 つの命令の「無視する」警告を外した）。比べの道具は `src/takanawa/dev/listing_geometry_check.py`（試験が使う）、`scripts/dev/probe_listing_geometry.py`（数える、過去の入力に takanawa を当てる）、`scripts/dev/probe_listing_geometry_rules.py`（過去の出力で規則を試す）。

## 基準

- main のコミット: 9aa2b235（spec v2.01、D-120、decisions D115）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- 規則は shelxl の過去の出力から決めた。集めた数は `probe_listing_geometry.py count` で出る（`out/` の下の shelxl の .lst を同じ内容を除いて **15970 本**。表が出るもの: CONF 2091、`Specified hydrogen bonds` 1497、MPLA 330、`Hydrogen bonds with`（探索）627、`Dihedral angle TORS` 118、`Distance DIST` と `Angle ANGL` 108（それぞれ）、`Distance CONT` 3。.ins に命令があるもの: CONF 2074、HTAB 1550、MPLA 333、RTAB 229）。独立な構造はセルで数えて CONF・HTAB・MPLA・RTAB の表のある 2187 本（この 4 つのどれかが出る .lst の、内容の異なるもの）で **58**。実データ（COD・CCDC）と、restraint の調べの合成の入力（`restraint-order` など、5 原子ほどの模型）が混ざる。CCDC の入力・出力の中身（座標、角、距離、su の値）はここに写さない（数と規則だけ）。
- shelxl を回したのは試験の外で **1 回**（§9）。足した試験は shelxl を回す（`tests/shelxl/test_listing_geometry_compare.py`）。

## 1. 節ごとに書いた形と出る条件

置き場所は BOND、CONF、RTAB の表（コードごと）、`Specified hydrogen bonds`、MPLA、`Hydrogen bonds with`（探索）、FMAP の塊の順（過去の出力 2187 本で、隣り合う節の対の空行の数を数えた。BOND→MPLA だけ（CONF 無し）、BOND→RTAB だけ、CONF→探索の HTAB の順も出た）。見出しの前の空行の数は、直前の節で決まる（下）。

| 節 | 形 | 出る条件 |
|---|---|---|
| CONF `Selected torsion angles` | 見出し、空行 1、行。`' %8.2f ( %4.2f)  A - B - C - D'`（L.S. 0 は `' %8.2f  A - B - C - D'`）。行末の空白は無い。表が空でも見出しと空行は書く | .ins に CONF（名前なし、数 1 つ、名前 4 つ）。BOND の表の後（前に空行 3） |
| RTAB `Dihedral angle TORS`、`Distance DIST`、`Distance CONT`、`Angle ANGL` | 見出し（`' Dihedral angle TORS  '`、`' Distance DIST  '`、`' Distance CONT  '`、`' Angle ANGL  '`。行末に空白 2）の次の行から行（空行なし）。角は `' %8.2f ( %4.2f)  名前 - … '`、距離は `' %9.4f (%6.4f)  名前 - 名前 '`。**行末に空白 1**。L.S. 0 は su と括弧なし | RTAB の行。コードごとに 1 つの表で、コードが .ins に最初に出る順。行は .ins の順。表の前は空行 2 |
| `Specified hydrogen bonds` | 見出し、列の見出し、行（空行なし）。` 欄 4 つ（それぞれ 13 文字に左詰め）D-H...A`。su は CIF の形（§2.4）。D に H が無いときは行の前に ` ** No suitable H-bond found for D...A = 3.25(3) A **` | `HTAB D A`（名前 2 つ）。.ins の順に 1 行ずつ。表の前は空行 2 |
| MPLA `Least-squares planes` | 見出し、` (* indicates atom used to define plane)`、空行、平面ごと: 式の行、空行、（2 つめから）角の行と空行、原子の行、空行、`Rms` の行。平面の間は空行 2。表の前は空行 3。最後の平面の後に空行 1 を足して次の節の前に置く（`extra_blank`） | MPLA の行。1 つの原子の平面は `NaN` の行を書く（§2.3） |
| `Hydrogen bonds with …`（HTAB の探索） | 見出し、`Appropriate HTAB instructions appended to .res file for future use.`、空行、列の見出し、行。`' %-24s%5.3f%9.3f%9.2f%9.3f    A [ 操作 ]'`（操作が無いと名前の後に空白 1）。表の前は空行 1（MPLA の後は 2） | 名前なしの `HTAB`（数 1 つも）。見つかった結合が 0 のときは見出しも書かない（過去の出力 15 入力） |
| .res の追記 | WGHT の後に、空行、`REM Instructions for potential hydrogen bonds`、`HTAB D A`。.ins が定義していない操作は `EQIV $n 操作` をその行の前に足す | 探索の結合があるとき（探索の表と同じ行）。保存した shelxl の .res と 3 入力で逐語が合った（§5） |

**MORE 0 でも 4 つの節は書く**（shelxl を 1 回回して確かめた: `nc_conf_htab` に `MORE 0` を足した入力で、BOND、CONF、TORS、MPLA、探索の表がそのまま出た。takanawa も同じで、形・値が合った。試験 `test_the_tables_are_written_with_more_0_…`。過去の出力の MORE は −1、3、無しだけだった）。

空行は `Listing.gap` で決めるが、shelxl の幾何の表は「次の見出しの前の空行に 1 足す」形で終わる（空の CONF の見出しの後の空行、最後の平面の後の空行）ので、`Listing.extra_blank` を足した（`gap` は残す。表の後の見出しの `gap(n)` に足して n + 1 になる）。見出しの前の空行: CONF 3、RTAB 2、`Specified` 2、MPLA 3、探索 1（MPLA の後は `extra_blank` で 2）。FMAP と `R1 =` の行は既存の `gap(2)`、`gap(1)`（MPLA の後と空の CONF の後は 3 と 2。shelxl も同じ）。

## 2. 規則

### 2.1 CONF

過去の出力で、名前のない CONF の表を、その .res の原子（takanawa の接続表）から選ぶ規則で再現した（`probe_listing_geometry_rules.py conf`）: 過去の出力 2091 表（内容の異なる .res と行ごと）のうち、**そのまま同じ 1814**、行の並びだけが違う 114（長さがほぼ等しい 2 つの結合の順。最後の座標で並べたため）、行の集まりが違う 81、takanawa が .res を読めない 51（拒否する入力）、対象外 31（名前つきの CONF など）。**shelxl の出した 87644 行のうち 86283 行（98.4 %）を予測し、予測した 86293 行のうち shelxl に無いのは 10 行だけ**。集まりが違う 81 は、おもに接続が不自然な合成の入力（`restraint-order`。1 つの原子が 4 つの原子と 1.4〜2.0 Å で結合する 5 原子の模型）、PART のある入力、Rb の入力 `cod/2244157`（接続表の隣の境）。

- **中心の結合 B–C**: 原子 C を原子の順に、C の隣のうち**原子の順で前にある B**（B の記号がまだ identity の操作）の結合。B は C の接続表の順（距離の順。**接続表は最初の座標で作るので、最後の座標で並べ直すと、長さがほぼ等しい 2 つの順が替わる**。これは「order」の数）。結合の長さは **1.9 Å より短い**（`CONF d` の d で変わる。d は 2.3、2.4、2.45 を確かめた）。確かめた境: 長さ 1.897 Å（合成の C–C）と 1.896 Å（Cu–O）のものは出て、1.904 Å（Cu–O）と 1.98 Å（合成の C–C）のものは出なかった。**金属との結合は全部この長さで落ちる**（Cu、Co、Ni、Zn、Fe、Ag、Au、Rb、Ir、Br–Cu など、2.0 Å 以上の結合は出ない。Cu–O と Co–O の 1.9 Å 未満の結合 2 つが出た。**原子の配位数の上限は無い**: 最初は「接続が 5 つ以上の原子の結合は出ない」と考えたが、Co の接続 6 の結合が出たので外した）。
- **A は B の隣の原子（C を除く）、D は C の隣の原子（B を除く）**。**外側の繰り返しが D、内側が A**（行は D ごとにまとまり、A が変わる）。A と D は対称操作で作った像でもよい（`C3_$1` など）が、**中心の結合 B–C は非対称単位の中の結合だけ**（B が対称操作の像の結合は出ない: 過去の出力 3 入力）。
- **出さない組**: A と D が同じ原子（3 員環）、A–B–C か B–C–D の角が **170° を超える**（**出たものの最大は 165.2°、出なかったものの最小は 170.3°**。確かめられた範囲で 170° とした）、4 つの原子の PART がちがう（0 以外が 2 つ）。H の原子は接続表に無いので出ない（BOND $H があっても）。
- **名前つきの CONF**: `CONF A B C D`（残基の種類つき `CONF_A …` も）は、その 4 原子のねじれ角を残基ごとに 1 行書く（保存した 1 構造で確かめた）。名前が 4 つでも 1 つの数でもない形（名前 2 つ、名前 + 数、2 つめの CONF）は書かず警告で名指す。
- su: §3。

### 2.2 RTAB

- コード DIST、CONT（距離）、ANGL、TORS。**コードごとに表が 1 つ**（.ins に最初に出る順。過去の出力で DIST→ANGL、TORS だけ、CONT だけ）。行は .ins の順。名前は `_$n`（EQIV の番号）を付けたまま書く。**表の見出しは行の前に空行を置かない**（CONF と違う）。見出しの行末の空白 2 と行の行末の空白 1 は shelxl のとおり。
- 数が合わない行、コードが違う行は書かず警告で名指す。原子が見つからない行も書かず名指す（shelxl の文言は見ていない）。CONT は DIST と同じ形（3 入力）。

### 2.3 MPLA

**平面は重みなしの最小二乗平面**（保存した 6 平面（`nc_conf_htab`）と、過去の出力で takanawa が最後まで走った 11 入力の平面で、式の p q r s、偏差、rms が 4 桁まで合った。1 平面だけ合わなかった: §6）。

- 単位法線ベクトル n（直交座標）と原点からの距離 d（**正になるように n の向きを決める**）。結晶座標の式 p x + q y + r z = d の `(p, q, r) = Mᵀ n`（M は直交化の行列）。偏差は `n·x − d`。**rms は定義の原子の数で割る**（N − 3 ではない）。`MPLA n 原子…` の n は平面を決める原子の数（残りは偏差だけ）。名前は `A > B` の範囲も受ける（H は入らない。`insfile.expand_ranges`）。
- 前の平面との角は、2 つの法線の鋭角（180° から引いた方）。
- 式の行: 最初の係数は `' ' + ('- ' か ' ')` に `%.4f`、2 つめ以降は `' - '` か `' + '` と空白 1 と `%.4f`。各係数の後に su、`' x'`、`' y'`、`' z'`。`' =  %.4f'`、行末に空白 1。偏差の行 `' %s%8.4f (%6.4f)  名前'`（`*` は定義の原子）。
- **1 つの原子の平面**は `' - NaN x -  NaN y -  NaN z =  NaN '`、`' Angle to previous plane =   NaN'`、`' *     NaN  名前'`、`' Rms deviation of fitted atoms =      NaN'`（過去の出力 1 入力）。2 つの原子は未観察で、書かず名指す。対称操作の原子（`_$n`）の平面は値と su を書き、名指す（`atoms in symmetry equivalents: not verified`。su は各原子の共分散を操作の回転で回してから伝播する。§12）。
- **残基のしるし**（`MPLA_PH C1 …`、`MPLA_*` など）のある MPLA は、残基ごとに平面を作り（`insfile.residues_of` の残基、各残基の中の原子だけ）、`residue suffix: one plane for each residue, the form not verified` で 1 回名指す。過去の出力の .ins（MPLA のある 776 本）に残基のしるしの MPLA は 0 で、形は見ていない（§12）。
- su: §3（式の su、偏差の su は正確な伝播で合った。**前の平面との角の su は決まらなかった**）。

### 2.4 HTAB

**名前つき `HTAB D A`（`Specified hydrogen bonds`）**: D の H のうち A に最も近いものの結合を 1 行。` D-H  H...A  D...A  <(DHA)` の 4 欄を 13 文字に左詰め。su は **CIF の形**（su が 1 で始まるとき 2 桁（10〜19）、そのほかは 1 桁（2〜9）になる小数の桁。19.5 以上は 1 つ上の桁の 2）。su のない値（riding の H の D–H、H…A、角）は 2・2・3・1 桁。**D…A の su は H が riding でも書く**（表の見出しの `(with esds except fixed and riding H)` のとおり）。D に H が無いと `** No suitable H-bond found for D...A = 3.25(3) A **` の行（過去の出力 2 入力）。残基のしるしのある `HTAB_名前 D A` は、残基が無いとき `residue not found, no row written` で行を書かず、残基が複数のとき最初の残基だけを見て `several residues: the first is used, not verified` で名指す（§12）。

**名前なし `HTAB`（探索）**: すべての H（D に結合した H）について、受容体 A（**N、O、F、S、Cl、Br**）が **H…A < r(A) + 2.0 Å** かつ **∠DHA > 110°**。A は対称操作の像でもよい。D 自身、PART のちがう組は除く。行は D の順、H の順、A の順。D は C、N、O を見た。**見出しの数 `2.000` は固定**（`HTAB 2` と `HTAB 2.00000` で 2.000 を見た。ほかの数は名指す）。確かめた受容体の元素: Cl、F、N、O、S は出て、**C、B、Cu、Rb、Zn は出なかった**（Br は出た組が 36 で、出なかった組 230 のほとんどは PART のある 1 構造（`eadp-exyz` の Cu–Br）に集まり、境は確かめていない）。Se、I、P、Si などは過去の出力に無く、出さずに名指す。**r(A) は shelxl が .lst の接続表の頭に印字する半径**（N 0.70、O 0.66、F 0.64、S 1.03、Cl 0.99、Br 1.14。cctbx の Cordero の半径（F 0.57、Cl 1.02、Br 1.20）では F の接触（2.57〜2.64 Å）を落とす: `convergence/2020017` の F の 7 行。最初の版はこれで行を落とした）。境から 0.01 Å 以内の組は警告で名指す。Se、I、P、Si などの半径は使わない（出さない）。出た最大の H…A は O 2.659（境 2.66）、N 2.684（2.70）、F 2.639（2.64）、Cl 2.979（2.99）、Br 3.139（3.14）、S 2.987（3.03）で、shelxl の半径で境が決まっている。

- **決まらなかったこと**: shelxl は探索で、この条件を満たす組の一部を出さない（過去の出力 627 表（内容の異なる .res と行ごと）で、`probe_listing_geometry_rules.py htab` の結果は、行の集まりが同じ 483（77 %）、並びだけが違う 2、違う 132、takanawa が .res を読めない 10。shelxl の出した 4849 行のうち **4827 行（99.5 %）を予測し**、予測した 5289 行のうち 462 行（8.7 %）を shelxl は出さなかった。対称操作の文字列は、行の名前が全部合う入力のうち 253 入力で違い、**違った 688 行はすべて受容体が特殊位置にある行**（一般位置の受容体の 3002 行は操作まで全部合った）。特殊位置では 1 つの位置に操作が複数あり、shelxl の選び方は決まらなかった（群の順で最初・最後・恒等を先にする 3 つの規則を試したが、操作が合う入力は 110 から 92 に減った）。特殊位置の受容体の行は警告で名指す）。出さない組の特徴（H の座標の符号、D…A、角、距離、操作、元素、PART、D–A の結合の数、受容体の接続）は 7 つ以上試して分けられなかった。**探索の表は書くたびに警告で「行は確かめていない」と名指す**。
- 表の行の名前は `D-H`（PART の文字つき）と、A の名前（PART の文字つき）と ` [ 操作 ]`。

### 2.5 .res の追記

shelxl の .res は WGHT の後に空行 1、`REM Instructions for potential hydrogen bonds`、探索の表の行ごとに `HTAB D A`（D と A の名前に PART の文字を付けない。A の操作は `_$n`）を書く。**.ins が定義していない操作は `EQIV $n x, y, z` を、最初に要る HTAB の行の前に足す**（番号は .ins が使っていない最小の番号。隙間を埋める。L-6r の後半の shelxl で、.ins が `EQIV $1`、`$3` のとき `$2`、`$4` と確かめた。`output-review.md` §11.4。それまでは「最大の番号の次」としていた）。**特殊位置の受容体は、同じ位置の別の操作を .ins が EQIV で定義していれば、その番号を使う**（`cod/2022811` と `cod/2244157`: shelxl は .ins の EQIV $3 と $14 を使った）。.ins の `HTAB D A` の行や `REM Instructions …` はそのまま上に残る。名前つきの HTAB だけの入力では何も足さない（過去の出力 698 入力）。Q ピークはこの後（空行 1 を挟んで）。

### 2.6 凡例（Operators for generating equivalent atoms）

**`HTAB D A_$n` が名指す EQIV は、結合表が使わなくても凡例に入る**（restraint が名指す EQIV と同じ。過去の出力で、HTAB が EQIV を名指す 36 入力のうち、直す前は 36 入力で凡例が違った（takanawa が書かなかった）。直した後は **30 入力で同じ**、操作は同じで番号だけが違う 3、違う 3（結合表の操作の番号の付け方、L-3 の `**` の警告のある入力）。`geometry_listing.htab_operations` を `used_ops` に足した。.ins にあるだけで何も名指さない EQIV は入らない（`nc_conf_htab`）。

## 3. su の作り方

- 距離と角は BOND と同じ（cctbx の `variance`、共分散と格子の su）。**ねじれ角は cctbx の `dihedral.variance` を使わない**: 保存した `nc_conf_htab` の 51 行で、shelxl の su より 10〜30 % 小さかった（0.179 対 0.22 など）。4 つの座標の共分散（直交座標）と数値微分（中心差分、1e-5 Å）の `J C Jᵀ` は、2 桁で shelxl と一致した。その理由は cctbx の勾配の式の誤り（§12）で、一般の配置では相関が無くても分散がずれる。過去の出力 40 入力（takanawa が最後まで走り、行の数が同じもの）で takanawa と shelxl の su の比を取ると、37 入力で中央値が 1.000 から 1.5 % 以内、1989 の su の組の 1807（90.8 %）が 5 % 以内。外れた 3 入力: `convergence/2020017/shelxl_old`（0.78。shelxl の出力が古い状態で、精密化が違う）、`afix-shapes/cod-2023025-rigid`（0.96。剛体の群の入力）、`absolute/reinvestigation/holdout/2244173`（0.98）。
- 対称操作の原子は共分散の回転（直交座標で M R M⁻¹）を入れる（ねじれ角と平面とも。平面は §12 で直した）。格子の su も数値微分で足す（対称操作の原子は操作を掛けた分数座標で）。
- 平面: 全原子（定義の原子と偏差だけの原子）の座標の共分散から、p q r d（`fit_plane`）と偏差を数値微分で伝播する（式の su は格子も足す）。**su の定義は第 1 の候補（正確な伝播）で合った**。式の su は `nc_conf_htab` の 6 平面（24 の su）で印字の最後の桁まで合い、過去の出力で takanawa が最後まで走った 11 入力の平面でも同様（su 783 のうち 677 が合い、合わなかった 106 は全部前の平面との角の su）。偏差の su も同じ。
- **前の平面との角の su（`approximate esd`）は決まらなかった**。試した候補は 7 つ（上限の 6 を 1 つ超えた。7 つめは (p, q, r) の su の対角から結晶座標の計量で角を出す案で、1 入力の 5 組だけで試した: 5 組のうち 3 組が 5 % 以内、1 組が 6 %、3 原子の平面の組は 0.123 対 0.161）。過去の出力の 15 入力、48 組の角と shelxl の su で試した 6 つ: (1) 2 つの平面の全原子を一緒にした正確な伝播、(2) 2 つの平面を独立にした正確な伝播、(3) 法線の直交座標の成分の共分散の対角（制約を考えない）から cos の su を出して sin で割る、(4) (3) の対角でなく全成分、(5) 法線の変化の方向への射影の対角、(6) 射影の全成分。**5 % 以内に合った組の数: (3) が 24、(5) が 17、ほかは 14**。(3) が合ったのは角が 54° 以上の組すべてで、小さな角（3° から 30°）では shelxl の su の方がずっと小さい（3.2° で 0.163、(3) は 1.19）。**(3) を書き、角の su を書くたびに「確かめていない」と警告で名指す**（L-6c の ATOM 表の 1 列目と同じ扱い、decisions D115 の 1）。
- AFIX の群: 剛体の群の原子だけのねじれ角・平面は su なし（同じ操作の中。BOND と同じ `AfixSu`）。riding の原子を含むねじれ角と平面は su を書かず名指す。AFIX n = 1・2 と置いた原子は名指す。

## 4. 確かめた入力と前後の数

保存した 40 入力（`out/listing-survey/` の 28 と `out/l6survey/` の 12）を main と今のブランチで回した（`probe_listing_format.py l6d/before`、`l6d/after`。takanawa が最後まで走ったのは 33 入力）。

| 節（`probe_listing_matrix2.py summary`、shelxl / takanawa） | 前 | 後 |
|---|---|---|
| 34b CONF | 3 / 0 | 3 / 3 |
| 34c `Hydrogen bonds with` | 3 / 0 | 3 / 3 |
| 34d RTAB | 4 / 0 | 4 / 4 |
| 34e MPLA | 4 / 0 | 4 / 4 |

- 空行（`gaps`）: 比べた隣り合う行の対 8819（前）、9165（後）で、空行の数が違う対 **0 と 0**。`blanks`: 34b（3, 1）、34c（2, 0）が 2 入力と（1, 0）が 1 入力、34d（2, 0）、34e（3, 0）が shelxl と同じ。`trail`（行末の空白）: 前は 34d で 25 行、34e で 30 行が shelxl だけ空白を持っていたのが、後は無い（L-6c までの 0 を悪くしていない）。
- 保存した 40 入力にあるのは CONF・RTAB TORS・MPLA・探索の HTAB だけ（`Specified`、DIST、ANGL、CONT、CONF の数・名前は過去の出力の入力に takanawa を当てて確かめた。§5）。
- **過去の出力の入力に takanawa を当てた**（`probe_listing_geometry.py collect/run/compare`）: 表のある 98 入力（セルと表の種類ごとに 2 まで）のうち takanawa が最後まで走ったのは 64（残りは takanawa が拒否する入力: 双晶、SPEC、制約の形など）。

## 5. 値の一致

保存した 40 入力（値は spec §2 の基準。値は shelxl の su の 0.05 と末位の丸め、su は 1 %）:

| 入力 | 表 | 形 | 値 合った/全部 | su 合った/全部 | 違い |
|---|---|---|---|---|---|
| nc_conf_htab（L.S. 2） | CONF、TORS、MPLA、探索 | 4/4 | 130/130 | 114/115 | 前の平面との角の su の 1 つ（3 原子の平面） |
| nc_ls0_tables（L.S. 0） | 同上 | 4/4 | 130/130 | su なし | なし |
| noncentro | TORS、MPLA | 2/2 | 70/70 | 63/64 | 同じ角の su |
| noncentro_bond | TORS、MPLA | 2/2 | 70/70 | 63/64 | 同じ |
| bond_h | CONF、探索 | 2/2 | 22/25 | 16/16 | O–H 0.821 対 0.823、H…A 2.979 対 2.978 など。H の位置の精密化の差（O1–H1 が自由に精密化される H。0.002 Å） |

過去の出力の入力（takanawa が最後まで走ったもの）:

| 表 | 比べた表 | 形が合った | 値 合った/全部 | su 合った/全部 | 合わなかったもの |
|---|---|---|---|---|---|
| CONF | 60 | 56 | 2442/2503 | 1844/2018 | 接続表の隣の違い（`cod/2244157` の Rb、19 行）、shelxl の古い出力 `convergence/2020017/shelxl_old`（134 行の su が 0.78 倍）、剛体の群（`cod-2023025`）の su が 4 %、1 行（`Cu1A^b`） |
| RTAB TORS | 4 | 4 | 16/16 | 12/12 | なし |
| RTAB DIST | 3 | 3 | 19/24 | 15/15 | 1 入力（精密化の差。0.0005 Å） |
| RTAB ANGL | 3 | 3 | 13/13 | 8/8 | なし |
| `Specified hydrogen bonds` | 39 | 37 | 773/776 | 243/243 | su の桁（19.5 の境）2 行、H の角 0.1〜0.2° の差 3 つ（riding の H の位置） |
| MPLA | 11 | 11 | 912/923 | 677/783 | 前の平面との角の su（106）、4 原子の平面（`Cl2` を含む）の係数 11 |
| 探索の HTAB | 21 | 8 | 298/301 | 0/0（su なし） | 探索が出さない組（§2.4）。形が合わない 13 表は、行の数が違う（takanawa が 1 行多い） |

この表の数は `probe_listing_geometry.py compare`（98 入力のうち takanawa が最後まで走った 64。CONF の表のあるもの 60 など）。

- **.res**: HTAB の行を足したあと、保存した shelxl の .res と比べた（`probe_listing_res_lines.py l6d/before l6d/after`: 行ごとの違いを数えた）。**40 入力の違いの行の数は 2504 から 2492 に減った**（`bond_h`、`nc_conf_htab`、`nc_ls0_tables` の 3 入力で 4 行ずつ減った。残りは原子の値などの精密化の差で、変わらない）。HTAB の追記（REM 行、HTAB の行、空行）は shelxl と **3 入力でバイトまで一致**。過去の出力の 627 入力（`probe_listing_geometry_rules.py res`）では、追記の行（REM、EQIV、HTAB）が逐語で合った入力が **412**（残りは、探索の行が違う入力と、特殊位置の受容体の操作が違う入力）。足した試験が 2 入力（`2244206` の L.S. 2 と 0）でも同じ追記を比べる。
- **試験**（`tests/shelxl/test_listing_geometry_compare.py`）: COD 2244206（CONF、TORS、MPLA 6 平面、探索）の L.S. 2 と 0、COD 2023085（CONF 2.4、DIST、ANGL、名前つき HTAB）の 4 サイクル、COD 2244034（`slow`）。値・su・形・空行・行末が shelxl と合う（前の平面との角の su の行は比べない）。

## 6. 決まらなかった形と名指しの警告

| 形 | 書いたもの | 警告 |
|---|---|---|
| HTAB の探索の一部の組（shelxl は条件を満たしても出さない） | 条件を満たす組を全部 | 毎回 `HTAB search rows not verified …`。境から 0.01 Å 以内の組と、Se・I・P・Si などへの接触も名指す |
| 前の平面との角の su | §3 の (3) | `MPLA esd of the angle to the previous plane not verified …` |
| N4 N5 N6 Cl2 の 4 原子の平面（COD 2022831）の係数 | 重みなしの平面 | なし（shelxl の面は重みなしの最小二乗より Σd² が 2 % 大きく、Cl2 の偏差が 0.0003 と小さい。重みを調べても（1/σ²、Z、法線方向の 1/σ²）合わなかった。ほかの 17 入力の平面は全部合う） |
| CONF のうち 1 行（`Cu1A^b-O1-C9-C8`、`h_cod_2023004`） | 書く | なし（PART 2 の Cu と 2.37 Å の O。ほかに同じ形の行が無く、規則が見えない） |
| 特殊位置の対称な 180° のねじれ角 | su を書く（0.05。shelxl は `( 0.00)`） | `torsion angle of 0 or 180 degrees with an atom on a special position: su not verified`（0 か 180 に 0.005 以内、原子の 1 つ以上が特殊位置。§12） |
| `CONF` の名前の形（2 つ、名前 + 数）、2 つめの CONF、数が 2.0 でない `HTAB 数` | 書かない | `form not verified, not written` |
| RTAB のコードと原子の数が合わない行、見つからない原子、1 つの名前が複数の原子 | 書かない（複数は最初の原子） | `code or number of atoms not verified …` など |
| MPLA の対称操作の原子 | 値と su（共分散を操作の回転で回して伝播。§12） | `atoms in symmetry equivalents: not verified` |
| MPLA の原子が 2 つ以下（1 つは NaN の行） | 2 つは書かない | `fewer than three atoms define the plane, not written` |
| 接続表の隣の境（重い原子の半径。Rb など） | cctbx の半径 | CONF の中心の結合（長さの境 1.9）は半径によらないが、接続表の隣は半径の差で 1 つ違う入力がある（`cod/2244157`、Rb: 19 行。B…Rb の距離が境） |
| 特殊位置にある HTAB の受容体の対称操作 | 接続表の操作 | `operation of an acceptor on a special position not verified`（一般位置の受容体の 3002 行は操作まで合い、特殊位置の 688 行が違った） |
| riding の原子を含むねじれ角・平面の su | 書かない | `su: riding atom, not verified` |
| AFIX n = 1・2 と置いた原子 | su なし | BOND と同じ警告 |
| 残基のしるしのある MPLA（`MPLA_PH` など） | 残基ごとに平面 | `residue suffix: one plane for each residue, the form not verified`（§12） |
| `HTAB_名前 D A` の残基が無い | 書かない | `residue not found, no row written` |
| `HTAB_名前 D A`、`HTAB_*` で D と A を持つ残基が複数 | SHELXL と同じく行は書かず `No suitable H-bond found` の 1 行（issue #11、`restraint-names.md`） | `several residues have both atoms: no row is written …` |
| 親の無い H | 探索と `HTAB D A` から外す | `hydrogen atom without a parent in the asymmetric unit: left out of the search and of HTAB D A`（H の名前を並べる。§12） |

## 7. 期待値を直した既存の試験

shelxl の出力に合わせる方向にだけ直した（許容は緩めていない）:

| 試験 | 直したこと | 理由 |
|---|---|---|
| `tests/unit/test_policy.py::test_warned[HTAB]` | `test_warned` の入力を `WPDB`（まだ無視して警告する）にし、HTAB は黙って受けつける試験（`test_the_instructions_of_the_tables_of_the_geometry_are_not_ignored`、CONF・HTAB・MPLA・RTAB）を足した | 4 つの命令は表を書くので「無視する」警告を外した |

ほかの既存の試験（単体 3130、全体、slow）は、期待値を直さずに通った（§8 の結果）。

## 8. 実行時間と試験の結果

- 大きい入力: CCDC 2506278（約 600 原子、L.S. 0）に CONF を足した入力で、前（main）は 68.5 秒、最大の記憶 653 MB。HTAB・MPLA・RTAB を足した今は **68.9 秒、663 MB**（CONF の 572 行は shelxl と同じ数）。全共分散は BOND と共有して作り直さず（`CovarianceSource`）、CONF の組み合わせは中心の結合で絞る。
- 保存した 40 入力は 1 入力 1〜2 秒（前と同じ）。
- 試験の結果（製品のコードの最後のコミット dbab6240 で。そのあとは文書と開発の道具だけ）: 単体（`tests/unit`）**3132 passed**。全体（`pytest -q`）**4998 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。1 時間 9 分）。slow（`-m slow`）**590 passed、16 xfailed、0 failed**（26 分）。足した試験: 単体 33（`tests/unit/test_geometry_listing.py`）と policy の 4、shelxl との比べ 5（`tests/shelxl/test_listing_geometry_compare.py`、うち slow 1）。

## 9. shelxl の実行回数

試験の外で shelxl を回したのは **1 回**（9 回の枠のうち）: MORE 0 の入力（`nc_conf_htab` に `MORE 0` を足したもの）。ほかは過去の出力 15970 本の保存したものと、足した試験の中の実行だけを使った。確かめたいことで shelxl を回さなかったもの: 名前つき CONF の別の形、`HTAB 数` の別の数、MPLA の対称操作の原子、2 つの原子の平面、探索が出さない組の条件。

## 10. 再現のコマンド

```sh
# 過去の shelxl の出力の数
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_geometry.py count
# CONF と探索の規則を過去の出力で試す（shelxl も takanawa の精密化も回さない）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_geometry_rules.py conf htab res [--details]
# 保存した 40 入力を takanawa で回して、4 つの節を shelxl と並べる
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6d/after
for mode in summary blanks gaps trail; do
  L6_OUT=out/l6d/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py $mode
done
# .res の違いの行を数える（前後）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_res_lines.py l6d/before l6d/after
# 過去の入力に takanawa を当てる
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_geometry.py collect out/l6d/past.json --per-structure 2
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_geometry.py run l6d/past out/l6d/past.json
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_geometry.py compare l6d/past out/l6d/past.json [--details] [--kind conf]
# 試験
PYTHONPATH=src env/bin/python -m pytest -q tests/unit/test_geometry_listing.py
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q tests/shelxl/test_listing_geometry_compare.py
```

## 11. spec の直しが要りそうな点（文案。spec は触っていない）

- §5 の行（215 行目）: 「CONF, HTAB, MPLA, RTAB, WPDB | 警告を出して続ける（.lst の表は作らない）。… | 出力のみ」を次のように分ける:
  - 「**CONF, HTAB, MPLA, RTAB** | .lst に表を書く（§9.3 の L-6d の節、D-121）。CONF（名前なし、`CONF d`、名前 4 つ）はねじれ角の表、RTAB は DIST・CONT・ANGL・TORS のコードごとの表、`HTAB D A` は `Specified hydrogen bonds` の表、名前なしの HTAB は探索の表（H…A < r(A) + 2.0 Å、∠DHA > 110°）と、shelxl と同じ .res の REM と HTAB の行、MPLA は重みなしの最小二乗平面。決まらない形（探索が出さない一部の組、前の平面との角の su、CONF と HTAB の一部の形）は確かめた形だけ書いて警告で名指す（D-116 の 4） | [済]（step L-6d） |」
  - 「**WPDB** | 警告を出して続ける | 出力のみ」
- §9.3 に L-6d の節を足す: (a) 4 つの節の形・出る条件・空行（§1 の表、`extra_blank`）、(b) CONF の選び方（中心の結合は非対称単位の中の B–C で、C の前の B、長さ 1.9 Å 未満、A と D の外側が D、角 170° 以下、PART、A ≠ D）、(c) su: ねじれ角は数値微分の伝播（cctbx の `dihedral.variance` は勾配の式の誤りで使わない。§12）、平面は全原子の共分散の数値伝播（対称操作の原子は回す）、(d) HTAB の探索の条件、CIF の形の su、(e) .res の追記と凡例（`HTAB D A_$n` の EQIV は凡例に入る）、(f) 名指す形（§6。MPLA の残基のしるしは残基ごとに平面を作り名指す）。
- §2 の基準に、「HTAB の探索の行は、shelxl が条件を満たす組の一部を出さないので、一致の数を数えない（探索の表は構造ごとの数 `行数` を比べない）」を足す案。
- decisions に D-121 を足す案: 「L-6d の決定: CONF の中心の結合の長さを 1.9 Å（CONF d で変える）とし、角が 170° を超える組、A と D が同じ原子の組を出さない。ねじれ角の su は数値微分の伝播（cctbx の `dihedral.variance` は使わない）。MPLA の前の平面との角の su と HTAB の探索の一部の組は決まらず警告で名指す」。

## 12. レビューの後の直し（reviewL6d の指摘）

レビュー（Opus、L-6d の最初の実装へのレビュー）の「中」1 件と「低」の 8 件（指摘の項目 1 から 9）を直した。精密化の数値、模型、shift、収束、su の尺度は変えていない。製品のコードの最後のコミットは `721f4515`（全体と slow はこれで回した）。そのあとは文書だけのコミット。

1. **中: 残基のしるしの MPLA（§2.3、§6）**: `read_mpla` は残基ごとに平面を作る。直す前は残基をまとめた 1 つの平面を書いていた。残基のしるしがあるときは `residue suffix: one plane for each residue, the form not verified` で 1 回名指す。過去の出力の .ins（MPLA のある 776 本）に残基のしるしの MPLA は 0 で、形は見ていない。試験: `test_mpla_with_a_residue_suffix_gives_a_plane_for_each_residue_and_names_it_once`、残基のしるしの無い MPLA は 1 つの平面で名指さないことの `test_mpla_without_a_suffix_…`。

2. **低: ねじれ角の su の理由（§3、§11）**: cctbx の `d_angle_d_sites` をレビューの 4 点（A(1,0,0)、B(0,0,0)、C(0,0,1)、D(0,1,1)）で確かめた（勾配、rad/Å）。A と B は正しい（(0,−1,0)、(0,1,0)）。C は (−1,0,0) で、正しくは (+1,0,0)。D は (+1,0,0) で、正しくは (−1,0,0)。
   一般の配置でも確かめた（両方の結合角が 30〜150° の 300 組、数値微分と比べる）。A と B は 5e-10 rad/Å 以内で一致する。D の符号は逆で、真の値は cctbx の値の −1 倍。C の真の値は、cctbx の C に cctbx の D の 2 倍を足したもの（どちらも 5e-10 rad/Å 以内）。
   試験で使う Blondel–Karplus の式は、数値微分と 300 組で 5e-10 rad/Å 以内に合った。F = r_A − r_B、G = r_B − r_C、H = r_D − r_C、A = F×G、B = H×G として、g_A = −|G|A/|A|²、g_D = |G|B/|B|²、g_B = −(1 + F·G/|G|²) g_A − (H·G/|G|²) g_D、g_C = (F·G/|G|²) g_A + (H·G/|G|² − 1) g_D。
   **レビューの「原子どうしの相関があるときだけ su がずれる」は、この 4 点の配置にしか当たらない。** 4 点では C と D の勾配の大きさが等しく、符号だけが違うので、対角（相関の無い）の共分散の分散は変わらない。一般の配置では、相関の無い共分散（各成分の su を 0.01〜0.1 の一様な乱数）でも、cctbx の分散と数値の分散の比は 300 組で最小 0.15、中央値 1.35、最大 10.2 で、1 % 以内に入るのは 3 % だけ。したがって理由は「cctbx の勾配の式の誤り（相関の有無によらず、一般の配置で su がずれる）」と書いた。cctbx に知らせるかは持ち主が決める。こちらでは何もしていない。
   試験: `test_the_torsion_su_by_numerical_propagation_agrees_with_blondel_karplus_for_correlated_atoms`（4 原子、相関のある共分散で、数値伝播と上の式による伝播が相対 1e-6 で合う）。

3. **低: 特殊位置の 180° のねじれ角（§6）**: 0 か 180 度に 0.005 以内（`SYMMETRIC_TORSION`）で、4 原子の 1 つ以上が特殊位置（`site_symmetry_table` で点群が 1 でない）のとき、su を書いて `torsion angle of 0 or 180 degrees with an atom on a special position: su not verified` で名指す。原因は追わない。試験 `test_a_torsion_angle_of_0_or_180_with_an_atom_on_a_special_position_is_named`: 特殊位置を含む 180°、−179.999°、0.001° は名指し、179.99° と 90° と、特殊位置の無い 180° は名指さない。

4. **低: MPLA の対称操作の原子（§2.3、§3）**: `_plane_su` は各原子の共分散を `image_rotation`（blockdiag(M R M⁻¹)、ねじれ角と同じ）で回し、格子の分は `image_fractions`（R f + t）に操作を掛けてから使う。名指しは残す。試験は、2 回軸（−x,−y,z、立方格子）の像の平面と元の平面の su（4 成分と偏差）が相対 1e-6 で一致すること（格子の su を入れる場合と入れない場合の 2 本）。回転を外すと、この 2 本とねじれ角の 1 本が落ちることを確かめた。

5. **低: 残基のつく `HTAB_名前`（§2.4）**: 残基が無いとき（`residue not found, no row written`）は行を書かずに名指す。直す前は `residues(record)[0]` の IndexError で幾何の表がまとめて落ちていた。残基が複数のときは最初の残基だけを見ると名指す。試験 `test_htab_with_a_class_without_residue_is_named_and_with_several_residues_the_first_is_named`。

6. **低: .res の新しい EQIV（§2.5）**: 隙間は埋めず、.ins の最大の番号 + 1 にしていた。**L-6r の後半で直した**: shelxl は隙間を埋める（.ins に $1 と $3 があるとき $2、$4。`output-review.md` §11.4）。試験は `test_a_new_eqiv_of_res_takes_the_lowest_number_the_ins_does_not_use`。

7. **低: 親の無い H（§6）**: `hydrogen_donors(graph, notes)` は、非対称単位の中に親の無い H を `hydrogen atom without a parent in the asymmetric unit: left out of the search and of HTAB D A` で名指す（H の名前を並べる）。探索の速さは今のまま直さない。試験 `test_a_hydrogen_atom_without_a_parent_is_left_out_and_named_once`。

8. **低: 小さい直し**: (a) MPLA の前の平面との角の su の警告は「this one agrees for the angles of 54 degrees and more」にした（`job.py`）。§3 の (3) は 54° 以上の組すべてで 5 % 以内に合い、50° 台は確かめていない。(b) `htab_requests` の docstring を、返す値 `(search, named, odd)` に直した。(c) 3 原子の平面の偏差は、shelxl が `-0.0000 (0.0000)`、takanawa が ` 0.0000` と書く。比べの道具は符号を外して比べるので、表示の差として記録するだけ。

9. **低: 試験（見出しの前の空行）**: `listing_geometry_check.blanks_before` は、各節の見出しの前の空行の数を、警告の行を数えずに数える。`differences` は shelxl と違うとき `blank lines before the heading` として挙げる。`tests/shelxl/test_listing_geometry_compare.py` の `agree` がこれを見る。単体の試験 `test_the_blank_lines_in_front_of_a_heading_are_compared_and_a_warning_line_does_not_count`。

**直したあとの数**（保存した 40 入力、`probe_listing_format.py l6d/final`）: summary は 34b（CONF）3/3、34c（HTAB）3/3、34d（RTAB）4/4、34e（MPLA）4/4 で、直す前と同じ。blanks は 4 節とも shelxl と同じ（34b (3, 1)、34c (2, 0) が 2 入力と (1, 0) が 1 入力、34d (2, 0)、34e (3, 0)）。gaps は隣り合う行の対 9165 のうち、空行の数が違うものが 0。trail の 34b〜34e の違いは 0。`.res` の違う行は 2492 で、直す前と同じ。

**試験の結果**: 単体（`tests/unit`）3143 passed（直す前の 3132 に 11 足した）。shelxl との比べ（`tests/shelxl/test_listing_geometry_compare.py`、`-m "not slow"`）4 passed（11 秒）。全体（`pytest -q`、コミット `721f4515`）5009 passed、18 skipped、2 xfailed、0 failed（slow の 606 は外れる。1 時間 9 分）。slow（`-m slow`、同じコミット）590 passed、16 xfailed、0 failed（26 分）。shelxl は試験の外では回していない（試験の中の shelxl は比べの 4 件と slow の 1 件）。

**持ち主に聞くこと**: (a) cctbx の `d_angle_d_sites` の誤りを知らせるか。(b) 特殊位置の 180° の原因（今は名指すだけ）。(c) `hydrogen_donors` の速さ（数千原子で数秒。接続表を使えば速くなる、急がない）。
