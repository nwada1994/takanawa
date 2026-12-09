# .lst の原子ごとの表（ATOM 表と su、N value の全行、correlation matrix elements）（step L-6c、2026-11-22）

[listing-sections-2.md](listing-sections-2.md)（L-6-0）の §2.3・§2.4 の 3 つの節（21 `N value esd shift/esd parameter`、23 `Largest correlation matrix elements`、24 ATOM 表）を、共分散を使って書いた。実装は `src/takanawa/cycle_tables.py`（サイクルごとのパラメータの表と相関）、`atom_listing.py`（ATOM 表）、`listing.py`（行の書式）、`job.py`（置き場所、MORE ごとの出し方）、`refine.py`（共分散の取り出し、`full_covariance`）、`normal_eqns.py`（OSF の交差項）。比べの道具は `src/takanawa/dev/listing_atoms_check.py`、`scripts/dev/probe_listing_atoms.py`（保存した 40 入力）、`scripts/dev/probe_listing_atoms_past.py`（過去の shelxl の出力 298 入力）。規則を決めた過去の出力の読みは `scripts/dev/probe_listing_atoms_rules.py`、剛体・回転の群のパラメータの比べは `scripts/dev/probe_listing_rigid.py`。**2026-11-22 のレビューの後の直し（MORE 0〜2 の出す行の規則、OSF を Mean と Maximum に入れる、剛体・回転の群のパラメータの名前、`Maximum vector length` ほか）は §11。以下の §1〜§10 は、直した形に合わせて書き替えてある。**

## 基準

- main のコミット: 05aff292（spec v2.00、L-6s まで）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。takanawa 0.0.1。
- 規則は shelxl の過去の出力から決めた（`out/` の下の shelxl の .lst を、同じ内容を除いて約 6500 本。N value の表は 6572 本、相関の表は 6546 本、ATOM 表の esd の行は 14426 本の 91154 原子）。shelxl を回したのは試験の外で 2 回だけ（§9）。CCDC の入力・出力の中身（座標、U、esd の値）はここに写さない（数と規則だけ）。
- 値の比べは spec §2 の基準。保存した 40 入力は L.S. 2 などで収束していないものがあり（takanawa は DISP を持たない入力で f'/f'' が shelxl と違う）、U の値が shelxl と 3e-5 ほど違う入力がある。この差は新しい節の差ではない（.res の値も同じだけ違う）。収束した入力の比べは試験（`tests/shelxl/test_listing_atoms_compare.py`）が取る。

## 1. 節ごとに書いた形と出る条件

| # | 節 | 形 | 出る条件 |
|---|---|---|---|
| 24 | ATOM 表 | タイトルの行（2 空白と TITL を 77 文字まで埋める）、見出し（`ATOM  x  y  z  sof  U11 … U12  Ueq`）、各原子の行（`' %-10s%9.5f%9.5f%9.5f%11.5f' + U`。異方性は U11 `%11.5f`、U22〜U12 `%9.5f`、Ueq `%10.5f`。等方性は U を 1 つ）、その下の esd の行。空行は、見出しの前 3（タイトルの前）、タイトルの後 1、見出しの後 1、esd の行のある表では各原子の後に 1 | 常に（L.S. 0 でも。MORE 0 では書かない）。L.S. 0 と CGLS は esd の行が無く、原子の間の空行も無い（最後の空行は 2） |
| 21 | `N value esd shift/esd parameter` | 見出し（前 2 空行、後 1）、行は `%6d%12.5f%12.5f%10.3f` に名前（§2.1）。OSF、FVAR n、BASF、EXTI、SWAT、原子のパラメータ | L.S. 1 以上。毎サイクル（MORE 0 は最後のサイクルだけ）。CGLS では書かない。出す行は MORE で決まる（§2.1） |
| 23 | `Largest correlation matrix elements` | 見出し（前 2、後 1）、3 列（値 `%10.3f`、名前の対）。無いときは ` No correlation matrix elements larger than  0.500`（前 1、見出し無し） | L.S. 1 以上。MORE 2 以上（と −2）は毎サイクル、MORE 1・既定・−1 は最後のサイクルだけ。MORE 0 と CGLS では書かない |

ATOM 表の位置は、最後のサイクルの `Max. shift` の行（と相関の表）の後、`Final Structure Factor Calculation` の前。takanawa が書く警告は、タイトルの前に出る（表の中に入らないように）。

## 2. shelxl の出力から決めた規則

### 2.1 N value の行

- 番号は OSF が 1、次に FVAR 2…（使われない FVAR も。esd 9.99999、shift 0.000。D64）、BASF、EXTI、SWAT（g、U）、そのあとに原子のパラメータ（原子の順に x y z U11 U22 U33 U23 U13 U12。EADP や EXYZ でつながる原子の U と座標の行は最初の原子だけ。riding の H は無い）。BASF が 2 番に出る例（保存した `twinabs`）で、EXTI・SWAT は BASF の後（`refine._first_extra_number` の今の番号と同じ）。
- 名前は `%3s  ` の座標（`  x  N1`）、`%4s ` の U（`U11 N1`）、等方性の原子の U も `U11`（`U11 C1`。保存した `twinabs` の MORE 3、相関の表の `U11 S1`）、`FVAR %2d `、`tors H3A`（回転する群のねじれ）。剛体の群と回転する群のパラメータ（`rotX`、`rotY`、`rotZ`、`size`、`tors`、`dist`）の名前と並び、値、単位、符号は §2.4。
- 出す行（過去の出力の読み。`probe_listing_atoms_rules.py`、§11.1）: MORE 3 以上は全部（最小 0.0）。OSF、FVAR、BASF、EXTI、SWAT の行は MORE によらず出す。それ以外の行は |shift/esd| がしきい値 T を超えるものだけで、**T は MORE とサイクルの位置で決まる: 最後のサイクル以外では 3^(2−\|MORE\|)、最後のサイクルではその 1/3**（MORE 1・既定・−1 は 3 と 1、MORE 2・−2 は 1 と 1/3、MORE 0 は表が最後のサイクルだけで 3）。観察（SHELXL の出力だけから。「`Maximum = X for P` の P が表に無ければ T は \|X\| 以上」と、出た行の最小の \|shift/esd\| が T の上の限り）: MORE 1・−1 の最後以外のサイクル（第 1 サイクルと途中。表 114388 本）は T が 2.984 と 3.002 の間、最後のサイクル（4580 本）は 0.958 と 1.001 の間。MORE 2・−2・MORE 0 は表が少ない（6、4、4 本ずつなど）ので、同じ入力を MORE 3 でも回した出力（全部の行の shift/esd が分かる）と並べて決めた: MORE 2 の最後以外は 0.931 と 1.020 の間（5 表）、最後は 0.313 と 0.334 の間（9 表）、MORE −2 は最後以外が 0.875 と 1.253、最後が 0.257 と 0.350、MORE 0 は 2.973 と 3.140（shelxl を回して足した出力を含む。§8）。前の版は最後のサイクルの行だけで MORE 2 を 1/3、MORE 1 を 1 と決めていて、途中のサイクルの行が違っていた（レビュー 3-1）。途中のサイクルで SHELXL が止まる入力（`REFINEMENT UNSTABLE`、`BAD AFIX`。12 本）の最後の表は、SHELXL が最後と知らないので最後以外の規則に従う。takanawa の最初の数サイクルの shift は shelxl と違う（spec §2。第 1 サイクルは takanawa が 1.33 倍ほど大きい）ので、MORE 0〜2 でどの行が出るかは収束したサイクルでだけ揃う。
- **MORE が整数でないとき**は整数部分（SHELXL を回して確かめた: MORE 2.5 は MORE 2 と同じ行と相関 21 個を書いた。§8）。行・相関・表を書くサイクルは `cycle_tables.table_level` の 1 つの水準に揃えてある。負の非整数、MORE −3 以下、MORE 0.5 は確かめていない。
- **OSF の行**: takanawa はスケールを分けて解く（spec §9.2、D-10）が、全部の正規方程式の交差項から値・esd・shift を出した（§4）。値は 5 桁、esd は shelxl と印字で一致した。
- **`Mean shift/esd` と `Maximum`**: SHELXL の Mean は表の全部の行（OSF、全部の FVAR、使われない FVAR の shift 0、BASF、EXTI、SWAT、原子のパラメータ）の |shift/esd| の平均で、Maximum は表の中で |shift/esd| が最大の行（OSF も）の符号つきの値とその名前（MORE 3 の表 55750 本のうち 55750 が Maximum、55741 が Mean に合う。残り 9 は印字の丸め）。takanawa の 2 行は、前は OSF を数えず（解くパラメータだけ）、OSF の shift が最大のとき（例: `Maximum = 30.396 for  OSF`）名前が違った。今は OSF を 1 つ数えて入れた（表示の 2 行だけ。適用する shift は変えない）。`for  OSF` の行末は、.lst が 65 文字まで、標準出力が `OSF` の後に 12 空白と時刻（shelxl の出力と同じ。単体の試験）。

### 2.2 相関の表

- 要素の選び方（MORE ごとの出し方を、過去の出力で数えた）: MORE 3 以上は |r| ≥ 0.1（最小 0.100）で、**上限は `-c` の値から 2 を引いた数**（既定 624 で 622。622 個の表が 3760 本ある。`-c1000` では 998 個になった。shelxl の 1 サイクルごとの行の `Maximum vector length` は `-c` から 1 を引いた値）。MORE 1・既定・−1 は |r| > 0.5（最小 0.500）で最大 24（24 個の表が 325 本、25 個以上は無い）。MORE 2 と −2 は |r| > 0.25（最小 0.251、0.264）で最大 24（サイクルの位置でしきい値は変わらない: 第 1・途中・最後のサイクルとも）。前の見込みの「MORE 2 は 21 個」は、保存した入力に 0.25 以上が 21 個あっただけ（別の入力は 10、11、17、24 個）。MORE 0 は表を書かない。MORE 2.5 は MORE 2 と同じ 21 個（§8）。
- 並び: |r| の大きい順（等しい印字の値の間は決められない。takanawa は |r| の厳密な値の順、等しければ後ろのパラメータの番号、前のパラメータの番号の順）。3 列で、1 列目の上から下、次に 2 列目、3 列目（列の長さは `ceil(n/3)`）。1 つの要素は `%10.3f` と空白 1 つと `名前 / 名前`。後ろのパラメータ（番号が大きい方）が先。名前は `パラメータ 原子`（OSF と EXTI の名前は後ろに空白が 1 つ付き、先に出るときは削られる。`EXTI / OSF ` と、行末の空白が付く）。最初の 2 列は 40 文字まで空白で埋める。
- 相関は、そのサイクルの共分散（制約の後の独立パラメータ、OSF を含む）から。OSF との相関は §4 の交差項から。
- 同じ値の並びと、MORE 1・2 の 24 個の上限の理由は決められていない（`-c1000` で MORE 1・2 の上限が動くかは未確認。24 のまま）。`No correlation matrix elements larger than` の数値は MORE 1 だけ 0.500（MORE 2 の `0.250` は未観察）。

### 2.3 ATOM 表

- sof: .res の sof から 10 を引いた値（過去の出力 105493 原子で差 0）。既定の sof の特殊位置の原子は多重度の割合。自由変数の原子は FVAR の値と係数の積。
- 名前は `listing.atom_name` の表示名（残基、PART の文字 `^a`）。PART 0 に置いた riding の H は、親が PART にあるとその文字が付く（保存した `names_long` の `H3A_9999^a`）。
- esd の行は、座標・U_ij・sof・Ueq の esd（§3）。riding の原子の行は座標の esd が無く、38 文字の空白で sof の列から始まる（sof の esd と U の esd は 0.00000）。**回転して d を精密化する群（AFIX n = 4、8）の H は esd がある**（過去の出力）。**剛体の群（AFIX 6、9）の H は座標の esd が無い**（過去の出力。同じ群の H 以外の原子には esd がある）。EADP でつながる原子は U の esd が同じ。EXYZ・同じ席の原子は座標と sof の esd が同じ。
- 等方性の原子の行は U が 1 つで、その esd は sof の esd の次の欄（`U11` の位置）。
- AFIX n = 1・2 の固定の群と placed の原子（座標を持たない H を置いたもの）: 座標・U・sof のうち群が精密化しないものの esd は 0。BOND の表がこれらの原子を `not verified` と名指しているのと同じく、ATOM 表でも `Warning: the esds of the atoms of an AFIX n = 1 or 2 group and of the placed atoms in the table of the atoms are not verified` を 1 回出す（esd の行のあるとき。レビュー 3-4）。

### 2.4 剛体の群と回転する群のパラメータ（N value の表と相関の表）

過去の出力 236 入力の MORE 1 の表（`scripts/dev/probe_listing_rigid.py`。AFIX 56、59、66、69 など）と、足した shelxl の出力 2 本（試験の外の実行 2 回。§8）で確かめた。MORE 3 の全行の並びは足した出力と、過去の CCDC 2506278 の MORE 3 の出力（AFIX 6 と AFIX 7 の群。2442 行の名前と番号が全部同じ。値は写さない）。

- **AFIX 6・9 の群**（剛体。AFIX 6、9 のほか、円形の群 56、59、66、69）: 群の最初の原子の名前で、`size`（AFIX n = 9 のときだけ）、`rotX`、`rotY`、`rotZ`（n = 6 でも）の順に、最初の原子の `x y z` の行の前に並ぶ。`size C11`、`rotX C11`、`rotY C11`、`rotZ C11`、`x  C11`、`y  C11`、`z  C11`、`U11 C11`（各原子の U は原子の順）。ほかの原子の座標の行は無い。値は shift（このサイクルの変化）、単位は rot が rad（esd は shelxl の 1.0 倍。収束したサイクルで一致）、size は単位なし。**符号は smtbx の逆**: 相関の表の rotX、rotY、rotZ と他のパラメータの相関は、過去の出力 138 組の全部で符号が逆だった（絶対値は 0.02 以内。size は符号も同じ 38 組）ので、takanawa は rot の値・shift・相関の符号を SHELXL に合わせて逆にして表示する。
- **AFIX 7・8（m = 0）の群**（回転する群）: 群の最初の原子の名前で `tors`（AFIX 8 は続けて `dist`）が、その原子の U の行の前に並ぶ。`tors H1`、`U11 H1`。AFIX 8 は `tors H2`、`dist H2`、`U11 H2`。**`tors` の値と esd は群の最初の原子が描く弧の長さ（Å）**で、smtbx の角（rad）に最初の原子の軸からの距離をかけたもの（足した出力の 2 つの群と riding の CH3 の 3 つで、takanawa の角の esd との比が 1/(軸からの距離) に一致した。CCDC 2506278 の 2 つの H を持つ群でも esd が 1.5% 以内）。`dist`（AFIX 8 の群の大きさ）は単位なしの比で、esd は smtbx の size と同じ（0.07194 と 0.07196）。
- **riding の群で X–H の距離を精密化するもの**（AFIX n = 4、8。AFIX 138、148、44、24 など）: `tors`（回転する群のとき）と `dist`、群の最初の H の名前、この順（足した出力の AFIX 138: `tors H3A`、`dist H3A`）。`dist` の値と esd は距離の変化を距離で割った比（takanawa の smtbx の長さは Å で、距離 0.96 で割ると shelxl の esd に 0.1% で合う）。過去の出力の `Maximum = … for dist H8` の名前（AFIX 148）とも合う。前の takanawa はこの 2 行をどちらも `tors` と書いていた。
- 並びの根拠は、群の最初の原子の位置にそのパラメータが入ること（riding の H は自分の行を持たないので、`tors H3A` は親の行の後ろ）。takanawa は smtbx の独立パラメータに名前を付ける（`shelx/constraints.py` の `listed_parameters`、`refine._parameter_names`）。値・esd・並び・名前を比べた数は §11.3。
- 確かめていない形: 群の最初の原子以外にも自分の行（U）を持つ回転する群で `tors` が最初の原子の U の前に来る順（足した出力で 1 つ、H の U の前に来たのを確かめた）、AFIX n = 4 の群の `dist`（確かめたのは AFIX 138 の n = 8 だけ。名指す、§6 と §12.2）、`dist` の riding の群での符号（値の符号は同じだった）、AFIX 7・8 で m ≠ 0 の群（AFIX 137 などの H は `tors` で既に合っていた）、円形でない m ≠ 0 の剛体（takanawa は m = 0 と 5、6 だけ受ける）。

## 3. esd の作り方と 1 列目

- 座標、U_ij、sof の esd は、制約を通した全共分散（`Refinement.full_covariance`。L-3 の BOND と同じ経路。一度作って BOND と共有する）の対角の平方根。U_ij は u* の要素を 2 つの逆格子の長さで割る。異方性の Ueq の esd は `as_cif_block` の一次の式、等方性は `variance_for_u_iso`。最後に精密化しない値（riding の U、固定の sof）は 0。ふつうは最後のサイクルの後で構造の正規行列を組み直して逆にした行列（最後のサイクルの行列でなく、最後の構造のもの）。shelxl の esd は最後のサイクルの行列から出るので、**収束していないサイクルでは小さな既知の差がある**（`disorder_more3` の C2A^a の sof の esd は ATOM 表で 0.00828、N value の表で 0.00825。1% 未満）。最後の構造の正規行列が特異で逆にできない入力（負の主値の原子。`test_npd_cod` の extreme）では、scitbx の Cholesky の失敗（`SCITBX_ASSERT(!cholesky.failure)` の RuntimeError だけ。ほかの失敗は隠さない）のとき最後のサイクルの（ダンピングした）行列と Jacobian の共分散に切り替え、**`** Warning: the esds of the atoms, of the BOND tables and of the free variables are those of the last cycle: the normal matrix of the final structure is singular **` を 1 回出す**。**BOND の表も同じ共分散を使うので、同じに切り替わる**（前は BOND の表が su なしになっていた入力に、最後のサイクルの su が書かれる）。最後に出る `Free variables: value and su` の su（`Refinement.free_variable_su`）も、同じ入力で前は同じ例外で止まっていたので、同じ切り替えに揃えた（小さい直し）。単体の試験は、実際に落ちる `covariance_matrix` の側を差し替えて、ATOM 表・BOND の表・FVAR の su と警告 1 回を確かめる。全試験の slow の 1 件がこれで落ちて見つかった。
- **1 列目（原子名の下の 1 つの値）は決まらなかった**。shelxl の定義は分からず、**7 つの形**を試した（過去の出力 91154 原子の印字した esd と、takanawa の正確な共分散で）:
  1. 軸の esd の二乗の和の平方根（Å）: 斜方では shelxl に合う（比の中央値 1.01）。単斜 P2(1)/c では shelxl が 8% ほど大きい（`more3` の比 1.055、`disorder_eadp` の 1.099。β が大きいほど大きい）。
  2. Cartesian の共分散の跡（相関を入れる）: 単斜で shelxl の 0.88 倍（相関を入れても大きさが足りない）。
  3. 計量行列の絶対値 `√(Σ|G_ij| s_i s_j)`: 単斜（鈍角）に合う（`more3` 1.000±0.007、`disorder_eadp` 1.006±0.014、過去の出力の中央値 1.002）。三斜は shelxl の 0.89 倍。
  4. 直交化行列の絶対値の和: 単斜は 3 と同じ。三斜は 0.89 倍。
  5. 符号つきの計量行列（相関 +1）: 単斜で 1.18 倍。
  6. **`√(Σ G_ii s_i² − 2 Σ G_ij s_i s_j)`**（計量行列の非対角の項を引く形。直交では 1 と同じ、鈍角の単斜では 3 と同じ）: 斜方、単斜、`h_exyz_p1`（P1）の 3 つで、ふつうの原子は印字の範囲で合う（`probe` の 8/8、`t_exyz_same_site` の 9/9、`h_disorder_pbca` の 8 のうち 6、三斜の過去の出力の中央値 1.013、5〜95 パーセントが 0.92〜1.17）。**強く傾いたセル（3 つの角が 64°〜76° の COD 2023294）では shelxl の 1.25 倍**、離れた 2 原子の無秩序（`h_disorder_pbca` の C3A、C3B）は座標が互いに強く相関し、shelxl の値が軸の esd から作る値の 0.75〜0.8 倍で、takanawa は 1.3 倍になる。
  7. 3 つの座標のブロックだけを逆にした分散の跡: ふつうの原子で shelxl の 0.94 倍、無秩序の原子で shelxl の 0.3 倍。
- 書いたもの: 形 6。表示は 5 桁。**警告（.lst と標準出力、1 回）で名指す**: `Warning: the first column of the esds in the table of the atoms (SHELXL's mean positional esd) is takanawa's estimate; SHELXL's definition of it is not verified`。0 を書く案（D-89）との比べ: 形 6 はふつうの原子では shelxl の値の近く（3% 以内に入る原子は保存した入力で 211/268、大きい入力 2506278 では 47/271 で、この入力は restraint があり esd の丸めが大きい）なので書く方を選んだ。強く傾いたセルと無秩序の原子では 25〜30% 違う。迷うなら 0 に替えられる（`atom_listing.positional_esd` の 1 か所）。**持ち主に聞く**（報告）。

## 4. OSF の行と OSF との相関

takanawa は OSF を解かずに、そのサイクルの Fc に最適なスケール k（OSF の二乗）を使う。全部の正規方程式の OSF の交差項は、データの行列の組み立てで手に入る量で出せる（`normal_eqns.data_normal_equations` が `ls.scale_cross = (k Σ w yc ∂yc/∂p, Σ w yc²)` を残す）。a = k Σ w yc g（独立パラメータの空間）、s2 = Σ w yc²、C = ソルバーが逆にした行列から作った共分散（自然な尺度）、s² = その共分散の尺度（`covariance_scale()` × su_scale²）として

- var(k) = s² / s2 + aᵀ C a / s2²、cov(k, p) = −C a / s2
- OSF の esd = √var(k) / (2 OSF)、OSF との相関 = cov(k, p) / √(var(k) C_pp)
- サイクルの後の OSF = √(k_opt − aᵀ Δp / s2)（k_opt はそのサイクルの最適なスケール、Δp は適用した shift）。shift = その OSF − 前のサイクルの OSF（第 1 サイクルは、入力の FVAR 1 が 1.0 でないときはその値、1.0 のときは shelxl が自分で見積もる値 `k_opt`）。

行列は、ソルバーが逆にした行列（変分射影の形）を Schur 補で近似したもの。両者の差は、収束していないサイクルと、restraint のある入力の収束点で出る（δ の 2 次。ソルバーの行列は S + δδᵀ/Σwyc² で、δ = Σw(yo−k·yc)∂yc/∂p）。結果: OSF の esd は、同じ模型の入力で shelxl と印字で一致（`more1`〜`more3`、`probe`、EXYZ、無秩序など。OSF の esd の行は judged の全部が合う）、OSF との相関も（`more3` の 112 個、`probe` MORE 3 の 61 個、最大の差 0.001）。

部分的に固定した座標や U、FVAR を使う U（ソルバーが縮約したパラメータで解く入力）は、縮約したパラメータの共分散から同じ式で書いた（`Refinement._linear_tables`）。

## 5. 確かめた入力と前後の数

### 5.1 保存した 40 入力（`probe_listing_format.py` で takanawa を回した。前 `out/l6c/before`、後 `out/l6c/final`。両方が走るのは 33 入力）

| | shelxl | takanawa の前 → 後 |
|---|---|---|
| 21 N value の入力数 | 23 | 2 → 23 |
| 23 correlation | 22 | 0 → 22 |
| 24 ATOM 表 | 32 | 0 → 32 |
| `gaps`（隣り合う行の組の空行の数。.lst） | | 7549 組のうち違い 0 → 8815 組のうち 0 |
| `gaps`（標準出力） | | 467 組のうち 0 → 464 組のうち 0 |
| `trail`（形が同じ行の長さ。.lst） | | 8406 行のうち違い 0 → 9745 行のうち 0 |
| `trail`（標準出力） | | 712 行のうち 0 → 712 行のうち 0 |
| `blanks`（見出しの前後の空行） | | 21 の (2,1) が 47/47、24 の (1,1) が 32/32、23 の (2,1) が 11/11（後の (1,3) は shelxl の次が H の生成で、L-6e が揃える） |

入力ごとの数（値は spec §2 の基準。「values」は ATOM 表の x y z sof U の値のうち shelxl の esd の 0.05 倍＋丸めの内、「esd」は 1% 以内（0.0005 未満は丸め）、「first」は 1 列目の 3% 以内、パラメータは最後の表の行（値、esd）、相関は shelxl の組のうち takanawa に同じ組があり差 0.01 以内の数と、最大の差。違う値は、L.S. 2 の入力の収束していない値の差（`bond` 系 U の 3e-5）と、shelxl が EXTI の g を 0.2 とした `exti` などで、新しい節の差ではない）:

| 入力 | values | esd | first | パラメータ（値/esd） | 相関 |
|---|---|---|---|---|---|
| `bond`、`bond_h`、`centro`、`fmap3`、`fmap_plan`、`list4_only`、`ls4`、`plan0`、`plan_negative`（P2(1)/c） | 104/120 | 117/117 | 11/11 | OSF の値が 0.0008（1.3 esd）違う、esd 1/1 | なし（どちらも `No correlation`） |
| `more1`、`more2` | 103/120 | 117/117 | 11/11 | 同上 | 21/21（`more2`、最大の差 0.001） |
| `more3`（MORE 3） | 103/120 | 117/117 | 11/11 | 82/94、esd 94/94（judged 4 が全部） | 112/112（最大の差 0.001、並びが同じ 105/112） |
| `disorder_eadp`、`disorder_more3`（PART、EADP、FVAR） | 99/99 | 99/99 | 9/9 | 2/2、77/77（esd 77/77） | 7/7、143/145（最大の差 0.010。1 組は 0.100 の境） |
| `exyz_site`（EXYZ、EADP） | 99/99 | 99/99 | 9/9 | 2/2 | 表なし |
| `twin2`（BASF、等方性） | 35/35 | 35/35 | 5/7 | 2/2 | 3/3 |
| `nowght`、`noncentro`、`nc_conf_htab`、`noncentro_bond`（斜方） | 96/120、351/359 | 115/117、302/302 | 11/11、11/24（esd が 1 桁で丸めが大きい） | 2/2、1/1 | 12/12 |
| `bond_ls0`、`dang_only`、`dfix_only`、`ls0_more3`、`nc_ls0_tables`、`symbond`、`names`、`names_long`、`short`、`split`（L.S. 0） | 120/120、359/359、91/91 | esd の行なし | | | |
| `exti`、`npd`、`swat` | 101/120、34/91（NPD） | 17/117（`exti`：shelxl の EXTI が 0.20、takanawa が 0.13 で模型が違う）、25/82 | | 0/2、表の数が違う | |
| `ccdc`、`eqiv`、`list4`、`merge`、`omit_shel`、`wght6` | takanawa が止まる入力 | | | | |

### 5.2 収束した入力（試験。`tests/shelxl/test_listing_atoms_compare.py`）

`probe`（P2(1)/c、CH3 の回転、無秩序の水で FVAR 2、10 サイクル）の MORE 3・2・1・0、EXYZ と EADP（`t_exyz_same_site`）、PART と EADP と FVAR（`t_disorder_eadp`）、riding の H と回転する群（`t_riding_h`）、P1（`h_exyz_p1`）、Pbca の EADP と無秩序（`h_eadp_pbca`、`h_disorder_pbca`）、L.S. 0、COD 1573263（P2(1)/c）、COD 2244034（三斜、COD の比べで既知の I-9 の座標の esd の差と相関の差を除く）。全部で、ATOM 表の値と esd は全部合い（EADP や EXYZ の原子の行も）、パラメータの表は最後の表の行と値と esd が合い（`tors` の esd だけ 10% 違う）、相関の表は組が同じ（0.1 の境の 1 組は除く）で値は 0.001 以内、並びは 94〜100% が同じ位置。`tors H3A`、FVAR 2、`U11 O2A^a`（等方性の U）の名前と並びも同じ。

### 5.3 過去の出力 298 入力（`probe_listing_atoms_past.py`。過去の shelxl の入力 3574 のうち 12 本おき）

shelxl の過去の入力（.ins、.hkl と shelxl の .lst が同じディレクトリにあるもの）3574 のうち 12 本おき 298 入力に takanawa を当て（takanawa が最後まで走ったのは 274）、shelxl の .lst の 3 つの節と並べた。入力は収束の度合いも、restraint、特殊位置、PART、EADP、EXYZ、部分的に固定した座標や U、AFIX 6・7・8、TWIN・BASF、SWAT・EXTI、CGLS、三斜・単斜・斜方・立方まで混ざる（収束していない値は spec §2 のとおり比べない）。

- 形（見出し、行の形、行の数と名前、表の数）が同じ: 258 入力、違う 16 入力。違う 16 の内訳: 12 は MORE 0〜2 で出す行が収束していない shift で入れ替わるもの（最後の表の行の名前が違う）、2 は shelxl が `No correlation` で takanawa が表を書く（または逆）入力（U が床に当たる入力と、共有の等方性の U の L.S. 1 の入力。どちらも収束していない 1 サイクルで、OSF などの値が shelxl と違う）、2 は NPD の入力で U が 100 を超え、欄が溢れる行。takanawa が最後まで走らない 24 入力は、takanawa が拒む入力か shelxl も入力エラーの入力（`ATOM NAMES NOT ALLOWED`、MERG 4、D 指数、負の PART の特殊位置、SAME across disorder parts など）。
- 値（ATOM 表の x y z sof U）: 34916 のうち 32869（94%）が spec §2 の基準内。外れるのは収束していない入力（FVAR や座標が違う）。esd: 19131 のうち 16011 が 1%（0.0005 未満は丸めの内）。1 列目: 1795 のうち 933（52%、3% 以内。esd が小さい原子は shelxl の印字の丸めが大きい）。
- パラメータの表の最後の表: 3566 行のうち値 3225（90%）、esd 3441（96%）。
- 相関の最後の表: shelxl の 8726 の組のうち takanawa に同じ組があり 0.01 以内が 8532（98%）。並びが同じ位置は 7116（82%、値の差が小さい組の入れ替わり）。組の集まりが完全に同じ表は 82。
- 縮約したパラメータで解く入力（部分的に固定した座標や U、FVAR を使う U）の表の数: 前は takanawa が書かず 40 対 1 などで合わなかったが、縮約した共分散から書いて合った（`partly-fixed`、`coded_u`、`x_cu_dfix_fv` の入力で、表の数、行、値、esd が同じ）。

### 5.4 大きい入力（実行時間と記憶）

CCDC 2506278（435 原子、2442 パラメータ、3 サイクル、MORE 3）を takanawa で回した（他の作業と並べた混んだ環境）: 前（main）82.3 秒・最大 998 MB、後 89.0 秒（+8%）・946 MB。.lst は 220 kB から 1.32 MB に増える（MORE 3 の表）。全共分散は BOND の表と共有して 1 度だけ作る（`full_covariance`）。サイクルごとの追加は、密な共分散の変換（2442² の倍精度 48 MB）と OSF の交差項、相関の選び出し（上三角の |r| の判定）だけで、逆行列は増えない。CCDC 2333601 は負の PART の H を拒む入力（takanawa）で回らなかった。shelxl も同じ入力を 59 秒で回した。

**BOND・ACTA のない大きい入力（レビュー 6-1）**: 上の測りは .res に BOND・BOND $H・ACTA があり、最後の全共分散が前から作られていた入力なので、新しく足した「最後の正規行列の組み立てと逆（サイクル 1 回ぶん）」を測れていなかった。CCDC 2506278 の .res から BOND・ACTA・CONF・PLAN・LIST を外し（L.S. 3、MORE 3）、前（main 05aff292）と後（この枝）を同じ環境で 1 本ずつ回した（`/usr/bin/time -l`）: 前 109.8 秒・最大常駐 743.6 MB、後 114.9 秒（+4.6%）・769.8 MB（+3.5%）。**+20% を超えない**（表の作成と最後の行列の逆が増えるだけ）。.lst は 220 kB から 773 kB。サイクルごとの密な行列（共分散の変換 `dense`、相関 `corr`、判定の mask、上三角 `triu` の 3〜4 本の n² の配列。n = 2442 で 1 本 48 MB、合わせて約 150 MB の一時的なもの）はパラメータの数の 2 乗で増える。n が 5000 になると 1 本 200 MB、合わせて約 700 MB なので、パラメータが数千を超える入力ではこの一時的な配列が記憶の山になる。今は問題ない（この入力は 770 MB で収まる）。経路は変えていない。

## 6. 決まらなかった形と名指しの警告（D-116 の 4）

- 1 列目（§3）: `Warning: the first column of the esds … is takanawa's estimate; SHELXL's definition of it is not verified`（.lst と標準出力、ATOM 表のあるとき 1 回）。
- 剛体の群と回転する群のパラメータ（`rotX`、`rotY`、`rotZ`、`size`、`tors`、`dist`）: **名前・並び・符号・単位を SHELXL に合わせて書く（§2.4）。前の名指しの警告（`the parameters that orient a rigid group …`）は外した。**
- ATOM 表: AFIX n = 1・2 の固定の群と placed の原子の esd（§2.3。1 回）。最後の構造の正規行列が特異で最後のサイクルの行列に切り替えたとき（§3。1 回）。
- 確かめていない形（§12.2。どちらも .lst と標準出力に 1 回）: AFIX n = 4 の riding 群の `dist` の行（`Warning: the dist rows of the riding groups with AFIX n = 4 (the X-H distance refined) are not verified against SHELXL`）、整数でない MORE（2.5 を除く）と整数の MORE −3 以下・4 以上（`Warning: the parameter table and the correlation matrix for MORE <値> are not verified against SHELXL`）。
- 表が作れなかったとき（その入力の例外）: `Warning: the table of the parameters and the correlation matrix elements could not be made: <型>: <内容>`（1 回）。
- 決めていないこと: MORE 2 と −2 の表は毎サイクル出す（−2 は 4 本の過去の出力と足した 1 本。MORE 2 は過去の 10 本と足した 1 本）、`No correlation matrix elements larger than` の数値は MORE 1 だけ 0.500（MORE 2 の `0.250` は未観察）、MORE の整数でない値は整数部分（MORE 2.5 は shelxl を回して確かめた。MORE 1.5、0.5、負の非整数は確かめていない。**1.5、0.5、負の非整数は §12.2 で名指す**）、MORE が 3 より大きい値は MORE 3 と同じ（MORE 4、5 は過去の出力に無い。**名指す。§12.7 の 1**）、MORE 1・2 の相関の上限 24 は `-c` で動くか未確認、MORE 0 と MORE 2 のしきい値の位置の幅（MORE 0 は 2.973 と 3.140 の間、MORE 2 の最後のサイクルは 0.313 と 0.334 の間。3 と 1/3 と書いたが、その幅の中の別の値は区別できない。**名指さない。指示どおり**）、MORE −3 以下（**名指す。shelxl の出力が無いので行の選び方は未確認**）。
- **MORE 0 と MORE 2 の出す行を `**` で名指すか**: 上の幅は、MORE 1 の表（約 11 万本）のように 0.02 以内に絞れてはいないが、規則 3^(2−MORE)（MORE 0 の 3、MORE 1 の 3 と 1、MORE 2 の 1 と 1/3）がどの観察とも合い、MORE 0・1・2・−1・−2 を同じ式で書ける。幅の中に別の値が入る確率は低いと見て、警告は出していない（D-116 の 4 に従うなら、MORE 0 と MORE 2 は「表の数が少ない規則」として報告に書く。持ち主の判断で警告を足せる。`cycle_tables.row_threshold` の 1 か所）。
- 並びで決められない形: 印字の値が同じ要素の順（takanawa は厳密な値の順。shelxl と並びが違う位置は、値の差が 0.001 以内の組に限る）、第 1 サイクルの shift の違いによる MORE 0〜2 の行の出入り。
- 特殊位置の ATOM 表: 既定の sof の特殊位置は多重度の割合を書く（過去の出力の窓で合う）。shelxl の出力で確かめたのは（行の形が合った）過去の出力の中で、saved 40 入力には特殊位置の入力が無い。

## 7. 試験

- 単体 `tests/unit/test_listing_atoms.py`（77 件。最初の作業は 47 件）: 行の書式（shelxl の行そのもの）、相関の列の並びと切り方（622、998）、MORE とサイクルの位置ごとの出す行の規則（shelxl の出力の一部を文字列で置く）と相関の規則、相関の選び方（後のパラメータが先、OSF の末尾の空白）、1 列目の式、読み手、走らせた run（MORE 3・1・0 の表の名前と数、ATOM 表の esd の行と riding の行と空行、L.S. 0 の ATOM 表、CGLS、AFIX 138 の esd、縮約したパラメータの表、表の失敗の警告、最後のサイクルの行列への切り替え 3 件）、`Maximum vector length`（3 件）、OSF を入れた Mean と Maximum（3 件）、剛体・回転の群のパラメータ（4 件）、警告の前の空行と AFIX n = 1 の群の名指し（2 件）。
- shelxl と比べる `tests/shelxl/test_listing_atoms_compare.py`（14 件。shelxl が無いと skip。COD の 2 件は slow）: §5.2。
- Windows の CI: 単体の試験は `read_text()` と `split("\n")` で読み、改行 `\r\n` と `\n` の両方で通る。shelxl と COD のデータが無い環境では shelxl の試験が skip。

### 7.1 期待値を直した既存の試験

**shelxl の出力に合わせる方向だけ。許容は緩めていない。**

最初の作業の 2 件:

1. `tests/unit/test_listing_format.py::test_a_run_writes_the_format_sections_with_shelxls_blank_lines`: `Weight` の見出しの後の空行を 1 から 2 に。shelxl は各サイクルの `Weight` の後に `N value` の表が続き、その間が 2 行（保存した 33 入力の `Weight` の見出し 81 のうち 45 が (1,2)）。前の期待値は表が無い takanawa の形だった。
2. `tests/shelxl/test_stop_read.py::run_both`: takanawa の標準出力から集める `** … **` の行（shelxl と比べる）から、新しい 1 列目の警告を除いた（shelxl が書かない takanawa だけの警告を除く既存のやり方。`test_hfix.py` などが `stars(r, "takanawa") == stars(r, "shelxl")` で見る）。

レビューの後の直し（2026-11-22）の分:

3. `tests/unit/test_listing_atoms.py::test_the_rows_that_shelxl_writes_follow_more`（MORE 2 を 1/3 とした期待値）: shelxl の規則（最後以外は 3^(2−MORE)、最後はその 1/3）の表に書き替えた（`..._follow_more_and_the_place_of_the_cycle`）。前の期待値は最後のサイクルの行だけで決めた誤った規則だった。
4. `tests/unit/test_linear_constraints.py::test_linear_shift_summary_uses_display_su_scale`: サイクルの `max_shift_over_su` が limse の値と等しいという期待を、「OSF 以外の行の最大が limse/su_scale で、サイクルの最大は OSF も入れた表の最大」に。shelxl の `Maximum` は OSF を含む（持ち主の決定 4）。
5. `tests/unit/test_shift_damping.py` の 2 件（`test_the_printed_shift_over_su_is_that_of_the_shift_as_applied`、同じ linear constraint 版）と `tests/unit/test_unused_fvar_count.py::test_mean_shift_divides_by_the_unused_free_variables`: 振動の抑えが半分にする shift/su と、使われない FVAR の数の割り算を、OSF を除いた行（解くパラメータ）で確かめる形に。OSF の shift は抑えと関係なく、mean には OSF が 1 つ入る。
6. `tests/shelxl/test_stop_read.py::run_both`: takanawa だけの警告 2 つ（AFIX n = 1・2 と placed の原子の esd、最後のサイクルの行列への切り替え）を除いた（2 と同じやり方）。

### 7.2 試験の結果

最初の作業（コミット fee63186 まで）: 単体 3052 passed、全体 4913 passed・18 skipped・605 deselected・2 xfailed・0 failed、slow 589 passed・16 xfailed・0 failed（1 回目は `test_npd_cod.py` の extreme が落ち、最後のサイクルの共分散への切り替えで直した。§3）。

レビューの後の直し（2026-11-22。製品のコードの最後 bd3a7ea1。全体と slow は 369f8d56 で回した。bd3a7ea1 との違いは `cycle_tables.py` の docstring だけ）:

- 単体（`tests/unit`）: 3080 passed（bd3a7ea1 + `test_stop_read.py` の除外。d50deb1d の 2 件を足して 3082。最初の作業の 3052 から +30）。
- 全体（`PYTHONPATH=src SHELXL_MEM=2g pytest -q`、1 時間 10 分）: **4942 passed、18 skipped、605 deselected、2 xfailed、0 failed**。
- slow（`-m slow`、26 分）: **589 passed、16 xfailed、0 failed**。
- shelxl と比べる `tests/shelxl/test_listing_atoms_compare.py`（12 件。slow の 2 件を除く）: 12 passed（コミット bd3a7ea1 の前に回した。全体にも入っている）。

## 8. shelxl の実行回数

L-6c の最初の作業で試験の外 **2 回**（上限 9）。どちらも CCDC 2506278 に L.S. 3、MORE 3（`-t1` と、`-t1 -c1000`）: 相関の表の上限が `-c` で決まる（622 と 998）ことと、`Maximum vector length` が `-c` から 1 を引いた値であることが分かった。

**レビューの後の直し（2026-11-22）で試験の外 6 回（上限 6）**（入力は `scripts/dev/make_listing_group_inputs.py` が作る。出力は git に入れない）:

1. `more/` の入力（COD 1573263 の原子を動かしたもの。94 パラメータ、L.S. 2）を **MORE 3** で: 2 サイクルの全部の行の shift/esd（次の 3 回と並べる）。
2. 同じ入力を **MORE 0** で: 表は最後のサイクルだけ。この 1 本で T は 2.97 と 4.03 の間、保存した過去の出力の表と合わせて 2.973 と 3.140 の間。
3. 同じ入力を **MORE −2** で: 最後以外は 0.875 と 1.253、最後は 0.257 と 0.350。相関は 21 個で最小 0.254。
4. 同じ入力を **MORE 2.5** で: 行も相関（21 個）も MORE −2 と同じ（整数部分の 2 と同じ）。
5. `groups/` の入力（AFIX 6、9、7、8（m = 0）の群。MORE 3、L.S. 3、63 パラメータ）: 名前・番号・並び・esd・相関（§2.4）。
6. `riding/` の入力（AFIX 138。MORE 3、L.S. 2）: `tors H3A`、`dist H3A` の名前・並び・esd の単位。

これらは §2.1（MORE 0〜2 の規則）、§2.4（群のパラメータ）の確かめに使い、ほかの確かめは過去の出力（約 6500 本）と、試験の中で shelxl を回すもの（試験の外の数に入れない）。

## 9. 再現のコマンド

```sh
# 保存した 40 入力を takanawa で回して、3 つの節を shelxl と並べる（shelxl は回さない）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6c/final
for mode in summary blanks gaps trail; do
  L6_OUT=out/l6c/final PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py $mode
done
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_atoms.py l6c/final [--details] [CASE...]
# 過去の shelxl の入力に takanawa を当てる（4 本ずつ）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_atoms_past.py collect out/l6c/past.json
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_atoms_past.py run l6c/past out/l6c/past.json --every 12
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_atoms_past.py compare l6c/past out/l6c/past.json --details
# 規則の読み（過去の shelxl の出力 6572 本: MORE ごとの出す行のしきい値、相関の選び方と上限 24・622、Maximum と Mean。
# --pairs は同じ入力を MORE を替えて回した 2 本を並べる。足した 6 回の出力を入れる）
PYTHONPATH=src env/bin/python scripts/dev/probe_listing_atoms_rules.py [--pairs out/l6c/more_pairs] [--details]
# 足した shelxl の入力を作る（shelxl は takanawa.dev.shelxl.run で回す）
PYTHONPATH=src env/bin/python scripts/dev/make_listing_group_inputs.py out/l6c/gen
# 剛体・回転の群のパラメータ（名前・番号・esd・相関の符号。過去の shelxl の出力に takanawa を当てる）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_rigid.py collect out/l6c/rigid.json
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_rigid.py run l6c/rigid out/l6c/rigid.json --every 3
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_rigid.py compare l6c/rigid out/l6c/rigid.json --details
# 試験
PYTHONPATH=src env/bin/python -m pytest -q tests/unit/test_listing_atoms.py
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q tests/shelxl/test_listing_atoms_compare.py
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q -m slow tests/shelxl/test_listing_atoms_compare.py
```

## 10. spec の直しが要りそうな点

（この節は spec を触らず、文案だけ。2026-11-22 の直しで書き替えた。）

- §9.3 に 3 つの節を足す: (a) ATOM 表（タイトルの行、見出し、行と esd の行の書式、空行の置き方、L.S. 0 と CGLS で esd の行が無いこと、MORE 0 で書かないこと、riding の原子と剛体の群の H の行は座標の esd が無いこと、1 列目は takanawa の見積もりで警告で名指すこと、**esd は最後の構造の行列から作り、特異のときだけ最後のサイクルの行列（警告 1 回）。shelxl は最後のサイクルの行列で、収束していないサイクルでは 1% 未満の既知の差がある**（D-102 か §9.3 (a) に）、AFIX n = 1・2 の群と placed の原子は警告）。(b) `N value esd shift/esd parameter`: 番号と名前の規則（§2.1、§2.4）、出す行（MORE 3 以上は全部。それ以外は OSF・FVAR・BASF・EXTI・SWAT と、|shift/esd| が **3^(2−MORE) を超える行（最後のサイクルでは その 1/3）**: MORE 1 は 3 と 1、MORE 2 は 1 と 1/3、MORE 0 は表が最後のサイクルだけで 3。MORE が整数でないときは整数部分。MORE 0 と MORE 2 の幅は §6 のとおり）。(c) `Largest correlation matrix elements`: |r| > 0.5（MORE 1、最大 24）、> 0.25（MORE 2 と −2、最大 24）、≥ 0.1（MORE 3 以上、最大 `-c` − 2）、MORE 1 は最後のサイクルだけ、MORE 0 と CGLS は書かない。
- **剛体・回転の群のパラメータ**（§9.3 の (b) に）: `size`（AFIX n = 9）、`rotX`、`rotY`、`rotZ`（AFIX 6、9。rad、SHELXL の符号）、`tors`（AFIX 7、8 と riding の回転する群。最初の原子の弧の長さ Å）、`dist`（AFIX 8 の大きさと riding の群の距離。比）。群の最初の原子の名前で、その原子の行の前に並ぶ。
- §9.2 の 458 行と D-10（**持ち主の決定 4、2026-11-22**: OSF を `Mean shift/esd` と `Maximum` に入れる）: 「OSF の shift/su が無いので `Mean shift/esd` と `Maximum` に OSF を入れない」を、「**入れる**。mean は表の全行（OSF、全部の FVAR、使われない FVAR の 0、BASF、EXTI、SWAT、原子のパラメータ）の |shift/esd| の平均、maximum は OSF を含めた最大とその名前（`for  OSF`）。takanawa はスケールを分けて解く（D-10）が、パラメータの表の OSF の行の値・su・shift/su と OSF との相関は、全部の正規方程式の交差項から作る表示の値で、適用した shift ではない。精密化の shift・収束・su の尺度は変えない」に直す。D-10 の文案: 「精密化はスケールを分けて解く（変えない）。パラメータの表の OSF の値・su・shift/su と OSF との相関は、全部の正規方程式の交差項から作る。var(k) = s²/Σwyc² + aᵀCa/(Σwyc²)²、cov(k,p) = −Ca/Σwyc²（a = k·Σw yc ∂yc/∂p、C は解いた行列の逆で、Schur 補に δδᵀ/Σwyc² が足されたもの）。OSF = √(k − aᵀΔp/Σwyc²)、shift は前のサイクルの OSF との差。」。552 行の「パラメータの表の OSF の行はまだ無い」も直す。
- §5 の CGLS の行: shelxl の CGLS の .lst には `N value` の表も相関も ATOM 表の esd の行も無い（conjugate gradient の行が代わりに出る）。takanawa は全行列で解くので、これらを書かない。
- D-89 の「持たない値は 0」の一覧: `Maximum vector length`（`Least-squares cycle` と `Total number of l.s. parameters` の行）は 0 でなく `-c` から 1 を引いた値（既定 623）。**今回直した（持ち主の決定 3）。一覧から外す。**

## 11. レビューの後の直し（2026-11-22）

レビュー（Opus）の指摘と持ち主の決定 1〜4 に対する直し。製品のコード、試験、道具、この文書。

### 11.1 MORE 0〜2 の出す行の数え直し（レビュー 3-1・5-1）と、数える道具（3-2）

- 道具 `scripts/dev/probe_listing_atoms_rules.py`: 過去の shelxl の出力（`out/` の下の SHELXL 2025/1 の .lst の、内容が同じものを除いた 6572 本。MORE 3 の表 55750 本）を読み、(1) サイクルの位置（第 1・途中・最後・途中で止まった最後）ごとに、出た行の最小 |shift/esd|（T の上限）と、`Maximum = X for P` の P が表に無い表の |X|（T の下限）、(2) 相関の表の要素の数と最小 |r|（MORE と位置ごと）、(3) MORE 3 の表で Maximum と Mean が表の全行から決まること、を数える。`--pairs` は、同じ .ins（MORE と L.S. の行を除いて同じ）を MORE を替えて回した 2 本の出力を、MORE 3 の表の shift/esd と並べて T を数百分の 1 まで絞る。
- 結果は §2.1。要点: MORE 1 の T は最後以外で 3（2.984〜3.002）、最後で 1（0.958〜1.001）。前の版は最後のサイクルの行だけで数えていた。
- 単体の試験: 作った構造（restraint 枠の C6 の構造 L.S. 2 と、COD 1573263 の原子を動かした入力 L.S. 2）の shelxl の出力の一部（MORE 3 の |shift/esd| 0.25 以上の行と、MORE 2・−2・0 が書いた行の名前）を試験の中に文字列で置き、`shown_parameters` が同じ行を選ぶことを確かめる（`test_a_middle_cycle_of_more_2_…`、`test_more_1_and_0_…`）。CCDC の値は置かない。

### 11.2 OSF を `Mean shift/esd` と `Maximum` に入れる（持ち主の決定 4）

§2.1。`Refinement._make_cycle_tables` が、表の OSF の行の shift/esd を mean（分母に 1 つ）と maximum に入れる（`.lst` と標準出力）。精密化の shift・limse・振動の抑え・収束は変えていない。MORE 3 の表では mean と maximum が表から決まる（単体の試験 `_check_the_shift_lines_against_the_tables`）。

### 11.3 剛体・回転の群のパラメータ（持ち主の決定 2）

§2.4。名前・並び・符号・単位を SHELXL に合わせて書く。確かめ: (1) 過去の shelxl の出力で剛体・回転の群のパラメータが表か相関に出る 680 入力のうち 227 入力に takanawa を当て、209 入力が最後まで走った（`probe_listing_rigid.py`、MORE 1 と 3 の表）: 表の同じ名前の行の番号が全部同じ（rotX 195/195、rotY 113/113、rotZ 108/108、tors 2671/2671、そのほかの行 278512/278512）。相関の表で、SHELXL の組が takanawa にもあるものの符号と値が（0.02 以内で）全部合う（rotX 6/6、rotY 66/66、rotZ 66/66、size 38/38、tors 70/70。前は rot の 138 組が全部逆符号、tors の esd は 2671 行のうち 8 行だけが 5% 以内で、残りは 10% 違った）。esd は tors が 2671 行のうち 2648 行で 5% 以内（残りは takanawa と shelxl で値の違う収束していないサイクル）、rot は収束したサイクルで 1.0 倍（収束していないサイクルは 0.9〜0.95 倍。表のほかの行も同じ）。(2) 足した shelxl の出力 2 本（試験の外 2 回。§8）: `groups/` の 63 行 × 3 サイクルが名前も番号も全部同じ（rotX/Y/Z C1、size C11、`tors H1` と `tors H2` が U11 の行の前、`dist H2`）、第 1 サイクルの esd は全部 1% 以内（tors H1 は 0.05692 に対し 0.05695 など）、相関 114 組 × 3 サイクルの符号が同じ（最大の差 0.02）。`riding/` の `tors H3A`、`dist H3A` の名前・並び・esd。(3) 過去の CCDC 2506278（MORE 3、2442 行）の AFIX 6 と AFIX 7 の群（`tors H1LA`、`rotX/Y/Z O2L`）の名前と番号が全部同じ、tors の esd が 1.5% 以内、相関の 605 組が符号も同じ（値は写さない）。

**単体の試験**: 剛体・回転の群のある made-up の構造（`test_the_parameters_of_rigid_and_rotating_groups_have_shelxls_names_and_places` ほか 3 件）: 名前・番号・並び、第 1 サイクルの esd、相関の符号、`Maximum` の行、AFIX 138 の `tors` と `dist`。

**実装**: smtbx の独立パラメータに名前を付ける（`shelx/constraints.py` の `rigid_rotatable_expandable_group_listed` と `rigid_pivoted_rotatable_group_with_symmetry` が作った独立パラメータを `listed_parameters` で取り出す）。`refine._parameter_names` が `group_parameters`（剛体と回転する群）と `distance_parameters`（riding の群の距離）と `_lever_arm` を決め、符号と単位は `cycle_tables.display_scale`（rot は −1、tors は最初の原子の弧の長さ、riding の dist は 1/d）。名指しの警告は外した。

### 11.4 `Maximum vector length`（持ち主の決定 3）

`Least-squares cycle` と `Total number of l.s. parameters` の行は `-c` − 1（既定 623、`-c1000` で 999）。標準出力に同じ行は無い。保存した shelxl の出力（`-c624` の 16320 本、`-c1000` の 1 本）の値と合う。単体の試験 3 件（既定、`-c624`、`-c1000`）。

### 11.5 縮約したパラメータの経路の step（レビュー 3-3）

`Refinement._linear_step` は、表に残す step を、limse と振動の抑えを掛けた後の、適用した step（同じサイクルの summary と同じ step）にした。表の shift/esd、`Maximum`、OSF の値と shift が summary と揃う。部分的に固定した U と DAMP の limse 1.5 の入力の単体の試験（以前の順序に戻すと落ちることを確かめた）。精密化の数値は変えていない。

### 11.6 最後の構造の行列が特異のとき（レビュー 1-1・1-2）、表を `_limit_adps` の後に（3-6）

§3。警告 1 回、Cholesky の失敗だけを捕まえる、BOND の表と `free_variable_su` も同じに切り替わる。単体の試験: 実際に落ちる `covariance_matrix` の側を差し替える 3 件（ATOM 表と BOND の表と FVAR の su と警告 1 回、BOND の表、別の失敗は隠さない）。表は `_limit_adps` の後に作るようにした（`Refinement.cycle`）ので、表の U が .res と同じ（範囲に当たったサイクルでも）。

### 11.7 小さい直し

- 1-2: `atom_listing.py` の docstring と §3。2-1: §4。
- 3-4: §2.3（警告 1 回）。
- 3-5: MORE の整数部分（§2.1）。shelxl で MORE 2.5 が MORE 2 と同じになることを確かめた。行・相関・表を書くサイクルは `cycle_tables.table_level` の 1 つの水準。
- 4-1: 相関の表の最後の行のすぐ下に付いていた警告の前に空行を 1 つ入れる（`Listing.apart_from_lines_above`）。
- 6-1: §5.4。
- 7-1: `listing-sections-2.md` §2.3 の 21・23 の行を `→ listing-atoms.md` に差し替えた。

### 11.8 確かめ（保存した 40 入力。前 `out/l6c/final`、後 `out/l6c/fix`）

| | shelxl | takanawa の前 → 後 |
|---|---|---|
| 21 N value、22a Mean、22b Max. shift、23 correlation、24 ATOM 表の入力数 | 23、23、23、22、32 | 同じ（23、23、23、22、32） |
| `blanks` 21 (2,1)、24 (1,1)、23 (2,1) | 47、32、11 | 47/47、32/32、11/11（前と同じ） |
| `gaps`（.lst） | | 8815 組のうち違い 0 → 8819 組のうち 0 |
| `gaps`（標準出力） | | 464 組のうち 0 → 459 組のうち 0 |
| `trail`（形が同じ行の長さ。.lst） | | 9745 行のうち 0 → 9742 行のうち 0 |
| `trail`（標準出力） | | 712 行のうち 0 → 698 行のうち 0 |
| `corr` | | `more2` 21/21（最大の差 0.001）、`more3` 112/112、`disorder_more3` 143/145、`nowght` 12/12、`twin2` 3/3（前と同じ） |
| 値（ATOM 表の x y z sof U、esd） | | 4184/4503、esd 2799/2958（前と同じ） |

- **パラメータの表の行の名前（保存した 40 入力のうち両方が走る 33 入力の表）: 47 表のうち同じ行になった表が 39 → 46、最後のサイクル以外の表 24 のうち 17 → 24。** 前に違った 8 表は、第 1 サイクルの `more2`（shelxl 1 行 対 takanawa 12 行）、`nowght`（1 対 34）、`disorder_eadp`（2 対 22）、`exyz_site`（2 対 29）、`twin2`（2 対 6）、`exti`（2 対 11）、`npd` の第 1 サイクル（5 対 12）と第 2 サイクル。残る 1 表は `npd` の第 2 サイクル（U の床に当たる入力。表の行は 9 対 8）。
- 過去の shelxl の入力 298 入力（`probe_listing_atoms_past.py`。最後の表と相関）: 形が同じ 258、違う 16、takanawa が最後まで走らない 24（前と同じ。違う 12 は収束していない入力の MORE 0〜2 の最後の表の行）。相関の組が 0.01 以内で合う数は 8532 → 8547（8726 のうち）、組の集まりが完全に同じ表は 82 → 87。
- `Maximum` に OSF を入れたため、標準出力の `Mean shift/esd` の行は takanawa が OSF を最大とする入力が増える（`more1`、`more3`、`bond` など: OSF の値が takanawa の DISP の違いで 1.3 esd 違う（spec §2）ので、shelxl が `for   y  C1` の第 1 サイクルを takanawa は `for  OSF` と書く）。形（欄の幅と行末）は shelxl と同じ。
- 実行時間と記憶は §5.4。

## 12. 見直しの後の直し（指摘 A〜E、2026-11-22）

2 回目の見直し（Opus、`harness/handoff/2026-11-15/reviewL6c2.out`）の指摘 A〜E への直し。指摘 B は直さず記録した（§12.3）。コミットは `e6c194e9`（A）、`bc23466b`（C・D・E と MORE −3 の直し）、`0d27f779`（C の AFIX n の引き方の直し。製品のコードの最後のコミット）。

### 12.1 指摘 A（ATOM 表のタイトルの前の空行が 4 つ）

- 原因: `_print_atoms` が、後ろに警告が続かなくても `apart_from_lines_above()` を呼んでいた。L.S. 0 と CGLS（esd の行が無い）でだけ、タイトルの前が 4 つになった（shelxl は 3）。
- 直し: 警告が続くとき（`with_su`、または最後のサイクルの行列の警告がまだ出ていないとき。`_last_cycle_covariance_due`）だけ呼ぶ。警告があるときの空行（4-1 の直し）は変えていない。
- 確かめ: 保存した入力 `out/l6c/fix/ls0_more3`、`out/l6c/fix/bond_ls0` を回し直し、タイトルの前の空行を数えた。直す前は 4、直したあとは 3（shelxl の `out/listing-survey/ls0_more3/shelxl/t.lst`、`bond_ls0/shelxl/t.lst` と同じ）。
- 単体の試験: `test_without_esds_the_title_of_the_atoms_has_three_blank_lines_before_it`（L.S. 0 と CGLS 0。直す前の実装では 2 本とも落ちる）。

### 12.2 指摘 C（決まらない形を `**` で名指す、D-116 の 4）

名指す形（.lst と標準出力に 1 回。文言は既存の警告に合わせた）:

- **AFIX n = 4 の riding 群の `dist` の行**（X–H の距離を精密化する群のうち n = 4 のもの。確かめたのは AFIX 138（n = 8）だけ）: `Warning: the dist rows of the riding groups with AFIX n = 4 (the X-H distance refined) are not verified against SHELXL`。その群の `dist` の行が表に書かれたときに出る。群の最初の H を `Refinement.unverified_dist_atoms` に覚え、`Cycle` で表の行と照らす。
- **整数でない MORE**（2.5 を除く。2.5 は shelxl が 2 として読むのを確かめた）と **整数の MORE −3 以下・4 以上**（4 以上は §12.7 の 1）: `Warning: the parameter table and the correlation matrix for MORE <値> are not verified against SHELXL`。表が書かれたときに出る。判定は `cycle_tables.more_verified`。
- 名指さないもの（指示どおり）: MORE 0・1・2・−1・−2 のしきい値 T = 3^(2−|MORE|)、最後のサイクルは 1/3（§2.1、§6）。整数の MORE −2 以上（指示の「整数の MORE −2〜3 以上で警告が出ないこと」を、−2 から 3 までと、その上の整数は名指さない、と読んだ。4 と 5 の扱いは §12.7 の 1）。

試験: `test_a_more_that_is_not_checked_against_shelxl_is_named_once`（1.5 と −3 は名指す。2.5、−2、2、4 は名指さない）、`test_the_dist_row_of_an_afix_n_4_group_is_named_once`（AFIX 134 は名指し、AFIX 138 は名指さない。AFIX 134 は n = 4 の riding 群の形を作るための入力で、確かめた形ではない）。`tests/shelxl/test_stop_read.py::run_both` の除外に、この 2 つの文言を足した（takanawa だけの警告）。

### 12.3 指摘 B（tors と dist の腕の長さ）— 直さず記録

- 腕の長さ（`_lever_arm`）は最初のサイクルの始めの構造で 1 回だけ計算する（`_parameter_names`）。
- 試した: dist の腕（1/結合長）を各サイクルの構造で計算し直す。試験の AFIX 138 の入力で、最初のサイクルの dist の esd は 0.01747（直す前。shelxl の 0.01748 と 0.1% で合う）から 0.01766 に、最後のサイクルは 0.01710 から 0.01728 に変わった（約 1%）。どちらの構造の値が shelxl と合うかは 1 つの入力では決められず、直しは戻した（指示の「大きくなるなら直さず書く」）。
- 記録: dist の値と esd は、結合長が精密化で動くと約 1% ずれる（この入力では 0.9〜1.1%）。shift/esd は変わらない。tors は剛体の回転で、この入力では変わらない（AFIX 7、8 の tors で最初の原子が結合長の精密化で動く影響は未確認）。

### 12.4 指摘 D（`_LISTED` の保持）

- 直し: `constraints._LISTED` を `weakref.WeakKeyDictionary`（キーは制約）にした。制約の参照が無くなると項目も消える。単体の試験 `test_the_listed_parameters_of_a_constraint_are_dropped_with_it`（制約の代わりに普通の物体を使う）。
- 残ったこと: 精密化を終えたあとも項目は消えない。試験の `_rigid_run` のあとでも、制約は生きた `Refinement` から参照されたまま（`gc.get_referrers` で確かめた。`Refinement` の `__dict__` の `model` を経由する）。`Refinement` を生かしている側は未特定（boost の内部参照かどうかも確かめていない）。レジストリはもう保持の原因ではないが、精密化の 1 回ぶんの解放は、この直しでは起きない。

### 12.5 指摘 E（特異のときの free variable su の尺度）

- 直し: 特異のとき `free_variable_su` は最後のサイクルの行列に今の `su_scale()` をかけていた。`full_covariance` と同じく最後のサイクルの尺度（`_last_cycle[2]`）にした。特異でないときは今の尺度のまま。docstring に書いた。
- 単体の試験 `test_the_free_variable_su_of_a_singular_run_takes_the_scale_of_the_last_cycle_as_the_esds_do`（`su_scale` を `free_variable_su` の中の直接の呼び出しだけ 3 倍にすると、直す前の実装は FVAR su が 3 倍になって落ち、直したあとは変わらない）。

### 12.6 MORE −3 以下の直し（見直しの途中で見つけた）

- 不具合: `shown_parameters` と `correlation_rule` が MORE の符号つき値で「3 以上」を見ていた。−3 以下では `row_threshold`（|MORE| を読む）が None を返し、行の比較で `TypeError: '>' not supported between instances of 'float' and 'NoneType'` になり、表が書けなかった（.lst に `** TypeError` の行）。
- 直し: |MORE| ≥ 3 で全部の行（`row_threshold` と同じ読み方）、相関は |r| 0.1 以上で上限なし（MORE 3 と同じ）。shelxl の MORE −3 の出力は無いので、行の選び方は確かめていない（§6 の名指しの警告で名指す）。
- 試験: 上の `test_a_more_that_is_not_checked_against_shelxl_is_named_once`（−3 で表が書け、TypeError が無いこと）。

### 12.7 持ち主に聞くこと（マージの前）

（オーケストレーターの答え、2026-11-22: 1 は (b)。D-116 の 4 のとおり、確かめていない MORE 4 以上の整数も名指す。指示の「整数の MORE −2〜3 以上」は「−2 から 3 までの整数」の意味だった。`more_verified` を −2 ≤ MORE ≤ 3 の整数と 2.5 に直し、単体の試験に MORE 4（名指す）と 3（名指さない）を足した。2 は、おすすめのとおり今のまま記録する。）

1. **MORE 4 と 5（整数）を名指すか。** 今は名指さない（指示の「整数の MORE −2〜3 以上で警告が出ないこと」を、−2 から上の整数は名指さないと読んだ）。D-116 の 4 の列挙（「MORE 5 以上」）は名指すと書いてある。MORE 4 と 5 は過去の出力に無く確かめていない。選択肢: (a) 今のまま（整数の MORE −2 以上は名指さない）、(b) 4 以上の整数も名指す（`more_verified` の 1 行）。おすすめは (b)。確かめていない値を黙って通すのは D-116 の 4 と合わない。
2. **指摘 B（dist の腕を今の構造で計算し直すか）。** 約 1% の違いで、どちらの構造が shelxl と合うかは 1 入力では決まらない。shelxl の 2 サイクル目以降の esd の出力で決めたい。おすすめは、今のまま（最初の構造）と記録しておき、次の shelxl の出力で確かめる。

### 12.8 spec の直しが要りそうな点（文案。spec は触っていない）

- §13.1 の D-116 の 4 の「名指す形」の列挙（`MORE 5 以上・−2・整数でない・読めない MORE の一覧の書き方`）を、確かめた形に合わせる: MORE −2 は確かめた（過去の 4 本と足した 1 本）ので名指さない。名指すのは、AFIX n = 4 の riding 群の `dist`、整数でない MORE（2.5 を除く）、整数の MORE −3 以下と 4 以上。

### 12.9 試験の結果（製品のコードの最後のコミット `0d27f779`）

- 単体（`tests/unit`）: 3094 passed、failed 0。
- 全体（`PYTHONPATH=src SHELXL_MEM=2g pytest -q`、約 1 時間 9 分）: 4956 passed、18 skipped、2 xfailed、605 deselected（slow の除外）、failed 0。
- slow（`-m slow`、約 26 分）: 589 passed、16 xfailed、failed 0。
- 途中の 1 回: `bc23466b` の全体と slow で、`tests/regression` の builder parity 2 本（`test_same_model_as_iotbx_path`）が落ちた。制約に付けた属性 `afix_n` が `describe_constraints` に出たため。`0d27f779` で、制約の属性をやめて、AFIX 群の原子の集合から n を引くようにした。この 2 回の全体と slow は途中で止めて、`0d27f779` で回し直した。
