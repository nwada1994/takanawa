# 標準出力と .lst の基本の行（L-2、2026-11-07）

shelxl 2025/1 の .lst と標準出力に書く次の行を、shelxl と同じ文言・欄の幅・桁で書いた。実装は `src/takanawa/listing.py`（書式）、`cellsummary.py`（V の行の値と原子量）、`rms.py`（DFIX・DANG の rms）、`job.py`（順番と送り先、測れるメモリ）、`reflections.py`（systematic absence の数）、`fourier.py` と `grids.py`（FMAP・GRID の行）、`shelx/insfile.py`（DISP の μ）。比べ合わせは `takanawa.dev.listing_basics_check`（`tests/shelxl/test_listing_basics_compare.py` と `scripts/dev/probe_listing_basics.py`）。

2026-11-07 のレビューの直し（必須 6 件、おすすめ 3 件、持ち主の決定、意見）の対応は §10。見直しのレビューの直し（必須 3 件、おすすめ 5 件、持ち主の決定、意見）の対応は §10.2。2 回目の見直しのレビューの直し（必須 1 件、おすすめ 6 件、意見）の対応は §10.3。

## 結論と限界

- 書く行: 入力の写し（エコー）、V の行（F(000)・Mu・Cell Wt・Rho。SFAC に D・T があっても書く）、`Least-squares cycle`・`Total number of l.s. parameters` の行、`Maximum memory for data reduction` の行、DFIX・DANG の rms（理由ごとの名指しの警告を付けることがある）、FMAP・GRID（格子を shelxl が決めたときだけ）、`Electron density` の行、標準出力の `Read instructions and data`、`Data:`、`Systematic absence violations` の行。
- 比べ合わせ: 25 入力（調整用 21、調整外 4、§7）。調整用の 21 のうち 19 は、比べた行がすべて shelxl と一致した。残り 2 は既知の差: CCDC 2333601 の rms（PART の原子を含む行の値。§3.3）と、CCDC 2506278 の FMAP 2 の GRID の層の始点（表示の 1 桁の差。§5）。調整外の 4 は全部一致（うち 2 つは §3.2 の shelxl の確かめ）。入力の写し（エコー）は、MORE −1・−2 を含めて全入力で一致。
- 「すべて一致」と言えるのは、比べた行だけ。比べていない値は次のとおり: Cell Wt と Rho（値は記録のみ。§1.3）、`Maximum vector length` と `Bad equivalents`（0。§4）、サイクルの数値（wR2・GooF・shift。L-6。§6）。
- 測れる値: メモリは takanawa の最大常駐メモリ（kB、§4）。
- .res と .fcf は main（4b8ebd7）と 44 入力でバイト一致（時刻の行 `created by takanawa … at HH:MM:SS` を除く。2026-11-07、この直しの後に比べ直した）。
- 残すもの（L-6）: Q ピークの表（`Fourier peaks appended`）、`Shortest distances`、`Molecule` の図、`Time profile`、起動の枠、反射の統計（`Reflections read`、`Systematic absence violations (I>3sig(I)) before merging` の .lst の行）、`Friedel opposites merged` の行（L-5 と一緒に）、`Occupancy sum`、残りの表、FMAP 3・4・5 の格子の塊と `Electron density` の行（今は警告だけで書かない）、サイクルの数値。

## 1. 入力の写しと V の行（要件 1）

### 1.1 入力の写し

- shelxl は .lst の最初に、.ins の最初の行から HKLF の行までを写す。`MORE 0` の行で写しを止める（その行は写す。その後の行は写さない）。`MORE −1`、`MORE −2` では止まらず、HKLF まで写す（§2）。HKLF の後の行は写さない。
- 写す形は、各行の先頭に 1 つ空白を付け、末尾の空白を落とす（`WGHT 0.03 0.5   ` は ` WGHT 0.03 0.5`）。空行（空白だけの行を含む）は 2 つの空白になる（確かめた: 空行、空白 1 つの行の両方が `  `）。`REM`、字下げの行、`!` の行はそのまま写す（` REM a comment`、`   indented comment`、` ! bang comment`）。
- 最初の行が TITL でなくても、先頭から写す（REM を TITL の前に置いた入力で確かめた）。
- `UNIT` の行の後に、空行、V の行、空行を入れる。`UNIT` の後の行（L.S. など）はその後に続く。
- 入力の写しは .ins の文字だけで作る（job の外のファイルは混ぜない）。文字コードは latin-1 で読んで latin-1 で書く。
- 読み込みで止まる入力（EQIV の重複など）は、shelxl が止まった行までしか写さないが、takanawa は HKLF まで写す（既知の差、エラーの経路。§6）。
- 観察（shelxl、確かめた）: `DISP` は `UNIT` より前に置く（後ろに置くと ` ** DISP MUST COME BETWEEN SFAC AND UNIT **`）。`DISP` は f'、f''、μ の 3 つの数（2 つは ` ** WRONG NUMBER OF NUMERICAL PARAMETERS **`）。`MORE` を `SFAC` と `DISP` の間に置くと shelxl は `UNIT MISSING` で止まった（L-2 の範囲外。takanawa の読み込みの順は変えない）。
- 確かめていない形（未確認。写しが shelxl と違うかもしれない）: タブを含む行、80 字を超える行、非 ASCII の文字、`UNIT` より前の `MORE 0`、字句のエラーで止まる入力（EQIV の重複を除く）。時間の都合で shelxl では回していない。

### 1.2 V の行

書式: ` V = %11.2f     F(000) = %9.1f     Mu = %6.2f mm-1      Cell Wt = %11.2f    Rho = %6.3f`（欄の幅は、survey と exp の入力の shelxl の行と一致を確かめた）。

- V: セルの体積（cctbx の `unit_cell.volume()`）。
- F(000): UNIT の内容の電子の数（異常分散の f' を含まない。`fcf.f000_from_unit`）。D と T は H と同じ 1 電子。確かめた: 1 つの SFAC に DISP の f' が 0.35 あっても F(000) は変わらない（probe の 284.0）。D 10000 個の入力で 10272.0（shelxl と一致、`probe_dtest_mu`）。
- Mu（mm-1）: 各 SFAC の内容について、DISP の μ（3 つ目の数）があれば `n × μ`、なければ NIST の質量吸収係数（cctbx の `attenuation_coefficient`、CELL の波長）から `n × (μ/ρ) × M / N_A × 10^24`（M は元素の原子量）。合計を `10 V` で割る。
  - DISP の μ は 1 原子あたりの吸収断面積（barn）。Mu(mm-1) = Σ n μ / (10 V)（V は Å³）。確かめた: C 10000、H 1000、N 100000、O 10 で 40.93（Σ = 532080、V = 1299.95）。C だけ 10000 の入力（ほかは表）で 10.49（表の部分と足し算になる）。μ = 0 は 0 の寄与（0.00）。DISP の μ は `insfile` が読む（HKLF より前の DISP だけ。`ins.disp_mu`）。
  - D には DISP が無くてもよく、そのとき shelxl は H の値（H の μ/ρ と H の原子量）を 1 原子あたりに使う（確かめたのは D だけ。T は確かめていない）。確かめた: D 10000 個（DISP なし）で shelxl の Mu は 0.48。D の質量で数えると 0.96 になり合わない。takanawa は同じ（`probe_dtest_mu`）。
  - 表の部分の確かめ: Uppu42（Ag Kα、0.56086 Å）0.64、probe（Mo）1.27、2244034（Cu、P1）2（shelxl の値と一致）、2244206（Mo）0.24、2022811（Mo）2.53、1573263 は 0.64。
- Cell Wt: UNIT の内容 × 原子量（§1.3）。D と T は、その同位体の質量。
- Rho: Cell Wt × 1.66054 / V（g/cm3）。

### 1.3 原子量

- 持ち主の決定（2026-11-07）: cctbx の現在の値（`tiny_pse`）を、元素ごとに shelxl に合わせて選ばず、1 つの表としてそのまま使う（2 桁への丸めはしない）。H 1.008、C 12.011、N 14.007、O 15.999、Co 58.933、Cl 35.452、S 32.066、Zn 65.392、Cu 63.546、Ag 107.868、Mo 95.941、I 126.904。
- D と T: cctbx の表に D は 2.0 の仮の値（`tiny_pse.table('D')`）しかなく、T は無い。このため `cellsummary.ISOTOPES` に別に与える。出どころは CODATA 2018 の値をそのまま使う（持ち主の決定、2026-11-07。shelxl の Cell Wt に合わせて選んだ値は使わない）:
  - D 2.01410177812（CODATA 2018）。D 10000 個の probe の Cell Wt は、shelxl の 20704.88 に対して takanawa 20704.90（差 +0.02）。D 12 個の probe（588.05）は、どちらも 588.05（差 0.00）。差は記録のみ（比べ合わせでは値を比べない）。
  - T 3.01604928（CODATA 2018）。shelxl では確かめていない（T の入力は回していない）。
- Cell Wt の差（shelxl 対 takanawa、記録。比べ合わせでは値を比べず、差を記録する。持ち主の決定）:

| 入力 | shelxl | takanawa | 差 |
|---|---|---|---|
| 1573263（調整用） | 793.70 | 793.73 | +0.03 |
| 2244206（調整用） | 1461.44 | 1461.45 | +0.01 |
| 2244034（調整外） | 539.93 | 539.94 | +0.01 |
| 2022811（調整外） | 746.10 | 746.12 | +0.02 |
| 2333601、2506278（調整用。CCDC の構造。値は公開のため除いた） | — | — | 小数 1 桁目の差（2333601 が大きい） |
| probe（C H N O Co） | 575.98 | 575.98 | 0.00 |
| probe、12 D | 588.05 | 588.05 | 0.00 |
| probe、10000 D | 20704.88 | 20704.90 | +0.02 |

- 旧の表（2 桁に丸めた値、H だけ 1.00794）は、shelxl の 4 件の Cell Wt と一致していた（Uppu42 793.70、合成 575.98、2244206 1461.44、2333601）。cctbx の値に変えると、2333601 で小数 1 桁目がずれる（上の表）。持ち主の決定に従い、差を記録して、表は cctbx のままにした（§8 の 2）。

### 1.4 表示の桁だけの差（記録）

- Mu: 2333601（Cu）で最後の桁が 1 違う。合成の Cu（μ/ρ は NIST）で 9.99 対 9.98（旧の記録）。Mo と Ag の例、2244034（Cu）の 2 は一致する。差は吸収の表の違いと見られる（cctbx の値と shelxl の値が μ/ρ の 0.1% 程度違う）。未解決（§8）。
- V: 大きな格子（2506278）で最後の桁が 1 違う（値は公開のため除いた）。shelxl の計算の順番の違いと見られる。
- V の許容: 相対 1e-6 は、この 2506278 の差を見てから広げた。だから V について 2506278 は調整外ではない（調整用に入れた。§7）。

## 2. パラメータの数と、サイクルの行（要件 3、#15、#25）

- `Total number of l.s. parameters = N  Maximum vector length = …  Memory required = a /b /c` は、最終の構造因子の計算の前に 1 回書く（空行で前後を区切る）。N は takanawa の独立なパラメータの数（比べ合わせの全入力で一致）。
- `Least-squares cycle N   Maximum vector length = …   Memory required = …` は、各サイクルの `wR2 … before cycle` の前に書く（空行を挟んで wR2 の行）。標準出力には書かない。
- MORE 0 では、写しを MORE 0 の行で止め、サイクルの行を書かない（shelxl の観察）。`wR2 … before cycle` は書く。
- MORE −1 と MORE −2 は、写しを HKLF まで書き、サイクルの行を書く（MORE 1〜3 と同じ）。確かめた: L.S. 3 の probe（`probe_more_minus1`、`probe_more_minus2`）で、shelxl の写しは HKLF まで、サイクルは 3 行。takanawa も一致（§7）。制限表のしきい値は、MORE −1 と −2 では既定（MORE 1）と同じ扱い（§6）。
- 観察: 最終の Total の行は、サイクル数に関係なく 1 回。L.S. 0 ではサイクルの行がない。

## 3. rms の行（要件 3、#28、持ち主の決定）

shelxl は最終の統計の後（.lst では `R1 = … for all data` の後）に、標準出力と .lst に書く。持ち主の決定（2026-11-07）: 行を省かない。shelxl が書く形の行は、takanawa の値を必ず書く。shelxl と違いうる行は、理由ごとの `**` の警告で名指す（標準出力と .lst に、2 つの rms の行の後にまとめる。理由ごとに 1 行、先頭 3 件と残りの数）。2026-11-08 の決め（オーケストレーター。持ち主の決定「shelxl が書かないと観察した形は shelxl に合わせて書かない」による）: 水素を端に持つ DFIX は値から外し、水素の行だけの形は行を書かない（shelxl が書かない形なので、省くのは shelxl に合わせること。§3.1、§8 の 8）。

### 3.1 DFIX: `R.m.s. bond length deviation (from DFIX values)  %7.4f (A)`

- 式: 適用された DFIX の行の（値 − 目標）の二乗平均平方根。
- shelxl で確かめた: 1 行 0.3936（dfix_only、L.S. 0）、2 行 0.2789（DFIX 1.4 C2 C3 を足した入力で `sqrt((0.3936² + 0.0243²)/2)` と一致）、1 命令で 2 組 0.4092（`DFIX 1.8 0.02 C1 C2 C2 C3`）、精密化あり 0.3924、0.3923（DFIX と DANG のある入力、L.S. 2〜3）、2.1589（2244034）、0.0045（2022811）、対称のある DFIX（symbond、2.9624）。
- shelxl で確かめた（PART）: PART 1 だけの DFIX（O2A と、同じ PART 1 に置いた C9 の間、1.45 Å を目標 1.40）は、shelxl が rms を書く（0.0500 A）。takanawa も 0.0500 A（一致）。PART -1 だけの DFIX も同じ（0.0500 A、一致）。
- shelxl で確かめた（2 つのパートをまたぐ DFIX）: PART 1 と PART 2（O2A と O2B、0.7 Å）、PART -1 と PART 2 のいずれも、shelxl は restraint を適用せず（`for 0 restraints`）、rms の行を書かない。takanawa も 0 restraints で、行を書かない（一致）。
- shelxl で確かめた（水素を端に持つ DFIX、2 回目の見直し、L.S. 0、10 Å の立方格子、LATT 1）: (1) 水の DFIX 2 行だけ（`O1W 3 0.6 0.6 0.6`、`H1W 4 0.696 0.6 0.6`、`H2W 4 0.57596 0.69294 0.6`、`DFIX 0.84 O1W H1W O1W H2W`、値 0.96。UNIT は 0 0 1 2）: shelxl の Summary は DFIX 2 行、rms deviation 0.1200 と書くが、R.m.s. の行は標準出力にも .lst にも書かない。2026-11-08 の直しの後の takanawa も、行を書かない（一致。直す前は 0.1200 A の行を書いて名指していた）。(2) (1) に重原子の DFIX（C1–C2、目標 1.40、値 1.50）を足す: shelxl の行は 0.1000 A で、重原子の 1 行の値と一致する（水素の行は値に入らない）。2026-11-08 の直しの後の takanawa も 0.1000 A（重原子の行だけ。水素の行は名指す。直す前は 3 行の rms 0.1137 A）。水素の行を値から外す規則は、この 1 つの形で確かめた（§8 の 8）。
- SADI だけの入力（R1_sadi_only）には行を書かない（shelxl も書かない）。
- 負の目標の DFIX（BUMP）は shelxl では rms に入る（R4: `DFIX -1.8` で 3.2064 = 1.4064 − (−1.8)）。takanawa は BUMP を受け付けない（D71）ので書く場面がない。
- 名指し（警告）: PART の原子を含む DFIX の行は、すべて名指す。理由は §3.3（CCDC 2333601 の PART -1 の原子を含む DFIX の rms は shelxl と違う）。PART 1 だけの DFIX と PART -1 だけの DFIX の一致（上）は probe の 1 組の幾何だけで確かめたので、警告から外さない。水素を端に持つ DFIX の行も、すべて名指す（理由 `a hydrogen end: left out of the value`。値からは外す）。名指しは 1 つの幾何だけで確かめたので外さない（PART の DFIX と同じ書き方）。PART の原子と水素の両方を持つ行は、水素の理由だけで名指す（値に入らないので、PART の理由「値を取る」は当たらない）。水素の行だけの DFIX（上の (1)）は、行も警告も書かない（行の無い rms には警告を付けない）。

### 3.2 DANG: `R.m.s. bond angle deviation (estimated from DANG)  %5.2f (deg.)`

- 式: DANG の 1,3 の距離 d13 について、中心の原子 k（両端と結合している 1 つの原子。その位置は、結合のグラフの辺に付いた対称操作を含む像で、対称操作を持つことがある）から、d(k,a)、d(k,b) と d13 で角度 θ を作る。偏差は θ(d13 の値) − θ(d13 の目標)（度）。行の値は偏差の二乗平均平方根。
- shelxl で観察した（入力の幾何、L.S. 0）: 1 行 8.40（dang_only）、2 行 7.09（C1–C3 2.5 と C2–C4 2.45）、1 命令に 2 組 9.28（`DANG 2.5 0.04 C1 C3 C2 C4`）。精密化あり（DFIX と DANG の入力、L.S. 3）で 8.33。
- shelxl で観察した（1,3 でない行が混ざる）: 1573263 の DANG 2.5 C1 C3（1,3）と DANG 1.4 C1 C2（1,2）では、shelxl の値は 8.40。1,2 の行は値に入らない（1,3 の行だけの値と同じ）。takanawa も 8.40（一致）。
- shelxl で観察した（1,3 の関係のない DANG だけ）: 行を書かない（probe の C1 C3、DANG のみ）。takanawa も、1,3 の行が 1 つも無いとき、行を書かない。
- 中心の探し方（2026-11-07、`rms.py`）: 両端の両方に結合する原子を、結合のグラフ（辺に対称操作を持つ）から探す。結合のグラフは H と D を含まない（shelxl の結合の表も含まない。水だけの入力の shelxl の表は `O1W - no bonds found`）。両端は、最初の端の位置を基準にした座標系（最初の端はその席のまま）で比べる。中心は位置で決まる: a の隣の像と b の隣の像が同じ点なら、同じ中心とみなす（docstring の「両端の隣」より広い。同じ席の別の原子は `central atoms at one site` で名指す）。1,3 でない行は値に入れない（上の観察と同じ）。結合の判定の半径は cctbx の Cordero（2008）の値で、shelxl の .lst の表の値とは違う（記録のみ: Zn–N 2.45 Å は shelxl では結合、takanawa では結合しない。DANG の中心の探しに効きうる）。名指す理由と、その扱い:
  - 中心の候補が 2 つ以上（別の席）: ファイルの順で最初の中心を使い、名指す（`more than one central atom`）。shelxl はファイルの順で最初の中心を取らなかった（下の 2 つの観察。値は shelxl と違い、名指す）。
  - 同じ原子の 2 つの像（N1 と、その x+1 の像）: 恒等の像を先に取る（キーは `(index, operation != 恒等, operation)`。2 回目の見直しで直した。`connectivity._node` と同じ順）。2 つの席なので `more than one central atom` も名指す。対称操作の理由は付かない（単体の試験）。
  - 同じ席の候補（EXYZ）: 1 つとみなし、名指す（`central atoms at one site`）。
  - 端か中心が対称操作を持つ: 対称操作を付けて距離と角度を計算して値に入れ、名指す（`a symmetry operation`）。shelxl で確かめたのは、端が対称の像（EQIV。端に反転、中心は恒等）の形だけ（下）。中心が対称の像の形は確かめていない（下の観察で、shelxl は中心に恒等の C2 を取り、対称の像の O1W は取らなかった）。
  - 中心が PART の原子（2 回目の見直しで直した）: 端が PART 0 でも、中心が PART n なら行を `a PART atom` で名指す（単体の試験。shelxl では確かめていない）。
  - 互いに結合している 2 原子（3 員環、η2）: 値は今のまま（共通の隣が作る角）、名指す（`bonded to each other`）。
  - cos が [-1, 1] の外（目標が 2 本の結合の和より長い形など）: 丸めて値に入れ、名指す（`cosine out of`）。
  - 両端が 1 点、または中心が端と同じ点（EXYZ）: 値に入れず名指す（`not evaluated`）。値に入る行が 1 つも無いときは、行を値 0 で書く（D-89）。
  - 水素を端に持つ行（上の 2 回目の見直しの観察）: 値に入れず名指す（`a hydrogen end`）。その行だけでは DANG の行を書かない（shelxl も書かない）。
- 警告の行（2 回目の見直しで直した。restraint の表の警告と同じ形）: 原子名に残基・PART・対称番号、value・target・sigma（`%.8g`）、同じ表示になる別の行には `[row n]`。DANG の理由には中心を添える（`centre C2`。中心が対称の像のときは `centre O1W (op -x+1,-y+1,-z+1)`）。理由ごとに 1 行、先頭 3 件と残りの数（標準出力と .lst の両方）。
- shelxl で確かめた（2026-11-07、L.S. 0、10 Å の立方格子、LATT 1、C1–C2–C3 の角 110 度、目標 2.5 Å。入力は比べ合わせの probe の `centre_split_dang` と `symmetric_end_dang`、`tests/unit/test_listing_basics.py` の `CENTRE_HEAD` と同じ形）:
  - 中心が 2 つ（C2 は PART 1、C2B は PART 2。C2B は C1 から 1.7 Å、C3 から 1.5 Å で、C2 と対称ではない）: shelxl は DANG の行を書き、値は 2.89 deg.。C2 を使った値と一致する（C2B を使うと 2.42 deg.。平均や rms の組み合わせでもない）。takanawa も 2.89 deg.（一致）。
  - 中心が 2 つ、並びを入れ替えた形（2 回目の見直し。C2B（PART 2）を C2（PART 1）より前に置く）: shelxl の値は 2.89 deg. のまま。shelxl は C2 を取り、ファイルの順で最初の C2B（2.42 deg.）を取らなかった。takanawa は 2.42 deg. を書き、名指す（`more than one central atom`）。ファイルの順が shelxl と一致したのは、元の並びの 1 つ目の入力だけ。shelxl の規則は分からない（C2 は PART 1 で番号が小さく、C1 に近い（1.5 対 1.7 Å）。2 つの入力では、どれとも区別できない）。規則は変えず名指す（持ち主の決定、§8 の 7）。
  - 端が対称の原子（`EQIV $1 -X+1,-Y+1,-Z+1`、`DANG 2.5 C1 C3_$1`、C3 の像が C2 に結合）: shelxl は DANG の行を書き、値は 2.89 deg.。takanawa も 2.89 deg.（一致）。
  - 中心が対称の像（2 回目の見直し。水 1 つ（O1W、ファイルの最初の原子）と C1、C2、C3、`DANG 2.5 C1 C3`）: shelxl の結合の表は、O1W を C1_$1、C2_$1、C3_$1 と結ぶ（O1W の反転の像が、C1 と C3 の両方の中心になれる）。shelxl の DANG の値は 2.89 deg.（C2 を取る）。takanawa は、ファイルの最初の原子 O1W の像を取り、2.18 deg. を書いて名指す（`more than one central atom`、`a symmetry operation`、`centre O1W (op -x+1,-y+1,-z+1)`）。
  - 水素を端に持つ DANG（同じ水の入力に `DANG 1.40 H1W H2W` を足した形、2 回目の見直し）: shelxl の DANG の値は 2.89 deg. で、H1W–H2W の行は値に入らない。水だけの入力（`DANG 1.40 H1W H2W` だけ）は、shelxl は DANG の行を書かない。takanawa も書かない（行が無いので名指さない）。
  - 確かめていない: 同じ席の候補（EXYZ）、3 員環、cos が範囲外、同じ原子の 2 つの像（N1 と x+1 の像。単体の試験だけ）、中心が PART n で端が PART 0 の形（単体の試験だけ）。
  - 確かめた形（対称の端、中心の分割、水素の行）を名指し続ける理由: 1 つの幾何だけで確かめた（10 Å の立方格子、C1–C2–C3 の角 110 度、水の O–H 0.96 Å、目標 2.5 Å、1.40 Å）。別の幾何で同じ値になるかは確かめていないので、名指しは外さない（§3.1 の PART の DFIX と同じ書き方）。

### 3.3 未解決: PART の原子を含む行（CCDC 2333601）

- shelxl の rms は、takanawa の式で同じ行から出した値と一致しない（DFIX、DANG とも。値は公開のため除いた）。
- shelxl の Summary（`rms deviation` の DFIX の欄）は takanawa の式の値と一致する。つまり shelxl の Summary は takanawa の式の値と同じで、rms の行だけが違う。
- 試した部分集合（どれも一致しない）: PART だけの行、PART を除いた行、DFIX の目標を結合長に使う。
- 2333601 で PART の原子を含む行は、PART -1 の 6 原子の環の行だけ（DFIX 5 組と、DANG 4 組）。PART 0 の行は PART の原子を含まない。shelxl との差が PART の行によるのか、ほかの行によるのかは確かめていない。PART の行はすべて名指す（§3.1）。
- 今の姿: 2333601 の rms の 2 行は書く（takanawa の式の値）。その後に、理由ごとに警告を 1 行出し、名指す（標準出力と .lst）。比べ合わせでは、この 4 組（標準出力と .lst の、DFIX と DANG）が shelxl と違う（既知。試験は 4 組だけを許す）。
- R-1（2026-11-24）で見直した: H と AFIX を戻しても値は同じ。PART −1 の 6 原子を PART 0 にした入力（shelxl 1 回）では、shelxl の rms の行が takanawa と一致し、DFIX の行は自分の Summary と同じ。つまり差は PART −1 の行に結びついているが、値の規則は 4 つの仮説（riding H、重み、ほかの restraint の行、PART −1 そのもの）で見つからず、既知の差のまま。試験は 2 つ（PART −1 のままで 4 組だけが違う、PART 0 で全部一致）。`negative-part.md` の R-1 §4.3。

## 4. 測れる値と 0（D-89、要件 5）

測れる値: このプロセスの最大常駐メモリ（`resource.getrusage(RUSAGE_SELF).ru_maxrss`、`job.peak_memory_kb`）。macOS は bytes なので 1024 で割り、Linux は kB のまま。`resource` が無い OS（Windows）では 0。書く時点までの最大値で、1 つのプロセスで何本も回すと、その job の値にはならない（プロセス全体の値）。単体の試験で、`sys.platform` と `resource` を差し替えて確かめた。

| 行 | 書く値 | 理由 |
|---|---|---|
| `Maximum memory for data reduction = u /m` | u = 上の kB、m = 0 | u は、このプロセスの最大常駐メモリ（kB）。shelxl の u（757、705 など）は shelxl の確保量で、同じ量ではない。欄は `%8d`。m（shelxl の上限）は測れない |
| `Least-squares cycle … Memory required = a /b /c` | 0 / kB / 0 | 測れる値は b に書く（欄の意味は下の観察）。a と c は測れない |
| `Total number … Memory required = a /b /c` | 0 / kB / 0 | 同上 |
| `Maximum vector length = v` | 0 | 測れない（shelxl の配列の寸法） |
| `Systematic absence violations: n    Bad equivalents: m` | n は計算、m = 0 | 判定は未確定（§5） |

- 観察（shelxl、確かめた）: `Memory required` の b は、L.S. 0 では `Maximum memory for data reduction` の u と同じ値（probe 705、1573263 の DANG の入力 763、PART 1 の DFIX の入力 746）。L.S. 3 の probe では違う（u 705、サイクル 1 の b 872、最終の b 807）。a は 21〜25、c は 29281（最終）と 112546（サイクル）。欄の意味は確かめていない。
- 欄の幅: u は `%8d`、Memory required の b は `%7d`（9,999,999 kB まで）。より大きい値は欄を広げて書き、切らない（単体の試験）。
- 測るのは Python のプロセス全体（cctbx と numpy を含む）の最大常駐メモリで、shelxl の確保量ではない。shelxl の値とは並ばない。

## 5. 差フーリエの行（要件 4、#22 の FMAP）

FMAP 2 のときだけ .lst に次の行を書く（標準出力には書かない）:

```
(表の後の空行、空行)
 FMAP and GRID set by program
(空行)
 FMAP   2   2  38
 GRID    -0.714  -2  -2     0.714   2   2
(空行)
 R1 =  0.0359 for   4816 unique reflections after merging for Fourier   (.lst と標準出力)
(空行、空行)
 Electron density synthesis with coefficients Fo-Fc
(空行)
 Highest peak …、Deepest hole …   (.lst と標準出力)
```

- 塊（`FMAP and GRID set by program` の 3 行）は、格子を shelxl が決めたときだけ書く（FMAP に axis が無いとき）。明示の GRID があるとき（`FMAP 2 3 4` と `GRID 0 0 0 2 2 2`）は書かない（shelxl の few.lst、`probe_explicit_grid`）。FMAP に axis があって GRID が無いとき（`FMAP 2 3 53`）も書かない（shelxl の観察、fourier.md §2.1、`probe_axis_without_grid`）。GRID だけ（FMAP に axis が無い）は自動の格子と同じで、塊を書く（fourier.md §2.1 の観察。今回は shelxl で確かめていない）。
- FMAP 行: 符号は入力の符号（`FMAP -2` は ` FMAP  -2   2  15`、shelxl の `signed40` の p.lst と `probe_fmap_minus2` で一致）。層の軸（1〜3）。層の数は、節が 103 x 103 のとき負（shelxl の規則）。2506278 の自動の格子（103 節）で層の数が負になる（shelxl と一致、`ccdc2506278_ls0_fmap2`）。tests/unit/test_grids.py の `FMAP 2 3 -87` も同じ規則。takanawa の規則（`grids.py`）: 53 節（刻み 0.02）が普通で、103 節（刻み 0.01）は、横の軸の全範囲（範囲 1 以上）があり、かつ 0.02 L_across が d_min / 2 を超えるとき（`grids._wide`）。
- GRID 行: 層の始点と刻み（× 100、F7.3）、across と down の始点と刻み（× 100、I4）。`grid.start`、`grid.step` は `fourier.Grid` の値（自動の格子は `grids.automatic_grid`）。
- 確かめた（塊あり）: 2244206（FMAP 2 3 27、GRID −1.042）、Uppu42（FMAP 2 2 38、GRID −0.714）、probe（FMAP 2 2 15、GRID −2.083）、2244034（FMAP 2 1 37、GRID −2.941）、FMAP だけ（既定の PLAN 20）、PLAN 0、PLAN 5、PLAN 10 の組み合わせ。
- 既知の差: 2506278 の FMAP 2 の GRID の層の始点（印字の最後の桁が 1 違う。増分は両方同じ）。層の増分は 1/N（N は層の節の数）。takanawa の始点は −1 増分、shelxl の始点は増分より絶対値が印字の最後の桁だけ大きい（値は公開のため除いた）。節の位置の差は 1e-5 程度。格子の規則（grids.py）の範囲で、L-2 の変更ではない。1 時間以上は追わない（§8）。
- 節が無い格子（nl が −1、1、2 など。`fourier.difference_map` が None を返す）: shelxl は ` Electron density synthesis with coefficients Fo-Fc` の行だけを書き、Highest peak と Deepest hole の行は書かない（shelxl の few.lst:267 と、`probe_no_interior`）。takanawa は同じ（`job._print_difference_map`）。
- `Highest difference peak` は .lst に書かない（D77、D79）。
- PLAN だけでは何も出ない（R6）。FMAP がなければ、R1 の行の後に差フーリエの行はない。
- FMAP 3、4、5（係数の違う地図）は、takanawa が警告を出して計算しない（`policy._check_fourier`）。その格子の塊と `Electron density` の行は L-6 に残す（今は書かない）。
- 確かめていない形（shelxl は回していない）: 塊を書く条件（`job._final` の `setting.axis == 0`）と、格子を自動にする条件（`fourier.settings` の `explicit is None`）が食い違う形。`FMAP 2 3 0` と GRID（軸 3 で nl 0。格子は自動、塊は書かない）、増分に 0 がある GRID（`FMAP 2` のとき。格子は自動、塊は書く）、数が 6 つでない GRID（同じ）、`FMAP 2 4` と GRID（軸 4 は明示の格子にならず、塊は書かない）、GRID の無い `FMAP 2 3`（nl を省いた形。nl の省略の値は確かめていない）、`FMAP 2 0 53`（軸 0 で nl を書く。塊は書く）。
- 残る差: Highest peak と Deepest hole の位置と高さ（noncentro_bond で位置が分率座標で 0.0002、R7 で Deepest hole の高さが 0.01 e/Å3）。既存の差フーリエの差で、L-2 の変更ではない（fourier.md の範囲）。
- Q ピークの表と `Shortest distances`（PLAN 正）は L-6。

## 6. 標準出力の行と、残った差

- 標準出力: ` Read instructions and data`（`Running` の後の空行の次）、` Data: …`、` Systematic absence violations: …`（`Data:` の次）。
- `Data:` の行は標準出力だけに出す（shelxl の .lst にはない）。`Maximum memory` の行は .lst だけ。
- MORE の警告（`policy.py`）: 「MORE は制限表のしきい値（確かめた値の範囲）を変える。MORE 0 は、写しを MORE 0 の行で止め、サイクルの行を書かず、途中のサイクルの Summary を書かない」と書く（旧の「other output is unchanged」は誤りだった）。MORE −1 と −2 は、写しとサイクルの行を変えない（§2）。
- 残る差（記録）: エラーの経路で echo が HKLF まで出る（EQIV の重複の入力、shelxl は止まった行まで。`restraints.py` で見つかるため、エコーの前に分からない）。
- wR2 と GooF（L.S. 0）: 入力の osf がちょうど 1.0 のとき、shelxl は osf を推定し直すが、takanawa は再現していない（`ls0-and-sigma0.md` §2.4、job.py の注記）。このため、restraint のある L.S. 0 の入力では統計の数値が shelxl と違う（rmsmix: GooF 1.324 対 1.319、1 restraint の DFIX の入力: 3.133 対 3.002）。L-2 の行ではなく、比べ合わせていない。
- 残る差（L-6 に残すもの）: サイクルの数値（wR2、GooF、shift）、`Mean shift`、`Idealized hydrogen` の表、`Reflections read` の行、`Friedel opposites merged`、Flack（L-5）。

## 7. 比べ合わせの結果

`scripts/dev/probe_listing_basics.py` の結果（`out/listing-basics/comparison.json`、shelxl 2025/1、`-t1`、2g。2 回目の見直しの直しの後に回し直した。結果は直す前と同じ: 比べた行 375、一致 370）。比べた行は、echo、V・F(000)・Mu、Cell Wt と Rho（記録のみ）、memory と cycle と total の行の数、FMAP と GRID の行（数と順）と、その塊（見出し・空行・FMAP・GRID・空行の並び）、Electron density の行の数、rms DFIX と DANG（標準出力と .lst）、absence と Read の行の数。

| 入力 | 組 | 主な内容 | 結果 |
|---|---|---|---|
| 1573263（COD、P21/c）L.S. 0 | 調整用 | DFIX 1.8 C1 C2、DANG 2.5 C1 C3 | 全部一致（rms DFIX 0.3936、DANG 8.4） |
| 1573263 L.S. 0 | 調整用 | DANG 2.5 C1 C3 と 1,2 の DANG 1.4 C1 C2 | 全部一致（DANG 8.4。1,2 の行は値に入らない） |
| 1573263 L.S. 10 | 調整用 | FMAP 2、PLAN 10 | 全部一致（FMAP 2 2 38、GRID、Electron density） |
| 1573263 L.S. 3 | 調整用 | MORE 0、DFIX、DANG | 全部一致（サイクルの行なし、rms 0.3923、8.33） |
| 2244206（COD、P212121）L.S. 10 | 調整用 | FMAP 2、PLAN 5 | 全部一致（FMAP 2 3 27、GRID −1.042） |
| 2333601（CCDC、ACTA と AFIX を外す）L.S. 0 | 調整用 | MORE 3、既存の DFIX・DANG・SADI | 既知の差: rms DFIX と DANG（§3.3。値は公開のため除いた）。ほかは一致（Mu は最後の桁が 1 違う） |
| 2506278（CCDC、ACTA と AFIX を外す）L.S. 0 | 調整用（V の許容を決めた） | 既存の DFIX・DANG・PART・SIMU など | 全部一致（rms DFIX・DANG、V） |
| 2506278 L.S. 0、FMAP 2 を足す | 調整用 | 大きな格子（103 節） | FMAP の層の数（負）は一致。既知の差: GRID の層の始点（§5） |
| probe（合成）L.S. 10 | 調整用 | FMAP 2、PLAN 10 | 全部一致 |
| probe L.S. 5 | 調整用 | DFIX（C1 C2）、DANG（C1 C3。1,3 でない） | 全部一致（rms DFIX 4.8784、DANG の行なし） |
| probe L.S. 10 | 調整用 | FMAP −2、PLAN 10 | 全部一致（` FMAP  -2   2  15`） |
| probe L.S. 10 | 調整用 | FMAP 2 3 4、GRID 0 0 0 2 2 2（明示の格子） | 全部一致（FMAP と GRID の塊なし、Electron density あり） |
| probe L.S. 10 | 調整用 | FMAP 2 3 −1、GRID 0 0 0 2 2 2（節が無い） | 全部一致（Electron density の行だけ） |
| probe L.S. 10 | 調整用 | FMAP 2 3 53（GRID なし） | 全部一致（塊なし） |
| probe L.S. 0 | 調整用 | DFIX 1.40 の O2A–C9（PART 1） | 全部一致（rms DFIX 0.05） |
| probe L.S. 0 | 調整用 | 同（PART −1） | 全部一致（rms DFIX 0.05） |
| probe L.S. 0 | 調整用 | DFIX O2A O2B（PART 1 と PART 2） | 全部一致（適用されない、行なし） |
| probe L.S. 0 | 調整用 | SFAC D（DISP なし、D 12） | 全部一致（F(000) 284、Cell Wt 588.05） |
| probe L.S. 0 | 調整用 | SFAC D（D 10000） | 全部一致（F(000) 10272、Mu 0.48、Cell Wt 20704.88） |
| probe L.S. 3 | 調整用 | MORE −1 | 全部一致（写しは HKLF まで、サイクルの行 3） |
| probe L.S. 3 | 調整用 | MORE −2 | 全部一致（同） |
| 2244034（COD、P1、Cu）L.S. 10 | 調整外 | FMAP 2、PLAN 0、DFIX | 全部一致（FMAP 2 1 37、rms 2.1589） |
| 2022811（COD、C2/m）L.S. 5 | 調整外 | DFIX | 全部一致（rms 0.0045） |
| centre_split_dang（10 Å の立方格子、LATT 1）L.S. 0 | 調整外（§3.2 の確かめ） | 中心 C2（PART 1）と C2B（PART 2）、`DANG 2.5 C1 C3` | 全部一致（rms DANG 2.89 の 2 行。shelxl も 2.89） |
| symmetric_end_dang（同じ格子）L.S. 0 | 調整外（§3.2 の確かめ） | `EQIV $1 -X+1,-Y+1,-Z+1`、`DANG 2.5 C1 C3_$1` | 全部一致（rms DANG 2.89 の 2 行。shelxl も 2.89） |

- 調整用の 21 入力のうち、比べた行がすべて一致したのは 19。既知の差は 2333601（rms、§3.3）と 2506278 の FMAP 2（GRID の始点、§5）。調整外の 4 入力は全部一致。全体で 25 入力、比べた行 375 のうち 370 が一致し、残り 5 は既知の差（2333601 の rms の 4 組、2506278 の GRID の 1 行）。Cell Wt と Rho の 25 組は記録のみ（一致の数には入れない）。
- `tests/shelxl/test_listing_basics_compare.py` の 22 試験（うち 3 つは slow）は、上の表の入力を含む（FMAP と GRID の塊、FMAP −2、節の無い格子、軸だけの FMAP、PART の rms、2 つの part をまたぐ DFIX、DANG の混在、D、MORE −1・−2、2506278 の FMAP 2、2333601 の既知の 4 組）。2 回目の見直しで足した 6 試験: centre_split_dang と symmetric_end_dang（一致）、並びを入れ替えた中心（既知の差: DANG 2.89 対 2.42）、水の DFIX だけ（2026-11-08 に一致の試験に直した: shelxl も takanawa も行を書かない）、水と C の DANG（中心の像、既知の差: DANG 2.89 対 2.18。DFIX の行は一致）、水の DFIX と重原子の DFIX の混在（2026-11-08 に一致の試験に直した: DFIX 0.1000 の 1 行、水素の行は名指す。直す前は 0.1137。中心の像の DANG を外した。その像は上の試験で確かめる）。既知の差の 2 入力は 25 入力に入れず、失敗する組と名指しを試験で固定する（§3.1、§3.2）。2026-11-08 の直しの後、slow を除く 19 試験を shelxl と回して通した。

## 8. 決めてほしいこと（持ち主）

1. PART の行の rms（§3.3）。決まった（2026-11-07、持ち主）: 行は省かず、PART の原子を含む行をすべて名指す（今の姿）。2333601 の差は既知の差として記録する。shelxl の rms の値を再現する規則は探さない。
2. 原子量（§1.3）。決まった（2026-11-07、持ち主）: cctbx の現在の値のまま（元素ごとに選ばない）。Cell Wt の差（2333601 と 2506278。2333601 のほうが大きい）は記録のみ。D と T は CODATA 2018 の値（§1.3）。
3. Mu の表の差（§1.4、Cu で 0.01 mm-1）。cctbx の NIST の値のままでよいか。
4. 2506278 の FMAP 2 の GRID の層の始点（§5）。決まった（2026-11-07、持ち主）: 既知の差（記録）のまま。試験は、その 1 つの数字だけを許す。
5. メモリの欄（§4）。Memory required の b に kB（測った最大常駐メモリ）を書く置き方でよいか。shelxl の欄の意味（a と c）は確かめていない。
6. T の質量（§1.3、3.0160）は shelxl で確かめるか。
7. 中心の選び方（§3.2、2 回目の見直し）。決まった（オーケストレーター、持ち主の決定による）: ファイルの順で最初のまま名指す。shelxl は C2 を取ったが規則は区別できていない（記録）。shelxl は、ファイルの順で最初の中心を取らなかった（C2 と C2B の 2 つの並びとも C2 を取った。水の像の入力では O1W の像でなく C2）。候補の規則（恒等の像を先、PART の番号、C1 からの距離）は、今の 3 つの入力では区別できない。
8. 水素を端に持つ DFIX（§3.1、2 回目の見直し）。決まった（オーケストレーター、持ち主の決定「shelxl が書かないと観察した形は shelxl に合わせて書かない」による）: (b)。shelxl に合わせ、水素の DFIX を値から外す（DANG と同じ）。水素だけの形は行を書かず、警告も出さない。名指しは 1 つの幾何だけで確かめたので残す。直す前は、水素の行を値に入れて行を書き、名指していた（0.1137 A、0.1200 A）。候補は (a) 今のまま名指す、(b) shelxl に合わせて値から外す、だった。

## 9. 作業の途中で見つけたこと

- `DISP` の μ は、Mu（mm-1）に Σ n μ / (10 V) で入る（確かめた式。μ は 1 原子あたりの吸収断面積、barn）。
- cctbx の D の質量は 2.0（仮の値）、T は無い。旧の表には D と T が無く、D や T を含む入力では V の行を書かなかった（`cellsummary.summary` が None を返していた）。
- shelxl の `Memory required` の b は、L.S. 0 では u と同じ値で、L.S. 3 では違う（§4）。
- DFIX で 2 つのパートをまたぐ行は、shelxl も takanawa も適用しない（0 restraints）。
- 旧の比べ合わせの穴（直した）: (a) rms の行の数を、標準出力と .lst を合わせて数えていた（片方だけに出ても、数が合うことがあった）。(b) FMAP と GRID を、入力の写しの中からも探していた（入力の FMAP や GRID の行に当たる）。(c) 写しの比べ方が V の行を除いていたので、V の行が 2 つあっても捕まらなかった。(d) 写しが両方とも見つからない（None）とき一致とみなしていた。
- `R.m.s.` の行は、Summary の `rms deviation` の DFIX の欄と同じ値（PART を除く入力では）。2333601 では PART の入力で、Summary の値と行の値が違う（§3.3）。
- `Bad equivalents`: 2333601 と 2244034 で数が出る。判定は未確定（4 で試した判定は合わなかった）。
- 2 回目の見直しで見つけたこと（shelxl、2026-11-07）: shelxl の結合の表は H を含まない（水だけの入力で `O1W - no bonds found`）。DANG の、H を端に持つ行は値に入らない。DFIX の、H を端に持つ行は、重原子の行がある形では値に入らない（0.1000 A）。水素だけの DFIX では行を書かない（§3.1、§3.2）。中心の選び方は、ファイルの順で最初ではない（§3.2）。

## 10. 直しの対応（2026-11-07、レビューの番号）

| 番号 | 直し | 節 |
|---|---|---|
| 必須 1 | 明示の格子（GRID あり、FMAP に axis あり）と、FMAP axis だけで GRID なしは、塊を書かない | §5 |
| 必須 2 | FMAP の符号は入力どおり（`FMAP -2`）。103 節の層の数は負（例: `FMAP 2 3 -87`） | §5 |
| 必須 3 | 比べ合わせ: 写しを行数ごと比べ、FMAP・GRID は写しの後で探して完全一致、rms は標準出力と .lst を別に数え、許容は表示の 1 桁（精密化したものも）。Cell Wt と Rho は記録のみ。新しい入力を足した（§7） | §7、`dev/listing_basics_check.py` |
| 必須 4 | rms: PART の原子を含む行は名指しの警告、PART 1 だけの DFIX は値を書く、2 つのパートをまたぐ DFIX は行を書かない、DANG の 1,3 でない行は値に入れない、計算できない行は名指す | §3 |
| 必須 5 | メモリ: 測った最大常駐メモリ（kB）を Maximum memory の u と、Memory required の b に。u と b の欄の意味は §4 | §4 |
| 必須 6 | SFAC の D・T: V の行を書く。質量（D 2.0141、T 3.0160）と、H の吸収。D の質量の根拠は shelxl の Cell Wt | §1.2、§1.3 |
| おすすめ 7 | 節が無い格子（nl が 1 か 2）は、Electron density の行を書く | §5 |
| おすすめ 8 | MORE の警告を直す。MORE −1 と −2 は shelxl で確かめて、写しとサイクルの行は MORE 1 と同じ | §2、§6 |
| おすすめ 9 | findings: μ の単位（barn、cm-1 ではない）、「すべて一致」を比べた行に限る、rms の条件を観察と選択に分けた | §1.2、§7、§3 |
| 意見 | DISP の μ を `insfile` に寄せた（1 か所） | §1.2 |
| 意見 | 写しの、確かめていない形を記録 | §1.1 |
| 意見 | absence の規則を記録 | §5（下の注） |
| 意見 | FMAP 3・4・5 の塊と Electron density は L-6 | §5 |

- absence の規則（§5 の注）: `Systematic absence violations` は、禁止された反射で I ≥ 3σ(I) のものの数（単精度）。単精度の `>` は試していない（`≥` と `>` の違いは I = 3σ ちょうどの反射だけ）。SHEL と 2θ で落とした反射は、この数の前に除くので数えない（`reflections.prepare`）。shelxl がこれらを数えるかは確かめていない（未確認）。

## 10.2 見直しのレビューの直し（2026-11-07、L-2 の直しの番号）

| 番号 | 直し | 節 |
|---|---|---|
| 必須 1 | D の質量は CODATA 2018 の値（2.01410177812）、T は 3.01604928。shelxl の Cell Wt に合わせた注記を消した。単体の試験と §1.2・§1.3 を直した。T は確かめていない（D だけ） | §1.2、§1.3 |
| 必須 2 | DANG の rms の行が消える形を直した（中心の候補が 2 つ以上、EXYZ の同じ席、対称の原子、cos の範囲外、互いに結合した 2 原子、測れない行は 0）。単体の試験は (a) 中心の分割、(b) EXYZ、(c) 対称の端、(d) 3 員環、と測れない行、cos の丸め。shelxl で (a) と (c) を確かめた。(a) の shelxl は、並びを入れ替えるとファイルの順と違う中心を取った（2 回目の見直しで確かめた。ファイルの順で最初の中心は名指す。§3.2、§10.3 のおすすめ 2） | §3.2 |
| 必須 3 | 2506278 の既知の差は、GRID の始点の数字だけを置き換えて行の文字全体を比べる。保存済みの行を書き換えて落ちることを確かめた | §5、§7 |
| おすすめ 4 | 比べ合わせ: FMAP と GRID の塊を並びで比べ（数も含む）。Electron density、absences、Read は数を比べる。FMAP の正規表現は、層の数が軸に付く形も拾う。塊を 2 回書く、見出しを消す、Electron density を 2 回書く、の 3 つで落ちることを、job の出した .lst を書き換えて確かめた | §7 |
| おすすめ 5 | メモリ: 「kB は shelxl の u と桁が合う」を消した。値はプロセスの最大常駐メモリで、欄は広げて書く。`sys.platform` と `resource` を差し替えた単体の試験 | §4 |
| おすすめ 6 | rms の警告が、標準出力と .lst の両方で、2 つの rms の行の後にあることを確かめる試験（job の出力、shelxl は要らない） | §3 |
| おすすめ 7 | 確かめていない格子の形を §5 に書いた。103 節の条件（`_wide`）の文も直した | §5 |
| おすすめ 8 | spec の文案（§5 の MORE、§9.3 のメモリの欄と rms の警告）を末尾に足した | 末尾 |
| 意見 | §8 の 1、2、4 は持ち主が決めた（「決まった」）。Cell Wt と Rho は ok None（記録のみ）。`cycle_memory` と `_memory_figures` の docstring、比べ合わせの :13 の docstring、D の試験の名前。2333601 の slow の試験（4 組の rms だけを許す） | §7、§8 |

## 10.3 2 回目の見直しのレビューの直し（2026-11-07、L-2 の直しの番号）

| 番号 | 直し | 節 |
|---|---|---|
| 必須 1 | 水素を端に持つ DANG の行を名指す。結合のグラフは H を含まないので、その行は 1,3 でない行として値に入れず、名指す（`a hydrogen end`）。shelxl で 2 本回した: 水だけは行を書かず、重原子の 1,3 の行を足すと shelxl の値は重原子の行だけの 2.89 deg.（水素の行は値に入らない）。辺に水素を入れる案は、この値と合わないので取らない。`DANG 2.0 C1 H2`（H2 は C2 に付く）も同じ扱いで、単体の試験で固定 | §3.2 |
| おすすめ 2 | 中心の並びを入れ替えた形（C2B を C2 より前に置く）を shelxl で 1 本回した。shelxl は C2 を取った（2.89 deg.）。ファイルの順で最初の C2B は 2.42 deg. になるので、名指す。規則は変えず、「shelxl で確かめた」を確かめた並びの範囲に直した。規則を変えるかは持ち主（§8 の 7） | §3.2、§8 |
| おすすめ 3 | 同じ原子の 2 つの像: 中心の候補の順を `(index, operation != 恒等, operation)` にした（`connectivity._node` と同じ順）。レビュー役の N1 の入力で恒等の N1 が選ばれ、対称操作の理由が付かないことを単体の試験で確かめた | §3.2 |
| おすすめ 4 | 中心が PART n のとき、端が PART 0 でも行を `a PART atom` で名指す（単体の試験）。shelxl では確かめていない | §3.2 |
| おすすめ 5 | 警告の行: restraint の表の警告と同じラベル（`job._row_label` と `_distinct_labels` を共用）。原子名に残基・PART・対称番号、value・target・sigma（`%.8g`）、同じ表示は `[row n]`。DANG の理由に中心（`centre C2`、対称の像は `centre O1W (op -x+1,-y+1,-z+1)`）。単体の試験を直した | §3.2 |
| おすすめ 6 | findings と spec の文案と docstring: 「同じ単位格子、対称操作なし」を今の実装に、「名指しの警告 1 行」を「理由ごとに 1 行」に（§9.2 の文案も）、端の対称の確かめを 1 形（端に反転、中心は恒等）に限定、`rms.py` の docstring を確かめた範囲に揃えた、§10.2 の必須 2 を今の結果に合わせた、spec の文案の「中心の候補が 1 つに決まった」を「2 つ以上（ファイルの順で最初）」に | §3.2、末尾 |
| おすすめ 7 | GRID の既知の差: 許す処理を `listing_basics_check.allow_known_grid_difference` にし、比べ合わせの試験（`test_large_grid_has_negative_layer_count`）と単体の試験の両方から呼ぶ。単体の試験は、層の始点の最後の桁の違い 1 つだけを許し、ほかの数字と空白の違いで落ちることを確かめる | §5、§7 |
| 意見 | `BONDED_ENDS` の文言を「the angle at their common neighbour is taken」に。`rms.py` の docstring は、確かめた形と名指す形に揃えた。centre_split と symmetric_end を compare の試験に足した。この直しで shelxl で回した 4 入力（水だけ、水と C の DANG、中心の並びを入れ替えた形、水素の DFIX と重原子の混在）も compare の試験に足した（既知の差として、失敗する組と名指しを固定。2026-11-08 に、水だけと水素の DFIX の混在は一致の試験に直した。「新（2026-11-08）」を見る） | §7 |
| 新（2026-11-08） | 水素を端に持つ DFIX（持ち主の決定、§8 の 8）: 値から外し（重原子の行だけで rms を取る）、名指す（`a hydrogen end: left out of the value`）。水素だけの行は行も警告も書かない（shelxl と同じ）。PART と水素の両方を持つ行は、水素の理由だけで名指す。単体の試験を足し（水素だけ、水素と重原子、PART と水素）、compare の試験の水の DFIX だけと、水と重原子の DFIX の混在を一致の試験に直した（中心の像の DANG は別の試験で確かめる）。shelxl の中心の規則は、ファイルの順ではない（§8 の 7） | §3.1、§3.2、§7、§8 |

## spec 文案（オーケストレーター用、未反映）

- §9.2（標準出力）の追加: 上の行に加えて、`Read instructions and data`（`Running` の次）、`Data:`、`Systematic absence violations: n    Bad equivalents: m`（`Data:` の次。m は takanawa では 0）、DFIX と DANG の rms の行（最終の統計の後。値は §3 の規則。理由ごとに `**` の警告を 1 行ずつ続けて書く）。
- §9.3（.lst）の追加: 入力の写し（先頭から HKLF まで。MORE 0 で止まり、MORE −1・−2 では止まらない。行頭に空白を 1 つ、末尾の空白を落とす、空行は 2 つの空白）、UNIT の後の V の行（F(000)、Mu、Cell Wt、Rho。D と T を含む）、`Least-squares cycle` の行（MORE 0 では書かない）、`Total number of l.s. parameters`、`Maximum memory for data reduction`（測った kB）、格子を shelxl が決めたときの `FMAP and GRID set by program` の塊（FMAP の符号と、103 節の負の層の数）と `Electron density` の行（節が無い格子でも書く）。持たない値（Maximum vector length、Bad equivalents）は 0（D-89）。
- §5（MORE の行、`docs/spec.md:210`）: 「ほかの出力は変えないと警告する」を改める。MORE は `Disagreeable restraints` の表のしきい値を変え、MORE 0 は写しを MORE 0 の行で止め、サイクルの行を書かず、途中のサイクルの Summary を書かない。MORE −1 と −2 は、写しとサイクルの行を MORE 1 と同じに書く（§2、§6）。警告の文言は `policy.py` の MORE の警告（`MORE sets the threshold …`、`MORE 0 also ends the echo …`）に合わせる。
- §9.3（.lst）の文案の追加（メモリ）: `Maximum memory for data reduction` の u と `Memory required` の b（L.S. 0 では u と同じ値の欄）に、このプロセスの最大常駐メモリ（kB、書く時点まで）を書く。欄の幅（u は `%8d`、b は `%7d`）より大きい値は欄を広げ、切らない。1 つのプロセスで何本も回すと、その job の値にはならない。m と a、c は 0（D-89）。
- §9.3 の文案の追加（rms の警告）: DFIX と DANG の rms の行（最終の統計の後）は、2 行の間に警告を入れず、2 行の後に理由ごとに `**` の警告を 1 行（標準出力にも）。名指しは先頭 3 件と残りの数（restraint の表と同じ。原子名は残基・PART・対称番号、値は value・target・sigma の `%.8g`、DANG は中心を添える）。shelxl が書く形の行は必ず書く。値に入れた行の理由（PART の原子（端と中心）、中心の候補が 2 つ以上（ファイルの順で最初）、EXYZ の同じ席、対称操作（端と中心）、cos を丸めた、互いに結合した 2 原子）と、値に入れなかった行の理由（水素を端に持つ DFIX と DANG、測れない行）は、文言で分ける。水素の行だけの DFIX（重原子の行が無い形）は、行も警告も書かない（shelxl と同じ）。
