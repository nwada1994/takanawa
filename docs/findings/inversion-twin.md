# 反転双晶（step 28a）

2026-11-10〜11。仕様の変更ではない。基点は 27a の 0e23126。27a の直し（25e4f91）を 2026-11-11 に取り込んだ（後述）。SHELXL 2025/1、`-t1`、`SHELXL_MEM=2g`。

## まとめ（最初に読む）

**受け付ける形**（`shelx/policy.py` の `_check_twin`。ここにないものはエラー）:

- `TWIN`（既定の反転）、または `TWIN -1 0 0 0 -1 0 0 0 -1` と、末尾に `2` を加えた形。`BASF` は 0 個または 1 個で、書くときの初めの値は 0 ≤ BASF ≤ 1。非中心対称（LATT が負）、`MERG 2`、`L.S.` 1 以上。
- BASF を書かないと 0.5 に固定（パラメータに入れない）。書くと 1 つの独立パラメータ（su あり）。精密化の途中で 0 より小さくなる、または 1 より大きくなるのはそのまま（P2₁2₁2₁ の −0.02995 を shelxl と比べて一致）。
- 受け付ける組: DFIX・DANG・SADI・ISOR・EADP・FLAT・SIMU・DELU・RIGU（restraint が実際に生成される形を確かめた）、DAMP、占有率の自由変数（`21`・`-21` と FVAR 2）、`SUMP c σ 1 2`（係数 1 で BASF を番号 2 で参照。FVAR は 1 つだけ）、HFIX の 13・23・33・43・93・137・147 と同じ番号の AFIX（`AFIX 0` 含む。それぞれ単独で比べた形）、`FMAP 2`・`PLAN`（警告つき）。
- エラーのまま: 反転以外の行列、n ≠ 2、負の n、複数の `TWIN`、複数の BASF、BASF の数が合わないとき（`WRONG NUMBER OF BASF COEFFICIENTS FOR TWIN`）、TWIN なしの BASF、中心対称、`L.S. 0`、`MERG` が 2 以外、EXTI・SWAT・EXYZ・SAME・CHIV・XNPD・CGLS との組、`FMAP` が 2 以外、ここにない AFIX・HFIX の番号、AFIX 13 と AFIX・HFIX の 33・147 の併用、座標・U の自由変数、一部だけ固定の aniso U と一部だけ固定の座標（22c。線形変換の経路に入り、.lst の BASF の行が出なくなるため）、ここにない形の SUMP（係数が 1 でないもの、FVAR が 2 つ以上、BASF なし）、複数成分（28b）、TWST と HKLF 5。
- **28b に回す**: BASF の初めの値が 0 ≤ BASF ≤ 1 の外（`BASF 1.5`、`BASF -0.2`、`BASF 10.3`）は `BASF 1.5 outside 0 to 1: a starting value outside the range is not verified yet (step 28b)` のエラー。`BASF 10.3` を shelxl が「10 を足した固定」と読むのか、そのまま読むのかは確かめていない。

**出力**: `.res` は TWIN の行を残し、WGHT → BASF（小数 5 桁）→ FVAR の順。`.lst` はパラメータ数に BASF を数え、サイクルごとのパラメータの表に BASF の行（番号は FVAR の数 + 1。FVAR の行が無い .ins は OSF が 1 番なので 2 番。値、su、shift/su、行末は `BASF  1 `）と、`Mean shift/esd` の行の `for BASF  1`（BASF と番号の間は空白 2 つ。name.lst は `for ` のあと 14 桁、端末は 16 桁で時刻が続く。shelxl と同じ）。`.fcf` の LIST 4・6 は Fc² に双晶の合成値 (1−x)Fc²(h)+x·Fc²(−h) を書く。Flack・Parsons の行は SHELXL の双晶の出力になく、takanawa にもまだない（一般の出力条件は L-5）。

**比べ合わせ**（調整用の合成、SHELXL と比べた形ごとに、基準外 0 が基本。例外は下の表）: BASF あり・なし、SUMP、DFIX など、57〜129 項目で基準外 0。b ≠ 0 の重み（`WGHT 0.05 0.5`）は 53 項目で基準外 0。FVAR の行が無い入力は 53 項目で基準外 0、BASF の行の番号 2 が .lst で一致。DAMP は印字の桁の境目の 1 項目。極性空間群（P2₁、Cc）は、双晶の有無を問わず原点の固定の差（spec I-9）が出る。

**調整外**: 合成 2 件（seed 181・193）は基準内 2/2。実データ（COD 2020017・2023184）は 0/2（2023184 は極性空間群の y の su 15 項目、2020017 は takanawa が未収束）。補助の 2023137 は AFIX 7 との組のため拒否。2020017 は診断に使った（下の「2020017 の未収束」）ので、29 では独立した調整外として扱わない。

**27a の取り込み**: `git merge origin/stage4/exti`（25e4f91）は衝突なし。双晶なしの入力は 27a のブランチと .res・.lst・.fcf がバイト一致。双晶の入力 60 余りも、取り込み前（4f266d3）と取り込み後でバイト一致。調整用の代表（通常・BASF 省略・DFIX・DAMP・riding の HFIX 13 と 137）の SHELXL との比べ合わせは取り込み前と同じ数。EXTI と TWIN・BASF の組はエラーのまま。

**未解決**: 2020017 で takanawa の tors H55A が減衰しない振動をする（SHELXL は収束）。同じ命令の組の合成 2 件では再現せず、原因は分かっていない（下の「2020017 の未収束」）。

**レビューの指摘の直し**（Opus 5.5 のレビュー、2026-11-12）は下の「レビューの指摘の直し（2026-11-12）」。spec の文案（D-103）はその節の最後。

## smtbx の部品

`cctbx.xray.twin_component` は行列、比率、比率の微分フラグを持つ。smtbx の `tst_least_squares.py` は同じ成分を `reparametrisation(twin_fractions=...)` と `as_xray_observations(twin_components=...)` に渡し、固定と精密化の両方を試している。takanawa はこの部品を使う（`job.py` が `xray.twin_component(rot_mx(反転), 比率, BASF の有無)` を作り、`refine.Refinement` が `reparametrisation` と観測に渡す）。該当の twin_component ヘッダに SHELXL コード由来との記述は見当たらない。

調整用 seed 79 を TWIN・BASF の入力ガードを通さず部品に渡す内部プローブでは、351 反射を anomalous として保持し、比率は独立列 28（scale を除く 29 個）に置かれた。先頭 3 反射で smtbx の Fc² は `(1−x)Fc²(h)+xFc²(−h)` と倍精度で一致した。BASF の微分は `Fc²(−h)−Fc²(h)`。先頭反射の全 29 独立列について中心差分（刻み 1e-7）と比較し、絶対値または 1 で正規化した最大誤差は 5.22e-9。

**takanawa の BLAS-3 の正規方程式の行は自前**（`normal_eqns.py`）。smtbx の `has_twin_components()` が真のとき BLAS-3 経路は使えないので、反転双晶の行 `grad = (1−x)·grad + x·grad(−h)`、BASF の列 `Fc²(−h)−Fc²(h)` を足した。native の smtbx の正規方程式と比べると、尺度と重みを収束させたあとの最大絶対差は行列 2.28e-13、右辺 2.20e-15（2 回の計算で重みと尺度が更新途中だと行列で 0.0009 の差が出る。差の原因は更新の順で、行の誤りではなかった）。BASF は SUMP の項と `restraints.py` の番号づけに接続した。EXTI がないとき BASF の番号は FVAR の数 + 1。

## 計算と出力の確かめ方

- 内部経路で seed 79 を 40 サイクル精密化: BASF 0.25414861、su 0.0292216、wR2 0.0600344、パラメータ 30。SHELXL の印字 0.25415(2921)、0.0600、30 と整合。
- `.fcf` の LIST 4: 非双晶の Fc² のままでは 351 行中 226 行が基準外（最大 2.586σ）。合成値にすると基準外 0（最大 0.001σ）、反射の順とヘッダーは一致。LIST 6 は 228 行でヘッダー・順序が一致し、Fc²・位相・Fo²・σ の基準外 0（微小値 3 行の位相は判定外）。
- Flack・Parsons: SHELXL は seed 79 の双晶の .lst に Flack・Parsons の行を書かない（SHELXL の双晶の例にも行がない）。takanawa は単体でもまだ書かない。双晶のときの扱いは同じ（書かない）で差はない。一般の出力条件は L-5。.lst の節は省かない（D-93）。
- 27a のブランチとのバイト一致の確かめ方は後述。

## 調整用の比べ合わせ

調整用の生成器は `scripts/dev/probe_twin_synth.py`（P2₁2₁2₁ の独立した Friedel 対、S の DISP を明示、2 成分の強度を比率で合成してノイズ）。seed 79、比率 0.3 が調整用。SHELXL で 351 unique、30 パラメータ、40 サイクル後 shift/esd 0.000、BASF 0.25415(2921)。どちらも UNIT と原子数の不一致を SHELXL が警告する合成入力。

| 形 | 項目数 | 基準外 | メモ |
|---|---|---|---|
| BASF あり | 53 | 0 | BASF 0.25415(2921) 対 0.25414861(2922)。14 su は印字精度不足 |
| BASF 省略（0.5 固定） | 57 | 0 | パラメータ 29 対 29 |
| `SUMP 0.3 0.05 1 2` | 53 | 0 | SHELXL の BASF 0.26153(2676)、takanawa の .res 0.26153。restraint 1 |
| DFIX | 59 | 0 | restraint 1 |
| DANG・SADI | 各 53 | 0 | restraint 各 1 |
| ISOR | 129 | 0 | restraint 12 |
| EADP | 53 | 0 | パラメータ 29 |
| 占有率の自由変数（21/−21、FVAR 2） | 69 | 0 | パラメータ 31 |
| FLAT（弱い拘束） | 53 | 0 | restraint 1。強い拘束で非平面にすると収束先が違う（受け付けた形ではない） |
| SIMU | 129 | 0 | restraint 66 |
| DELU（BIND で結んだ対） | 129 | 0 | restraint 1 |
| RIGU | 129 | 0 | restraint 2 |
| DAMP 5 10（seed 79） | 53 | 1 | O2 U su 0.00085 対 0.000864。印字の丸めの境目 |
| DAMP 5 10（seed 80） | 45 | 1 | S2 U su 0.00033 対 0.000338。同上。印字の桁の差として記録し受け付ける |
| 明示行列 `TWIN -1 0 0 0 -1 0 0 0 -1`（n あり・なし） | 各 53 | 0 | |
| AFIX 43 × 6 と S | 56 | 0 | 25 su は印字精度不足。1713 反射・34 パラメータ |
| HFIX 13・23・33 | 37・33・34 | 0 | |
| HFIX 137・147・43・93 | 34・32・32・38 | 0 | 上の 7 例の SHELXL の .res を再入力して AFIX 13・23・33・137・147・43・93 で比べ直しても基準外 0 |
| FMAP 2・PLAN 20 | 53 | 0 | 精密化の値のみ。地図は下 |
| `WGHT 0.05 0.5`（b ≠ 0、2026-11-12） | 53 | 0 | wR2 0.0485 対 0.0485。.res の次の WGHT の提案も同じ（0.0000 0.0000）。ほかの入力は `WGHT 0.1`（b = 0）だけだった |
| FVAR の行が無い（2026-11-12） | 53 | 0 | 30 パラメータ。.lst の BASF の行の番号は両方 2（EXTI の行も FVAR の行が無いと 2。27a の入力で確かめた） |
| P2₁2₁2₁、真の比率 0.01 | 53 | 0 | BASF は両者 −0.02995 |
| P2₁（極性）、真の比率 0.01 | 56 | 11 | y の値 4、y の su 7。下 |
| P2₁（極性）、双晶なし（真の比率 0） | 54 | 10 | 同じ種類の差。双晶と無関係 |
| P2₁ + Ir + HFIX 137 × 3（seed 11、BASF 真値 0.38） | 82 | 1 | IR1 y su のみ（下） |
| Cc + Ir + HFIX 137 × 6（seed 21、BASF 真値 0.38） | 171 | 8 | 下 |
| 同じ Cc、双晶なし | 167 | 7 | 下 |

riding の独立した調整用例は `tests/shelxl/hinputs.py` の生成器を使った（P2₁2₁2₁、S、双晶強度）。AFIX 137 + 異方性原子の RIGU + FMAP 2・PLAN 20 の合成（ノイズ seed 71・72）は各 64 項目で基準外 0、34 パラメータ・9 restraint が一致、最終 shift/su は収束。

### 極性空間群の差（spec I-9）

P2₁ の y の su は、双晶を外した対照でも同じ種類の差が出る。双晶の差ではなく、前からある spec の I-9（極性空間群の原点の固定）。2023184 の y の su は 4〜13% 小さい（15 項目。最大は CL1 の 0.000150 → 0.000131 で約 13%、ほかは 4〜9%。差は Å にして約 0.0003 Å）、調整用 P2₁ の y の値の差は約 0.000023（約 0.0002 Å）。オーケストレーターの判断（2026-11-11）: 極性空間群の双晶は双晶なしと同じ扱いで受け付け、エラーにも新しい警告にもしない。

重い原子が 1 個で su を支配する合成では差が大きい。Cc + Ir（seed 21）で IR1 x su は SHELXL 8e-05 に対し takanawa 1.9e-05、z su は 7e-05（双晶なし）〜8e-05（双晶）に対し 1.7e-05。双晶ありの Cc の 8 項目は、IR1 の x・z とその su の 4、N15 x su（0.00049 対 0.0005）、H10A・B・C（下）。双晶なしの 7 項目も同じ形（IR1 の x・z とその su の 4、H10A・B・C）。双晶が I-9 の差を大きくするのではなく、重い原子の su の差が I-9 の記述（数 %〜20%）より大きく出る形がある。Cc + Ir の IR1 は約 4 倍（約 −76%）で、I-9 の記述（数 %〜20%、EXTI では 1〜35%）の外にある。持ち主が受け付けた（2026-11-11「無視して良いレベル」。plan.md）。spec I-9 への追記の文案は下の「spec の文案」。

### HFIX 137 の H の名前の入れ替わり（双晶と無関係）

Cc の合成で、C10 の 3 個の H の位置は SHELXL と takanawa で同じ集合だが、名前が循環して入れ替わる（SHELXL の H10A は takanawa の H10B と同じ位置、など）。比べ合わせは名前で行うので 3 項目が基準外になる。双晶なしでも同じなので、双晶とは関係がない。原因は調べていない。

## 双晶の差フーリエ（FMAP 2・PLAN）

公開 [SHELXL マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php) の TWIN は観測強度を各成分の計算強度の比率付き和に当てはめると記述し、LIST 8 は detwin した Fo² を書くと記述する。FMAP 2 に使う双晶成分の分配式は、その記述からは確定できない。

seed 79 の FMAP 2・PLAN 20 で、精密化は 53 項目中 0 基準外。SHELXL の最高・最低・1σ は 0.136・−0.156・0.040、現行計算は 0.131・−0.151・0.039。最高ピークの位置は SHELXL (0.2353, 0.2418, 0.1842)、現行 (0.2287, 0.2496, 0.1938)（約 0.10 Å）。Q の順番と複数の位置・高さも異なる。SHELXL の .lst は Fourier 後 R1 0.0162、228 反射、最高・最低 0.14・−0.16 を記す。

試した仮説（`scripts/dev/probe_twin_map.py` に残る。製品経路には入れていない）: (1) 現行の混合 Fc² による補正、(2) 相手の計算強度の寄与を Fo² から引き主成分比率で割る、(3) 混合強度に対する残差を主成分の Fc² に加える、(4) 係数の σ を主成分比率倍して地図の重みを変える。(2) は 0.174・−0.199・0.053、(3) は 0.130・−0.148・0.039、(4) は 0.133・−0.153・0.039 で、いずれも一致しない。(2)(3) は負の補正強度の扱いが未完成。

持ち主の決定（2026-11-11）で文献（Herbst-Irmer & Sheldrick 1998）の分け方を 1 回だけ試した。主成分比率で割る形は、既存の補正 Fo² × F0² / Fc²_twin と数学的に同じで、上の 0.131 対 0.136、位置の差約 0.10 Å と同じ。割らない形は最高 0.378、最低 −3.516、1σ 0.332 で一致しない。負の Fo² は通常の FMAP 2 と同様に Friedel 対を平均してから 0 に丸める。

**扱い**: FMAP 2・PLAN を受け付ける。地図の行と Q ピークは書く。標準出力と .lst に `**` の警告 1 行（`Twin difference Fourier map, R1 and Q peaks may differ from SHELXL`）で名指す（spec D-89・D-93）。試験: `tests/shelxl/test_inversion_twin.py::test_twin_map_warns_in_listing_and_stdout`。

## 調整外

事前登録（結果を見る前に決めた）: 実データは COD 2020017・2023184、補助に 2023137。合成は P2₁2₁2₁ の seed 181（生成比率 0.2）・193（0.35）。結果は実装の診断や調整に使わない。

DISP の与え方: `takanawa.dev.compare` は DISP の無い入力で SHELXL を ACTA 付きで 1 回回し、CIF の `_atom_type_scat_dispersion_*` から f′・f″ を取って両方の入力に同じ DISP を書く。これは spec §2・§6.3 と decisions の定める回帰比較の方法で、製品には入れない。「ACTA だけ除く」は元の命令を変えないことを意味し、この追加と両立する。

| 入力 | 項目数 | 基準外 | メモ |
|---|---|---|---|
| 合成 seed 181 | 57 | 0 | 10 su は印字精度不足。反射 504、パラメータ 30 |
| 合成 seed 193 | 45 | 0 | 22 su は印字精度不足。反射 1618、パラメータ 30 |
| COD 2020017（Cc、L.S. 32） | 1684 | 568 | 10 su 判定不能。反射 13146、パラメータ 824、restraint 434 は一致。最終 shift/su は SHELXL 0.000、takanawa 0.172（未収束） |
| COD 2023184（P2₁） | 304 | 15 | 40 su 判定不能。反射 1953、パラメータ 167、restraint 4 は一致。最終 shift/su は両方 0.000 |
| COD 2023137（補助） | - | - | `AFIX 7` と双晶の組が未確認のため拒否 |

調整外の実データは 2 件中 0 件、合成は 2 件中 2 件が基準内。

### 2023184 の 15 項目（分類のみ）

すべて y 座標の su で（takanawa が 4〜13% 小さい）、値・U・BASF の値や su の基準外はない（BASF は SHELXL 0.00306(2321)、takanawa の .res は 0.00306）。SHELXL → takanawa（差）は CL1 0.000150 → 0.000131 (−0.000019)、O1 0.000460 → 0.000426 (−0.000034)、O2 0.000480 → 0.000439 (−0.000041)、O3 0.000410 → 0.000391 (−0.000019)、O4 0.000500 → 0.000465 (−0.000035)、N1 0.000560 → 0.000527 (−0.000033)、N2 0.000570 → 0.000535 (−0.000035)、N3 0.000610 → 0.000568 (−0.000042)、C4 0.000670 → 0.000636 (−0.000034)、C5 0.000640 → 0.000604 (−0.000036)、C6 0.000660 → 0.000625 (−0.000035)、C7 0.000660 → 0.000626 (−0.000034)、C8 0.000640 → 0.000614 (−0.000026)、C9 0.000650 → 0.000614 (−0.000036)、C10 0.000690 → 0.000650 (−0.000040)。空間群は P2₁（y 方向に原点が自由）なので、上の I-9 の差として分ける。

### 2020017 の未収束

takanawa の最終の第 32 サイクルは `Mean shift/esd = 0.003 Maximum = 0.172 for tors H55A`、最大の位置変化は H55C の 0.019 Å。第 21〜32 サイクルの最大はすべて tors H55A で、符号を交互に変え、絶対値は 0.161 から 0.172 に増加する。BASF は同じ期間 0.38429 と 0.38430 を交互に動き、shift/su は −0.001 と 0.001。SHELXL は 0.38430(718) に収束。

**対照（TWIN と BASF だけを除いた同じ入力、両方 L.S. 32）**。1685 項目中 854 が基準外（両方とも未収束で、双晶なしのモデルはデータに合わず SHELXL も `Possible inversion twin or centrosymmetric space group` と出す）。SHELXL の最終の最大 shift/su は 0.068（U13 C22）で、第 29〜32 サイクルに 0.055 から 0.068 へ増える。takanawa は 0.189（z Ir1。Cc の原点の方向で、毎サイクル約 3.5% ずつ単調に減る）。

tors H55A の shift/su の絶対値を takanawa の各サイクルで追った（符号は毎サイクル反転する。作業用のプローブで `Refinement._shift_summary` の中の比を記録した。コミットしていない）:

| | 第 3 サイクル | 第 10 | 第 20 | 第 32 |
|---|---|---|---|---|
| 双晶あり（2020017 そのまま） | 0.136 | 0.149 | 0.160 | 0.172 |
| 双晶なし（対照） | 0.239 | 0.058 | 0.006 | 0.000 |

双晶なしでも tors H55A の符号は交互に変わるが、毎サイクル約 0.8 倍に減衰して第 26 サイクルには 0.001 まで落ちる。双晶ありでは減衰せず、絶対値が毎サイクル約 0.001 ずつ増える。したがって「振動はメチルの回転の性質で、減衰しないのは双晶があるときに限る」。ただし 2020017 では SHELXL が収束しており、takanawa だけが収束しない。

**調整用の再現（仮説 2 つ、命令の組を合わせた合成）**。重い原子（Ir の DISP）、HFIX 137、BASF の真値 0.38、極性の空間群を組み合わせた。`scripts/dev/probe_twin_methyl.py`:

1. P2₁、Ir 1 個 + HFIX 137 × 3、3362 反射（d_min 1.1）、seed 11: 両方 40 サイクルで収束（最終 shift/su は SHELXL 0.004、takanawa 0.0）。82 項目中 1 項目が基準外（IR1 y su 5e-05 対 1.1e-05。I-9）。tors の振動は出ない。
2. Cc（2020017 と同じ空間群）、Ir 1 個 + HFIX 137 × 6、1658 反射（d_min 1.3）、seed 21: 両方収束（最終 shift/su 0.0）。171 項目中 8 項目が基準外（上の I-9 と H の名前）。tors の振動は出ない。

どちらも 2020017 のような減衰しない振動は再現しなかった。ほかの要因（13146 反射 824 パラメータで 3 つの tors を同時に精密化、RIGU 434 個、AFIX 43 の多数の riding H、FMAP）は試していない。仮説の上限（2 つ）に達したので、**未解決として記録して先へ進む**。

**2020017 の使い方（レビューで直した書き方）**: 上の「tors H55A の shift/su を各サイクルで追ったこと」と「TWIN と BASF だけを除いた対照を回したこと」は 2020017 そのもので行った。つまり 2020017 は診断に使った。直し（コード）には使っていない。調整外の入力そのものは、結果を見る前に `dcdbe98` で事前登録した。29 では 2020017 を独立した調整外として扱わない（診断済みの実データとして使う）。

## 27a の取り込みと一致

2026-11-11 に 27a の直し（`origin/stage4/exti` の 25e4f91。EXTI のときの重み b·K·m·P、WGHT の提案、Most Disagreeable Reflections、各サイクルの R1 を build の状態で作る、policy の拒否の追加、AFIX の形の当てはめ）を `git merge` で取り込んだ（40471bd）。衝突はなかった。両方の経路が動くことの確かめ:

- 取り込み前（4f266d3）と取り込み後で、双晶の入力 60 余り（調整用の合成、riding、restraint、DAMP、FMAP、explicit な行列、実データ 2020017・2023184・合成の調整外 181・193）の takanawa の .res・.lst・.fcf が日時・メモリ等の変動行を除いてすべてバイト一致（`FMAP` のピークの行を含む）。27a の直しの多くは EXTI があるときの経路（重み、Most Disagreeable Reflections、`_extinction_r1`）で、そうでない直し（policy の AFIX の形、`weighting._data`）も、この入力では出力を変えなかった。サイクルごとの R1 の作り方（`_extinction_r1` の build の状態）は EXTI があるときだけで、双晶の R1 は元から build の状態の `ls.fc_sq`（合成した強度）から作る。SHELXL との比較では R1(Fo>4sig)・R1(all) が 4 桁で一致する。
- 調整用の SHELXL との比べ合わせを取り込み後に回し直した結果、取り込み前と同じ数:

  | 形 | 取り込み前 | 取り込み後 |
  |---|---|---|
  | BASF あり（通常） | 53 項目中 0 | 53 項目中 0 |
  | BASF 省略 | 57 項目中 0 | 57 項目中 0 |
  | DFIX（restraint） | 59 項目中 0 | 59 項目中 0 |
  | DAMP 5 10（seed 80） | 45 項目中 1（S2 U su） | 45 項目中 1 |
  | HFIX 13（riding） | 37 項目中 0 | 37 項目中 0 |
  | HFIX 137（riding） | 34 項目中 0 | 34 項目中 0 |

- 双晶なしの入力は 27a のブランチ（25e4f91）と .res・.lst・.fcf がバイト一致: 合成 seed 79 の LIST 4・LIST 6・DFIX、EXTI の合成（EXTI .02、L.S. 40、LIST 6 あり・なし）、実データ 2333601（.res・.lst）。（0e23126 とも、取り込み前に 3 例でバイト一致を確かめた。）
- EXTI と TWIN・BASF の組はエラーのまま（`TWIN with EXTI is not verified yet`）。このステップでは広げない。

## レビューの指摘の直し（2026-11-12）

Fable 5.2 のレビュー（必須 2、おすすめ 7、意見 5）への対応。`git merge origin/main`（ab54334。22c の一部だけ固定の座標、`_check_partly_fixed`、`site_transform`、spec v1.81）を最初に取り込んだ（e3aa70e）。衝突はなかった（`refine.py` の `self.ls.variable_gradients = ...` は main の側が文脈の行にあっただけで、このブランチの `restraint_variables` / `restraint_variable_gradients` がそのまま残った）。22c の受け付けの規則（`_check_partly_fixed`）と `site_transform` の動きは変えていない。取り込み後に `tests/unit`、`tests/test_blas3_product.py`（2538 passed）と 22c・28a・27a の shelxl の試験を回した。

| 指摘 | 直し | 試験 |
|---|---|---|
| 必須 1 | `_check_twin` が一部だけ固定の aniso U（`TWIN with a partly fixed anisotropic U is not verified yet (S1)`）と一部だけ固定の座標（`TWIN with partly fixed coordinates is not verified yet (C1)`）を拒む。文言は EXTI の形。`Refinement.__init__` の guard に TWIN も入れた（`NotImplementedError: TWIN with linearly constrained or partly fixed U or coordinates is not verified yet`） | `test_twin_policy.py`（`S1 1 .1 .2 .3 11 0.03 0.03 0.03 10.00000 0 0` と別の位置の固定、`C1 1 10.25 0.3 0.4 11 0.03` と y の固定。全部自由の原子は通る）、`test_twin_guards.py`（`Refinement` の guard、実際に線形変換の経路に入る U と座標の 2 形） |
| 必須 2 | BASF の初めの値が 0 ≤ BASF ≤ 1 の外はエラー（`BASF 1.5 outside 0 to 1: a starting value outside the range is not verified yet (step 28b)`）。境界の 0 と 1 は通す。精密化の途中で範囲の外に出るのは今のまま | `test_twin_policy.py`（`1.5`、`-0.2`、`10.3`、`-10.3`、`1.000001`、`-0.000001` を拒否、`0`、`0.0`、`0.3`、`1`、`1.0` を通す） |
| 3 | `Mean shift/esd` の行の `for BASF  1`（空白 2 つ）を `listing.shift_mean_max` の BASF の分岐で作る。name.lst は `for ` のあと 14 桁、端末は 16 桁（時刻が続く）。shelxl の `cmp.lst` の行と端末の出力（`synth79.log`）に合わせた。上の「まとめ」の `for BASF  1` はこの出力のとおり | `test_listing.py`（行全体の一致と、行末の空白を含む長さの試験） |
| 4 | TWIN と CGLS、AFIX 13 と AFIX・HFIX の 33・147 の併用（`TWIN with AFIX 13 and AFIX/HFIX 33/147 is not verified yet`）、`SUMP` の係数が 1 でないもの（`SUMP 0.3 0.05 -1 2`、`SUMP 0.6 0.05 2 2`、`SUMP 0.3 0.05 0.5 2`）をエラーにした。EXTI と同じ扱い（比べていない形はエラー、D-13） | `test_twin_policy.py`（拒否の組と、単独で比べた形が通ること） |
| 9 | FVAR の行が無い .ins で BASF の番号がずれる件。`Refinement` の `_first_extra_number = max(len(ins.fvar), 1) + 1` を BASF の行・EXTI の行・SUMP の BASF の番号（`restraints.compile_sump`）に使う。shelxl はこの入力で BASF の行を 2 番、EXTI の行を 2 番とする（`out/inversion-twin/s28a-fix/fvarless/shelxl/cmp.lst`、`exti_nofvar`）。takanawa は直す前に 1 を書いた | `test_inversion_twin.py::test_basf_number_without_a_fvar_line_agrees_with_shelxl`（比べ合わせ 53 項目で基準外 0、BASF の行の番号と `Mean shift/esd` の行末が両方で同じ。直す前の番号に戻すと落ちることを確かめた）、`test_exti.py::test_extinction_row_number_without_a_fvar_line`（EXTI の行、両方 2。27a の他の試験は変わらず通る） |
| 8 | 調整用に b ≠ 0 の合成を足した（seed 79、比率 0.3、`WGHT 0.05 0.5`）。53 項目で基準外 0（`out/inversion-twin/s28a-fix/wght_b`）。仮説は要らなかった。.res の次の WGHT の提案の行も同じ | `test_inversion_twin.py::test_weighting_with_b_agrees_with_shelxl` |
| 意見 11 | U が下限より下の原子（入力で、または前のサイクルのあとで `_held`）と双晶の組。BLAS-3 の行の `NotImplementedError: twinning with corrections is not verified` ではなく、`Refinement.cycle()` の頭で `ValueError: TWIN with an atom whose U is below the floor of the Debye-Waller exponent (S1, in the input) is not verified yet` にした（原子の名前と入力・サイクルの別を示す）。`cycle()` の外（最後の `evaluate()`）は変えていない。policy では事前に拒めない（下限は d_min で決まる）。行の中の `NotImplementedError` は二重の守りとして残す | `test_twin_guards.py`（S1 の U を −0.2 にした合成で、`_held` があり、`cycle()` が名前つきで止まる。普通の双晶は 1 サイクル回る） |
| 意見 12 | 非 strict の経路（`job.refine_files(strict=False)`）が TWIN の行列を見ずに反転を作っていた。`policy.is_inversion_twin(words)` を作って policy と job の両方が使い、反転以外の行列、n ≠ 2、複数の TWIN は `ValueError: TWIN: only the inversion twin with two components is verified` | `test_twin_guards.py`（`TWIN 1 0 0 0 1 0 0 0 1` ほか 4 形。strict=True は `Refused`） |

**直す前（7a03adc）との出力の比べ**（`out/inversion-twin/pre28fix/parity.log`。調整外の実データと合成を除く、これまでの双晶の入力 21 件の takanawa の .res・.lst・.fcf を、直す前と今で比べた）: 111 ファイルがバイト一致（時刻・メモリの行を除く）。違うのは、`Mean shift/esd` の行の `for BASF 1` → `for BASF  1`（26 の .lst。意見 3 の直し）と、今回足した FVAR の行が無い入力（BASF の番号が 1 → 2、SUMP の入力は直す前は `SUMP requires a defined FVAR number above 1` のエラー）だけ。これまでの入力で今回の拒否に当たったものは無い（新しい拒否が過去の比べ合わせの入力を落とさない）。22c を取り込んだことによる出力の差もない。

**記録だけ（コードは変えない）**:

- 意見 10: `compare.py` の BASF の su は最後の `ls.covariance_matrix()` から取る。.lst に印字するのは最後のサイクルの行列の su。DAMP があるとき、比べている su と印字している su が違いうる。EXTI の比べ方も同じ作り。比べ合わせの基準外は DAMP の 1 項目（印字の桁の境目）だけで、害は見えていないので直していない。
- 意見 13: HFIX 137・147 の初めの torsion の探索（`torsion.place`）は双晶を考えていない。双晶でない Fc と入力の osf で探している。調整用の比べ合わせ（HFIX 137 の 34 項目、147 の 32 項目、Cc + Ir + HFIX 137 の 171 項目）は一致していて害は見えない。初めの torsion は最小二乗で精密化されるので、収束した値には響かないはず（確かめてはいない）。29 の点検で、探索が双晶の強度を見ない形を入れるなら確かめる。
- 意見 14: .lst のパラメータの表に OSF の行が無い。shelxl の表は `1 … OSF` の行から始まる（`compare-refined/shelxl/cmp.lst:142`）。takanawa の表は BASF の行（番号 2）だけが出る。27a の EXTI の行から続いている作り（27a の findings にも同じ記録）なので、差の記録だけにして L のステップに回す。
- おすすめ 7: shelxl の双晶の .lst には `Reflection statistics for twin component 1 only (TWST 1 set)` の見出しの節がある（`compare-refined/shelxl/cmp.lst:110`。続く行は `Number of data for d > 1.000A (CIF: max) and d > 0.833A (CIF: full)`、`Unique reflections found/possible (point group)`、`(Laue group)`、`Unique Friedel pairs found/possible`）。takanawa の双晶の .lst にはこの節が無い（main にもまだ無い。非双晶の .lst の `Unique reflections found …` の節も今の takanawa は書かないので、L のステップでその節を作るときに、双晶のときは見出しを `Reflection statistics for twin component 1 only (TWST 1 set)` にする）。.lst の節は省かない（D-93）ので、L のステップで落とさないように、ここに記録しておく。

## spec の文案（D-103）

spec は触っていない（オーケストレーターが入れる）。文案:

**§5 命令の表**。今の `| SWAT, TWIN, BASF | エラー | [段階 4]（前に出す、D-91） |` を、次の 2 行にする:

> | SWAT | エラー | [段階 4]（前に出す、D-91） |
> | TWIN, BASF | 反転双晶を確かめた形だけ精密化する（`TWIN` 単独、または `TWIN -1 0 0 0 -1 0 0 0 -1 [2]`）。Fc² は (1−x)Fc²(h)+x·Fc²(−h)（x は BASF）。BASF は 0 個（0.5 に固定、パラメータに入れない）または 1 個（初めの値は 0 ≤ BASF ≤ 1。独立パラメータ 1 個、su あり。精密化の途中で範囲の外に出るのはそのまま）。非中心対称（LATT が負）、`MERG 2`、`L.S.` 1 以上。受け付ける組: DFIX・DANG・SADI・ISOR・EADP・FLAT・SIMU・DELU・RIGU、DAMP、占有率の自由変数、`SUMP c σ 1 2`（係数 1 で BASF を番号 2 で参照。FVAR は 1 つだけ）、HFIX の 13・23・33・43・93・137・147 と同じ番号の AFIX（どれも単独。AFIX 13 と 33・147 の併用はエラー）、`FMAP 2`・`PLAN`（差フーリエは shelxl と数 % 違うため警告）。エラー: 反転以外の行列、n ≠ 2、複数の TWIN・BASF、BASF の数が合わないとき（shelxl と同じ `WRONG NUMBER OF BASF COEFFICIENTS FOR TWIN`）、TWIN なしの BASF、BASF の初めの値が 0〜1 の外（28b）、中心対称、`L.S. 0`、`MERG` が 2 以外、EXTI・SWAT・EXYZ・SAME・CHIV・XNPD・CGLS との組、座標・U の自由変数、一部だけ固定の aniso U と座標、係数が 1 でない SUMP、複数成分（28b）、TWST、HKLF 5。重みは §8.2（P は双晶の合成 Fc²）。.res・.lst・.fcf は §9 | [済]（step 28a、確かめた形だけ） |

**§9.1 .res**: `TWIN` の行を入力のまま残し、`WGHT` → `BASF`（`BASF%10.5f`）→ `FVAR` の順に書く。BASF を精密化しない（書いていない）ときは BASF の行を書かない。

**§9.3 .lst**: パラメータ数に BASF を数える。サイクルごとのパラメータの表に BASF の行（番号は FVAR の数 + 1。FVAR の行が無い .ins は OSF が 1 番なので 2 番。`%6d%12.5f%12.5f%10.3f   BASF  1 `）。`Mean shift/esd` の行の最大の shift が BASF のときは `for BASF  1`（BASF と番号の間は空白 2 つ。name.lst は 14 桁、端末は 16 桁で時刻が続く）。

**§9.4 .fcf**: LIST 4・6 の Fc² は双晶の合成値 (1−x)Fc²(h)+x·Fc²(−h)。LIST 6 の Fo² は K で割った値。

**BASF の範囲（§5 の行に含む）**: 初めの値が 0 ≤ BASF ≤ 1 の外は 28b でエラーを外す。`BASF 10.3` を shelxl が「10 + 0.3 の固定」と読むのか、そのまま読むのかを 28b で確かめる。

**I-9 への追記**: 「反転双晶（TWIN・BASF、step 28a）の極性空間群（P2₁、Cc）でも、双晶なしの対照と同じ向きと大きさの差が出る。COD 2023184（P2₁）の y の su は takanawa が 4〜13% 小さい（15 項目）。Cc + Ir（重い原子 1 個が su を支配する合成）では、極性の方向の IR1 の su が約 4 倍（約 −76%、shelxl 0.0013 Å、takanawa 0.0003 Å。双晶なしの対照も同じ）違い、上の数 %〜20%（EXTI では 1〜35%）の外にある。持ち主が「無視して良いレベル」として受け付けた（2026-11-11）。エラーにも新しい警告にもしない。」

**既知の違い（§13 の I か、D-103 の本文）**:

- 双晶の差フーリエ（FMAP 2・PLAN）: 最高ピークの位置が約 0.10 Å、高さが数 %（0.131 対 0.136）違う。Q の順番と複数の位置・高さも違う。`**` の警告 1 行を出す（D-89・D-93）。
- Flack・Parsons の行は書かない（shelxl も双晶では書かない。一般の出力条件は L-5）。
- DAMP の印字の桁の境目の 1 項目（DAMP 5 10）。
- 極性空間群の原点の固定の差（I-9）。
- `Reflection statistics for twin component 1 only (TWST 1 set)` の節と、パラメータの表の OSF の行が .lst に無い（L のステップ）。
- COD 2020017 で takanawa の tors H55A が減衰しない振動をして収束しない（shelxl は収束）。原因は分かっていない（step 29）。

**決定の行（D-103）**: 「反転双晶の TWIN/BASF を確かめた形だけ精密化する。smtbx の `twin_component` を使い、BLAS-3 の行は反転双晶の行（(1−x)·∂I(h) + x·∂I(−h) と BASF の列 I(−h) − I(h)）を自前で作る。BASF を書かないときは 0.5 に固定する。比べていない組と、BASF の初めの値が 0〜1 の外はエラー（28b で外す）。極性空間群の差は I-9。差フーリエは警告つきで受け付ける（持ち主、2026-11-11）。調整外の合成 2/2 は基準内。実データ 2020017 は takanawa が収束せず、2023184 は I-9 の差。2020017 は診断に使ったので 29 では独立した調整外にしない。」

## 試験

- 単体: `tests/unit/test_twin_normal_eqns.py`（反転双晶の正規方程式を native の smtbx と比べる、固定と精密化）、`tests/unit/test_twin_policy.py`（受け付ける形と拒否する形。レビューの直しで BASF の範囲、一部だけ固定の U・座標、CGLS、AFIX 13 の併用、SUMP の係数を足した）、`tests/unit/test_twin_guards.py`（`Refinement` と `job` の止まり方）、`tests/unit/test_listing.py`（`for BASF  1` の行）、`tests/unit/test_write_res.py`（BASF の書式）、`tests/unit/test_fourier_data.py`。
- SHELXL: `tests/shelxl/test_inversion_twin.py`（refined・fixed・sump・dfix の精密化の比べ合わせ、LIST 4・6 の .fcf、FMAP の警告。レビューの直しで b ≠ 0 の重みと、FVAR の行が無い入力の BASF の番号を足した）、`tests/shelxl/test_exti.py::test_extinction_row_number_without_a_fvar_line`。
- 全体の試験（`PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`、27a の取り込み後）: 1 回目は 3960 件中 3 件が失敗（3957 passed、18 skipped、527 deselected、2 xfailed、40 分 18 秒）。どれも 28a の変更による古い試験: (1) `tests/test_blas3_product.py::test_refuses_twin_components[merohedral law]` は反転双晶を BLAS-3 が拒否することを期待していた。反転双晶の行を足したので、反転以外の行列を拒否する試験に直した。(2) `tests/unit/test_dev.py::test_parameter_u11_is_judged_with_the_unrounded_takanawa_value` の 2 件は、比較器が `refinement.twin_components` を読むようにした（BASF の比較）ので、代わりの refinement に属性がなく落ちた。`compare._parameters` で `getattr(..., "twin_components", ())` にした。直した後の 2 回目は **3960 passed、0 failed**（18 skipped、527 deselected、2 xfailed、40 分 27 秒）。

## 次にすること

- 2020017 の tors H55A の減衰しない振動の原因（双晶のときだけ起きる）。調整用の合成では再現していない。調整外の実データなので、これ以上の診断や調整はしない（tors H55A の追跡と、TWIN を外した対照は済んでいて、29 では独立した調整外として扱わない）。別の調整用の入力（多数の riding H、RIGU、AFIX 43 を組み合わせた大きな合成）で作れるなら、そこで調べる。
- 極性空間群の原点の固定（I-9）。重い原子 1 個が su を支配する形では差が su で約 4 倍になる（Cc + Ir の合成。持ち主が受け付けた。spec I-9 への追記は「spec の文案」）。
- `Reflection statistics for twin component 1 only (TWST 1 set)` の節と、パラメータの表の OSF の行（L のステップ）。
- 比較器の BASF の su を印字する su と同じ行列から取る（意見 10。DAMP のとき）。
- BASF の初めの値が 0〜1 の外（28b）。
- HFIX 137 の H の名前の入れ替わり（双晶と無関係）。
- Flack・Parsons の出力条件（L-5）。
- 複数成分（28b）、EXTI・SWAT と TWIN の組、中心対称の空間群の反転双晶、TWST と HKLF 5。

## main の取り込み（2026-11-11、bc5e26c）

`git merge origin/main`（063fc37）。27a の追加（非中心対称の EXTI、L.S. 0 と EXTI の組、`Refinement.fcf_scale()`、`statistics_at_osf` と `fourier.one_pass_scale` の重みの m、`policy.is_osf_one`）、22b（負の PART）、23（AFIX の形の当てはめ）が入った。衝突は `refine.py` の `Refinement.__init__` の 1 か所だけ（28a の `twin_components` と main の `k_res` の属性の追加）で、両方を残した。`policy.py` は自動で合い、EXTI と TWIN・BASF の組は `_check_twin` の `TWIN with EXTI is not verified yet` でエラーのまま、TWIN は L.S. 1 以上を要求する（L.S. 0 と TWIN の組は 28a のまま）ので、双晶の経路は `fcf_scale()` で `ls.scale_factor()`、`b_multipliers` で 1 になり前と変わらない。
- 取り込み後の SHELXL との比べ合わせ（`out/inversion-twin/mainmerge/`）: 通常 53 項目中 0、BASF 省略 57 中 0、DFIX 59 中 0、DAMP 5 10（seed 80）45 中 1（S2 U su。取り込み前と同じ）、HFIX 13 が 37 中 0、HFIX 137 が 34 中 0。取り込み前の数（上の表）と同じ。
- `tests/shelxl/test_inversion_twin.py`、`test_twin_policy.py`、`test_twin_normal_eqns.py`、`test_policy.py` は 317 passed、`tests/shelxl/test_exti.py` と `test_exti_weights.py` は 26 passed。全体の試験は **3968 passed、0 failed**（18 skipped、527 deselected、2 xfailed、40 分 37 秒）。

## main の取り込み（2026-11-12、e3aa70e）

`git merge origin/main`（ab54334。22c の一部だけ固定の座標、spec v1.81、D-92）。衝突なし。`refine.py` では 22c の `_has_linear_site`、`_fixed_sites`、`site_transform`、`_verify_parameter_relations` の固定座標の検査が入り、28a の `restraint_variables` / `restraint_variable_gradients`（`self.ls.variable_values = self.restraint_variables`）はそのまま残った。22c の受け付けの規則（`policy._check_partly_fixed`）は変えていない。TWIN と一部だけ固定の座標の組は、28a の `_check_twin` と `Refinement.__init__` の guard で拒む（必須 1）。
- 取り込み直後の確かめ: `tests/unit`、`tests/shelxl/test_inversion_twin.py`、`test_exti.py`、`test_partly_fixed_shelxl.py`（22c の shelxl の比べ合わせ）、`test_linear_u_shelxl.py`、`test_sump.py` は通った（直しを入れたあとの shelxl の試験は 88 passed、1 xfailed、290 秒）。
- 22c を取り込んだ側で、双晶の出力は変わらない: 上の「直す前（7a03adc）との出力の比べ」。

## main の取り込み（2026-11-12、41ed55e。step L-3）

オーケストレーターの指示で、全体の試験の前にもう一度 `git merge origin/main`（868a62a。step L-3 の結合表と BOND の表、spec v1.82、D-102）。衝突なし。入ったのは `src/takanawa/bond_listing.py`（新規）、`job.py` の結合表の部分と `_final` の `_bond_tables`、`policy.py` の `WARN` から `BOND` を外した 1 行、試験で、`listing.py` と `refine.py` は変わっていない。L-3 の側の .lst の節の順（結合表 → BOND の表 → FMAP・GRID → merged R1）と警告の条件は変えていない。28a の `job.py`（TWIN・BASF、`basf_row`、差フーリエの警告）とは別の場所なので、両方がそのまま残った。
- 取り込み直後の `tests/unit` と `tests/test_blas3_product.py` は 2577 passed。
- **TWIN と BOND の組（28a では比べていなかった）**: L-3 の `bond_lines` は `refinement.build_covariance()` と `refinement.ls.covariance_matrix()` から長さと角度の su を作るので、双晶のときは BASF の列を含む共分散から作る。seed 79 の双晶に `BOND` を足して shelxl と比べた（`out/inversion-twin/s28a-fix/bond_twin`）。表の行・値・su は、双晶を外した対照（`bond_untwinned`）と同じ種類の差だけだった: 最後の桁の丸め（値は 1.8890 対 1.8889 など、差が su の約 0.02 倍以下。su は `(0.20)` 対 `(0.19)` のように最後の桁 1 つ）と対称操作の番号（`O2_$6` 対 `O2_$10` など。この合成は乱数の座標でほぼ等距離の接触が多い。L-3 の「symmetry operator numbering not verified」の警告の対象で、双晶と無関係）。双晶で新しく出る差はない。policy は変えていない（TWIN と BOND の組は受け付けたまま。L-3 の BOND の比べ合わせの基準を双晶の入力に広げる試験は足していない）。

## 全体の試験（レビューの直しと 2 回の main の取り込みのあと、2026-11-12）

`PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`（41ed55e、L-3 取り込み後の版）: **4176 passed、0 failed**（18 skipped、527 deselected、2 xfailed、43 分 28 秒）。失敗はなく、直しは要らなかった。22c を取り込んだ版（e3aa70e）では、直しを入れる前後の部分の試験（`tests/unit` と `tests/test_blas3_product.py` が 2538 passed、22c・28a・27a・SUMP・線形 U の shelxl の試験が 88 passed、1 xfailed）を回した。L-3 を取り込む前に回していた全体の試験は、指示で途中で止めた（19%、失敗なし）。
