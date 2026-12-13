# 標準出力と .lst の、GUI が読む行（1-1、2026-10-12 から改訂）

spec §9.2、§9.3 の行（GUI が拾う行を含む。基準は shelxl の出力。D-90）を shelxl 2025/1 の出力と並べて確かめた。実装は `src/takanawa/listing.py`（書式）、`refine.py`（値）、`fourier_data.py`（Fourier 用のデータと R1）、`reflections.py`（反射の処理）、`job.py`（順番）。比べ合わせは `takanawa.dev.listing_check`（`env/bin/python -m takanawa.dev.listing_check tests/data/cod/<n>.cif`）と `tests/shelxl/test_listing_compare.py`。

## 書式（shelxl の出力から）

桁は shelxl の出力どおり（単体テスト `tests/unit/test_listing.py` が、shelxl の行をそのまま期待値にして確かめている）。

| 行 | 書式 |
|---|---|
| 実行 | ` Running %2d threads on %2d processors` |
| 反射 | ` Data:%8d unique,%7d suppressed   R(int) = %6.4f   R(sigma) = %6.4f` |
| サイクル | ` wR2 = %7.4f before cycle %3d for %7d data and %6d / %6d parameters` |
| GooF | ` GooF = S = %9.3f;     Restrained GooF = %10.3f for %7d restraints` |
| 最大シフト | ` Mean shift/esd =%8.3f  Maximum =%10.3f for <16 桁>at <時刻>`（.lst は `at` より後を書かない） |
| 最大の動き | ` Max. shift =%6.3f A for <原子>        Max. dU =%6.3f for <原子>` |
| 最後 | ` wR2 = %6.4f, GooF = S = %5.3f, Restrained GooF = %5.3f for all data` |
| R1 | ` R1 = %6.4f for %d Fo > 4sig(Fo) and %6.4f for all %d data` |
| Fourier 用の R1 | ` R1 = %7.4f for %6d unique reflections after merging for Fourier` |
| 表（.lst） | ヘッダは完全一致で見つける行（`listing.WORST_HEADER`、shelxl と同じ）、行は `%6d%4d%4d%14.2f%14.2f%11.2f%12.3f%11.2f` |
| 題名 | ` Final Structure Factor Calculation for  <TITL>`（.lst のみ） |
| 完了 | ` +  %-14sfinished at %s   Total elapsed time:%10.2f secs  +`（.ins と .hkl を開けたときだけ） |

- 16 桁の欄（パラメータと原子）は、座標（x、y、z）が `%3s  `、それ以外が `%4s `、原子名は 11 桁に詰める。`tors H3A`、`U11 Ag1`、` OSF`、`FVAR  2` の形を確かめた（FVAR は .lst のパラメータ表の書き方に合わせた。シフトの行での FVAR はまだ見ていない）。
- `Max. shift` の原子名の後の空白は、原子名によらず 8 個（確かめた例の多くで）。例外: `O1B"^b` は 7 個（一つだけ、名前の規則は未確認）。
- PART の原子は名前に PART の文字を付ける（`O2B^b` は PART 2、`O2A^a` は PART 1）。
- shelxl の .lst の説明文（`Error/esd is calculated …`、`Weight = …`、`Friedel opposites merged` など）は写していない（AGENTS.md）。
- 完了の箱: shelxl は、知らない命令（FOOB）のときは箱を出すが、.ins や .hkl が無いときは出さない（三つの場合を shelxl で回して確かめた）。takanawa も同じにした。

## 値の確かめ

| 行 | probe（合成） | 1573263（中心対称） | 2244206（非中心、P2₁2₁2₁） | 2244034（P1、極性） |
|---|---|---|---|---|
| 書式（layout） | 一致 | 一致 | 一致 | 一致 |
| Data（unique、R(int)、R(sigma)） | 一致（OMIT なし） | 一致 | 一致 | 一致 |
| 最後の wR2、GooF、R1 | 一致（wR2 は I-1、既知） | 一致 | 一致 | 一致 |
| Fourier 用の R1 | 一致（0.0489） | 一致（0.0359） | 一致（0.0362） | 一致（0.0330） |
| restraint の数、Restrained GooF | 一致（0） | 一致（0） | 一致（0） | 一致（3） |
| Most Disagreeable（50 行） | 同じ反射、同じ値 | 同じ反射、同じ値 | 同じ反射、同じ値（対称で同じ反射は同じとみなす） | 同じ反射、値は許容差内 |

OMIT h k l の入力（probe に `SHEL 99 0.9`、`OMIT 3 1 0`、`OMIT 6 3 0`）: shelxl は ` Data:    1861 unique,      0 suppressed` と ` 800 rejected`（SHEL の 798 と OMIT の 2）。takanawa も同じ。1573263 で、OMIT h k l の 2 反射（等価な反射を含む）を入れても一致する（R(int)、R(sigma) を含む）。

## Fourier 用の R1 と Fo'（I-22 の解決）

shelxl は、Fourier の計算と LIST 6 の .fcf で、異常分散の寄与を Fo から取り除いている（LIST 4 は取り除かない: Fo² と |F|² を f' と f'' を含んだまま書く。レビュー P7、`fcf.md` §2）:

    Fo'^2 = Fo^2 / k * |F0|^2 / |F|^2

k は尺度（Fo^2 ≒ k|F|^2）、F は f' と f'' を含む構造因子、F0 は f'' だけを 0 にした構造因子。非中心対称では、Friedel 類（cctbx の asu で対をまとめる）ごとに Fo'^2 を平均する。重みは SHELX の等価反射の平均と同じ（Fo^2 > 3σ なら Fo^2/σ^2、そうでなければ 3/σ）。σ' = (Σ 1/σ^2)^(-1/2)。平均のあと負の値は 0 にする。R1 = Σ|Fo' − |F0|| / Σ Fo'（Fo' = sqrt(Fo'^2)）。実装は `fourier_data.build()`。

この規則で、probe、1573263、2244206、2244034 の R1 が shelxl と一致した。以前の「規則が分からない」（中心対称で 0.0007 ずれ、.fcf の F² が入力と合わない反射が probe で 2661 中 166）は、この補正で説明がつく: 弱い反射では |F0|^2/|F|^2 が 1 から大きくずれる（f'' の虚部が効く）。

## su の倍率と逆行列（1-1 の改訂）

- シフト/su の分母は、shelxl が表示する su（su_scale 倍）。非中心対称の 2244206 では倍率 1.348。最初のサイクルの Maximum は、倍率なしで −0.019、倍率ありで −0.014 になり、shelxl の −0.011 に近づいた。残りの差は途中のサイクルの経路の差（中心対称の probe でも、倍率に関係なく最初のサイクルの Mean が 0.723 対 0.562 ずれる）。
- smtbx の `covariance_matrix()` は呼ぶたびに逆行列を求める（1528 パラメータで約 1.5 秒）。サイクルの中で 1 回だけ求め、solver のシフトと一緒に使う（`refine._OnceInverted`）。2333601 の 2 サイクルは 27.8 秒から 25.6 秒。

## パラメータの名前（tors、FVAR）

- 独立パラメータの名前は、Jacobian の行で最も重い完全なパラメータの名前（x、y、z、U11…、U、occ）。
- 回転する四面体の基（AFIX 137、147 など。`rotating` で判定）の捩れは `tors <最初の H>`。AFIX 147（OH）は、わざと 60° ずらした出発点で確かめた: shelxl も takanawa も `tors H9`。
- 自由変数の占有率は `FVAR  <n>`（.lst の表の書き方）。

## 表（most disagreeable）の比べ方

- 表は、ヘッダの次の空行の次から、次の空行（または終わり）までを行とする。行は 8 つの数で、`*` の印が付いた行は印を除いて 8 つ。8 つに読めない行は表を終えず飛ばさず、比べの失敗として名指す（D-90、下の「表の読み方」）。
- `*` の印は比べる（片方だけ印の行は失敗）。
- 比べるのは対称で同じ反射（cctbx の asu を anomalous で求めた添字）。値の許容差は、表が最後のモデルから出ること（パラメータの一致は 0.05 su）に合わせた: Fo²・Fc² は相対 0.6%、Error/esd は 0.03 か相対 1%、Fc/Fc(max) は 0.0015、d は 0.005。
- 2244034 で Fc² が 0.5% ずれるのは、AFIX 23 の N–H 距離（spec 1-6）が弱い反射の Fc に効くため。2243994（AFIX 13 の N–H）も同様で、上位 50 行の境目で入れ替わりがある。
- 残る差（I-23、未対応）: 対称で同じ反射のどの添字を表に出すか。2244206 では shelxl が (−7,2,15)、takanawa が (−7,−2,−15) を出す（値は同じ）。shelxl の選び方（入力の添字か）は未確認。

## 残った差と未対応

1. **I-23**: 表の代表の添字（上の通り）。値には影響しない。
2. **I-24**: Mean shift/esd は OSF を含まない（smtbx は尺度を分けて解き、OSF の shift/su を出せない）。shelxl は含む。
3. **Highest peak、Deepest hole**（1-5、FMAP）、**Flack x**（段階 4）、**Disagreeable restraints**（段階 2）は、まだ書いていない。書式は `listing.peak()` と単体テストにある。
4. **途中のサイクル**の値（wR2、GooF、シフト）は shelxl と一致しない（spec §2 で合わせない）。収束後の値は一致する。
5. **Max. dU の riding H の除外**は、shelxl の出力で riding H の名前が Max. dU に出ないことから決めた（値の定義は途中のサイクルでは確かめられていない）。

## 作業の途中で見つけたこと

- smtbx の `covariance_matrix_and_annotations()` は 73 個（全パラメータ）、`step()` は 64 個（独立）。独立の順番の名前は、`jacobian_transpose_matching_grad_fc().as_dense_matrix()` の行から取った。
- 2333601（CCDC、ローカルのみ）の入力に ACTA と SAME があり、方針どおり止まる。ACTA と SAME を外して、smtbx の restraint（437 本）の経路で行を出すことを確かめた（例外なし）。restraint 付きの GooF は `ls.restrained_goof()` の値（段階 2 まで暫定）。

## 表の読み方（D-90、issue takanawa_private#7）

### shelxl の表の形（out/ の shelxl の .lst で確かめた）

- ヘッダ（`listing.WORST_HEADER`）の次は空行で、表の行はその次から。
- 表は空行で終わる。out/ にあるヘッダが完全一致する表 28426 個は、全部この形で、ファイルの終わりで切れたものは無かった。
- 行は 8 つの数: h k l（`%6d%4d%4d`）、Fo²・Fc²（`%14.2f`）、Error/esd（`%11.2f`）、Fc/Fc(max)（`%12.3f`）、d（`%11.2f`）。
- `*` の行は、out/ の 15 個の .lst に 200 行あった。`*` は全部、行の列 2（0 から数えて 1）に付き、h の欄の先頭 2 文字が ` *` に替わる（`   1` が ` * 1`、`  -1` が ` *  -1`）。その行は 9 つの語になる。Fc² は 200 行とも正（|Fc²| を書く形）、Fo² は 20 行で負。h が 3 桁の負の数のときは、`*` が h に続いて ` *-100` になる形を読めるようにしたが、shelxl の出力では確かめていない。
- 15 個のうち、shelxl の出力と分かったのは 5 個（`differential-stage2/shelxl/unsupported-012`、`stage4-survey/boundaries/p1_over_one`、`stage4-survey/boundaries/noncent_over_one`、`fix29k/runs/shelxl/a1-100`、`fix29k/rerun/shelxl/s74-100`。どれも `restraint framework survey` などの合成の入力）。残りは、どちらの出力か確かめていない。
- COD の入力（`out/cod/1573263/shelxl`）の表には `*` の行が無かった。`OMIT 1 5 2`（表の 1 行目の反射）を入れた shelxl の 1 回の run（`out/i7/star-1573263`）では、その反射は表から消えるだけで、`*` の行は出ず、表は 50 行のままだった。`*` の出る条件は、ここでは確かめていない（spec の「suppressed or used for Rfree」）。
- 同じ入力の shelxl と takanawa で、`*` の反射は一致した（`fix29k` の a1-100 は (−1, 2, 6)、s74-100 は (0, 8, 5)）。その 2 つは、Fc² が負になる双晶の反射で、takanawa が `*` を付ける場合（`listing.worst_row`、`tests/unit/test_negative_fc_squared.py`）と同じ。

### 旧い読み方の誤り

- `_table` は、`*` の行の先頭の `*` を数に直せずに `ValueError` となり、黙って飛ばしていた。上の a1-100 と s74-100 では、shelxl も takanawa も、50 行のうち 49 行しか読まれていなかった。今は 50 行を読む。
- 8 語でも数に直せない行は、飛ばされていた（比べの失敗として見えなかった）。

### 新しい読み方（`listing_check._table`、`_row`）

- ヘッダの次の空行を飛ばし、空行（または終わり）で表を終える。
- 行の先頭が ` *` なら、その 2 文字を除いた残りを読む。残りが 8 つの語で、h k l は整数、他は実数なら、表の行。
- 行でないもの（語の数が違う、数に直せない、数が続いて書かれている）は、表を終えず、飛ばさず、`Report.unreadable` に入れて失敗にする。表示は「`shelxl's table, line N, is not a row of 8 numbers: '…'`」（`takanawa's table` も同じ形）。
- `*` の印は `compare_tables` で比べる。片方だけに印がある行は失敗（「`starred True/False`」）。
- 単体試験は `tests/unit/test_listing_table_read.py`（COD 1573263 の表の行、`*` の行は上の形で作る、読めない行、印の比べ）。

### 試験の結果

- 単体（`tests/unit`、shelxl を使わない）: 3645 passed（新しい試験 9 件を含む）、failed 0。
- 既定の全体（`pytest -q`、`SHELXL_MEM=2g`、shelxl との比べ合わせを含む。`-m slow` は除く）: 5605 passed、18 skipped、2 xfailed、failed 0（3759 秒）。`*` の印の比べは、既存の shelxl との比べ合わせを落とさなかった。skip の 18 件の理由は確かめていない。

### GUI の読み方（参考。基準にしない。D-90）

- ShelXle 1.0.1882 の `Window::worstReflections`（`window.cpp:3473–3488`）は、見出しを完全一致で探し、その次の空行の次から 8 語の行を読み、8 語でない行で止める。`*` の行は 9 語なので、GUI の一覧は最初の `*` の行で止まる。

## 公式 ShelXle 1.0.1882 が拾う行（参照だけ、D-90）

ソースは `shelxle-1.0.1882` の読みだけで、ビルドも実行もしない。`ファイル:行` と拾う語で示す。(a) は spec の節、(b) は takanawa が shelxl と同じ形で書くか、(c) は shelxl と比べている道具・試験。`listfile.cpp:374` の `fillListFileData` が標準出力と .lst の行を読み、`window.cpp` の表と `fourxle.cpp`・`fcvsfo.cpp` が .fcf を読む。

| 拾う行（拾う語） | ShelXle の場所 | 出る所 | (a) | (b) | (c) |
|---|---|---|---|---|---|
| `Running n threads on n processors`（語 1、4。`\d` は 1 桁） | listfile.cpp:925 | 標準出力 | §9.2 | 書く。2 桁の数は GUI が拾わない（抜け C） | listing_check `running`（layout）、listing_basics_check |
| `Command line parameters:`（行） | listfile.cpp:943 | 標準出力・.lst | §9.3（L-6a） | 書く | listing_format_check（`command`） |
| `Version n/n`（`Version\s+\d+/\d+`） | listfile.cpp:867 | 標準出力・.lst（枠） | §9.3（L-6a） | 書く。版 `0.0.1` は `/` が無く拾われない（抜け B） | 比べていない |
| `Data:` の行、`R(int)`・`R(sigma)` の次の語 | listfile.cpp:982 | 標準出力・.lst | §9.2、§9.3 | 書く | listing_check `data`、listing_reflections_check |
| `wR2 = … before cycle … for … data and … / … parameters`（語 2, 5, 7, 10, 12） | listfile.cpp:953 | 標準出力 | §9.2 | 書く | listing_check `cycle wR2`（最後のサイクルは印字の雑音内） |
| `GooF = S = …; Restrained GooF = … for … restraints`（語 4, 8, 10） | listfile.cpp:1009 | 標準出力 | §9.2 | 書く | listing_check `cycle GooF`（最後のサイクルの値） |
| `Mean shift/esd = … Maximum = … for … at …`（語 3, 6、`for` と `at` の間） | listfile.cpp:1051 | 標準出力 | §9.2（OSF を含む。D-120） | 書く | listing_check `cycle mean shift`（layout）、listing_atoms_check |
| `Max. shift = … A for … Max. dU = … for …`（語 3, 6、dU） | listfile.cpp:1074 | 標準出力 | §9.2 | 書く | listing_check `cycle max shift`（layout）、listing_atoms_check |
| `wR2 = …, GooF = S = …, Restrained GooF = … for all data`（wR2 だけ読む。GooF は listfile.cpp:388 で外れている） | listfile.cpp:1153 | 標準出力・.lst | §9.2 | 書く | listing_check `final wR2`（GUI が読まない GooF も比べる） |
| `R1 = … for … Fo > 4sig(Fo) and … for all … data`（語 2、4、12） | listfile.cpp:1123 | 標準出力・.lst | §9.2 | 書く | listing_check `final R1`（D-53） |
| `R1 = … for … unique reflections after merging for Fourier`（語 2） | listfile.cpp:1140 | 標準出力・.lst | §9.2 | 書く | listing_check `R1 after merging` |
| `Unique reflections found / possible (Laue group)`（語 5。full は語 6） | listfile.cpp:882, 893, 903, 914 | .lst（反射の統計） | §9.3（L-6b） | 書く | listing_reflections_check（`Laue group`） |
| `Max. 2-theta = …`（`theta` の次） | listfile.cpp:858、282 | 標準出力・.lst | §9.3（L-6b） | 書く | listing_reflections_check（`2-theta`）、test_listing_reflections_compare.py |
| `Highest peak … at … [ d A from atom ]`（語 2、4–6、括弧の中の語 0、3。6 語以上） | listfile.cpp:1164 | 標準出力・.lst | §9.2、§2 | 書く | listing_check `highest peak`（layout）、fourier_check、test_fourier_compare.py |
| `Deepest hole …`（同じ形。12 語以上） | listfile.cpp:1188 | 標準出力・.lst | §9.2、§2 | 書く | listing_check `deepest hole`（layout）、fourier_check |
| `Flack x = … by classical fit to all intensities`（語 3） | listfile.cpp:1212 | 標準出力 | §9.2、D-107 | 書く | listing_check `Flack x`（x と su） |
| `Flack x = … selected quotients (Parsons' method)` と続きの `… Parsons' method`（語 3、語 0） | listfile.cpp:1212 | 標準出力 | §9.2・§9.3 の 5（D-145） | 書く（0.3.0 から。一般の双晶と HKLF 5 は名指す） | listing_check `Parsons x` |
| `finished at … Total elapsed time: … secs`（`time:` の次） | listfile.cpp:1241 | 標準出力・.lst | §9.2 | 書く | listing_check `total elapsed`（layout） |
| `**` を含む行（警告）、`CANNOT OPEN FILE` | listfile.cpp:1110、window.cpp:2555 | 標準出力・.lst | §9.2、§5 | 書く（CANNOT OPEN FILE は job.py:1969） | `**` は listing_basics_check、listing_format_check、test_warning_split.py。CANNOT OPEN FILE は比べていない（抜け D） |
| ` Final Structure Factor …`（最後の構造因子の印） | listfile.cpp:89 | .lst | §9.3 | 書く | listing_check `final structure factor`（layout） |
| ` Disagreeable restraints`（最後の構造因子の後だけ）、表の行（2 語以上、RIGU を除く、500 行まで）、` Summary of restraints applied`（終わり） | listfile.cpp:92、96、100、58–117 | .lst | §9.3（段階 2） | 書く | listing_check `disagreeable restraints`（見出しの行）、tests/shelxl/test_restraint_table_compare.py（行の値） |
| `Most Disagreeable Reflections` の表（ヘッダの完全一致、その次の空行の次から、8 語の行） | window.cpp:3473–3488 | .lst | §9.3 | 書く（`*` の行も） | listing_check `_table`（D-90 で直した。tests/unit/test_listing_table_read.py） |
| `_shelx_title` | fourxle.cpp:1546 | .fcf | §9.4 | 書く | fcf_check（title） |
| `_shelx_refln_list_code`（listType は fcvsfo.cpp:190 でも） | fourxle.cpp:1555 | .fcf | §9.4 | 書く | fcf_check（list code）、test_fcf_compare.py |
| `_exptl_crystal_F_000` | fourxle.cpp:1550 | .fcf | §9.4 | 書く | fcf_check（F(000)） |
| `_cell_length_a` 〜 `_cell_angle_gamma` | fourxle.cpp:1560–1576 | .fcf | §9.4 | 書く | fcf_check（cell） |
| `_symmetry_equiv_pos_as_xyz`、`_space_group_symop_operation_xyz`（次の行から） | fourxle.cpp:1597 | .fcf | §9.4 | 書く | fcf_check（symmetry） |
| 反射の行（`_refln_phase_calc` の次。列は fcvsfo.cpp:241、277、337、379 の `_refln_B_calc`、`_refln_observed_status`、`_refln_phase_calc`、`_shelx_refinement_sigma` で数える） | fourxle.cpp:866、1650；fcvsfo.cpp:183–379 | .fcf | §9.4 | 書く（LIST 4・6） | fcf_check（指数、Fc²、位相）、test_fcf_compare.py |
| （読まない）`_shelx_F_calc_maximum`、`_reflns_d_resolution_high` は ShelXle が書く（scatt.cpp:488）が、読む所は無い | fourxle.cpp:1546–1606 に無い | .fcf | §9.4 | 書く | fcf_check（maximum \|F\|、resolution も比べる。GUI が読まない分も比べる） |

### 抜け（spec に無い、takanawa が書かない、比べていない行）

- **抜け A（Parsons）**: takanawa は書かず名指す（D-107）。GUI の Parsons の欄は空になる。試験は `NOT_YET`（`tests/shelxl/test_listing_compare.py`）。**0.3.0 で直した**（`absolute-structure.md`、D-145）。
- **抜け B（版）**: GUI は `Version n/n` を拾うが、takanawa の版は `0.0.1` で斜線が無く、拾われない。比べていない。記録だけ。
- **抜け C（Running の桁）**: GUI の `\d` は 1 桁だけ。takanawa の 2 桁の数（10 以上）は拾われない。比べていない。記録だけ。
- **抜け D（CANNOT OPEN FILE）**: takanawa は書く（job.py:1969）が、比べる試験が無い。
- **抜け E（GUI の表の終わり）**: GUI の表は `*` の行で止まる（9 語で `break`）。shelxl の出力も同じ形で、takanawa も同じ。記録だけ（GUI は基準にしない）。
- **抜け F（fcf_check の記述）**: fcf_check の docstring は、ShelXle が maximum |F| と resolution を読むと書いていた。ShelXle が読むのは title・list code・F(000)・cell・symmetry（fourxle.cpp:1546–1606）で、この 2 つは書くだけ（scatt.cpp:488）。docstring は「spec §9.4 の header 値」に直した。比べの中身は変えていない。
