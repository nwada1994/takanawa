# x86_64 の SHELXL と arm64 の SHELXL の違い、Linux の機械でだけ落ちた試験（2026-12-23）

Linux の機械（x86_64、SHELXL 2025/1 が直に動く）で全部の試験を回すと、main で 59 件が落ち（既定の試験で 9 件、`-m slow` で 50 件）、Mac（arm64 の SHELXL を VM で動かす）では通った。原因は「x86_64 の SHELXL が最後の桁などで違う」と見込まれていたので、1 件ずつ、Mac の SHELXL と x86_64 の SHELXL の出力どうしと takanawa を比べた。**SHELXL の違いが原因だったのは 59 件のうち 53 件（終了の番号 39、2 sigma の tie の数え方 5、同じ入力の出力の違い 9）で、残り 6 件の原因は試験の入力が Linux で違ったことだった。takanawa の誤りは見つからなかった。** 値は合成の入力と COD の構造のものだけを書く（CCDC のものは書かない）。

| 原因 | 件数 | 直した所 |
|---|---|---|
| 1. 落ちたときの終了の番号と、残る .lst | 39 | `shelxl.crashed()`、`crashed_before_the_first_cycle` |
| 2. 試験の入力が違った（分解能の境界の反射） | 6 | `dev/dmin.py` の `without_the_edge` |
| 3. 2 sigma のちょうどの反射（tie）を数える | 5 | `listing_check._final_r1_values` |
| 4. 同じ入力で SHELXL の出力が違う | 9 | 試験ごとの許し（`shelxl.x86()` で分ける） |

（3 の 5 件のほかに、4 の ABIN の 3 件も tie の違いを含む。）

## 1. 落ちたときの終了の番号（39 件）

`HFIX 13n、14n` の「SHELXL が落ちる」入力（`test_cif_inputs.py` の `..._crash_shelxl_and_are_refused`）で、SHELXL は Mac では終了の番号 139（128 + SIGSEGV）で .lst が空、x86_64 では 174（Fortran の実行時が `forrtl: severe (174): SIGSEGV` と書いて出す番号）で、.lst が 3451 バイト残る（見出しから `Default effective X-H and X-D distances` の表まで）。.res は空で、サイクルも統計も無い。試験は「139 で .lst が空」を見ていたので、「落ちた（負の番号、139、174）、サイクルも統計も .res も無い」を見る形にした。

## 2. 試験の入力が違った（6 件、SHELXL の違いではない）

合成の入力の反射を `miller.build_set(d_min=…)` や `structure_factors(d_min=…)` で作ると、分解能がちょうど d_min の反射（セルの辺が整数なので、例えば 14 × 15 × 16 Å のセルの (7, 0, 6) が 1.6 Å、10 × 11 × 12 Å のセルの (0, 22, 18) が 0.4 Å）が入るかどうかは、d*² の最後のビットで決まる。arm64（積和の融合）と x86_64 で最後のビットが違い、Mac はこれらの反射を入れず、Linux は入れた。反射が 1 つ多いと、続く乱数の雑音がすべてずれるので、データが別物になる。

- 影響した試験: `test_lsx_nextra.py`（nextra 0 と 100）、`test_rfree.py`（CGLS と L.S. の 3 件）、`test_dwcut_compare.py`（iso0）。もう 1 件、`test_warning_split.py::test_exti_parameter_uncertainty[1-1-False]` は、Linux のデータでは x86_64 の SHELXL が `REFINEMENT UNSTABLE - CANNOT INVERT L.S. MATRIX` で止まり、試験は警告の有無しか見ないので、何も比べずに通っていた（落ちた 59 件には入らない）。
- 同じ入力にすると SHELXL は 2 つとも同じだった。例: nextra 0 の Linux の入力を Mac の SHELXL にも渡すと、.res の値は 6 原子 54 個のうち 1 つが 1e-5 違うだけで、統計も同じ。その入力では takanawa が SHELXL から最大 2e-5（`C2 U11`、`C3 U12`）離れた。SHELXL の共役勾配は 300 サイクルで最小に届かず、takanawa は行列を解くので、離れ方は入力の雑音で変わる。Mac の入力では許し（1.1e-5）に収まっていた。dwcut の iso0 は、Linux の入力で SHELXL（どちらの版も）の最も深い穴が C8 の所の -43.76 になり、takanawa の最も深い穴は C7 の所の -43.33 だった（2 つの穴が近く、どちらが深いかが入力で変わる）。
- 直し: `takanawa.dev.dmin.without_the_edge(d_min)`（d_min × (1 + 1e-9)）で、境界の反射をどの機械でも入れない。Mac の入力は 1 バイトも変わらないことを、使った生成関数の出力の MD5 で確かめた（`probe_lsx_nextra.cases()` の 10 種と `micro` の 5 種、`npd_iso_hkl_text`、`npd_axis_hkl_text`）。Linux の入力は Mac のものと同じになった。`probe.hkl_text` 全体には入れなかった: 境界の反射を Mac が入れる場合も多い（辺が 5 から 20 Å、d_min が 0.4 から 2.0 Å の直方晶のセルで境界の反射を数えると、6934 のうち 4090 を Mac が入れた）ので、全部に入れると Mac の入力が変わる。別の生成関数が同じことを起こしたら、その関数だけに同じ 1 行を足し、Mac の出力が変わらないことを確かめる。

## 3. 2 sigma の tie の数え方（5 件）

x86_64 の SHELXL は、合成のデータ（ABIN、EXTI、負の PART、SWAT）で、`Fo > 4sig(Fo)` の数を Mac の SHELXL より 1 つ（多くて 2 つ）多く数えることがある。2 sigma のちょうどの反射（`|Fo² − 2σ(Fo²)| ≤ 1e-6 |Fo²|`）を数えるかどうかが違う。同じ入力で 2 つの SHELXL の統計を比べた 21 の実行のうち、この数が違ったのは 11 回（10 回が +1、`test_exti` が +2）で、R1(Fo>4sig) の最後の桁が 1 つ違う。ほかに、ノイズ無しのデータの 1 回で数が 178 と 205 と大きく違った（sigma が丸めの大きさの入力）。

D-53 が許す範囲で、`compare.compare` は R1(Fo>4sig) を、数えた tie の選び方（D-63）で確かめるので通る。`listing_check` の最終の R1 の行（`_final_r1_values`）は、数が違うとき R1(Fo>4sig) の印字も同じことを求めていた。数が tie の範囲で違うときは R1(Fo>4sig) の印字を比べない（R1(all) とデータの数は比べる）ことにした。比べない R1(Fo>4sig) は、同じ入力で `compare.compare` も使う試験が、配列から選び方を数えて確かめる。

## 4. 同じ入力で SHELXL の出力が違うもの（9 件）

同じ入力に Mac の SHELXL と x86_64 の SHELXL をかけて、takanawa と並べた。同じ入力の 21 の実行で、.res の値は 20 回が 1e-5 以内（原子の座標と U の最後の桁）で、回る CH3 の H の位置だけが 1.1e-4 違った。統計は、tie の数と R1(all) の最後の桁（下の 1 件）以外は同じ。

| 試験 | arm64 の SHELXL | x86_64 の SHELXL | takanawa |
|---|---|---|---|
| BIND の R1(all)（合成の入力） | 0.2507 | 0.2506 | 0.25065122（0.2507 になる縁の 1.2e-6 上）。2 つの間 |
| 回る CH3 の H の位置（AFIX 37、合成） | takanawa から 0.0008 Å | arm64 から 0.0014 Å、takanawa から 0.0021 Å | arm64 の x86_64 と反対の側 |
| COD 1569783 の WGHT の b（既定の WGHT から） | 0.2003 | 0.1941 | 0.2003（最後の格子の 1 歩は 0.0062） |
| ABIN の P2(1) の LIST 6 の Fo'²（3 つの反射、合成） | takanawa から 0.31 sigma | arm64 から 0.38 sigma（takanawa から 0.70 sigma） | 2 つより下 |
| 密度の無い原子（COD 2023085 に足した XE。全部の U が上限の 2）の U の零の固有値 | −0.0000、NPD の印 | +0.0000、`may be split` | −0.0000、NPD の印 |
| ノイズ無しのデータの古典の Flack x の su（合成） | 0.003（Parsons の 0.000 が小さく、注釈無し） | 0.000 で、`Classical Flack determination preferred because s.u. lower` | 0.000 で、注釈無し |
| 大きい格子の GRID の最初の層（CCDC 2506278 の試験） | takanawa より最後の桁が 1 つ小さい | takanawa と同じ | 値は書かない |

- **R1(all) の最後の桁**: SHELXL の統計は単精度の和で、R1 が刻みの縁にあるとき最後の桁が機械で変わる。許しは BIND の `ch2-0-no-bond` だけに 1.1e-4。
- **回る CH3 のねじれ角**: 浅い最小で、SHELXL の 25 サイクルの終わりの位置が機械で 0.0014 Å 違う。許しは `test_a_ch3_of_afix_and_hfix_37_and_38_after_refinement[37-nc]` だけに 0.0025 Å。
- **WGHT の提案**: 最後の格子の 1 歩（b で 0.0062）の違い。`KNOWN_DEFAULT` に x86_64 のときだけ足した。
- **LIST 6 の Fo'²**: Fo'² が大きく Fc が小さい（`|F0|` が 3 に近い）3 つの反射で、Fo'² が印字された |F0| で割られる。許しは P 1 21 1 の 3 件だけに 0.35 sigma から 0.70 sigma。
- **NPD の印**: 零の固有値の符号は固有値の計算の雑音。試験は SHELXL の NPD の印を、x86_64 では無し、arm64 では XE に期待する（takanawa の印は XE）。
- **Flack x の su**: ノイズ無しのデータでは 2 つの su が丸めの大きさで、どちらが小さいかは雑音。x86_64 のときだけ、注釈の有無を比べない。
- **GRID**: x86_64 の SHELXL と takanawa が同じで、arm64 の SHELXL だけが 1 桁違う。この試験は arm64 では `GRID` だけの違い、x86_64 では違い無しを期待する。

takanawa が 2 つの SHELXL の間にいるのは R1(all) だけで、ほかはどちらかの SHELXL と同じか、2 つの SHELXL の違いと同じ大きさの所にいる。takanawa の誤りの印は無かった。

## 5. 比べの道具が止まった SHELXL を見逃していた穴

`compare.compare` は、SHELXL が止まる（` ** ... **` のエラー、落ちる）と、行 `shelxl finished` を失敗にして返していた。試験の一部は行の一部だけを見ていて、止まっていても通っていた。一般の双晶の試験で、DISP の行が `UNIT` より後ろにあり、SHELXL が `** DISP MUST COME BETWEEN SFAC AND UNIT **` で止まっていたのに通ったのがこれ（`feat/general-twins` の 517d9dc で入力を直した）。

- `compare.compare`、`listing_check.run_both`、`listing_basics_check.run_both`、`listing_format_check.run_both`（`listing_reflections_check.run_both` も）、`npd_scenarios.run_both`、`origin_synth.converged`、`sponge_inputs.converged` は、SHELXL が最後の構造因子の計算（`Final Structure Factor Calculation`）まで行かなかったら `ShelxlStopped` を上げる。止まることを確かめる試験だけが `shelxl_may_stop=True` を渡す（`test_abin`、`test_abin_hklf5`、`test_hklf5`、`test_sponge_combinations`、`test_twst` の止まりの試験）。
- 直接 `shelxl.run` を呼ぶ試験は、この確かめの外にある。全部の試験（既定と `-m slow`）を、`shelxl.run` が最後まで行かなかった実行を記録する一時のプラグイン（git に入れない）を付けて Linux で回し、止まった実行を出した試験を読んだ。

## 6. 全部の試験を回して見つかったもの

Linux で、比べの道具が raise する形と、止まった実行の記録のプラグインを付けて、既定の試験と `-m slow` を回した。

- **止まっていたのに通った試験**: 1 件だけ。`test_warning_split.py::test_exti_parameter_uncertainty[1-1-False]` が、Linux のデータ（上の 2）で x86_64 の SHELXL が止まる（`REFINEMENT UNSTABLE - CANNOT INVERT L.S. MATRIX`）のに、警告の有無だけを見て通っていた。入力のデータを直したら（`npd_axis_hkl_text` の `without_the_edge`）止まらなくなった。Mac のデータは同じ（Mac の SHELXL はこの入力で止まらない）。Mac では全部の試験を止まりの記録つきで回していない（Linux の入力は Mac のものと同じにしてある）。
- **raise したのは、止まることを確かめる試験だけ**: 既定の試験で 61 件、`-m slow` で 6 件（`ShelxlStopped`）。どれも SHELXL の止まりの文言を比べる試験で、`shelxl_may_stop=True` を渡した。入力を直した試験は無く、直して SHELXL と合わなくなった試験も無い。
- **直接 `shelxl.run` を呼ぶ試験の止まり**: 既定の試験で 54 の試験関数（333 回）、`-m slow` で 16（154 回）が止まった実行を出した。名前と中身で読むと、どれも止まりの文言（` ** BAD AFIX ...`、`UNIT MISSING`、`TERMINATED BECAUSE ...`、`No reflections with given TWST component number` など）を SHELXL と比べる試験で、止まらなければ落ちる。「止まって何も比べていない」試験は見つからなかった。
- **結果**: 既定の試験は 7788 件が通り、失敗は無い（38 件 skip、2 件 xfail）。`-m slow` は 1718 件が通り、上の 6 件（`test_rfree.py` の `classes_without_a_line` の 4 件と `test_npd_cod.py` の負の Ueq の 2 件、止まりの試験への `shelxl_may_stop` の付け忘れ）が落ちた。直して、この 10 件（パラメータを含む）を Linux と Mac で回して通った。Mac では、触った試験のファイル（20 件の元の失敗、止まりの試験 207 件、単体の試験 5196 件）が通った。

## 7. 試験の許しの一覧（`shelxl.x86()` は `platform.machine()` が x86_64 のとき）

| 試験 | 許し | 条件 |
|---|---|---|
| `test_cif_inputs` の 3 つの crash の試験 | 終了の番号は `shelxl.crashed()`、.lst と .res は「サイクルも統計も無い」 | どの機械でも |
| `test_cif_inputs::test_bind_adds_the_linked_part...[ch2-0-no-bond]` | R1(all) 1.1e-4 | x86_64 のとき |
| `test_torsion_compare::test_a_ch3_of_afix_and_hfix_37_and_38_after_refinement[37-nc]` | H の位置 0.0025 Å | x86_64 のとき |
| `test_suggestion::test_suggestion_is_the_same_four_decimals[1569783-default]` | xfail（最後の格子の 1 歩） | x86_64 のとき |
| `test_abin::test_b_different_from_zero...`（P 1 21 1） | LIST 6 の Fo'² 0.70 sigma（arm64 は 0.35） | x86_64 のとき |
| `test_npd_cod::test_an_atom_without_density...` | SHELXL の NPD の印は無し（arm64 は XE） | x86_64 のとき |
| `test_absolute_structure_observations::...[10 quotients-None]` | 古典の Flack x を選んだ注釈 | x86_64 のとき |
| `test_listing_basics_compare::test_large_grid_has_negative_layer_count` | GRID の違いは無し（arm64 は GRID だけ） | x86_64 のとき |
| `listing_check._final_r1_values` | tie の範囲で数が違うとき R1(Fo>4sig) の印字を比べない | どの機械でも |
