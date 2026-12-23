# HKLF 5・ABIN・TWST の調べ（step T-0、issue takanawa_private#9、spec D-129）

2026-12-02。ブランチ `survey/t0-hklf5-abin`。製品のコード（`src/takanawa/`）は変えていない。ここに書くのは、takanawa の今の形、smtbx・cctbx の部品、shelxl 2025/1 を `-t1` で回して確かめた振る舞い、COD の実データ、決めてもらう点と実装の step の案。基準は shelxl と同じ結果と出力（spec §2、§9、D-87、D-90）で、GUI の読み方には合わせない。

shelxl の行を引くのは合成の入力と COD の入力だけ（CCDC の 2333601・2506278 は使っていない）。「確かめた」は shelxl を回して見たこと、「推測」はマニュアルの記憶や見立て。shelxl のバイナリは調べていない。

## 0. 道具と再現のしかた

すべて `scripts/dev/`（git に入れる）。出力は `out/t0/`（git の外）。`PYTHONPATH=src env/bin/python scripts/dev/probe_t0_hklf5.py <exp 名>` で、1 つずつ回せる（shelxl 1 回は約 1 秒。VM の起動が速い）。

| ファイル | 中身 |
|---|---|
| `hklf5_synth.py` | 合成の構造（`groups_synth` の 7 原子、単斜 P2₁/c、P2₁、P2₁2₁2₁）と、HKLF 5 の .hkl（`hklf5()`: 領域ごとの法則と分率、重なる反射の割合、片方の領域だけの反射。`raw_lines()`: 群を 1 つずつ書き、観測値を任意の規則で作る）、.fab（`partial_factors()`、`fab_text()`、`subset_ins()`: 一部の原子を外した .ins と、外した原子の A、B） |
| `t0_run.py` | `out/t0/exp/<group>/<name>/` に .ins .hkl（.fab）を書き、`takanawa.dev.shelxl.run` で回して .lst と .fcf を読む |
| `probe_t0_hklf5.py` | shelxl の実験（`exp_*` の 1 つが 1 つの問い。下の各節に名前を書いた） |
| `probe_t0_smtbx_hklf5.py` | smtbx の HKLF 5 の道（`as_xray_observations(scale_indices=…)`）で shelxl の数を再現できるか |
| `probe_t0_smtbx_basf_gradient.py` | smtbx の分率の微分が、バッチ番号の組み合わせごとに正しいか（中心差分と比べる） |
| `probe_t0_cod.py`、`probe_t0_cod_run.py` | COD の探し（HKLF 5 か ABIN と .hkl のある CIF）と、見つけた CIF の shelxl での実行 |

合成の入力の作り方: 構造因子は `fourier_data.structure_factors`（f′・f″ 込み）で任意の整数の指数について計算し、「法則」は書き方の便宜だけ（HKLF 5 では各行の指数がそのまま Fc の指数になる）。観測値は、確かめたい規則どおりに作ったノイズ無しの強度で、shelxl の L.S. 0 の R1・wR2 がちょうど 0.0000 になるかどうかで規則を決めた（外れれば 0.1〜0.8 になる）。FVAR を 1.0 以外（0.99）にして、L.S. 0 で OSF を推定させない。

## 1. takanawa の今

### 1.1 双晶のコードの形

- **反転双晶（D-103）**: 成分は `xray.twin_component(rot_mx(-1…), 値, grad)` 1 個（`job.py:474-478`）。smtbx の `merohedral_components` に載り、`Refinement`（`refine.py:455`）が BASF の番号（FVAR の数 + 1、`_basf_number`、`refine.py:503-507`）、値と勾配の出し入れ（`refine.py:1692-1703`）、.res の BASF の行（`refine.py:939-974`）を持つ。
- **一般の HKLF 4 の双晶（D-105）**: `twin.integer_components`（`twin.py`）が行列の累乗と負の n の成分を作る（`job.py:453-468`）。検査は `policy.is_verified_general_twin`（`policy.py:223`）と `_check_twin`（`:246`）（確かめた 2 つの組だけ）。成分は反転と同じ `twin_component`。
- **BLAS-3 の行**（`normal_eqns.py:103-143`）: 反射ごとに `linearisation.linearise(h)` を回し、第 1 成分の微分に `1 − ΣBASF` を掛け、成分ごとに「変換した指数」で `linearise` して `BASF_j ×` の微分を足し、BASF の列に `I_成分 − I_第1成分` を入れる（`merohedral_components` の道。HKLF 5 の道は無い）。EXTI の連鎖律は混ぜた強度に掛ける（`normal_eqns.py:146-153` あたり、`extinction_gradient` `:59`）。SWAT は `swat_gradient`（`:68`）。
- **fork の経路（D-128、fork-normal.md の P-4b）**: `normal_eqns.data_normal_equations` の `accumulate`（`:105-`）が `fork_blocks.blocks` に載る。反射のブロックは行を独立に作るので、HKLF 5 の行（反射ごとに成分の指数の並び）もそのまま載せられる。今は HKLF 5 が `data_normal_equations` に入らない（`_refuse_unsupported_corrections`、`normal_eqns.py:49-51`、fork-normal.md:317）。
- **D-114**: 混ぜた Fc² が負になる反射は、R1 では |Fc| = sqrt(max(Fc², 0))、`Most Disagreeable` の表では ` *` で始め |Fc²| で書く（`stats.py:51`、`listing.py:322`、`refine.py:1581`）。HKLF 5 の負の例でも shelxl の行は同じ形（下の 3.3）。

### 1.2 HKLF 5・ABIN・TWST を止めている所

- **HKLF 5**: `shelx/policy.py:600-601`（`ins.hklf_format != 4` は `takanawa does not support HKLF %d yet`）。それより後ろの層の防ぎ: `normal_eqns.py:49-51`（`twin_fractions` があれば `NotImplementedError`）、`reflections.py:507-514`（`options_for` が `HKLF %s` を `NotImplementedError`）、`absolute_structure.py:51` のコメント。
- **TWST・ABIN**: `shelx/policy.py:27-31` の `NOT_YET`（段階 4）、使用は `:112`。読み込みの層では `shelx/build.py:34-39` の `NOT_APPLIED` と `shelx/build_iotbx.py:36-40` の `_IGNORED_BY_IOTBX` にも載る（読んで捨てるだけ）。`lexer.py:35-40` は命令名として知っている。
- **BASF の検査**: `policy.py:251`（TWIN なしの BASF はエラー）。HKLF 5 では TWIN が要らないので、この検査を HKLF 5 の組で外す必要がある。
- **TWST の見出し**: すでに `listing.py:612-613`（`twin component 1 only (TWST 1 set)`、`all twin components combined (TWST 0 set)`）と `listing_values.twin_statistics`（`:320-348`、TWIN で n > 0 かつ BASF があれば TWST 1）がある。TWST 命令そのものは読まない。`job.py:1040-1041` は TWST 0 の統計を「未確認」と警告する。

### 1.3 HKLF 5 を入れるときに触る所

| 層 | ファイル:行 | 中身 |
|---|---|---|
| 読み | `reflections.py:213` `read_hklf4`、`:292` `prepare`、`job.py:297`、`:394` | 今は `iotbx.shelx.hklf.reader` の指数・Fo²・σ だけ（batch は捨てる）。HKLF 5 は batch を読み、行ごとの配列にする。`Options`（`:33`）と `Report`（`:56`）に行ごとの数（`Reflections read` は正の batch の行だけ、など）を足す |
| 併合 | `reflections.py:292-412`（`map_to_asu`、`shelx_merge`、`remove_systematic_absences`） | HKLF 5 は併合しない（3.2）。**今の `fo_sq` は指数が重ならない併合済みの配列で、`Refinement`・`fcf`・`fourier_data`・リスト表が指数をキーにしている**。HKLF 5 は同じ指数の行が複数ある（バッチ違い、重複）ので、配列の形（行ごと）と、指数を引く所の洗い出しが設計の中心 |
| 正規方程式 | `normal_eqns.py:22-56`（ガード）、`:103-143`（行） | 反射ごとに「成分（指数、尺度の種類）の並び」を持たせる。**分率の微分は smtbx の C++ に頼れない**（2 節）ので自前の行で出す。`fork_blocks` はそのまま |
| 精密化 | `refine.py:455-540`（`Refinement`）、`:682-684`（`as_xray_observations`）、`:939-974`、`:1692-1703` | `twin_components`（`twin_component`）の代わりに `twin_fraction`（HKLF 5 の分率）。BASF の数 = 領域の数 − 1、BASF なしは全部 1/N に固定。`sum(BASF)` を持つ SUMP との関係 |
| 統計量 | `stats.py`、`refine.py:785`、`:1581`、`listing.py:322` | R1・wR2・GooF は測定行ごと（3.3）。負の Fc² は D-114 |
| .lst | `listing.py`（`reflection_statistics` `:616`、データの節）、`listing_values.py:320-348`、`job.py:1040` | MERG 0 の形のデータの節（3.2）。TWST の見出しと数 |
| .res | `shelx/write_res.py`（BASF の行は反転・一般の双晶で済み） | HKLF 5 の行はそのまま（`HKLF 5` を書き戻す） |
| .fcf | `fcf.py:285-362`（`document`、LIST 4・6 の行、`:358` の `_shelx_F_calc_maximum`） | LIST 4 は測定行ごと、LIST 6 は Fourier 用の併合（3.5） |
| 差フーリエ | `fourier_data.py`（`build`、`classes`、`f0_amplitudes`）、`fourier.py:726`、`refine.py:1625`（`_fourier_data_at_scale`） | Fo′ の式（3.5）を行ごとに |
| Flack | `absolute_structure.py:51-52`（`refinement.twin_components` を拒む）、`:97-100` | 3.7 |
| fork | `normal_eqns.py` の `accumulate` | 行の作り方だけ |

## 2. smtbx・cctbx の部品

確かめたもの（コードを読み、`probe_t0_smtbx_hklf5.py`、`probe_t0_smtbx_basf_gradient.py` で数も確かめた）。

- **HKLF 5 の observations**: `cctbx.xray.observations`（`observations.h:276-302` の構築子）。`miller.array.as_xray_observations(scale_indices=batch, twin_fractions=(twin_fraction(値, grad),…))`（`cctbx/miller/__init__.py:5395`）。`iotbx.shelx.hklf.reader` は `(3i4,2f8.0,i4,f8.4)` で batch を読む（`hklf.h`）。
  - 正の batch の行が「測定」（`indices_`・`data_`・`sigmas_` に入る）、負の batch の行はその次の正の行の成分（`index_components_`）。成分行の Fo²・σ は捨てる（shelxl も同じ。3.1）。
  - 尺度: batch 1 と成分の −1 は「第 1 成分」の `1 − Σ(分率)`（`update_prime_fraction`）、batch n ≥ 2 と成分の −n は `twin_fractions[n − 2]`。**shelxl の読みと同じ**（3.1）。測定行の値は `scale(i) × I(h) + Σ_成分 scale × I(h_成分)`（`least_squares.h:process_twinning`）。
  - 数の一致: 合成の 2 領域（refine5）の shelxl の最終の .res の座標と BASF（0.30085）で smtbx を動かすと、R1 は 0.0330（737）と 0.0516（929）で shelxl と一致、Fc² も .fcf と一致（表示の丸めの内）。wR2 は 0.1158 対 0.1120 で違うが、これは smtbx が OMIT −2 の Fo² の切り（Fo² < −σ を −σ に）をしていない分で、HKLF 5 のせいではない（切ったあとの Fo² を使うと shelxl の式と合う）。精密化で BASF は 0.30016 に収束（shelxl 0.30085(250)）。
- **分率の微分は片側だけ正しい**（`least_squares.h:process_twinning`）。中心差分と比べた結果（`probe_t0_smtbx_basf_gradient.py`、`composite_*`）:
  - 成分 −2 と観測 1（TWINABS の普通の形）: 正しい。
  - 成分 −1 と観測 2（COD 2023253 の形。観測が第 1 成分でない）: **smtbx の微分は 0**（正しくは `I(観測) − I(成分)` の符号つき。中心差分の −0.000893 に対し smtbx は 0）。
  - 成分 −1、−2 と観測 1 の 3 行: smtbx の値が違う（中心差分 0.000168、smtbx −0.000142）。
  - 原因: C++ は「成分に分率があるとき `I_成分 − I_観測`」を足すだけで、観測の尺度が第 1 成分でないとき（`I_観測` に `+1`）と、成分の尺度が第 1 成分のとき（`−I_成分`）を入れない。値（Fc²）は全部正しい。
  - **結論: HKLF 5 の行は takanawa が自前で作る**（分率 j の列 = `Σ_{尺度が j の行} I − Σ_{尺度が第 1 成分の行} I`）。D-105 の BLAS-3 の行と同じ作り方で、smtbx の native の正規方程式（`least_squares.build_normal_equations`）には頼れない。
- **`twin_component` / `merohedral_components`（HKLF 4）**: 法則（`rot_mx`）で指数を変える（`observations.h:generate`、転置して `iround`）。HKLF 5 では使わない（指数は各行がそのまま持つ）。
- **`f_mask`**（ABIN の A + iB の候補）: `least_squares.py:55-90` の `f_mask`（`fo_sq` と同じ大きさの複素数配列）は、C++ の `accumulate_reflection_chunk`（`least_squares.h:operator()`）で**測定行の指数 `h` にだけ**足される（`f_calc_function.compute(h, f_mask[i_h], …)`）。成分の指数には `boost::none`（足さない）。shelxl は成分ごとに自分の指数の A + iB を足す（3.9）ので、**smtbx の `f_mask` は HKLF 5・TWIN と ABIN の組には使えない**。単独の ABIN なら `f_calc += f_mask` で足り、微分は `f_mask` が定数なので原子の列は変わらない（`2 Re(F* ∂F)` の F に A + iB を含める）。takanawa はすでに Debye-Waller の補正で同じ形を持つ（`refine.py:252-262` が `f_mask` に `delta` を入れ、`normal_eqns.corrected_observable_grad` `:13` が `f = f_calc + delta` で微分を作り直す）。ABIN はこの道に載せるのが自然（FVAR の列の微分は自前、3.9）。
- **`iotbx/shelx` の hklf**: batch 番号を読む。`HKLF 5` 専用の検査（空欄の batch、範囲外）は無い。shelxl の `REFLECTION n HAS WRONG FORMAT` は自前で出す。
- **`observations.filter_data`**（HKLF 5 の絞り込み）: 系統消滅（`is_sys_absent`）の規則は「観測が消滅で成分もすべて消滅のとき捨てる、どれか 1 つでも消滅でなければ残す」で、shelxl の振る舞い（3.2）と同じ。分解能・`min_i_o_sig`・OMIT の指数の絞りも持つが、shelxl の SHEL・OMIT の規則（3.2）とは別なので使わず自前で。
- **olex2.refine の手がかり**: この環境に olex2 は無い（`env/lib/python3.14/site-packages/` に `olex*` なし）。smtbx の HKLF 5 の部品は olex2 が使うために作られたもの（`observations.h` の注釈）。
- **見立て**: 値の計算と観測の持ち方（`observations`、`twin_fraction`、batch の読み）は部品が使える。**行（微分）と正規方程式は自前**（takanawa の D-105 の BLAS-3 の道を広げる）。ABIN は `f_mask` を使わず、DW の `delta` の道に A + iB を載せる。

## 3. shelxl の振る舞い（確かめた）

以下、入力の名前は `exp_*`（`probe_t0_hklf5.py`）と `out/t0/exp/<group>/<name>`。合成は単斜 P2₁/c（β 97.5°、782 反射）か P2₁（f″ のある S）、構造因子は特に断らない限りノイズ無し。

### 3.1 HKLF 5 の読み

`exp_component_values`、`exp_batches`、`exp_batches2`。

- **群の作り**: 負の batch の行（成分）が先に何行か続き、最後に正の batch の行（観測）。観測の行の Fo²・σ だけが使われ、**成分の行の Fo²・σ は使われない**（成分の行に観測と同じ値、成分の値、0 を書いても R1・wR2 が同じ）。単独の正の行は 1 行だけの群。観測の行を先に書く（成分が後）と、後ろの成分は次の群の成分になり、結果は意味を持たない（wR2 0.60。shelxl は止めない）。
- **尺度（確かめた）**: 測定行の Fc² = k²·Σ_j s(batch_j)·|F(h_j)|²（j は成分の行と観測の行）。`s(±1) = 1 − ΣBASF`、`s(±n) = BASF_{n−1}`（n ≥ 2）。成分の行の符号は「成分か観測か」だけを表し、尺度は絶対値で決まる。ノイズ無しで R1 = 0.0000 になる形: 成分 −2 と観測 1（std）、**成分 −1 と観測 2（`rev_batch_minus1`。COD 2023253 の形）**、3 領域（成分 −3、−2 と観測 1、BASF 2 個）。
- **BASF の数**: 領域の数 − 1 個が普通。多く書くと（`b2`: BASF 2 個で領域 2）黙って受け付け、そのパラメータも精密化の対象になる（パラメータ 31）が、`1 − Σ` は全部の和（wR2 0.0505 は、書いた 2 個の和を引いたため）。**BASF が足りないときは batch が範囲外で止まる**（下）。BASF なし（既定）: 全領域を 1/N に固定し、パラメータに数えない（2 領域 0.5、3 領域 1/3 ずつ。`nobasf`、`three_domains_no_basf`、パラメータ 29 = 精密化しない）。N は batch の絶対値の最大。`BASF 0` と書けば精密化する。
- **エラー**: batch が 0 の行、BASF の数 + 1 より大きい |batch|、書式が合わない行は `** REFLECTION      14  HAS WRONG FORMAT **`（数は .hkl の行番号。`bad5th`、`batch0_component`、`three_domains_one_basf`、`batch4_one_basf`）。
- **TWIN と HKLF 5**: どの TWIN（`TWIN`、`TWIN -1 0 0 0 -1 0 0 0 -1`、`TWIN 1 0 0 0 -1 0 0 0 -1 2`、n = 3）でも `** ILLEGAL TWIN/HKLF COMBINATION **` で止まる（`exp_twin_with_hklf5`）。
- **HKLF の s・sm・行列**（`exp_filters`、`exp_filters2`）: `HKLF 5 s` は Fo²・σ の倍率（wR2 は変わらない）、`sm` は σ だけ（R(sigma) が 3 倍、wR2 0.0444）。行列は**成分の行にも**同じに掛かる（`h_真 = M·h_ファイル`。ファイルの指数を M⁻¹ h にして R1 0.0000）。特異な行列は `** HKLF MATRIX SINGULAR **`。

### 3.2 併合・棄却・フィルタ・.lst と標準出力の違い

`exp_merg`、`exp_filters`、`exp_filters2`、`exp_shel_component`、`exp_lst_diff`。

- **併合しない**。MERG が無い、1、2、3、4 のとき `** MERG code changed to 0 for compatibility with HKLF and BASF parameters **` を .lst（`Operators for generating equivalent atoms` の後ろ、`Reflections read` の前に空行 1 つずつ）と標準出力に書いて 0 にする。**`MERG 0` と書いたときはこの行が無い**（COD 2023091、2023253）。同じ指数・同値な指数の行は別のデータのまま（300 行 100 クラスで `Reflections read 300`、データ 300、`.fcf` も 300 行）。R(int) の行も `Inconsistent equivalents` の行も `Unique reflections, of which N suppressed` の行も無く、HKLF 4 + MERG 0 と同じ形になる:
  ```
        896  Reflections read, of which       0  rejected

    -8 =< h =<  8,     -7 =< k =<  7,    -11 =< l =< 12,   Max. 2-theta =   46.42

          0  Systematic absence violations (I>3sig(I)) before merging

         0  Data suppressed,     R(sigma) = 0.0584

   Maximum memory for data reduction =      831 /        7
  ```
  （`out/t0/exp/e1/plain/plain.lst`。`R(sigma)` は Σσ/ΣFo² を測定行（正の batch の行）で取った値（0.058368 → 0.0584）。HKLF 4 + MERG 0 の同じデータと一致。`exp_lst_diff` の差は MERG 0 の形、統計の見出しと数、BASF の行、メモリの数だけ。）
- **標準出力**: HKLF 5 では `Data:  … unique, … suppressed   R(int) …` の行と `Systematic absence violations:  n    Bad equivalents:  m` の行が**出ない**（`e1/plain/stdout.txt`、COD すべて）。HKLF 4 + TWIN では出る。
- **`Reflections read`** は正の batch の行（測定）の数。`rejected` は群の数。**指数の範囲の行（`-8 =< h =< 8, …`）は成分の行の指数も含む**（測定行だけを HKLF 4 + MERG 0 で読ませると k の下限が −6、HKLF 5 は −7。`exp_lst_diff`）。`Max. 2-theta` は同じ入力で 52.44 のまま（成分の分を含むかは決まらなかった）。
- **系統消滅**: 観測だけの行（単独の正の行）が消滅なら捨てる（`rejected` に数える）。**強い消滅（I > 3σ）でも `Systematic absence violations` は 0 のまま**（HKLF 4 では 40 と数える。`hklf4_strong_absences` と `hklf5_strong_absences`）。群は、観測と成分の**全部が消滅のときだけ**捨てる。観測が消滅で成分が消滅でない、観測が消滅でなく成分が消滅、のどちらも群は残る（`absences`、`strong_absences`）。
- **SHEL・OMIT の 2θ**: 行ごとに判定する。観測の行が範囲外なら群を捨て（`rejected` に数える）、**成分の行が範囲外なら、その成分だけを Fc の計算から外す**（群は残る。Fo² を成分の分も入れて作ると wR2 0.38、成分なしで作ると wR2 0.0003。`exp_shel_component`）。`N Reflections outside SHEL resolution limits rejected` の N は観測と成分の行をあわせた数（in_in・in_out・out_in・out_out 各 30 群で 120）。
- **OMIT h k l**: 測定（観測）の行の指数と同じか、その類の representative（l、k、h の最大）と同じなら、その群を捨てる。成分の行の指数には効かない。ほかの同値な指数でも効かない（`omit_nonrep_exact`、`omit_nonrep_representative`、`omit_equiv_of_obs`、`omit_component`）。（**T-1a 1 本目の 3 節の 1 で直した**: 線の指数そのまま、representative ではない、成分の線にも効く。T-1a 直しの 2 節で、観測が消滅のときの効き方も直した。）
- **OMIT s（s ≤ 0）**: 既定の −2 は HKLF 4 と同じ切り（測定行の Fo² < −σ を −σ に）。`OMIT 5 180` は `Data suppressed 3` と書き、データの数は変えず、Fourier 用の併合の数から 3 つ引く（HKLF 4 の OMIT s > 0 と同じと推測。takanawa は s > 0 をエラーのまま）。
- **L.S. 0**: 動く（本調べのほとんどが L.S. 0）。OSF の扱い（FVAR 1.0 のとき推定）は HKLF 4 と同じ。

### 3.3 R1・wR2・GooF・表

`exp_refine5`、`exp_negative_fc`、COD の実行。

- **単位**: R1・wR2・GooF は測定行（正の batch の行）ごと。Fo² は OMIT −2 の切り、HKLF の s・sm を経たもの。Fc² は混ぜた強度（EXTI・SWAT 込み）。`R1 = … for N Fo > 4sig(Fo) and … for all M data` の M は測定行の数。重みは P = (max(Fo²,0) + 2Fc²)/3 の Fc² が混ぜた値（shelxl の .fcf の Fc² から計算した wR2 0.1120、GooF 0.729 が .lst と一致）。smtbx の `r1_factor`、Fc² は shelxl と一致した（上の 2）。
- **`Fo > 4sig(Fo)`** の数は HKLF 4 と同じ規則（Fo² ≥ 2σ(Fo²)）。smtbx の `cutoff_factor=2` で 737 と shelxl が一致。
- **精密化**: `L.S. 15` で BASF は 0.2 から 0.30085(250)（真 0.3）に収束。.lst のパラメータ表は `1 … OSF`、`2 … BASF  1`（FVAR の数 + 1 から。2 個以上は `BASF  1`、`BASF  2`）。`Mean shift/esd` の最大のパラメータ名に `BASF  1` が出うる（COD 2023283 など）。.res の BASF の行は 7 値ごと（D-105 と同じ）。
- **`Most Disagreeable Reflections`**: 指数は測定行の指数（`out/t0/exp/e1/plain/plain.lst`）。混ぜた Fc² が負になる（`1 − ΣBASF` < 0 や BASF < 0）反射は ` *` で始まり、Fc² は |Fc²|、Fc/Fc(max) は sqrt(|Fc²|)/Fc(max)（`exp_negative_fc`。D-114 と同じ形）。`Extinction (EXTI) or solvent water (SWAT) correction may be required` の警告も出る。
- **Fo と Fc の符号**: R1 は |Fo|・|Fc| で、負の Fc² は D-114 の sqrt(max(Fc², 0))（smtbx の `f_sq_as_f` の規則と shelxl の R1 は上の合成で一致）。
- **`R1 = … for N unique reflections after merging for Fourier`**: N は Fourier 用の併合（3.5）のクラスの数。

### 3.4 EXTI・SWAT・restraint など

`exp_exti_swat`。

- **EXTI**: 消衰の倍率 m は**混ぜた強度** I = Σ s·|F(h_j)|²（消衰前）と**観測の行の指数の θ**から作り、I に m を掛ける。ノイズ無しの合成で R1 = 0.0000（成分ごとに m を掛けた作り方は R1 0.0019、wR2 0.0059 で合わない）。HKLF 4 の双晶（D-105）と同じ規則。
- **SWAT**: A = 1 − g·exp(−8π²U s²) は**観測の行の指数の s**で、混ぜた強度に A² を掛ける（成分の指数の s で成分ごとに掛けると wR2 0.0118 で合わない。観測の指数の s で wR2 0.0004）。これも HKLF 4 の双晶と同じ規則。
- **restraint・AFIX・HFIX・PART・SUMP 等**: データの行と独立で、shelxl は HKLF 5 でも普通に回す（実データで確かめた。4 節の表）。COD の HKLF 5 では、AFIX（riding H）が大半、restraint は 2023091（DFIX 3、ISOR、SIMU、PART 3）、2023094（SADI）、2023362（SADI 2、SIMU、PART 12）、2023490（DFIX、PART）、**EXTI は 5 件**（2022623、2022814、2022817、2023391、2023478。BASF と同時）。SWAT・SUMP・EADP・SAME・TWST・ABIN は無い。

### 3.5 .fcf

`exp_fcf_hklf5`、`exp_fcf_list6`。

- **LIST 4**: 測定行ごとに 1 行（併合しない。885 測定行で 885 行。同じ指数の行も別の行）。Fc² は混ぜた Fc²（k² で割った尺度）、Fo² は Fo²/k²、σ も /k²。`_shelx_F_calc_maximum` は混ぜた強度の最大の平方根のように見える（D-105 の一般の双晶と同じ）が、HKLF 5 では厳密には確かめていない（分からなかったこと）。
- **LIST 6**: 行は **Fourier 用の併合のクラス**（`R1 = … for N unique reflections after merging for Fourier` の N）。Fo′²（LIST 6 の `_refln_F_squared_meas`）は、測定行ごとに
  `Fo′² = (Fo²/k²) × |F0(h_観測)|² / (Σ_j s_j |F(h_j)|²)`
  （F0 は f″ = 0 の構造因子、分母は混ぜた強度。k² を割った尺度）、σ′ も同じ倍率（**T-1b で違った: σ′ には倍率を掛けず、併合の σ′ = (Σ 1/σ_i²)^(−1/2)、σ_i は σ/K**。T-1b の節の 2 節）、Fc は `|F0(h_観測)|`、位相は `F0(h_観測)` の位相。**成分の指数の構造因子は Fo′ の式の分子に入らない**（観測の行の指数だけ）。確かめた 3 種の行（`exp_fcf_list6`）:
  - 単独の batch 1（尺度 0.7）: Fo′² = Fo²/0.7 × |F0|²/|F|²（0.7 を割り、f″ を外す）。
  - 単独の batch 2（尺度 0.3）: Fo′² = Fo²/0.3 × …。
  - 重なる行（成分 −2 と観測 1）: Fo′² = |F0(観測の指数)|² のノイズ無しの値（混ぜた Fo² を混ぜた Fc² で割って観測の成分に配る）。
  雑音つきの合成（`exp_fcf_list6_noisy`。1 つの測定だけのクラス 544）の重なる行で、式の値との比が 0.9977 で一定（Fo のとり方の細部か散乱因子の表の違い。式の形は、batch の尺度だけを割る式や、観測の指数の |F0|² そのものより合う）。
  同じクラスの複数の測定行は、HKLF 4 の LIST 6 と同じ重み（`fourier_data.classes`、D-35）で併合するように見える（697 クラス、866 測定行。重みの規則そのものは確かめていない）。この Fo′ の式は D-105 の「混ぜた強度を分母にした補正」と同じで、法則による「成分 1」が「観測の行」になるだけ。
- **LIST 3・5・7・8**: どれも書く（HKLF 5 でも HKLF 4 でも）。LIST 8 は `d-spacing` と `1/sqrt(w)`（`_shelx_refinement_sigma`）の列つき。takanawa の LIST は 4・6 だけ（spec §5）なので、そのまま。
- **エラー**: HKLF 5 と LIST の組でのエラーは無い。

### 3.6 差フーリエと Q ピーク

`exp_fourier_hklf5`。FMAP 2、PLAN 5。構造の原子 1 つを外し、HKLF 5 のデータ（重なる行、単独の行、片方の領域だけの行）と、同じ構造の HKLF 4（重なり無し）で比べた。Q1 は外した原子の位置（真 0.5603 0.6820 0.1031）に出る（HKLF 5: 0.5562 0.6823 0.1035、高さ 8.48。HKLF 4: 0.5581 0.6819 0.1030、10.01。高さの差は反射の数の違い）。**差フーリエは LIST 6 と同じ Fo′（3.5）を使うと見てよい**（脱双晶した値で原子が出る）が、takanawa の差フーリエで Fo′ の式と合わせた位置・高さの比べはまだ（実装の step で shelxl の .res の Q と比べる）。`Highest peak`・`Deepest hole` の行は HKLF 4 と同じ形。

### 3.7 Flack・Parsons

`exp_twin_with_hklf5`、`exp_twst`、`exp_flack_hklf5`。

- 非中心対称（P2₁、f″ のある S）の HKLF 5 では、`Flack x = … by classical fit to all intensities` と `… from N selected quotients (Parsons' method)` の行が出る。BASF なしでは `** Classical Flack determination preferred because s.u. lower **` も出た。
- **値の確かめ**（`exp_flack_hklf5`。S の f″ = 5、真の反転の分率 0.30、領域 2 の分率 0.25、行の半分が重なる行、雑音あり）: **classical は 0.294(9) で真の値を取り戻す**（重なる行も混ぜた Fc² で正しく扱う）。**Parsons は 0.252(4) で真の値から外れる**（領域の分率 0.25 に近いが、偶然かは分からない）。重なる行の無い対照（全行が batch 1 の単独）は、classical 0.293(8)、Parsons 0.294(3)（同じデータの HKLF 4 は 0.292(11)、0.294(3)）。つまり**重なる行があると shelxl の Parsons の x は真の値からずれ、その規則（どの行を選び、Fo と Fc をどう使うか）は単純な式では再現できない見込み**。classical の su は HKLF 5（8）と HKLF 4（11）で違う（n_F の数え方）。
- 実データ COD 2022814（P2₁、HKLF 5、EXTI あり、4 節）は shelxl が `Flack x = 2.943(751) by classical fit …`、`-1.542(999) … (Parsons' method)`、`** Absolute structure cannot be determined reliably **` を書き、CIF の Flack 2.9(7) と classical が一致する。
- takanawa の一般の HKLF 4 の双晶 n = 2 は `Warning: classical absolute-structure x and su are not verified for this model` と名指している（D-107）。HKLF 5 の組も、式を確かめるまでは名指しが妥当（決める点 9）。
- su は **TWST で変わる**（3.8）。

### 3.8 TWST

`exp_twst`（HKLF 5 と HKLF 4 + `TWIN 1 0 0 0 -1 0 0 0 -1 2` の BASF あり・なし、TWIN なしの HKLF 4 に TWST 0、1、2、3、−1 と、なしを組み合わせた 30 入力）。

- **効くのは `Reflection statistics for …` の見出しと数だけ**。R1・wR2・GooF・.fcf・.res（`TWST n` の行のエコーと日時を除く）・.lst のほかの節は TWST で変わらない（`hklf5_basf_twst*` の .fcf と .res の diff が空）。例外が 1 つ、**Flack の su が変わる**（`-0.019(18)` が `(17)`（TWST 0）と `(19)`（TWST 2）になる。**推測**: takanawa の su の規則 √((n − p)/(n_F − p))（`cod-comparison.md`）の n_F が、TWST の統計の数に依る）。TWST 2 では Friedel 対が 0 になり、`No quotients, so Flack x determined by classical fit to all intensities` と書く。
- **既定**（TWST なし）: TWIN があり n > 0 で BASF があるか、HKLF 5 で BASF があれば `twin component 1 only (TWST 1 set)`、そうでなければ `all twin components combined (TWST 0 set)`。TWIN なしの HKLF 4 は TWST 0。**`BASF 0` と書けば TWST 1**（BASF の行があればよい）。今の `listing_values.twin_statistics` の規則（TWIN で n > 0 かつ BASF）と合う。HKLF 5 では TWIN が無いので「BASF があるか」だけ。
- **値の効き方**: `TWST 0` は BASF があっても `all twin components combined (TWST 0 set)`。`TWST 1` は BASF があるとき `component 1 only (TWST 1 set)`、BASF が無いときは TWST 0 の見出し（値を無視）。`TWST 2` は BASF があるとき `twin component 2 only (TWST 2 set)`、BASF が無いと無視。**TWIN も BASF も無い HKLF 4 では TWST の値は無視**（TWST 0 の見出し）。**負の値は既定（1）**。**成分の数を超える値（2 領域に TWST 3）は `** No reflections with given TWST component number **` で止まる**（見出し `twin component 3 only (TWST 3 set)` を書いて止まる。.fcf は空）。
- **数**: HKLF 5 の `twin component n only` は、**|batch| = n の行**（負の成分の行も正の観測の行も）の指数の集まりの統計（`exp_twst2_count`。batch 1 が 774 行、−2 が 458 行、2 が 112 行の入力で、TWST 1 は 774、TWST 2 は 458 + 112 行の異なる指数 506 と一致。`found` の 2 列めは d > 0.833 Å の数）。TWST 0（全部）は全部の行の指数（成分の行も含む。1569 データで 1634 1617、Laue 931 914。最大分解能の d も成分の指数に引かれて 0.805 に下がる。`d > 0.805A (CIF: max)`）。TWST 1 は測定行の指数のクラスの数（HKLF 5: 1569 データで point group 1569、Laue group 866、Friedel 対 703）。`possible` の列は、その集まりの d_min で決まる（TWST 2 は 1095 980 など）。HKLF 4 + TWIN は TWST 0 で 1700 1667（`TWIN` の行列を全反射に掛けた指数を足す）、TWST 2 は行列を掛けた指数（1569 1536、Laue 866 848、Friedel 703 688）。
- `.res` は `TWST n` の行をそのまま書く（`TWST 0` 等）。

### 3.9 ABIN

`exp_abin_basics`、`exp_abin_fvar`、`exp_abin_n2`、`exp_abin_coverage`、`exp_abin_friedel`、`exp_abin_friedel2`、`exp_abin_hklf5`、`exp_abin_twin4_metric`。構造の原子 2 つ（5 原子残し）を外し、外した原子の A、B（f″ は 0）を .fab に書き、完全な構造の強度を観測にした。

- **式（確かめた）**: `Fc² = k² |F_原子 + c(h)·(A + iB)|²`。k は OSF（FVAR 1）で、**A + iB には k より前に足す**（k²|F + A + iB|² で L.S. 0 の wR2 = 0.0000。|kF + (A + iB)|² では 0.0127）。
  `c(h) = (n1 の係数) × exp(−8π² · U · s²)`、`s = sinθ/λ`（`s² = 1/(4d²)`）。
  - `ABIN`（数なし）、`ABIN 1`、`ABIN 1 1`、`ABIN -1`、`ABIN 1 0`: 係数 1、減衰なし。
  - `ABIN 0`: 使わない（c = 0。.fab を読みもしない）。
  - **`ABIN n1`（n1 ≥ 2）**: 係数は **FVAR n1**（精密化するパラメータ。FVAR にその番号が無いと `** ABIN refers to unset FVAR **`）。n1 が負のときは絶対値（`ABIN -2` = `ABIN 2`）、整数でない値は丸める（`ABIN 1.5` = `ABIN 2`）。
  - **`ABIN n1 n2`（n2 ≥ 2）**: さらに U = **FVAR n2** で `exp(−8π²·U·s²)` の減衰（精密化する）。n2 = 0、1、負は減衰なし。FVAR 0.99 0.5 0.8 で `ABIN 1 2`: c0 = 1.0000、U = 0.5000（フィットの rms 0.003）。`ABIN 2 3`: c0 = 0.5000、U = 0.8000。`ABIN 3 2`: c0 = 0.8000、U = 0.5000。
  - A と B は同じ c(h) で掛かる（非中心対称では B ≠ 0。B の係数を分けるのではない。中心対称の合成は B = 0 で区別できなかったが、この形が自然）。
  - FVAR n1・n2 は精密化される（FVAR 2 を 0.9 から 0.5 に収束させた。`refine_fvar2`。パラメータ表に `FVAR  2` の行）。**微分は takanawa 側で足す**（smtbx の `f_mask` は定数なので FVAR の列が無い）。
- **.fab の書式**: **自由書式で読む**（`3I5,2F10.2`、`3I4,2F8.2`、`3I4,2F10.4`、スペース区切りの `h k l A B` のどれも同じに読めた）。列がくっつく書式は確かめていない。**`0 0 0` の行で読みを止める**（その後ろの行は読まない。途中に置くと後ろのクラスが足りず `TERMINATED BECAUSE 374 PARTIAL STRUCTURE FACTORS MISSING`）。終わりの `0 0 0` の行は無くてもよい（COD の 5 件は付けていない）。空行は読み飛ばす（`exp_abin_fab_end`）。COD の実物は 2 通り（`3I5,2F10.2` の固定幅が 2023248・2023273、先頭の空白を落とした自由書式が 2023116。CIF の text field が空白を落とした可能性もある）。
- **指数の対応**: データの類の **どの同値な指数（Friedel の反対も）で書いてもよい**（cctbx の asu の指数、shelxl の representative、全部の同値な指数、別の同値な 1 つ、のどれでも R1 0.0000。A、B の符号・位相は shelxl が対称操作で写す）。.fab の**余計な指数の行**（データに無い `9 9 9`）は、`0 0 0` の前でも後ろでも無視。**データのクラスの分が無いと** `** TERMINATED BECAUSE 161 PARTIAL STRUCTURE FACTORS MISSING **`（数は足りない**クラス**の数）。.fab が無いと `** CANNOT OPEN FILE name.fab **`。.fab があって ABIN が無いと .fab は使わない。同じ指数が 2 行あるときは値が効く（どちらが勝つかは確かめていない）。
- **Friedel の対（非中心対称、外した原子に f″ あり）**: .fab に h と −h の両方を書いても、h だけを書いても、R1 はほぼ同じ（0.0196 と 0.0196。完全な構造の観測との差は f″ の分で残る）。**−h の A、B は h の共役のように扱われ、−h の行の A、B は独立には使われない**ように見える（片方の行を 300+300i に汚すと、どちらの側でも wR2 が 0.5〜0.98 に壊れる。`exp_abin_friedel2`）。両方書いたとき両方が効く（平均？）かは確かめていない。MERG 2 と 3 のどちらでも同様。
- **HKLF 5 と ABIN（および HKLF 4 + TWIN と ABIN）**: A + iB は**成分ごとに、各行の自分の指数**で足す（`Fc² = k² Σ_j s_j |F(h_j) + c(h_j)(A + iB)(h_j)|²`。HKLF 5 の合成で R1 0.0000、観測の指数の A、B を全成分に足すと 0.15）。**.fab に成分の指数のクラスが全部要る**（観測の指数だけだと `TERMINATED BECAUSE 300 PARTIAL STRUCTURE FACTORS MISSING`）。HKLF 4 + TWIN（計量を保つ法則、P2₁2₁2₁、a = b）でも各成分の指数で足す（wR2 0.0000）。
- **.lst・.fcf・差フーリエ**（`exp_abin_outputs`）: ABIN の行は .ins のエコーに出て、`ABIN` は .res にそのまま書かれる。**.lst に ABIN 専用の節・行は見つけていない**（エラー行以外）。**.fcf の Fc² は A + iB を含む値**（LIST 4 の Fc² が `|F + c(A+iB)|²` に 0.003 以内で合う）。**LIST 6 の Fc と位相も A + iB を含む**（反射 (2 0 0) で Fc 73.11 = |F_原子 + F_外した原子|、原子だけなら 54.71）。**差フーリエは A + iB を含む Fc で作る**: 外した原子を .fab に入れると Q ピークが 0.00 に消え、.fab なしでは外した原子の位置に Q1 9.53、Q2 7.25 が出る。
- **COD の実物**（下の 4）: 5 件すべて HKLF 4 + `ABIN`（数なし）、shelxl がそのまま完走して CIF の R1・wR2・GooF を再現した。**3 件は中心対称**（P-1 が 2023248・2023273、R-3 が 2023116）、2023029（P2₁/c）も中心対称、2023343（I2/a）も中心対称。非中心対称の実物は無い。

## 4. COD の実データ

**探し方**: `probe_t0_cod.py`（`probe_stage4_cod.py` の形）。COD の `www.crystallography.net` は今日は繋がらず（20 秒で応答なし）、**Granada のミラー（`https://qiserver.ugr.es/cod/`）**で、1 件ごとに 2 秒あけ、User-Agent に個人の情報は入れていない。番号の範囲は IUCr の Acta E（2023〜2024 年）の 2023000〜2023100、2023300〜2023500、2022600〜2023000、2243700〜2244300 の順に決めた（実際に見た範囲は下の「状況」）。前の探しで取ってあった `out/*/cod-search/` の CIF（2023100〜2023299）はそのまま写して使った（ダウンロードしていない）。

**見つかったもの（`_shelx_res_file` に `HKLF 5` か `ABIN` があり、`_shelx_hkl_file`（ABIN は `_shelx_fab_file` も）があるもの）と、shelxl でそのまま回した結果**（`probe_t0_cod_run.py`。`out/t0/exp/cod/<番号>/`）。すべて完走し、CIF の R1(gt)・wR2・GooF と、パラメータ数、BASF の値が一致（GooF の末尾 1 は丸め）。

| COD | 種別 | 空間群（TITL） | 領域・BASF | 測定行 | パラメータ | shelxl（R1(gt)、wR2、S） | CIF | 同じ .res の命令 |
|---|---|---|---|---|---|---|---|---|
| 2022607 | HKLF 5 | - | 2 領域、BASF 1 個 | 8416 | 227 | 0.0475、0.1384、0.883 | 同 | MERG OMIT×1 AFIX |
| 2022623 | HKLF 5 | P2(1)/c | 2 領域、BASF 1 個 | 4182 | 221 | 0.0409、0.1142、1.042 | 同 | DFIX EXTI AFIX |
| 2022685 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 3773 | 89 | 0.0374、0.0762、1.063 | 同 | MERG OMIT×1 AFIX |
| 2022754 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 4411 | 192 | 0.0353、0.1023、1.065 | 同 | OMIT×2 AFIX |
| 2022786 | HKLF 5 | - | 2 領域、BASF 1 個 | 6257 | 132 | 0.0387、0.0758、1.037 | 同 | DFIX OMIT×2 AFIX |
| 2022787 | HKLF 5 | - | 2 領域、BASF 1 個 | 5038 | 132 | 0.0356、0.0756、1.077 | 同 | DFIX OMIT×2 AFIX |
| 2022814 | HKLF 5 | P2(1) | 2 領域、BASF 1 個 | 11357 | 315 | 0.0482、0.1305、1.053 | 同 | EXTI OMIT×2 AFIX |
| 2022817 | HKLF 5 | - | 2 領域、BASF 1 個 | 5665 | 303 | 0.0414、0.0900、1.030 | 同 | EXTI MERG AFIX |
| 2023075 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 7742 | 314 | 0.0578、0.1622、1.033 | 同 | MERG AFIX |
| 2023091 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 9189 | 188 | 0.0654、0.2189、1.089 | 同 | DFIX ISOR MERG PART SIMU OMIT×23 AFIX |
| 2023092 | HKLF 5 | C2/m | 3 領域、BASF 2 個 | 3236 | 54 | 0.0675、0.2288、1.040 | 同 | DFIX MERG OMIT×1 |
| 2023094 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 8664 | 536 | 0.0395、0.1022、1.050 | 同 | SADI OMIT×6 AFIX |
| 2023098 | HKLF 5 | P2(1)/n | 2 領域、BASF 1 個 | 8891 | 194 | 0.0223、0.0449、0.767 | 同 | AFIX |
| 2023215 | HKLF 5 | P2(1)/c | 2 領域、BASF 1 個 | 4276 | 102 | 0.0251、0.0498、0.998 | 同 | SHEL OMIT×7 AFIX |
| 2023216 | HKLF 5 | P2(1)/n | 2 領域、BASF 1 個 | 4116 | 102 | 0.0277、0.0401、0.797 | 同 | SHEL OMIT×1 AFIX |
| 2023222 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 9114 | 212 | 0.0354、0.0552、0.820 | 同 | SHEL OMIT×1 AFIX |
| 2023253 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 63949 | 234 | 0.0388、0.0606、0.879 | 同 | MERG OMIT×1 AFIX |
| 2023283 | HKLF 5 | P2(1)/n | 2 領域、BASF 1 個 | 15440 | 191 | 0.0362、0.1044、1.086 | 同 | SHEL OMIT×3 AFIX |
| 2023298 | HKLF 5 | P21/c #14 | 2 領域、BASF 1 個 | 2745 | 49 | 0.0505、0.1589、1.116 | 同 | OMIT×1 AFIX |
| 2023334 | HKLF 5 | P21/n #14 | 2 領域、BASF 1 個 | 5418 | 121 | 0.0352、0.0917、1.189 | 同 | OMIT×4 AFIX |
| 2023362 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 7452 | 486 | 0.0692、0.2064、1.046 | 同 | PART SADI SIMU OMIT×5 AFIX |
| 2023391 | HKLF 5 | Pbnm Eu3SiO @1 | 2 領域、BASF 1 個 | 3694 | 30 | 0.0491、0.1396、1.128 | 同 | EXTI |
| 2023413 | HKLF 5 | P2(1)/c | 4 領域、BASF 3 個 | 3820 | 91 | 0.0438、0.0873、1.048 | 同 | OMIT×1 AFIX |
| 2023478 | HKLF 5 | P2(1)/c | 2 領域、BASF 1 個 | 2284 | 117 | 0.0471、0.1427、1.043 | 同 | EXTI OMIT×2 AFIX |
| 2023489 | HKLF 5 | P2(1)/c | 2 領域、BASF 1 個 | 1846 | 136 | 0.0292、0.0667、1.054 | 同 | OMIT×2 AFIX |
| 2023490 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 4777 | 297 | 0.0496、0.1487、1.037 | 同 | DFIX PART SHEL OMIT×15 AFIX |
| 2023494 | HKLF 5 | P-1 | 2 領域、BASF 1 個 | 7790 | 514 | 0.0413、0.1167、1.071 | 同 | OMIT×8 AFIX |
| 2023029 | HKLF 4 + ABIN | P2(1)/c | — | 41975 | 419 | 0.0502、0.1084、1.020 | 0.0502、0.1083、1.019 | OMIT×1 AFIX |
| 2023116 | HKLF 4 + ABIN | R-3 | — | 51761 | 399 | 0.0397、0.0974、1.031 | 同 | SIMU OMIT×4 AFIX |
| 2023248 | HKLF 4 + ABIN | - | — | 17642 | 226 | 0.0452、0.1139、1.016 | 同 | SHEL OMIT×2 AFIX |
| 2023273 | HKLF 4 + ABIN | P-1 | — | 20510 | 277 | 0.0270、0.0671、1.064 | 同 | AFIX |
| 2023343 | HKLF 4 + ABIN | I2/a | — | 21998 | 432 | 0.0769、0.1228、0.986 | 同 | PART SHEL OMIT×8 AFIX |

（HKLF 5 の 27 件と HKLF 4 + ABIN の 5 件。「同」は CIF の R1(gt)・wR2・S（丸めの 1 末桁を除く）が shelxl の最終と同じ。パラメータ数は CIF の `_refine_ls_number_parameters` とも一致。`ABIN` の件の .fab: 2023248・2023273 は `3I5,2F10.2`、2023116 は自由書式。2023092 の DFIX は小文字の `dfix` の 2 行。）

**実データの傾向**（HKLF 5 の 27 件）: 全件 BASF あり（1 個が 25 件、2 個 1 件（2023092）、3 個 1 件（2023413））。batch は 1 と 2（と 3、4）、成分は −2（`−1` と観測 2 の形が 2023253）。TWIN と同時の例、SWAT・SUMP・EADP・SAME・TWST・ABIN との同時の例は無い。AFIX（riding H）は 25 件、OMIT h k l は 22 件、SHEL は 5 件、.ins に MERG 行があるのは 7 件（`MERG 2` が 2023075 など）。**EXTI は 5 件**（2022623、2022814、2022817、2023391、2023478。BASF と同時）、DFIX は 6 件、SADI 2、SIMU 2、ISOR 1、PART 3 件（2023091、2023362、2023490）。**非中心対称は 2022814（P2₁、EXTI あり、11357 行、315 パラメータ）の 1 件**で、shelxl の最終に `Flack x = 2.943(751) by classical fit`、`-1.542(999) … (Parsons' method)`、`** Classical Flack determination preferred because s.u. lower **`、`** Absolute structure cannot be determined reliably **`（CIF の Flack は 2.9(7)）。ABIN の 5 件はすべて HKLF 4 で、`ABIN` は数なし、すべて中心対称、TWST は 1 件も無い。

**tests/data/ に入れる候補**（今は入れない）: HKLF 5 は **2023298**（P2₁/c、軽い、49 パラメータ、2745 行）、**2023216**（P2₁/n、102、4116）、**2023092**（C2/m、3 領域、54）、**2023413**（4 領域、91）、**2023391**（Pbnm、30 パラメータ、EXTI、AFIX なし）、**2023478**（P2₁/c、117、EXTI）、**2023253**（成分 −1 と観測 2、大きい 63949 行。速さの試験に）、**2023091**・**2023362**・**2023490**（restraint・PART 付き）、**2022814**（非中心対称 P2₁、EXTI。Flack を確かめるとき）。ABIN は **2023248**（P-1、226、.fab `3I5,2F10.2`）、**2023273**（P-1、277）、**2023116**（R-3、399、.fab 自由書式）。

**状況**: 探しは範囲を決め切らずに止めた（指示の 2000 件に対し、ダウンロードは約 520 回: 取得した CIF 507 件と 404 の 15 件）。見た番号: 2022600〜2022820（Acta E 2023 年の volume 79 の一部）、2023000〜2023100、2023300〜2023500（volume 80）。前の探しのキャッシュ（`out/*/cod-search/`、2023100〜2023299）もそのまま読んだ。`2243700〜2244300` と 2022820〜2023000 は見ていない。見た CIF は、ダウンロードした 507 件と、前の探しのキャッシュ 2023100〜2023299 の約 200 件で約 700 件。そのうち HKLF 5 が 27 件、ABIN が 5 件（HKLF 5 の約 3.9%、ABIN の約 0.7%）。ほかの年代（Acta Cryst. C・E の別の巻、IUCrData）や、HKLF 5 と ABIN を同時に使うもの、TWST を書いたものは、この範囲に無かった。**`www.crystallography.net` は今日は繋がらず**（20 秒で応答なし）、Granada のミラー（`qiserver.ugr.es/cod`）だけを使った。

## 5. 分からなかったこと

1. **HKLF 5 の TWST n の `possible` の列**（その集まりの d_min で決まるように見えるが、決まり方の細部）。
2. **Flack・Parsons の式**（HKLF 5 の組。重なる行があると shelxl の Parsons の x が真の値からずれる理由、どの行を選び Fo・Fc をどう使うか）、`_shelx_F_calc_maximum` の定義（HKLF 5 の LIST 4・6）、LIST 6 の併合の重み。
3. **ABIN の .fab に Friedel の対の両方があるとき**の扱い（片方が使われるか平均か）と、同じ指数が 2 行あるとき。
4. **ABIN の B の係数**（非中心対称。中心対称の合成は B = 0 で区別できなかった）と、LIST 6 の Fo′ の式が A + iB を含む Fc で変わるか（Fc は含むと確かめた）。
5. **.fab の書式の限界**: 列がくっつく固定書式（`-1234.56-5678.12`）は確かめていない。タブ・CRLF・終わりの行の有無。
6. **L.S. > 0 での ABIN の su**（FVAR n1・n2 を含めた共分散、n1・n2 を原子の占有率と共有したとき）。
7. **HKLF 5 の最終の batch の行が負で終わる**（正の行が無いまま EOF）、batch が空欄、4 桁の batch。
8. **HKLF 5 の `Max. 2-theta`**が成分の指数の d を含むか（指数の範囲の行は含む。3.2。合成では `Max. 2-theta` に差が出なかった）。
9. **HKLF 5 の OMIT s > 0 の細部**（`Data suppressed` の数え方。takanawa は s > 0 をエラーのまま）。
10. **波長が違う行（HKLF 5 の 8 列めの f8.4）**・**HKLF 6**。
11. **COD の探しの残り**（4 節の「状況」: 2022820〜2023000、2243700〜2244300 は見ていない。別の年代・巻も）。

## 6. 持ち主に決めてもらう点

1 点ずつ、選べる形とおすすめ。

1. **HKLF 5 の領域の数**。(a) 2 領域だけ、(b) 2〜3、(c) 任意（BASF の数 = 領域の数 − 1、4 領域まで確かめた）。**おすすめ (c)**: 実装は N に依らず、実データに 3 領域（2023092）、4 領域（2023413）がある。合成の 2・3・4 領域と COD で比べる。
2. **batch の読み方**。(a) shelxl の規則どおり（成分 = 負の行の並び、最後の正の行が観測、|batch| = 1 は 1 − ΣBASF、n ≥ 2 は BASF n−1、成分の −1 も可）、(b) 確かめた並びだけ受け付ける。**おすすめ (a)**。shelxl が止める入力（batch 0、BASF の数 + 1 を超える |batch|、書式違い）は同じ文言 `REFLECTION n HAS WRONG FORMAT`（n は .hkl の行番号）で止める。観測の行が先の並び（shelxl は止めず、意味のない結果）は、読みの規則（負の行を溜めて、正の行で閉じる）をそのまま実装すると shelxl と同じ結果になるが、**確かめた形ではない**ので、最後の群が正の行で閉じない入力と合わせてエラーにするのがおすすめ。
3. **TWIN と HKLF 5 の組**。shelxl は `** ILLEGAL TWIN/HKLF COMBINATION **` で止める。**おすすめ**: 同じ文言で止める。
4. **BASF なし**。(a) shelxl と同じ（全領域 1/N に固定。N = batch の絶対値の最大）、(b) エラー。**おすすめ (a)**（2、3 領域で確かめた。ただし実データは全件 BASF あり）。BASF が領域の数 − 1 より多い入力（shelxl は黙って受け付け、余分な BASF は精密化に入り、`1 − Σ` だけに効く）は、**おすすめ: エラー**（確かめた形でなく、実害がない）。
5. **MERG と HKLF 5**。shelxl は MERG 1〜4 と既定を 0 にして `MERG code changed to 0 …` を書く。**おすすめ**: 同じ。**MERG 0 のデータの節の形**（`Reflections read`・範囲・`Systematic absence violations`・`Data suppressed, R(sigma)`）は HKLF 4 + MERG 0 と同じなので、HKLF 5 の実装で出来る。**HKLF 4 + MERG 0 を受け付けるか**（今はエラー、spec §5）は別に決める（おすすめ: HKLF 5 の step では受け付けず、統計は内部の形だけ共有する）。
6. **HKLF 5 と組にできる命令の範囲**。実データは AFIX（riding H）、restraint（DFIX、SADI、ISOR、SIMU）、PART、OMIT h k l、SHEL、EXTI（5 件）。SWAT は shelxl が使えて規則が分かった（混ぜた強度に掛ける）が実データに無い。**おすすめ**: 第 1 の step は **riding H（AFIX・HFIX）と今受け付ける restraint（HKLF 4 で比べた形）、PART、OMIT h k l、SHEL、OMIT 2θ、HKLF s・sm** まで（restraint と PART は実データ 4〜5 件で比べる）。**EXTI は第 2 の step**（D-105 の混ぜた強度の道を HKLF 5 の行に広げる。合成と、実データ 2023391（30 パラメータ、AFIX なし）・2023478・2022623・2022817）。SWAT・SUMP（BASF との）・EADP・SAME・自由変数は、実データに無いので**エラーのまま**。HKLF の行列は、成分の行にも掛ければ shelxl と同じ（確かめた）が、実データ無し、**おすすめ: 恒等のまま**（今のエラーのまま）。
7. **.fcf の LIST 4・6**。**おすすめ**: 両方書く（式は 3.5）。LIST 3・5・7・8 は今のエラーのまま。
8. **差フーリエと Q ピーク**。**おすすめ**: 出す（LIST 6 の Fo′ を使う）。比べ合わせは shelxl の .res の Q（位置 0.02 Å、高さ）。
9. **Flack・Parsons**。**おすすめ**: HKLF 5 の組は書かずに名指す（D-107 の一般の双晶 n = 2 と同じ）。重なる行があると shelxl の Parsons の x が真の値から外れる（3.7）ので、式を確かめるのは別の step で後。非中心対称の HKLF 5 の実データは COD 2022814（P2₁、EXTI あり。shelxl の classical 2.943(751)、CIF 2.9(7)）の 1 件があり、式を確かめる step で使える。
10. **TWST の範囲**。(a) 命令を読み、見出しと数だけ（3.8の規則）、(b) HKLF 5 の step に含めず後。**おすすめ (a) を HKLF 5 の step に入れる**。HKLF 4 の TWIN の TWST（成分 2 以上の数え方）は確かめた形だけ（TWST 0、1、既定、無視される組、成分数を超える値はエラー）。HKLF 5 の TWST n は「|batch| = n の行の指数」の統計（3.8）で確かめた。Flack の su が TWST で変わる件は、Flack を名指す間は無関係。
11. **ABIN の範囲**。(a) `ABIN` 単独（係数 1、減衰なし）だけ、(b) + n1（FVAR の係数）、(c) + n2（U の減衰）。**おすすめ: まず (a)**。実データの 5 件がすべて `ABIN` 単独、かつ中心対称。(b)(c) は FVAR の列の微分が要り、実データが無いので次の step。非中心対称の ABIN（Friedel の扱いが未確認）は**エラーのまま**にして、中心対称だけ。HKLF 4（MERG 2 の併合済みの 1 反射に 1 つの A + iB）から。
12. **ABIN と双晶**。HKLF 5・HKLF 4 TWIN との組は shelxl で各成分の指数の A + iB（確かめた）。**おすすめ**: 後の step（HKLF 5 の step の後）で、実データが無い（COD の ABIN は 5 件とも HKLF 4 で双晶なし）ので合成の比べだけ。それまでは ABIN と TWIN・HKLF 5 の組はエラー。
13. **確かめた形だけ受け付けるか**。**おすすめ**: 受け付ける（原則どおり）。上の 2〜12 で「確かめた形」を決め、残りはエラー。
14. **COD の CIF を `tests/data/cod/` に入れるか**。**おすすめ**: 入れる（HKLF 5 は 2023298、2023216、2023092、2023413、EXTI の 2023391・2023478、restraint・PART の 2023091・2023362・2023490、非中心対称の 2022814、速さの 2023253。ABIN は 2023248、2023273、2023116）。実装の step で比べ合わせの試験に使う。持ち主が決める（今は入れていない）。

## 7. 実装の step の案

順は HKLF 5 → TWST → ABIN。HKLF 5 が大きいので 3 つに分ける。

**T-1a: HKLF 5 の読みと精密化（L.S. と統計量）**。大きい。
- 中身: `.hkl` の batch の読み（`reflections.py` の新しい `read_hklf5`/`prepare_hklf5`: 行ごとの配列、群の作り、OMIT s の切り、HKLF s・sm、SHEL・OMIT 2θ を行ごと、系統消滅は群、OMIT h k l は観測の行、併合なし）。`Refinement` に `twin_fraction` と、行ごとの成分（指数、尺度の種類）を持たせ、**自前の BLAS-3 行**（分率の微分は 2 節の式）。BASF の数・既定の固定、`MERG` の書き換えと警告。`policy.py` の検査（TWIN との組 `ILLEGAL TWIN/HKLF COMBINATION`、`REFLECTION n HAS WRONG FORMAT`）。.lst のデータの節（MERG 0 の形）と見出し（TWST の規則は今のまま）、標準出力に `Data:` 行を出さない。.res の BASF（済）。**指数が重なる行を許す `fo_sq` の形**と、それを指数で引く所（`fcf.py`、`fourier_data.py`、リスト表、統計）の洗い出し。
- 触る: `reflections.py`、`job.py`、`refine.py`、`normal_eqns.py`、`shelx/policy.py`、`shelx/build.py`（NOT_APPLIED は TWST・ABIN のまま）、`listing.py`・`listing_values.py`、`stats.py`、`tests/unit/*`、`tests/shelxl/test_hklf5.py`（新規）。fork は行の作り方だけ（`fork_blocks` は変えない）。
- 合否: §2 の基準で shelxl と比べる（L.S. 0 と L.S. 15 の両方）。**合成**: 2・3・4 領域（P2₁/c、P-1）、重なる行・単独・片方の領域だけの行・成分 −1 と観測 2、BASF あり・なし、OMIT h k l・SHEL・OMIT 2θ・HKLF s、負の Fc²。**COD**: 2023298、2023216、2023092、2023413、2023253（−1 と 2）、restraint・PART の 2023091・2023094 は受け付ける範囲に入れるなら。調整に使わなかった入力（合成の別の seed、COD の別の 2〜3 件）で確かめる（AGENTS.md の規則）。
- 試験の形: 単体（batch の読み、群、尺度、微分の中心差分、エラー文言）、shelxl との比べ合わせ（`tests/shelxl/`、合成）、COD の slow。
- 見込み: **Sonnet の作業者 2 本、各 3〜4 時間**（読み・policy・統計と、行・精密化。順に）、レビュー（Opus）high 1 回 + 見直し。
- 危ないところ: (1) **重複する指数の行**。今のコードは `fo.indices()` を data・sigma・fc_sq と並べて位置で使う所が多く（`normal_eqns.py:96`、`refine.py:1578-1640`、`fourier_data.py:124-131`、`weighting.py:231`）重複していても動くが、指数の集合として扱う所（`fourier_data.build`・`classes` のクラス併合 `:141`、`fcf.py:318`、`reflections.reflection_statistics` `:462`、`refine.py:1869`、`absolute_structure.py:59`）は行ごとの形に直す必要がある。fork の経路は行の位置で分けるので影響が小さい。(2) 行の数が大きい実データ（2023253 は 63949 行、234 パラメータ。takanawa の反射ごとの `linearise` の Python のループで 1 サイクルの時間）。(3) smtbx の分率の微分を使う誘惑（2 節。使わない）。(4) `R1`・`Fo>4σ`・OMIT −2 の切りを測定行ごとに（今の併合済みの配列と数え方が違う）。

**T-1b: .fcf（LIST 4・6）・差フーリエ・Q ピーク**。中。
- 中身: `fcf.py` の測定行ごとの行（LIST 4）と、Fourier の併合の行（LIST 6、Fo′ の式）。`fourier_data.build` に行ごとの Fo′・F0 の入力。差フーリエと Q ピーク・`Highest peak`。Flack は名指し。
- 合否: .fcf の Fc²・Fo²・σ・Fc・位相は §2 の基準（Fc² の差が 0.05σ 未満、位相 1°）、Q ピークは §2 の Q の基準。
- 見込み: Sonnet 1 本、2〜3 時間。レビュー medium。
- 危ないところ: LIST 6 の併合の重み（クラスをまたぐ行の併合）と `_shelx_F_calc_maximum` の定義（確かめていない）。

**T-1c: EXTI と実データの組み合わせ**。中。
- 中身: EXTI（混ぜた強度に掛ける、D-105 の道。BASF と同時）、HKLF 5 と riding H・restraint・PART の組を比べて受け付ける範囲を決める（持ち主の 6 点め）。実データ: EXTI は 2023391・2023478・2022623・2022817、restraint・PART は 2023362・2023490・2023091・2023094。調整に使わなかった別の入力で確かめる。
- 見込み: Sonnet 1 本、2〜3 時間。小さければ T-1a に含める。
- 危ないところ: restraint と一般の双晶の組が前に別の極小に落ちた例がある（twin.md の DFIX 3 成分）。
- **T-1c で済んだ**（「T-1c（issue takanawa_private#12）」の節）。EXTI の組は合成と COD 5 件で比べ、restraint・PART の実データは T-1a で済んでいた（2023091・2023094）。

**T-2: TWST**。小。
- 中身: `lexer` の TWST を読み、`policy` で値を検査（成分の数を超える値は `** No reflections with given TWST component number **` で止める）、`listing_values.twin_statistics` に TWST の規則（3.8）、HKLF 4 の TWIN との組（行列を掛けた指数）と、HKLF 5 との組（|batch| = n の行の指数）。
- 触る: `listing_values.py`、`listing.py`（見出し）、`policy.py`、`shelx/build.py`・`build_iotbx.py`（TWST の `NOT_APPLIED` を外す）。
- 合否: 見出しと数（`Unique reflections found …`）の shelxl との一致、R1・wR2・.fcf が変わらないこと。HKLF 4 の TWIN（28b の入力）と HKLF 5（T-1a の入力）の 0・1・既定・無視される組。
- 見込み: Haiku か Sonnet 1 本、1〜2 時間。Flack の su が TWST で変わる件は Flack を名指す間は無関係。

**T-3: ABIN**。中〜大。
- 中身: .fab の読み（自由書式）、対称で類に写して位相を付ける（`miller.sym_equiv_indices`。cctbx の部品）、`TERMINATED BECAUSE n PARTIAL STRUCTURE FACTORS MISSING`・`CANNOT OPEN FILE` の文言、`Fc² = k²|F + A + iB|²`（DW の `delta` の道に載せる。HKLF 4 + 中心対称から。BLAS-3 の行の微分は `corrected_observable_grad`）。.fcf の Fc²。(b)(c)（n1・n2）は後の step。HKLF 5・TWIN との組は成分ごとの指数。
- 触る: `refine.py`、`normal_eqns.py`、`reflections.py`（.fab の読み）、`shelx/policy.py`、`build.py`・`build_iotbx.py`、`fcf.py`、`fourier*.py`。
- 合否: 合成（中心対称、A + iB を成分ごとに）と COD の 3 件（2023248、2023273、2023116。調整に使わない 2023029・2023343）。
- 見込み: Sonnet 1〜2 本、各 3 時間（ABIN 単独で 1 本）、HKLF 5・TWIN との組を足すなら T-1a のあと。
- 危ないところ: 対称操作の位相の写し（中心でない群の screw・glide）、`f_mask` を使わず DW の道を共有するときの `dwcut` との合成、非中心対称の Friedel（エラーにする）、大きい .fab（2023116 は 51761 行 + .fab 7805 行）。

**依存**: T-1a → T-1b、T-1c、T-2（T-1a の `Refinement` の形に依らないので並行可）、T-3（T-1a の行の形を使う組だけ後）。T-2 と T-3 の単独の部分は T-1a と並べられる（同時に 2 本まで）。

**総量の見立て**: 作業者（Sonnet）で 6〜8 本、延べ 15〜20 時間、レビュー（Opus）3〜4 回。HKLF 5 が最も大きく、T-1a の設計（重複指数の配列）が後の step の形を決めるので、T-1a の設計の確認を T-1b・T-3 の前に入れるのがおすすめ。

## T-1a 1 本目（issue takanawa_private#10）: HKLF 5 の読み・policy・L.S. 0 の .lst と統計量

2026-12-02。ブランチ `feat/t1a-hklf5`。D-130 のうち、HKLF 5 の読み（batch、群、行ごとのフィルタ）、policy、混ぜた Fc² と L.S. 0 の .lst・標準出力・.res を入れた。**L.S. > 0 と CGLS は `takanawa does not refine HKLF 5 data yet (L.S. 0 only)` で止める**（2 本目）。.fcf、差フーリエと Q ピーク、`R1 = … for N unique reflections after merging for Fourier` の行は T-1b まで書かずに名指す。（T-1b で済んだ）基準は shelxl と同じ結果と出力（spec §2、§9、D-87、D-90）。比べた shelxl の行は合成の入力と COD の入力のものだけ（CCDC は使っていない）。

### 1. 結論

- 合成の入力（P2₁/c、P-1、P2₁2₁2₁、P2₁ + f″、2・3・4 領域、BASF あり・なし、成分 −1 と観測 2、重なる行・単独の行・片方の領域だけの行）と COD 9 件（調整用 6、調整外 3。D-131 で 2023283 を調整用に移し、2022754 を調整外に足した。下の「T-1a 直し」の節）を shelxl と L.S. 0 で比べて、R1・wR2・GooF・反射数・パラメータ数・restraint の数・原子・BASF・.res の `BASF` と `HKLF 5` の行・反射の節（`Reflections read` から `Reflection statistics` まで、空行も）・標準出力の行・Most Disagreeable の表が合う。合わないのは 2 つだけ: COD 2023253 の wR2・GooF（0.7 % 大きい。6 節の 1。Most Disagreeable の表は、Error/esd が全行で同じ 0.6 % だけ小さい（wR2 と GooF の差と同じ理由）ので比べていない。4.2）と、riding H の座標の表示の桁の境目（2023413 の H4 y、H7A y）。
- 受け付けない組: TWIN（`** ILLEGAL TWIN/HKLF COMBINATION **`）、batch 0・BASF の数 + 1 を超える |batch|・書式違い（`** REFLECTION n  HAS WRONG FORMAT **`）、末尾が負の行で終わる .hkl、BASF が領域の数 − 1 より多い入力、L.S. > 0、EXTI・SWAT・SUMP・EADP・SAME（TWST・ABIN は今のままエラー）。
- shelxl の振る舞いで T-0 の 3 節に無かった・違っていたものを見つけた（3 節）。大きいのは、**OMIT h k l は線の指数そのまま**（representative ではない。成分の線にも効く）、**落ちた群の成分の線は次に残る群の成分になる**（shelxl が観測の線だけ外して成分の線を残す）、**絶対消滅の観測の測定は、最後の消滅でない成分の指数で表に出る**の 3 つ。

### 2. 配列の設計

#### 2.1 形

HKLF 5 は同じ指数の行が何本もあり、測定行ごとに成分の並び（指数、尺度の種類 = |batch|）を持つ。今の `fo_sq`（併合済みで指数が重ならない `miller.array`）の形を変えずに、**測定行の `miller.array` と、成分の線の別の配列**の組にした（`hklf5.Hklf5Set`、`src/takanawa/hklf5.py`）:

| 配列 | 中身 |
|---|---|
| `fo_sq` | 測定行（残った観測の線）の `miller.array`。ファイルの順、**指数は書いたまま**（漸近単位に写さない、同じ指数が重なってよい）、Fo²（HKLF の s、OMIT s の切りの後）と σ（**観測の線が消滅のときは、最後の消滅でない成分の線の値**。T-1a 直しの 2 節）。`anomalous_flag` は非中心対称なら True（併合しない）。`Refinement.fo_sq` はこれ |
| `scale_index` | 測定行の \|batch\|（尺度の種類。1 は `1 − ΣBASF`、n ≥ 2 は BASF n−1） |
| `offsets`、`component_hkl`、`component_scale_index` | 測定行 i の成分は `component_hkl[offsets[i]:offsets[i+1]]`、その \|batch\| は `component_scale_index` の同じ範囲。成分の Fo²・σ は持たない（使わない） |
| `labels` | 測定行を表に出す指数（観測の指数。観測が消滅なら最後の消滅でない成分の指数。3 節の 8） |
| `measurement_lines`、`component_lines` | 元の .hkl の線の番号（0 から）。試験・調べ用 |

`hklf5.read(text, n_basf)` が .hkl を線ごとに読み（固定書式 3I4、2F8、I4。空欄は 0、`h = k = l = 0` の線で終わる）、`hklf5.prepare(lines, crystal_symmetry, wavelength, options)` が群を作ってフィルタをかけ、`(Hklf5Set, Report)` を返す。`Report` は HKLF 4 と同じ型で、`hklf5 = True`、`n_rejected_groups`（`Reflections read, of which N rejected` の N は群の数）、`merg_message` を足した。

#### 2.2 cctbx の部品を使うか自前か

- **値（Fc²）は cctbx の `xray.observations` を使う**（`miller.array.as_xray_observations(scale_indices=…, twin_fractions=…)`）。`Hklf5Set.as_xray_observations(twin_fractions)` が「成分の線（負の尺度の番号）が測定行の前に並ぶ」全部の線の配列を作って渡すと、smtbx の `crystallographic_ls` が `Σ_j s_j |F(h_j)|²`（各線は自分の指数）を作る。R1・wR2・GooF・重み・尺度は smtbx と takanawa の今の経路（`Refinement`、`stats`）がそのまま出す。BASF は `xray.twin_fraction(値, grad)`（BASF あり: `grad` True、なし: N − 1 個の 1/N、固定）。理由: T-0 の 2 節で値は合うと確かめてあり、`Refinement` の smtbx への依存（尺度の最小二乗、重み、`fc_sq`）をそのまま使える。
- **読み・群・フィルタは自前**（`hklf5.py`）。`iotbx.shelx.hklf.reader` は batch を読むだけで、shelxl の止める規則（`REFLECTION n HAS WRONG FORMAT` と線のエコー）、線ごとの SHEL・OMIT 2θ・OMIT h k l、群ごとの消滅、落ちた群の成分の扱い（3 節）を持たない。`observations.filter_data` の規則は shelxl の SHEL・OMIT とは別（T-0 の 2 節）。
- **微分は使わない**（2 本目が自前で作る。T-0 の 2 節）。L.S. 0 は値だけで足りる。`normal_eqns._refuse_unsupported_corrections`（`normal_eqns.py:49`）が `observations.twin_fractions` があると `NotImplementedError` にするので、policy をすり抜けても BLAS-3 の行には入らない。

HKLF 4 の道は変えていない（`reflections.prepare`、`Refinement` の `twin_components`、`normal_eqns` はそのまま）。

#### 2.3 HKLF 5 の行が通る所、直した所、止めた所

T-0 の「危ないところ (1)」の一覧を確かめた。測定行の配列は「位置で使う所」にはそのまま通り、**指数の集合として使う所は HKLF 5 のとき通らないようにした**（T-1b・2 本目が置き直す）。

| 場所（ファイル:行） | 使い方 | HKLF 5 では |
|---|---|---|
| `normal_eqns.py:96` `indices = ls.observations.fo_sq.indices()`（`accumulate` は行の位置で `indices[index]`） | 位置 | 測定行ごとの形で通る。**2 本目が成分の行を足す所**。今は `:49` で止まる |
| `refine.py:1564-1606` `most_disagreeable`（`fo.indices()`、`fo.d_spacings()`） | 位置 | 通る。**表の指数と d は `Hklf5Set.labels` に替えた**（`:1596`）。HKLF 4 の `fcf.representative` への置き換えは HKLF 5 ではしない（`job.py:1535`。指数は書いたまま） |
| `refine.py:1608` `variance_arrays`（`fo.d_spacings()`） | 位置 | 通る（分散分析の d は観測の指数の d。label との差は未確認、6 節の 7） |
| `weighting.py:231` `_data`（`fo.indices()` は EXTI のときだけ） | 位置 | 通る（EXTI は止めている） |
| `fourier_data.py:124-131`（`miller_array.indices()` で F0 を計算）、`:141` `classes`（`map_to_asu` でクラスに併合） | 集合 | **通さない**: `job.py` が HKLF 5 では `_difference_map` を呼ばず（`:565`）、`.fcf` を書かず（`:2114`）、`r1_after_friedel_merging` を呼ばない（`:1561`）。**T-1b がここを行ごとの Fo′ にする**（**T-1b で済んだ**: 入力の指数を label にするだけで足りた。T-1b の 3 節） |
| `fcf.py:318` `classes = … fo.indices()`、`fcf.document` | 集合 | 通さない（上） |
| `reflections.reflection_statistics`（`:453`。`fo.d_spacings()` と `fo.indices()` から found/possible） | 集合 | 通すが入力を替えた。`listing_values.hklf5_statistics_of` が `hklf5.statistics_set`（\|batch\| = 1 の線、または全部の線の指数を、消滅を除いて漸近単位に写して重複を除いた `miller.set`）を渡す |
| `refine.py:1873`（`su_scale` の `fo_sq.n_bijvoet_pairs()`） | 集合 | HKLF 5 は `n_f = n` に固定。**L.S. > 0 では shelxl の n_F の数え方を確かめる**（2 本目） |
| `absolute_structure.py:59`（`opposite = −fo.indices()` で反転した F を計算）、`ordinary_classical` | 集合 | `ordinary_classical` は `refinement.twin_fractions` があれば `None`（`:52`）→ classical・Parsons・信頼度の 3 つの警告の名指し（D-107 の一般の双晶 n = 2 と同じ形）。値は書かない |
| `refine.py:260` `dw_correction.differences(fo_sq.indices())`、`:342`（EXTI）、`:370`（SWAT） | 位置 | EXTI・SWAT は policy が止める。U が下限より下の原子（`_held`）は成分の指数に補正が付かないので `NotImplementedError`（`refine.py:_setup`） |
| `torsion.place(model, fo_sq)`（HFIX 137・147 の座標の無い群の回転角。差フーリエ） | 集合 | HKLF 5 では `policy.Refused`（`job.py:437`）。座標のある群は影響しない |
| `compare.takanawa_ties`（D-53 の Fo>4σ の同点） | 位置 | HKLF 5 用の分岐を足した（`hklf5.prepare` の測定行から） |
| `compare._parameters`（L.S. 0 でも `takanawa_su` が正規方程式を組む） | — | HKLF 5 は `su_t = {}`（L.S. 0 は su を比べない） |

`fork` の経路（`fork_blocks`）は反射の位置でブロックに分けるので、HKLF 5 の行もそのまま載る見込み（2 本目が確かめる）。

#### 2.4 policy と job の流れ

- `policy.check`: `is_hklf5(ins)`（`HKLF 5`）なら `_check_twin` の代わりに `_check_hklf5` を回す。TWIN は policy では止めず、**`job.refine_files` が連結表のあと、MERG の警告の前に `ReadStop("ILLEGAL TWIN/HKLF COMBINATION")`** で止める（shelxl の置き場所）。L.S. > 0・CGLS、EXTI・SWAT・SUMP・EADP・SAME、数でない BASF は policy のエラー。MERG は 0〜4 を受け付ける（HKLF 4 は今のまま 2・3 だけ。MERG 3 の「確かめていない」警告は HKLF 5 では出さない）。`HKLF` の形式は 4 と 5（s、sm、恒等の行列。恒等でない行列は今のエラーのまま）。
- `job.refine_files`: `.hkl` を `hklf5.read` で読む（BASF の数 n_basf を渡し、`|batch| > n_basf + 1` の線で `FormatError`）。**`FormatError` は連結表を書いたあとまで持ち越して**投げる（shelxl は演算子の表のあとに書く）。BASF が `領域の数 − 1` より多ければ `policy.Refused`。MERG が 0 でなければ警告 `MERG code changed to 0 for compatibility with HKLF and BASF parameters`（`MERG 0` なら無い）。`hklf5.prepare` → `Refinement(model, hklf5_set.fo_sq, hklf5=…, basf=…)`。
- `run()`: `ReadStop`・`FormatError` を、` Read instructions and data`、読みの警告、空行、（`FormatError` は桁の定規 `   11112222333344444444555555556666` と ` >>線<< ??`、空行）、`** … **` の順で標準出力と .lst に書く。`Data:` の行と `Systematic absence violations:` の行は書かない。.lst は `Unique reflections` と R(int)・Friedel の行の代わりに `       0  Data suppressed,     R(sigma) = 0.0705`（`listing.data_suppressed`）。
- 名指す警告（policy が、エラーが無いときに出す。**.fcf・差フーリエ・`R1 = … after merging` の 3 つは T-1b で済んで外した**）: .fcf を書かない、FMAP があるときは差フーリエを作らない、`R1 = … after merging for Fourier` の行を書かない。非中心対称で f″ のあるものは classical Flack・Parsons の 3 つの警告（既存の `absolute_structure.may_report`）。

#### 2.5 2 本目への引き継ぎ

- **正規方程式の行**: `normal_eqns.data_normal_equations` の `accumulate` に「`ls.observations.twin_fractions` があるとき」の分岐を足す。測定行 i の勾配は `Σ_{j ∈ 群} s_j · ∂|F(h_j)|²/∂p`（各線は自分の指数。`linearisation.linearise(h_j)` を線ごとに）。s_j は `1 − ΣBASF`（\|batch\| = 1）か BASF n−1（n ≥ 2）、BASF なしは 1/N（**N = 1 は分率 0.0 が固定で 1 つ**（T-1a 直しの 1 節）: s_j = 1 − 0 = 1 で、BASF の列は無い）。**BASF の列**（`grad` True の分率 j）は `Σ_{尺度が j の線} I − Σ_{尺度が第 1 成分の線} I`（T-0 の 2 節。smtbx の C++ は成分 −1 と観測 2 の形で 0 を返すので使わない）。成分の線は `Refinement.hklf5.offsets` で位置から引く（測定行の線 `fo_sq` の指数は観測の線の指数のまま。観測が消滅で測定の線が成分のときも、Fc² の和は観測の線を含む（消滅なので 0）。Fo²・σ・label だけが測定の線のもの。T-1a 直しの 2 節）。`_refuse_unsupported_corrections` の `twin_fractions` の止め（`normal_eqns.py:49`）を外す。
- **fork**: `fork_blocks.blocks` はブロックを測定行の位置で分ける。HKLF 5 は行ごとの成分の並び（`offsets` など）を子プロセスに渡せば足りる（fork 前のグローバルから読むか、`accumulate` の引数）。
- `Refinement` の `twin_components` を見ている所を `twin_components or twin_fractions` に直す（BASF の行 `refine.py:960`、EXTI の番号 `:947`、`:1500`、`:1647`、`restraint_variables`・`restraint_variable_gradients` `:1707`・`:1714`、`:881`（`_held` と TWIN））。`_basf_number` と `_setup` の `reparametrisation` は対応済み。.res の BASF の書き戻しも済（`job.py:578-581`）。
- `Refinement.su_scale` の n_F（`refine.py:1873`）、`variance_arrays` の d、`Hklf5Set.labels` の使い道。
- 尺度の推定（FVAR が 1.0 のとき）は shelxl と合わない（HKLF 4 と同じ I-25。合成の試験の入力は takanawa の最小二乗の尺度を FVAR に書いて比べている）。L.S. > 0 では尺度が収束するので関係しない見込み。
- 試験の道具: `tests/shelxl/test_hklf5.py` の `assert_agrees`（compare・反射の節・format・listing_check・表の指数での比べ）と `listing_check.compare_tables_by_index`（同じ指数の行が重なる表の比べ）。L.S. > 0 の比べにそのまま使える（`osf=False` と `known` で許す行を渡す）。

### 3. 確かめた shelxl の振る舞い（T-0 の 3 節に無かったもの、直したもの）

合成の入力は `scripts/dev/hklf5_synth.py` の `raw_lines`・`hklf5`（P2₁/c、7 原子）。ノイズ無しの入力で R1 が 0 になるかどうかで規則を決めた（尺度は `absolute=1.0` で 1）。

1. **OMIT h k l は線の指数そのまま**（T-0 の 3.2 を直す）。representative でも別の同値な指数でもない: P2₁/c で、非 representative の指数 n と representative r を、n だけ・r だけ・両方のデータに入れて OMIT n と OMIT r を試すと、**線の指数が OMIT の指数と書いたとおり同じ線だけ**が落ちた（観測の線なら群ごと、`rejected` に 1 と数える）。**成分の線にも効く**: 成分の線の指数が同じなら、その線だけ Fc から外れる（群は残る。ノイズ無しの入力で R1 が 0 から 0.0004 に）。T-0 の「成分には効かない」は `rejected` の数だけを見た誤り。見つからない OMIT の警告は HKLF 5 では「線の指数と同じでなければならない」の文言。
2. **落ちた群の成分の線は、次に残る群の成分になる**（**規則は T-1a 直しの 2 節で直した**。ここは 1 本目が見た形）。OMIT h k l で観測の線を外すと、shelxl はその線だけを外して成分の線（負の batch の行）を残す。残った成分の線は次の観測の線の成分として読まれる（ノイズ無しで OMIT した観測の次の測定の Fc² が、外した群の成分の分だけ増える。R1 0.0006）。**SHEL・OMIT 2θ で観測の線が範囲外の群、系統消滅で落ちた群も同じ**（範囲内で OMIT しない成分は次に残る群へ。続けて落ちた群の成分は全部、次に残る群へ。ファイルの最後に落ちた群の成分は誰にも付かない）。範囲外の成分の線と OMIT した成分の線は、その線だけ外れる。**1 本目は「次に残る群」を、消滅の判定の後に決めていた（誤り）。shelxl は線を順に読み、消滅の判定の前に、落ちた群の成分が次の観測の群に入っている**（直しの 2 節）。
3. **系統消滅**: 判定は書いた指数で（漸近単位に写さない）。群は、**その群の線（前の落ちた群から引き継いだ成分、OMIT・範囲外で外れなかった成分、観測）のすべてが消滅のときだけ**捨てる（1 本目は、群自身の成分だけを見ていた。誤り。直しの 2 節）。**`Systematically absent reflections rejected` の行の数は、最初に残る群より前の消滅の群の数だけ**: 消滅の線をファイルの最初に置くとその数が出て、途中や最後の消滅の群は `rejected` に数えても行に入らない（先頭の 3 本で 3、先頭の 1 本の後に正常な群があると 1、SHEL で落ちた群を挟んでも先頭の連なりの中なら数える）。COD 2023283 の「1」はファイルの 1 行目の消滅の線。数え方の理由は分からないが、規則どおりに合う。**その先頭の消滅の群の観測が I ≥ 3σ(I) なら、`Why rejected` の行に出て `Systematic absence violations` に数える**（観測の線の値、書いた指数。途中の消滅の群は、強くても数えず、載せない。直しの 2 節）。
4. **R(sigma)**: 残った測定行のうち、**観測の線が消滅のものを除いた** Σσ/ΣFo²（OMIT s の切りの後の Fo²）。群が消滅の観測と present の成分で残るときも、その観測は R(sigma) に入らない。
5. **`Max. 2-theta`**: 範囲内の線（観測と成分、落ちた群の成分も）のうち、**系統消滅の線を除いた**最大。**指数の範囲**（`h =< … l =<`）は系統消滅の線も入る（HKLF 4 の「範囲内の反射の範囲」と同じ）。
6. **SHEL・OMIT 2θ の線の数**: `N Reflections outside SHEL resolution limits rejected` の N は線の数（観測と成分）、`Reflections read, of which n rejected` の n は落ちた**群**の数（範囲外の観測、消滅、OMIT）。OMIT 2θ の線は SHEL の外を除いて数える（HKLF 4 と同じ）。`MORE` を −2〜4 にして `Why rejected` の行（MORE 3 以上）まで合う。**MORE 0 は MERG の警告の行があるとき、反射の節の前の空行が 1 本少ない**（`merg_message`）。
7. **`Reflection statistics`**: BASF の行があれば `twin component 1 only (TWST 1 set)` で \|batch\| = 1 の線（観測と成分）の指数、なければ `all twin components combined (TWST 0 set)` で全部の線の指数。**系統消滅の線は数えない**（`(ignoring systematic absences)`）。found は漸近単位（Laue・点群）の異なる指数の数。possible の列は、**その線の集合の d_min の分解能まで**の数（HKLF 4 と同じ `reflection_statistics`）。T-0 の「possible の決まり方」の仮説 1（その集合の d_min）で、試した合成の入力と COD 8 件のすべてで合った。
8. **Most Disagreeable の指数**: 測定行の指数は書いたまま（representative に直さない）。**観測が消滅で present の成分があるときは、最後の present の成分の指数**（`Hklf5Set.labels`。d もその指数の d。**Fo²・σ もその線の値**: 直しの 2 節）。shelxl の `.fcf` の指数も同じ規則に見える（2023413 で確かめた。最初の present の成分にすると 1 本だけ合わない）。表の下の方の行は、Error/esd が近い別の行と入れ替わることがある（50 本目の近く）。同じ指数の行が複数あるので、表の比べは指数（書いたまま）と値で行う（`listing_check.compare_tables_by_index`）。
9. **読み**: 空の行は `0 0 0` で、そこで読みを止める（Fortran の空欄は 0）。`h = k = l = 0` の線は batch が 1 でも止める（どちらも shelxl と合った）。`REFLECTION n` の n は行番号で、線のエコーは ` >>` + 線 + `<< ??`、数でない欄（`abc.de`）も同じ。**波長の欄（8 列め）は読まない**（takanawa の文言で止める。shelxl は未確認）。
10. **shelxl が通して takanawa が止めるもの**（D-130）: 末尾が負の行で終わる .hkl は shelxl が黙って成分を捨てて回る（886 行読んで同じ結果）。BASF が領域の数 − 1 より多い入力は 31 パラメータで回る（余分な BASF は精密化する）。
11. **FVAR が 1.0**: shelxl は L.S. 0 でも尺度を推定する（HKLF 4 と同じ I-25。同じデータの HKLF 4 でも shelxl の推定は takanawa の最小二乗の尺度と 1.3 % 違う）。HKLF 5 では 0.1 % から 7 %（BASF なし）違う。比べ合わせの入力は takanawa の尺度を FVAR に書いて推定を避けた。
12. **BASF の負の値・合計が 1 以上**: 混ぜた Fc² が負になる反射は D-114 の ` *` の行（Fc² は \|Fc²\|）で shelxl と同じ（BASF [0.8, 0.7]、[0.5, 0.5]、[−0.2, 0.4]）。R1 は \|Fc\| = √max(Fc², 0)。
13. **PART と restraint**（L.S. 0）: DFIX・DANG・SADI・SIMU・ISOR と、自由変数の占有率の PART（`21`、`-21`）を HKLF 5 に付けて、restraint の表・Summary・パラメータ数・restrained GooF が shelxl と合った（データと独立）。COD 2023092 の DFIX 2 本（小文字）も合った。

### 4. 比べ合わせの結果（L.S. 0）

#### 4.1 合成（`tests/shelxl/test_hklf5.py`）

R1・wR2・GooF・Restrained GooF（D-52 の許容）・反射数・Fo>4σ の数・パラメータ数・restraint の数・全原子の座標・U・占有率・FVAR、`.res` の `BASF` と `HKLF` の行、反射の節（1 行ずつ）、`listing_format_check` の全項目（枠・Weight・占有率の和・節の有無・空行・行末の空白）、`listing_check`（`R1 after merging`、`highest peak`、`deepest hole`、非中心対称の `Flack x`・`Parsons x` は名指しなので除く）、Most Disagreeable の表（指数は書いたまま、値は D-52 の表の許容）が合う。

| 入力 | 結果 |
|---|---|
| 2 領域 BASF あり（P2₁/c、ノイズあり、重なる行・単独・片方だけ） | 合う |
| 2 領域 BASF なし（1/2）、3 領域 BASF なし（1/3）、3 領域 BASF 2 個、4 領域 BASF 3 個 | 合う |
| 成分 −1 と観測 2（COD 2023253 の形）、両方の順を混ぜた入力 | 合う |
| 負の混ぜた Fc²（BASF [0.8, 0.7]、[0.5, 0.5]、[−0.2, 0.4]） | 合う（` *` の行も） |
| P-1、P2₁2₁2₁、P2₁ + f″（Flack・Parsons は名指し） | 合う |
| OMIT h k l（観測、成分、同値な別の指数、representative、2 本、見つからない）、SHEL 1.6 0.7、SHEL 20 0.95 + OMIT −3 50、OMIT 0 55、消滅（強い単独、両方消滅、観測だけ消滅、成分だけ消滅、先頭の消滅）、HKLF 5 2、HKLF 5 2 … 3、OMIT −3 | 合う |
| MERG 0・1・3・4（2 と無しは基本の入力）、MORE −2〜4 | 合う |
| DFIX・SIMU + ISOR・SADI、PART と自由変数 | 合う |
| 止め（batch 0、batch が BASF を超える、数でない欄、データ無し、TWIN の 3 通り） | 標準出力と .lst の `** … **` の行と定規の行が同じ |

#### 4.2 COD（`-m slow`、`tests/data/cod/hklf5/`。.res の最後の値で L.S. 0。FVAR は .res の値）

| COD | 空間群 | 領域・BASF | 測定行（読んだ/残った） | R1(gt) / R1(all) | wR2 | GooF | パラメータ・restraint | 結果 |
|---|---|---|---|---|---|---|---|---|
| 2023298 | P2₁/c | 2・1 | 2745 / 2744 | 0.0505 / 0.0537 | 0.1589 | 1.116 | 49・0 | 合う（調整用） |
| 2023216 | P2₁/n | 2・1 | 4116 / 3597 | 0.0277 / 0.0447 | 0.0401 | 0.796（takanawa 0.797、D-52 の内） | 102・0 | 合う（調整用） |
| 2023092 | C2/m | **3・2** | 3236 / 3235 | 0.0675 / 0.0950 | 0.2288 | 1.040 | 54・2 | 合う（調整用） |
| 2023413 | P2₁/c | **4・3** | 3820 / 3775 | 0.0438 / 0.0514 | 0.0873 | 1.048 | 91・0 | 合う（調整用。riding H の H4 y、H7A y が 5 桁めの境目 0.213035 で 1 違う、表示の丸め） |
| 2023253 | P-1 | 2・1、成分 −1 と観測 2 | 63949 / 62899 | 0.0388 / 0.0713 | 0.0606（takanawa 0.0610） | 0.879（0.885） | 234・0 | **wR2・GooF が 0.7 % 違う**（6 節の 1）。Most Disagreeable の表は比べていない（行・Fo²・Fc² は同じで、Error/esd が全行 0.6 % 小さい。wR2・GooF の差の写し。下の「T-1a 直し」の 4 節）。ほかは合う（調整用） |
| 2023215 | P2₁/c | 2・1 | 4276 / 3603 | 0.0251 / 0.0349 | 0.0498 | 0.999 | 102・0 | 合う（調整外） |
| 2023222 | P-1 | 2・1 | 9114 / 7479 | 0.0354 / 0.0640 | 0.0552 | 0.820 | 212・0 | 合う（調整外） |
| 2023283 | P2₁/n | 2・1 | 15440 / 12195 | 0.0362 / 0.0534 | 0.1044 | 1.086 | 191・0 | 合う（**調整用**（D-131 で調整外から移した）。`Default effective X-H … for T =` の行の温度 19.85 が 19.8（shelxl）と 19.9 で違う。HKLF 5 と関係しない既存の表示の丸め） |
| 2022754 | P-1 | 2・1 | 4411 / 4408 | 0.0353 / 0.0357 | 0.1023 | 1.065 | 192・0 | 合う（**調整外**。D-131 で足した。Cu Kα、AFIX 137、OMIT h k l 2 本。P-1 で系統消滅は無い。最初の 1 回で合った） |

調整外の選び方（**書き直した**。「持ち主の決定 14」は spec にも issue にも無い。1 本目の作業者の案だった）: 1 本目の案の調整外は 2023215、2023489、2023334。**2023489 と 2023334 は `BIND`／`CONN` のある riding H の組を takanawa が止める**（`CONN/BIND/FREE with riding or idealised AFIX/HFIX groups …`、HKLF 5 と関係しない既存の止め）ので比べられず、T-0 で見た別の HKLF 5 の COD（2023222、2023283）に替えた（spec D-131 の (3) が 2023215・2023222・2023283 と名指した）。**D-131 は 2023283 を、`Systematically absent reflections rejected` の数の規則を決めるのに使った疑いがあるとして調整用に移させた。新しい調整外は 2022754（下の「T-1a 直し」の節の 3）**。2023298・2023216・2023092・2023413・2023253 は、規則を決めた入力（調整用）。**規則は合成で決めたもの（3 節）で、COD の 5 件と、調整外とした 3 件のどれにも合わせた数値は無い**（2023283 の先頭の消滅の群の数は、合成で決めた規則と合ったが、決める途中で見ていた疑いは残る）。2023413 の `rejected` の違い（45 と 43）は、OMIT で成分の線が除かれた群を消滅で落とす順の誤りで、調整用で見つけて直した。

takanawa の L.S. 0 は、2023253（63949 行、234 パラメータ）で全体約 1.7 秒（shelxl 1.0 秒。Fc² の 1 回、読みと群は約 0.3 秒。`out/t1a/slow_hklf5_2.log`）。

### 5. 名指しにして書かないもの

- **.fcf**（LIST 4・6）: 書かない（**T-1b で済んだ**。名指しは外した）。`name.fcf` は読みの終わりで空にされたまま。`Warning: no .fcf is written for HKLF 5 data yet (LIST 4 and 6 are step T-1b); name.fcf is left empty`。T-1b。
- **差フーリエ・Q ピーク**（**T-1b で済んだ**。名指しは外した）: FMAP があれば `Warning: no difference Fourier map is calculated for HKLF 5 data yet: no Q peaks, no \`Highest peak\` and \`Deepest hole\` lines (…)`。`.res` に Q ピークは書かない。`Electron density synthesis` の節も書かない。T-1b。
- **`R1 = … for N unique reflections after merging for Fourier`**（**T-1b で済んだ**。名指しは外した）: 書かない（Fourier 用の併合は T-1b）。警告で名指す。
- **Flack・Parsons**（非中心対称で f″ のあるもの）: classical・Parsons の値は書かず、`Warning: classical absolute-structure x and su are not verified for this model` ほか 3 つの警告（D-107 の一般の双晶 n = 2 と同じ）。

### 6. わからなかったこと

1. **COD 2023253 の wR2・GooF が shelxl より 0.7 % 大きい**（OMIT −3 55 のとき 0.0610 対 0.0606、0.885 対 0.879。`OMIT -3` だけで 0.0610 対 0.0607、`OMIT -2` で 0.0608 対 0.0604、`OMIT 0 55` なら一致）。R1・反射数は合う。**OMIT s の切り（Fo² < 0.5·s·σ を 0.5·s·σ に）が効く 328 本（63949 本中、221 本が成分の無い batch 2 の単独の行）**が原因に見える: shelxl 自身の .fcf（切った Fo² が −σ）から標準の式で wR2 を計算すると takanawa と同じ 0.0608 になり、shelxl が印字する 0.0604 にならない（shelxl の内部の wR2 は .fcf の値と別の Fo² を使っている）。切りの水準を 0.5·s·σ の 0.55 倍あたりにすると wR2・GooF の桁が両方合う。合成の入力（batch 2 の単独の行、成分 −1 と観測 2、P-1、MERG 0、WGHT a = 0.0118、OMIT −2・−3・−1・−5・0）では合うので、2023253 だけの特徴（63949 行の実データ）か、切られる行の種類に依る。仮説 4 つ（切りの水準、MERG 0、観測の型と成分の有無、WGHT）で決まらず、記録して止めた。`tests/shelxl/test_hklf5.py` の `KNOWN_STATISTICS` に 2023253 の wR2・GooF を名指しで許している（spec D-131 の (4)。2 本目の L.S. 15 の比べでもう一度見る）。**Most Disagreeable の表をこの入力で比べない理由**（直しの 4 節）: 行（指数）、Fo²、Fc² は同じ（0.01 以内）で、Error/esd = sqrt(wD²/<wD²>) だけが全行で 0.6 % 小さい（21.78 に対し 21.65、16.79 に対し 16.69、…）。<wD²> は全反射の平均で、wR2 と GooF を作るのと同じ和なので、wR2・GooF の 0.7 % の差と同じ原因で、その差が決まるまでは表の許容では比べられない。
2. **ファイルの先頭の消滅の群だけ `Systematically absent reflections rejected` に数える**理由（3 節の 3）。規則は合成と COD 2023283 で合うが、shelxl の数え方の意味は推測。
3. **落ちた群の成分が次の群の成分になる**（3 節の 2）の細部: OMIT・SHEL・消滅が混ざって続けて落ちるときの連なり。**直しの 2 節で、23 通りの入力（OMIT・SHEL・消滅の組み合わせ、連なり）を shelxl と比べて規則を直した**（1 本目の規則は、そのうち 13 通りで合わなかった）。
4. **`Max. 2-theta` が OMIT・SHEL で落ちた群の線を含むか**: 消滅でない線は含めている（3 節の 5）。SHEL・OMIT 2θ の入力で節が合ったが、2θ の最大が落ちた群の線で決まる入力は作っていない。
5. **観測が消滅で present の成分が 2 本以上のとき**の label（最後の present の成分）は COD 2023413 の 1 件で確かめた。**直しの 2 節で、線ごとに値が違う合成の入力でも確かめた**（成分が 2 本、先頭の成分だけ消滅、など。label と Fo²・σ は最後の消滅でない線）。成分が全部 OMIT されたときは、群の線に消滅でないものが無いので、群が消滅の群として落ちる。
6. **観測が全部 batch 2 の入力**（BASF が領域の数 − 1 より多いので止める）、HKLF 5 の 8 列め（波長）、HKLF 6。（**BASF が 0 個の `BASF` の行と、領域が 1 つ（N = 1）で成分の線がある入力は、直しの 1 節で確かめて直した**: BASF の値なしは shelxl が `** WRONG NUMBER OF NUMERICAL PARAMETERS **` で止める。N = 1 の成分の線は shelxl が尺度 1 で足す。1 本目は成分の線を黙って落としていた。）
7. **`variance_arrays` の d**（分散分析の分解能の群。観測の指数の d のまま、label の d ではない）。合成と COD の 20 入力で `Analysis of variance` の行の有無は合うが、値の比べは `listing_diagnostics_check` に入っていない（HKLF 4 でもこの表の値は比べていない）。
8. **shelxl の FVAR 1.0 の推定**（I-25）は HKLF 5 でも再現していない。
9. **（レビュー L8、記録だけ。直さない）欄の読みが Fortran と違う**（`hklf5.py` の `read`）: `1_0` のような欄を読んでしまう（Python の `int` が下線を許す。Fortran の書式読みの `I4` は止める）、欄の中の空白を読まない（Python の `int` は `1 2` を止める。Fortran の書式読みは空白を詰めて 12 と読む）。shelxl が止める行と止めない行の境目を、これらの形では確かめていない。実データには出ない形。
10. **（レビュー L9、記録だけ。直さない）LIST が無い .ins にも「.fcf を書かない」の警告が出る**（`policy.hklf5_warnings`）。shelxl は LIST が無いとき .fcf を書かないので、名指しは余計な警告になる。警告は takanawa の行で、比べ合わせは警告を見ない（`NAMED`）ので、害は無い。T-1b で .fcf を書くときに、LIST のあるときだけにする。（**T-1b で済んだ。ただし前提が違った**: shelxl は HKLF 5 でも LIST が無いとき LIST 6 の .fcf を書く。名指しは外し、takanawa も LIST 6 を書く。T-1b の 2 節）

## T-1a 直し（レビューの後、D-131）

2026-12-03。ブランチ `feat/t1a-hklf5`。1 本目の Opus のレビューの指摘のうち、H1（領域が 1 つで成分の線がある .hkl）、M1（消滅で群を捨てる判定に、前に落ちた群から引き継いだ成分が入っていない）、M3（調整外の COD をもう 1 件）、M5（2023253 の表を比べない理由）と軽い直し（L3〜L7、L10、`refine.py` の文言）を直した。L8・L9 は記録だけ（上の 6 節の 9・10）。M4（HKLF 5 で受け付ける命令の一覧を「確かめた形だけ」に）、L1（DW の下限の d_min）、L2（BASF の値の範囲）は 2 本目でする。基準は 1 本目と同じ（shelxl と同じ結果と出力。spec §2、§9、D-87、D-90）。比べた shelxl の行は合成の入力と COD の入力のものだけ（CCDC は使っていない）。入力は `out/t1a2/`（git の外）に作り、確かめた形は `tests/shelxl/test_hklf5.py` と `tests/unit/test_hklf5_reading.py` に入れた。

### 1. H1: 領域が 1 つ（|batch| の最大が 1）で、成分の線（batch −1）がある .hkl

**shelxl の振る舞い**（P2₁/c の合成、150 群、各群は成分 −1 と観測 1、`FVAR 0.99`、L.S. 0）:

| 入力 | Fo² の作り方 | shelxl の結果 |
|---|---|---|
| BASF なし | \|F(観測)\|² + \|F(成分)\|²（尺度 1 ずつ） | R1 0.0000、wR2 0.0000（パラメータ 29） |
| BASF なし | \|F(観測)\|² だけ | R1 0.5269、wR2 0.6358（成分を足している証拠） |
| `BASF`（値なし） | — | **`** WRONG NUMBER OF NUMERICAL PARAMETERS **`**（命令を読む段階で止まる。HKLF 4 + TWIN でも同じ） |
| `BASF 0.1` | \|F(観測)\|² + \|F(成分)\|² | 受け付ける（パラメータ 30、R1 0.0513。D-130 は、BASF が領域の数 − 1 より多い入力をエラーにする） |

つまり **shelxl は N = 1 でも成分の線を足す**（BASF なしの 1/N = 1 なので尺度 1）。1 本目の `twin_fractions()` は N = 1 で空を返し、`Refinement` が HKLF 4 の道に入って成分の線を黙って Fc² から落としていた（合成の入力で、R1(Fo>4σ) が shelxl 0.167 に対し takanawa 0.261）。

**直し**（(b)）: `Hklf5Set.twin_fractions` が N ≤ 1 のとき、固定の分率 1 つ（値 0.0）を返す。smtbx の `as_xray_observations` は分率が 1 つ要るので、その代わり。`1 − Σ分率 = 1` なので第 1 成分の尺度は 1 のまま。**成分の線の無い N = 1 の入力も、HKLF 5 の道を通る**ようになった（今までは HKLF 4 の道。値は同じ。classical Flack の `ordinary_classical` は HKLF 5 では `None` なので、名指しのままになる）。`BASF` の値なしは `policy` が `WRONG NUMBER OF NUMERICAL PARAMETERS (BASF at line n)` で止める（1 本目は BASF が 0 個として読み、`REFLECTION 1 HAS WRONG FORMAT` を出していた）。`BASF 0.1`（N = 1）は D-130 の「BASF が領域の数 − 1 より多い」で止める（文言は既存のまま）。

試験: 単体（`test_calculated_intensity_is_the_sum…` に「one domain with components」を足した。Fc² = 成分と観測の和、分率は 1 つで固定 0.0、`BASF 0.1` の止め、`BASF` の止め）、shelxl との比べ合わせ（`test_one_domain_with_components_adds_them_as_shelxl_does`: 成分のある群とない群、Fo² を成分を足して作った入力と足さずに作った入力）。直しを外すと後者が落ちる（R1 0.261 対 0.167）ことを確かめた。

### 2. M1: 消滅で群を捨てる判定と、落ちた群が残す成分

**shelxl の振る舞い**（ノイズ無しではなく、線ごとに Fo² を変えた合成で。各群の線 j の Fo² は、その群の混ぜた強度の (1 + 0.07 j) 倍にして、測定が Fo² をどの線から取るかが分かるようにした。P2₁/c。消滅の線は (h, 0, l 奇数)。この節の入力は 23 通りと、強い消滅・Fo² の取り元を見た 10 通りで、`out/t1a2/m1c.py`、`m1e.py`〜`m1i.py`、`cmp1.py`。`out/` は git の外）:

1. **線は、ファイルの順に読まれる**。成分の線が範囲外（SHEL・OMIT 2θ）か OMIT h k l の指数なら、**その線だけ**が外れる。観測の線が範囲外なら、その群は落ちる。落ちた群の（外れなかった）成分の線は、次の観測の線の群に入る。
2. **消滅の判定は、その群の線（前の落ちた群から引き継いだ成分を含む）で行う**。群の線がすべて消滅なら、群が落ちる。1 本目は群自身の成分だけを見ていた。例: 群 A（成分が消滅でない、観測は OMIT h k l）→ 群 B（観測が消滅だけ）→ 群 C（普通）で、**B は A の成分を引き継いで残る**（`rejected` は A だけで 1。B は消滅の群として落ちない）。1 本目は B を消滅で落とし、`rejected` が 2、最初に残る群より前だと `Systematically absent reflections rejected` に 1 と出していた（shelxl は出さない）。
3. **引き継いだ成分は、最初に残る群が使い切る**: A、B1（消滅だけ）、B2（消滅だけ）なら B1 が A の成分を取り、B2 は落ちる。A1、A2（どちらも OMIT）、B なら B は両方の成分を取る。A の観測が SHEL の外（成分は内）でも同じ。A の成分が範囲外か消滅（B は消滅だけ）なら、B は落ちる（線が残らない）。消滅の観測と範囲外の観測が続くとき（Z: 消滅で範囲外、B: 消滅）は、Z が範囲外で落ち（`SHEL` の行に数える）、B が A の成分を取る。ファイルの最後の A（観測が OMIT）の成分は誰にも付かない。
4. **測定の線は、群の線のうち最後の消滅でない線**: 観測が消滅でなければ観測。観測が消滅で、消滅でない成分があるなら、**その最後の成分の線**で、**指数も Fo²・σ もその線の値**になる（label だけでなく Fo²・σ もそう。1 本目は label だけだった。成分が 2 本、先頭の成分だけが消滅でない、成分と観測の順、などで確かめた）。R(sigma) は、観測の線が消滅の測定を数えない（1 本目のまま。Σσ/ΣFo² が、数えた場合の 0.0102 でなく、数えない場合の 0.0104 と合った）。
5. **OMIT h k l は、測定の線の指数に効く**: 観測の線が消滅で成分が消滅でないとき、観測の指数の OMIT は効かない（群は残る。測定の線は成分で、成分の指数に OMIT が無いから）。観測が消滅でなければ、観測の OMIT で群が落ち、成分は次に残る。成分の線の OMIT はその線だけを外す（外した後で群の線がすべて消滅なら、消滅の群として落ちる。ファイルの先頭ならその数に入る）。**消滅でも OMIT された観測が、ファイルの先頭で群の線が無いなら、消滅として数える**（OMIT より消滅の判定が先）。
6. **`Systematically absent reflections rejected` の数は、最初に残る群より前の、消滅で落ちた群の数**（1 本目のとおり。2 節の 2 のとおり、引き継ぎで残る群は数えない）。**この先頭の群の観測が I ≥ 3σ(I)（単精度）なら、`Why rejected` の行に載り（`systematically absent but >3sig(I)`、指数は書いたまま、Fo²・σ は観測の線の値）、`Systematic absence violations (I>3sig(I)) before merging` に数える**。途中の消滅の群は、強くても行に載らず、数に入らない（T-0 の「強い消滅でも 0」は、途中の群の場合）。成分の線だけが強い群、観測が弱い群は数えない。1 本目はこれを 0 のままにしていた（先頭に強い消滅の群がある入力で落ちる。`COD 2023391` がこの形。EXTI があるので試験には入っていない）。

**直し**: `hklf5.prepare` の群の作りを、1 本のループ（線を順に読み、成分をバッファに溜め、観測の線で範囲外、消滅（バッファとあわせて）、測定の線の OMIT を判定し、落とすときはバッファを次へ残す）に書き直した。測定行の Fo²・σ・label は測定の線から取る。`Hklf5Set` の配列の形は同じ。

**確かめ**: 23 通りの入力（1 本目の規則で 13 通りが合わなかった。`out/t1a2/cmp1.py`）で、`Reflections read` の `rejected`、`Systematically absent` の数、各測定の label と Fo²・σ が shelxl の .fcf と合う。試験は shelxl との比べ合わせの `test_the_components_of_a_group_that_was_dropped_stay_for_an_absent_observation_as_shelxl_does`（既定）と `test_the_groups_that_are_dropped_and_the_components_they_leave_agree_with_shelxl`（slow。SHEL の外、使い切り、連なり、先頭の消滅の群、消滅で OMIT、先頭の強い消滅、ほか。全部で 13 形。反射の節・R1・wR2・GooF・表まで比べる）と、単体（`test_the_components_of_a_group_that_was_dropped_make_…`、`test_the_first_group_that_can_be_kept_…`、`test_the_absent_groups_before_the_first_one_kept_are_the_violations…`、ほか）。**今まで合っていた入力は同じ結果のまま**: 1 本目の合成の slow の比べ（フィルタ、消滅、SHEL、OMIT 2θ、…）と COD 8 件（`2023413` の `rejected` 43 も）が、直した後も全部通った（slow の HKLF 5 の 18 件が、M1 を入れた直後に全部通る）。単体の試験で変えたのは 1 件だけ: `test_the_counts_of_the_rejected_lines_stay_between_the_heading_and_the_reflections_read` の先頭の消滅の群の Fo² を 50 から 10 にした（σ 5 に対し 50 は強い消滅で、今は `Why rejected` の行に載るため。試験の目的は消滅の行の位置で、強さではない）。

### 3. M3: 調整外の COD をもう 1 件

D-131 の (3): 2023283 は `Systematically absent reflections rejected` の数の規則を決めるのに使った疑いがあるので、調整外から**調整用に移し**（`tests/data/cod/README.md` と `tests/shelxl/test_hklf5.py` の `ADJUSTMENT`・`CHECK`）、まだ使っていない HKLF 5 の COD を調整外に足す。候補（2022754、2022685、2023494）を T-0 の取得物（`out/t0/cod/`）で見た: 2022754（P-1、AFIX 137、Cu Kα）と 2022685（P-1）は takanawa が受け付ける。**2023494 は `AFIX 127`（disordered methyl）で止まる**（HKLF 5 と関係しない既存の止め）。

**2022754 を選んだ**（順に従った。規則は変えていない）: L.S. 0 で shelxl と、R1(gt) 0.0353、R1(all) 0.0357、wR2 0.1023、GooF 1.065、読んだ 4411 行で `rejected` 3（4408 データ）、パラメータ 192、restraint 0、反射の節（`Max. 2-theta` 155.29 を含む）・Most Disagreeable の表・.res の `BASF`・全項目の format check が**最初の 1 回で合った**。`tests/data/cod/hklf5/2022754.cif` と `tests/shelxl/test_hklf5.py` に入れた（`-m slow`）。**空間群が P-1 なので系統消滅は無く、消滅の規則の確かめにはならない**（OMIT h k l 2 本と AFIX 137 の riding H は確かめた）。

**消滅の群がファイルの先頭以外にもある入力**での確かめ（調べだけ。git には入れていない。`out/t1a2/codx.py`）: 使っていない HKLF 5 の COD を同じ L.S. 0 の比べに通した。
- **2022786**（P2₁/c、`rejected` 389 のうち消滅の観測 388 本、先頭には無い）、**2022685**、**2022787**、**2022607**: 全項目が合う。2022786 が、**途中の消滅の群が `Systematically absent reflections rejected` に入らない規則と、消滅の群の落とし方**（M1 の直し）の、調整に使っていない実データでの確かめになる。
- **EXTI を外して**回した 2022817（C2/c、消滅の観測 338 本）と 2023478（P2₁/c、103 本）: 全項目が合う（両方のプログラムが同じ入力）。**2023391**（Pbnm、EXTI を外す）: 先頭に消滅の群が 1 つあり I ≥ 3σ で、`Why rejected` の行と `Systematic absence violations 1` を含む反射の節、R1・wR2・GooF が合う（この規則の実データでの確かめ。T-0 の表の EXTI の 5 件のうち 1 件）。表の Error/esd だけ 2 % 違う（EXTI を外したモデルが合わず、Fo² の尺度の 0.04 % の差が効いたものと見る。調べていない）。

### 4. M5: 2023253 の Most Disagreeable の表を比べない理由

`table=name != "2023253"` の理由を確かめた（`out/t1a2/t2253.py`）: 表の行（指数）、Fo²、Fc² は shelxl と同じ（0.01 以内、最初の 10 行が同じ順）で、**Error/esd だけが全行で 0.6 % 小さい**（shelxl 21.78、16.79、16.41、15.63 に対し takanawa 21.65、16.69、16.32、15.53。比は 1.0055〜1.0064 で一定）。Error/esd = sqrt(wD²/<wD²>) の <wD²> は全反射の平均で、wR2 と GooF を作るのと同じ和だから、wR2 0.0606 対 0.0610、GooF 0.879 対 0.885（比 1.0066、1.0068）の 0.7 % の差と同じ原因による。つまり**表の値の違いは wR2 の差の写しで、別の問題ではない**。wR2 の差の原因（6 節の 1）が決まるまで、許容では比べられない。試験のコメント（`test_hklf5.py` の `KNOWN_STATISTICS` の上）と 1 本目の節の 1 と 6 節の 1 に書いた。`KNOWN_STATISTICS` のコメントに D-131 の (4)（記録して名指しで許す、2 本目の L.S. 15 でもう一度見る）を書いた。

### 5. 軽い直し

- **L3**: `hklf5.prepare` の `labels`（消滅の観測は最後の消滅でない成分の指数）、`measurement_lines`、`component_lines` の単体試験（`test_the_measurement_is_the_last_line_of_its_group_that_is_not_absent`、`test_the_numbers_of_the_lines_that_are_kept`）。
- **L4**: MORE −2〜4 と、MORE 0 で MERG の警告があると反射の節の前の空行が 1 本少ない規則（`listing_values.py` の `reflection_lines`）の回帰試験。`more_input`（SHEL の外の線、先頭の強い消滅、成分のある群）で、**反射の節だけ**を shelxl と比べる（`reflection_sections_agree`）。MORE 0 と 3 以上は .lst のほかの節が HKLF 5 と関係なく違う（原子の表、`Summary of restraints` など）ので、`assert_agrees` ではなく反射の節の比べにした。既定の全体に入れたのは MORE 0（MERG 2 と MERG 0 の 2 通り）だけ、slow に MORE −2、−1、1、2、3、4。規則を外すと落ちることを確かめた。
- **L5**: `tests/unit/test_hklf5_reading.py` の左右が同じ式の assert を、警告の中身（FMAP の有無で 2 本と 3 本、順序）を見る形に直した。
- **L6**: 使っていない import（`tests/unit/test_hklf5_reading.py` の `build`、`tests/shelxl/test_hklf5.py` の `numpy`）と関数（`table_rows`）を消した。ほかの変えたファイルは AST で調べ、`hklf5.prepare` の使っていない変数（`owner`、`observation_rows`）を消した（`dev/listing_check.py` の `_lines_of` は 1 本目の変更ではない）。
- **L7**: `absolute_structure.py` の古いコメント（「Align … before accepting HKLF 5」）を、今の形（twin_components・twin_fractions があれば classical を作らず、job が名指す）に直した。`listing_values.hklf5_statistics_of` の docstring（「possible は確かめていない」）を、確かめた（3 節の 7）に合わせて書き直した（`unverified=False` のまま）。
- **`refine.py` の `NotImplementedError`**（`TWIN with linearly constrained or partly fixed U or coordinates …`）は、HKLF 5 のとき `HKLF 5 data with linearly constrained …` になる（TWIN のときの文言と、`tests/unit/test_twin_guards.py` の期待は変わらない）。SWAT の同じ形の文言（`tests/unit/test_swat_refinement.py` が期待する）は policy が先に止めるので、そのまま。
- **L10**: 上の T-0 の 3.2 の OMIT h k l の記述に、1 本目の 3 節の 1 で直した旨を足した。
- **L8・L9**: 上の 6 節の 9・10 に記録（直さない）。

### 6. 試験と Actions

コミット 9ae8972e（これ以後は文書だけの変更）で:

- 単体（`tests/unit`）: **3715 passed**（`test_hklf5_reading.py` は 61 から 70 になった）。
- 既定の全体（`SHELXL_MEM=2g`、`pytest -q`、1 時間 3 分）: **5688 passed、18 skipped、2 xfailed、634 deselected（slow）、0 failed**。警告 5 件は `tests/shelxl/test_stop_read.py`（HKLF 4）の `refine.py:1588` の 0 割りで、この直しと関係しない。
- slow の HKLF 5（`-m slow tests/shelxl/test_hklf5.py`、3 分 17 秒）: **26 passed**（COD 9 件、フィルタ、MERG、3・4 領域、負の Fc²、ほかの空間群、restraint と PART、M1 の 13 形（1 件の中）、MORE −2、−1、1〜4 の 6 件）。このファイルの既定の分は 13 件で、全体に入る。
- GitHub Actions（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1a-hklf5`）: run 46979533930（コミット 92577119。それ以後は文書だけ）で、unit (ubuntu-latest) 3 分 21 秒 **success**、unit (windows-latest) 5 分 17 秒 **success**。もう 1 回、試験の数を書いたコミット 0cf8c0fe（コードは同じ）で run 46990987475: ubuntu 5 分 0 秒、windows 5 分 8 秒、どちらも **success**。
- 試験の時間: 2023253（63949 行）の `hklf5.prepare` は 0.17 秒、読みは 0.15 秒（ループの書き直しで遅くならない）。


### 7. 分からなかったこと（この直しで）

1. **N = 1 で `BASF 0.1` を shelxl が受け付けるときの R1**（0.0513）の意味（`1 − Σ` が 0.9 になるのに wR2 が 0.0000 と書かれ、R1 だけ 0.05）。D-130 でエラーなので調べていない。
2. **先頭の消滅の群だけを数え、載せる理由**（`Systematically absent reflections rejected` と、`Why rejected`・`Systematic absence violations`）。規則は合成の 6 通りと COD 2023283・2023391 で合うが、shelxl の内部の意味は推測できない（先頭の群はデータを読む段階で落とし、途中の群は後の段階で落とす、という見立て）。
3. **線ごとの Fo²・σ が違う実データでの、測定の線の取り方**。合成（線ごとに Fo² を変えた入力）では最後の消滅でない線で合うが、COD の 8 + 4 件は、群の線の Fo²・σ が同じ（TWINABS の形）なので、これは区別できない。
4. **OMIT 2θ（`OMIT s 2θ`）が範囲外の線を作る入力**での、この節の連なりの確かめ。SHEL の入力で確かめ、OMIT 2θ は 1 本目の合成の入力（`omit 2-theta`、`shel and omit 2-theta`）が引き続き合うことだけを見た。
5. **2023391（EXTI を外す）の Most Disagreeable の表の Error/esd が 2 % 違う理由**。EXTI を外したモデルの合わなさに依ると見るが、調べていない（EXTI の組は T-1c）。**T-1c で済んだ**: 2023391 は EXTI ありの入力で、L.S. 0 と 15 の Most Disagreeable の表を含む全部が合った。

## T-1a 2 本目（issue takanawa_private#10）: HKLF 5 の L.S. > 0

2026-12-03。ブランチ `feat/t1a-hklf5`。D-130 のうち、正規方程式の行（BASF の列を含む）、L.S. > 0、受け付ける組を「確かめた形だけ」にすること（レビューの M4）、L1（Debye-Waller の下限）、L2（BASF の値の範囲）、fork の経路を入れた。CGLS は止めたまま。EXTI（T-1c）、.fcf・差フーリエ（T-1b）、TWST・ABIN は名指し・エラーのまま。（T-1c で EXTI は済んだ。）基準は shelxl と同じ結果と出力（spec §2、§9、D-87、D-90）。引いた shelxl の行は合成の入力と COD の入力のものだけ（CCDC は使っていない）。入力と調べのスクリプトは `out/t1a3/`（git の外）。

### 1. 結論

- **L.S. 15 で、合成（2・3・4 領域、BASF あり・なし、N = 1、成分 −1 と観測 2、尺度 1 の線が 2 本以上の群、OMIT h k l・SHEL・OMIT 2θ・HKLF s・sm・MERG 0〜4、restraint・PART、P-1・P2₁2₁2₁・P2₁ + f″）と COD 12 件（調整用 6、調整外 4、restraint・PART 2）が、§2 の基準で shelxl と合った**（座標・U・占有率・FVAR とその su、BASF とその su、R1・wR2・GooF・Restrained GooF、パラメータ表、shift/esd、.res、.lst の各節）。合わなかったのは次の 3 つだけ: 2023253 の wR2・GooF（L.S. 0 と同じ 0.7 %。7 節）、2023092 の R1(Fo>4σ)（takanawa 0.0674288、shelxl は 0.0675 と印字。印字の 1 単位。最終レビューの後に測り直した値で、この節を書いたときの 0.067445 は誤り。「T-1a 直し 2」の 6 節）、BASF の su が 5 % 違う群の形（2 節の「H 型」。警告で名指す）。
- **BASF の列は、smtbx の C++ の微分でも真の微分でもなく、shelxl の列を再現した**（2 節）。観測が \|batch\| = 1 のとき、尺度 1 の成分の線は列に入らない。真の微分では、観測が \|batch\| = 1 で尺度 1 の成分もある群の合成で、BASF が 0.07〜0.12 su、su が最大 7 % ずれる。
- **su の n_F**（`su_scale`）は、`Reflection statistics` の集合の異なる指数の数（Friedel の反対を 1 つに）で shelxl と合った（3 節）。
- **受け付ける組は、L.S. 15 で比べて合った命令だけ**にした（4 節）。L.S. > 0 の BASF の開始値は、各値も合計も −0.2〜1.1（5 節。合計の下限は D-132 の (c) で足した）。DAMP は直し 2 で受け付けに替えた。
- **L1**: Debye-Waller の下限は、成分の線も含めた全部の線の d_min で決める。shelxl は成分の線の指数も上限で打ち切る（5 節）。
- fork の経路は、行の道（`accumulate`）に載せるだけでそのまま分けられた（8 節）。

### 2. 行と BASF の微分

#### 2.1 行

測定行 i の勾配 = `Σ_{j ∈ 群} s_j · ∂|F(h_j)|²/∂p`。群は観測の線と成分の線で、各線は自分の指数の `linearisation.linearise(h_j)`（`normal_eqns.py:96` の `hklf5_rows`）。`s_j` は \|batch\| = 1 なら `1 − ΣBASF`、n ≥ 2 なら BASF n−1、BASF なしは 1/N（N = 1 は固定の 0.0 の分率で 1）。成分の線は `Hklf5Set`（`offsets`、`component_hkl`、`component_scale_index`）だけから引く（出どころは 1 つ）。D-105 の BLAS-3 の行と同じ形で、`data_normal_equations` の `accumulate`（`normal_eqns.py:173`）が行ごとに `hklf5_rows` を呼ぶ。`Refinement._setup`（`refine.py:695` あたり）が `ls.observations.fo_sq.size() == len(hklf5.scale_index)` を確かめ、`ls.hklf5`（`refine.py:709`）に集合を渡す。`_refuse_unsupported_corrections` の `twin_fractions` の止め（`normal_eqns.py:22` の `_refuse_unsupported_corrections`）は、集合の無い分率・EXTI・Debye-Waller の補正・twin law との組だけを止める形に替えた。

#### 2.2 BASF の列

分率 k（尺度 n = k + 2）の列は `Σ_{尺度 n の線} I − F`。F は **観測が \|batch\| = 1 なら観測の線の I だけ、そうでなければ尺度 1 の成分の線の I の和**（`normal_eqns.py:140` の `first_domain`）。真の微分の F は尺度 1 の線すべての和。

shelxl を L.S. 15 で回した値と比べた（合成。a = h、b = LAW2 h、c = LAW3 h の指数。成分の線は負の batch、最後が観測。1 つの形の群 100 本と、単独の線 140 本。BASF 0.3 でデータを作り、0.3 から始める。`out/t1a3/s5.py`）:

| 群の形 | shelxl の BASF（su） | 真の微分の列 | 上の列 |
|---|---|---|---|
| A `[-2 b, 1 a]` | 0.29654 (0.00407) | 合う | 合う |
| B `[-1 a, 2 b]`（COD 2023253 の形） | 0.29654 (0.00407) | 合う | 合う |
| C `[-2 b, -1 c, 1 a]`、D `[-1 c, -2 b, 1 a]` | 0.29707 (0.00352) | 0.29692 (0.003443) **合わない** | 0.29707 (0.003524) 合う |
| E `[-1 b, 1 a]` | 0.29616 (0.00347) | 0.29640 (0.003244) **合わない** | 0.29616 (0.003472) 合う |
| F `[-2 a, 2 b]`、G `[-2 b, -2 c, 1 a]`、J `[-1 a, -2 c, 2 b]`、L `[-2 b, -2 c, 2 a]` | 合う | 合う | 合う |
| I `[-1 a, -1 c, 1 b]` | 0.29829 (0.00342) | （比べていない。C・E と同じ形） | 合う |
| 3 領域（BASF 0.3、0.2）M `[-3 c, -2 b, 1 a]`、N `[-1 a, -2 b, 3 c]`、O `[-3 c, -1 a, 2 b]`、P `[-2 b, -1 a, 3 c]`、Q `[-3 c, -3 b, 1 a]` | 合う | — | 合う |
| **H** `[-1 a, -1 c, 2 b]` | 0.29693 (0.00361) | BASF 0.29692 合う、su 0.003443 | BASF 0.29692 合う、su 0.003443 **5 % 違う** |
| **R** `[-1 a, -1 c, 3 b]`（3 領域） | BASF 1・2 の su が 5 % 大きい | — | H と同じ |

（C・E は、shelxl の最終の値で BASF の列の右辺 Σ w (Fo² − k Fc²) k d を出すと、真の微分の列は C で −5.3、E で +9.4、観測の線だけの列は −0.10、−0.09 で、shelxl の最終の値は後者の列の最小点。散らばりの目安は 1000 程度。`out/t1a3/s6.py`。）T-0 の 2 節の smtbx の微分の誤り（成分 −1 と観測 2、成分 −1・−2 と観測 1）は再確認していない。この作業の列は smtbx の C++ を使わない。

**H 型**（観測が \|batch\| = 1 でなく、尺度 1 の成分が 2 つ以上）は、BASF の値は真の微分の列と合うが、su が shelxl で 5 % 大きい（shelxl 0.00361、真の微分 0.003443、尺度 1 の成分を 1 つだけ入れた列 0.003524（先頭）・0.003653（最後）、全部落とした列 0.003762）。仮説 4 つ（全部入れる、先頭の 1 つ、最後の 1 つ、全部落とす）で決まらず、記録して止めた。`job.refine_files` が `Warning: N groups of the HKLF 5 data have two or more components of batch 1 or -1 and an observation of another batch (the first at line L …): the su of BASF is not verified for them`（BASF を精密化する L.S. > 0 だけ。`Hklf5Set.groups_not_verified`、`hklf5.py:200`）と名指す。実データでは、OMIT h k l で観測を外した群の成分が次の群に持ち越されたとき（COD 2023092 の 1 群）に出るだけで、su への影響は 1 % より小さく、比べ合わせの許容の内。

単体の試験（`tests/unit/test_hklf5_rows.py`）: 10 形（成分 −2 と観測 1、成分 −1 と観測 2、成分 −1・−2 と観測 1、−2・−3 と観測 1、4 領域、成分 1・2 と観測 3、BASF なしの 2・3 領域、N = 1、負の第 1 成分の尺度）で、原子の列（x y z U と最後の列）と BASF の列を中心差分と比べた: **原子の列は相対 2e-6 で一致、BASF の列は「中心差分 + 観測が尺度 1 の群の尺度 1 の成分の I」に一致**（shelxl の列。尺度 1 の成分と観測 1 の群は 2 形だけ）。行の和（`data_normal_equations`）は、行から組んだ正規行列と右辺に 1e-10 で一致。

### 3. su の n_F

`Refinement.su_scale`（`refine.py:1883`）は、HKLF 5 のとき `hklf5.n_f`（`hklf5.py:390`）を使う: `Reflection statistics` に数える線（BASF あり: \|batch\| = 1 の線、なし: 全部の線。系統消滅を除く）の異なる指数の数。Friedel の反対は 1 つにする。shelxl の su から逆算した（2 領域の合成: su の比 1.0864 から n_F − p = 222.8、n_F = 253。\|batch\| = 1 の線の異なる指数が 253、測定行は 293、全部の線は 268）。BASF なしの 2・3 領域、P2₁ + f″（Friedel 対を 1 つに）でも、全部の原子の su が合った（合成。COD は中心対称）。作り直しが毎サイクル 5 回あって 63949 行で 0.13 秒ずつかかったので、`Refinement` が 1 回だけ作る（`refine.py:1898`）。

### 4. 受け付ける組と止める組（M4）

`policy._check_hklf5`（`policy.py:277`）は、HKLF 4 の TWIN の検査（`_check_twin`）の形で、**L.S. 15 の比べ（合成と COD）で shelxl と合った命令だけを受け付け**、ほかは takanawa の文言（`takanawa does not support X with HKLF 5 yet (line n)`）で止める。

受け付ける（比べた入力）:
- restraint: DFIX（合成、COD 2023092・2023091）、DANG・FLAT（合成。FLAT は N1 N3 N5 N7）、SADI（合成、COD 2023094）、SIMU・ISOR（COD 2023091）、DELU・RIGU（直し 2 で比べ直した）。`$`（EQIV の原子・元素）を含む restraint は止める。**この節を書いたときの合成の DELU・RIGU・SIMU・ISOR は、何も restraint しない入力で比べていた**（`ANIS` を原子の後ろに書いたので原子は等方性のまま、原子が結ばれていない）。直し 2 の 7 節で、異方性（`ANIS` を原子の前）・結ばれた N3 O6 N7 で、restraint が 3・9・12・12 本ある入力に直した。DFIX・DANG の目標が自由変数・負の形も直し 2 の 2 節で比べた。
- AFIX 0・13・23・33・43・137・138・147（COD の riding H）。HFIX の命令そのものは止める（COD の .res は AFIX の形）。
- PART と自由変数の占有率（合成の `21`・`31`、COD 2023091）。
- DAMP（直し 2 の 4 節。1 本目と 2 本目の最初はここを「止める」にしていた）。
- データと出力: OMIT h k l・SHEL・OMIT s 2θ（s ≤ 0）・HKLF 5 の s・sm・MERG 0〜4・WGHT・EQIV（COD の HTAB・CONF のもの）・BOND・CONF・HTAB・MPLA・RTAB・LIST 4・6・FMAP・PLAN・GRID・MORE・TEMP・SIZE・TITL など。
- 精密化する BASF の開始値は、各値も合計も −0.2〜1.1（5 節、直し 2 の 3 節）。

止める（takanawa の文言。比べていない、または合わなかった）: EXTI（T-1c。T-1c で受け付けに替えた）、SWAT、SUMP、EADP、EXYZ、SAME、CHIV、XNPD、FREE、BIND、CONN、DEFS、RESI、HFIX、AFIX 6・66・9・93 など上のほかの AFIX、CGLS、自由変数の線形結合（座標・U が自由変数）、一部だけ固定の異方性 U・座標、`$` つきの restraint、BASF の範囲（5 節）。TWIN は policy では止めず、job が `ILLEGAL TWIN/HKLF COMBINATION` で止める（1 本目のまま）。

COD で止まるが HKLF 5 と関係しないもの: **2023362**（SADI・SIMU・PART 12 本）は `BAD AFIX 13 CONNECTIVITY OR PART NUMBERS: C13 BONDS TO O3^a C14 O3B^b C12`（riding H と PART の組。takanawa の既存の止め）、**2023490**（DFIX・PART・SHEL）は `CONN/BIND/FREE with riding or idealised AFIX/HFIX groups … is not supported yet`（同じく既存の止め）。T-1c か別の step で。

### 5. L1・L2

**L1（Debye-Waller の下限）**: `Refinement` の `_calc_floor` を、測定行だけの d_min でなく、成分の線も含めた全部の線の d_min で決める（`refine.py:645`、`Hklf5Set.d_min`、`hklf5.py:192`）。shelxl で確かめた（`out/t1a3/s14.py`。観測は d > 1.4 Å、成分は d < 1.0 Å の合成、N1 の U を −0.06 にする: 測定行の下限は −0.099、全部の線の下限は −0.041 で、間に入る）: shelxl の R1 0.1995・wR2 0.434 に対し、成分の線の補正をしない Fc² は R1 0.2019・wR2 0.475。つまり **shelxl は成分の線の Debye-Waller の指数も 1 で打ち切る**。全部の線の d_min の下限で `_held` に入り、`NotImplementedError`（`HKLF 5 with an atom whose U is below the floor of the Debye-Waller exponent`）になる（成分の線の補正は入れていない）。U = −0.02（下限の上）は一致、−0.12 は両方とも下限の下。

**L2（BASF の値の範囲）**: 合成（データの BASF は 0.3、3 領域は 0.3・0.2）を、BASF の開始値を替えて L.S. 15 で回した（`out/t1a3/s13.py`）。shelxl と takanawa が同じ BASF・su になったもの: −0.2、0、0.3、0.8、1.0、1.1、−0.3（データも −0.3）、3 領域の (−0.1, 0.4)、(0.5, 0.5)、(0.9, 0.2)、データの BASF が (0.8, 0.7)、(−0.2, 0.4)、(0.5, 0.5)、1.5 のものを真の値から始めたとき。**shelxl 自身が発散する**（データの BASF は 0.3 と 0.2。R1 が 18 以上、FVAR が NaN、原子が NPD）: 開始値 −0.5、−1.0、1.2、1.3、1.5、10.3、3 領域の (0.7, 0.6)、(2.5, 3.5)。takanawa もそれらでは最小二乗が破綻する（10.3 は `TypeError: must be real number, not complex`）。そこで L.S. > 0 では **各 BASF と合計が −0.2〜1.1 の内**だけ受け付ける（`policy.HKLF5_BASF_RANGE`。この節を書いたときは合計の上限だけで、下限は D-132 の (c) で足した）。L.S. 0 はどんな数でも受け付ける（負の混ぜた Fc² を T-1a で比べた）。HKLF 4 の 0〜1 より広いのは、shelxl の混ぜた Fc² が負になる領域（第 1 の尺度 1 − Σ が負）を発散しない範囲で比べられたため。範囲の境目（−0.3 は開始値としては比べていない、1.1 の上）は分からなかった。

### 6. L.S. 15 の比べ合わせ

#### 6.1 合成（`tests/shelxl/test_hklf5.py`、`ls` を 0・15 にした）

2・3・4 領域（BASF あり）、BASF なし（2・3 領域）、成分 −1 と観測 2、N = 1（成分の線あり）、フィルタ（OMIT h k l の観測・成分・2 本、SHEL、OMIT 2θ、SHEL + OMIT 2θ、系統消滅・先頭の消滅、HKLF s・sm、OMIT s）、MERG 0・1・3・4、restraint（DFIX・DANG・SADI・FLAT。SIMU・ISOR・DELU・RIGU はこの形では何も restraint していなかったので、直し 2 の 7 節で比べ直した）、PART と自由変数の占有率（2 つ）、P-1・P2₁2₁2₁・P2₁ + f″（Flack・Parsons は名指し）、BASF の開始値 7 通り。全部合った。入力の作り直し: SHEL は L.S. 15 では、制限の内の線で Fo² を作った別の入力（`consistent`。成分が制限の外の群は Fo² に入れない。そうでないとモデルがデータに合わず、15 サイクルでも収束しない）。restraint の目標は、モデルの距離に近い値（原子が結ばれていない合成なので、1.5 Å のような目標では 15 サイクルで収束しない）。N = 1 の「成分を足さずに作った Fo²」の入力は L.S. 0 だけ（モデルに合わない入力は R1 の印字の境で 1 違った）。P2₁ の極性の軸（y）は、原点の行（spec D-127、I-9）のため、全部の原子の y が共通の値（6e-5 の分率）ずれ、S4 の y の su も差（shelxl 0.00011、takanawa 0.000186）がある。同じ合成を HKLF 4 で回しても同じ大きさだった（直し 2 の 5 節）。試験は、y の共通のずれと su の差を大きさで縛る。

**見つけた出力の違い 1 つ**: L.S. ≥ 1 の極性の群で、`Floating origin restraints generated` の後に MERG の警告（HKLF 5）が来るとき、shelxl はその行の後に空行 2、警告、空行 2 の後に `Reflections read` を書く。takanawa は 1、警告、3 だった（反射の節の前の空行の数。`job.py:2065` の `merg_warning`、`listing_values.py:382`）。直した。

#### 6.2 COD（`-m slow`。`.res` の最後の値から。L.S. 0 は従来どおり）

L.S. 15（shelxl と takanawa の最終の値）:

| COD | 区分 | 結果 |
|---|---|---|
| 2023298、2023216、2023413、2023283 | 調整用 | 合う |
| 2023092 | 調整用（3 領域、BASF 2 個、DFIX 2） | 合う。R1(Fo>4σ) は takanawa 0.0674288（印字 0.0674）、shelxl 0.0675（印字の 1 単位。1.1e-4 で縛って許す。`final R1` の行も。直し 2 の 6 節）。.res の BASF は 0.26177・0.09377 と 0.26182・0.09378（su の 5 % の内） |
| 2023253 | 調整用（63949 行、成分 −1 と観測 2） | **wR2 0.0606 対 0.0610、GooF 0.879 対 0.885（L.S. 0 と同じ 0.7 %。7 節）**。421 項目のほかは全部合う（座標・U・su・BASF とその su・R1・パラメータ・shift） |
| 2023215、2023222、2022754、2022786 | **調整外** | 全部合う（規則をこれらに合わせていない。2022786 は途中に消滅の群が 388 本ある入力） |
| 2023091（DFIX 3・ISOR・SIMU・PART 3、OMIT 23 本） | restraint・PART | 全部合う |
| 2023094（SADI、OMIT 6 本、Cu Kα） | restraint | 全部合う |
| 2023362（SADI・SIMU・PART）、2023490（DFIX・PART・BIND・FREE） | restraint・PART | takanawa が HKLF 5 と関係しない既存の止めで止める（4 節）。入れない |

`tests/data/cod/hklf5/` に 2022786、2023091、2023094 を足し、README の区分を更新した。EXTI のある COD（2022623、2022814、2022817、2023391、2023478）は T-1c で使っていない。（T-1c で使い、`tests/data/cod/hklf5/` に 5 件を足した。）

### 7. 2023253 の wR2・GooF（D-131 の (4)）

L.S. 15 でも L.S. 0 と同じ差で、**精密化の違いではない**（他の項目は全部合う）。新しく分かったこと（`out/t1a3/s9.py`〜`s12.py`）:
- **OMIT 0 55 では完全に合う**（shelxl 0.0596・0.865、takanawa 0.05960・0.8650）。OMIT −1・−2・−3・−10 では takanawa が 0.0004〜0.0005（相対 0.7 %）大きく、GooF は 0.005〜0.007 大きい。Q = Σ w D² の差は −1〜−10 で一定（shelxl が 1.2 % 小さい）で、切りの水準（−1 のときは Fo² < −0.5σ を切る）によらない。
- 合成（Fo² = −c σ を混ぜた batch 1・batch 2 の単独の線・混ぜた群）では、OMIT −1〜−5 と 0 の wR2・GooF が shelxl と 4 桁で一致（`s10.py`）。つまり切りの規則は合っていて、2023253 の実データの何かが違う。
- 2023253 は −σ·0.5 の切りに掛かる行はごく少なく（80 行）、**負の Fo² は 4169 行**（62899 行の 6.6 %。F² が −0.5σ から 0 の間が 2782 行）。それらの Fo² を 0 にすると Q が 1.04 % 減り、GooF は 0.8757（shelxl 0.875、takanawa 0.8803）に近づく。説明はつかない（shelxl が −0.5σ より 0 に近い負の Fo² をほぼ 0 にしているように見えるが、合成ではそうなっていない）。
- 試したが合わなかった: P の max(Fo², 0) を外す、負の Fo² を分子で 0 にする（Q が 4.9 % 減りすぎ）、重みに切る前の Fo² を使う、切る前の σ を使う。
記録して止めた（仮説は 1 本目の 4 つに今回の 4 つを足したが決まらず）。`KNOWN_STATISTICS` の許しはそのまま。Most Disagreeable の表は L.S. 15 でも 2023253 だけ比べない（Error/esd が一定の比 0.6 % 小さい）。

### 8. fork と速さ

`fork_blocks` の変更は無い。行の並び（`offsets` ほか）は `accumulate` の閉包に入っていて、fork した子がそのまま読む（子は何も書き換えない）。`tests/unit/test_fork_blocks.py` に、COD 2023298（2 領域）と 2023092（3 領域、持ち越しの成分あり）の `data_normal_equations` を、`-t1`（直列）と 2・3 本の子で比べる試験（`test_the_forked_normal_equations_of_hklf5_data_are_those_of_the_serial_loop`、正規行列は相対 1e-13）と、同じ結果を繰り返す試験を足した。`test_hklf_5_twin_fractions_do_not_reach_the_blocks` は、集合の無い分率だけが止まる形（`test_twin_fractions_without_the_hklf5_set_do_not_reach_the_blocks`）に替えた。

COD 2023253（63949 測定行、成分の線 19542 本、234 パラメータ。同じ入力）の時間（この Mac、8 コア、秒）:

| 実行（L.S.） | shelxl `-t1` | takanawa `-t1`（直列） | takanawa `-t8`（既定。fork の子 8 本） |
|---|---|---|---|
| 0 | 1.2 | 2.2 | 1.6 |
| 3 | 1.9 | 6.3 | 2.9 |
| 15 | 4.7 | 18.4 | 6.3 |
| 1 サイクルあたり（L.S. 15 と 0 の差 / 15） | 0.23 | 1.08 | 0.31 |

fork は直列の 3.5 倍速い（1 サイクル 1.08 秒が 0.31 秒）。`-t1` の 1 サイクルは shelxl の 4.7 倍。fork あり・なしで正規方程式が同じこと（相対 1e-13）は上の試験で確かめた。キャッシュの前（`-t1` の L.S. 15 が 28.3 秒、`-t8` が 16.2 秒）から、`as_xray_observations` と n_F のキャッシュで 35 % 速くなった（`-t8` は 61 % 速い）。

1 サイクルの大半は `hklf5_rows` の Python の行（線ごとの `linearise`、1 サイクル 0.5〜0.6 秒）と、smtbx の値の計算。毎サイクルの `as_xray_observations`（Python のリストで 6 万行の指数を作り直し、1 回 0.14 秒）を `Hklf5Set` にキャッシュし（`hklf5.py:151`）、`su_scale` の n_F を 1 回にした（3 サイクルの cProfile で 7.2 秒から 4.6 秒）。

### 9. 試験と Actions

コミット（これ以後は文書だけの変更）で:

- 単体（`tests/unit`、前台）: **3795 passed**（1 本目と直しの 3715 から 80 増。`test_hklf5_rows.py` 19 本、`test_hklf5_reading.py` の policy・n_F・d_min・名指しの群、`test_fork_blocks.py` の HKLF 5 の fork）。
- 既定の全体（`SHELXL_MEM=2g`、`pytest -q`、1 時間 3 分 11 秒）: **5772 passed、18 skipped、2 xfailed、663 deselected（slow）、0 failed**。警告 5 件は `tests/shelxl/test_stop_read.py`（HKLF 4）の `refine.py` の 0 割りで、この作業と関係しない（直しのときと同じ）。既定の全体に入る HKLF 5 の L.S. 15 は、2 領域 BASF あり、BASF なし（2・3 領域）、成分 −1 と観測 2、N = 1。
- slow の HKLF 5（`-m slow tests/shelxl/test_hklf5.py`、9 分 2 秒）: **53 passed、2 skipped（L.S. 0 の restraint 付き COD 2 本）、0 failed**。COD は L.S. 0 が 10 本、L.S. 15 が 12 本。
- GitHub Actions（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1a-hklf5`）: run 47000303940（コミット 3a3571f8。それ以後は文書だけ）で、unit (ubuntu-latest)・unit (windows-latest) とも **success**。

### 10. 分からなかったこと

1. **2023253 の wR2・GooF の 0.7 %**（7 節）。
2. **H 型の群の BASF の su**（shelxl が 5 % 大きい。列の式の全体: なぜ観測が尺度 1 のとき尺度 1 の成分が列に入らないのかも、規則が合うだけで意味は分からない）。観測が消滅の群（測定の線が成分）の列は、観測の線の I（消滅なので 0）を使う規則のままで、比べた COD（2023413 など）で合った。
3. **BASF の開始値の範囲の境目**（shelxl が発散する開始値は −0.5 と 1.2 の間で分かれる。データごとに違うはず）。
4. **DAMP**（`DAMP 5 0.5` で 1 つの su が 1.8 % 違った）。最終レビューの後に、同じ差が HKLF 4 にもあると分かり、受け付けに替えた（「T-1a 直し 2」の 4 節。差の原因は分からない）。
5. **2023362・2023490 の止め**（HKLF 5 と関係しない既存の止め: PART と riding H の連結、BIND・FREE と riding H）。
6. **成分の線の Debye-Waller の補正**（L1。shelxl は打ち切るが、takanawa は `NotImplementedError` で止めるだけ）。
7. **P2₁ の極性の軸の原点**（共通の 6e-5 の分率のずれ 4e-4 Å と、S4 の y の su の差）。ここに書いた「D-127 の 3e-5 Å より大きい」は誤り（3e-5 Å は main との出力の違い）。最終レビューの後に同じ合成を HKLF 4 で回し、同じ大きさの差が出ることを確かめた（「T-1a 直し 2」の 5 節）。HKLF 5 の行の重みの問題ではなく、I-9 の (A) の種類。
8. takanawa の 1 サイクルは 63949 行で 1.08 秒（`-t1`）、shelxl の 0.23 秒の 4.7 倍。`hklf5_rows` を行列にすれば速くなるが、していない。

## T-1a 直し 2（最終レビューの後）

2026-12-03。ブランチ `feat/t1a-hklf5`（2 本目の最後は a497e463）。Opus の最終レビューの指摘と、持ち主の決定（spec にはオーケストレーターが D-132 として書く）に従った: (a) H 型の群は今のとおり警告で名指して受け付ける、(b) BASF の列と n_F は今のとおり、(c) BASF の開始値は各値も合計も −0.2〜1.1、(d) DAMP は受け付ける（差は記録し、試験は大きさで縛る）、(e) P2₁ の極性の軸は HKLF 4 の対照を取る、(f) 2023092 の R1(Fo>4σ) の印字の境は記録し、試験は数で縛る。方針は変わらない（HKLF 5 で受け付けるのは L.S. 15 で shelxl と比べて合った形だけ。D-130）。引いた shelxl の行は合成の入力と COD の入力のものだけ（CCDC は使っていない）。入力と調べのスクリプトは `out/t1a4/`（git の外）。shelxl は `-t1`、`SHELXL_MEM=2g`。

### 1. 結論

- **DFIX・DANG の目標が自由変数（`21`、`21.5`、占有率と共有、1 つの変数で 3 本、2 つの変数）、DFIX の負の目標（anti-bump）、DANG の負の目標は、L.S. 0 と 15 の合成で shelxl と全項目が合った**。受け付けて、試験に足した（2 節）。止めたのは **負の自由変数の DFIX（`DFIX -21 …`）だけ**: shelxl は自由変数の su を 9.99999（精密化しない変数の印字）と書き、takanawa は `its su is undefined` で止まる（HKLF 4 のデータでも同じ `ValueError` を確かめた）。
- **BASF の合計の下限**（−0.2）を足した。文言は上限のものに揃えた（3 節）。
- **DAMP を受け付けた**。`DAMP 0.7 15`（既定の値を書いた形）、`DAMP 1 5`、`DAMP 0 15` は全項目が合う。`DAMP 5`・`DAMP 5 0.5` は S4 の U の su だけ 1.8 % 違い（0.00102 対 0.00100）、これは HKLF 4 の同じ合成でも出る差（4 節）。
- **P2₁ の極性の軸の差は、同じ構造の HKLF 4 でも同じ大きさで出る**。I-9 の (A) の種類で、HKLF 5 だけの差ではない（5 節）。試験は、y の共通のずれと y の su の差を大きさで縛った。
- **許しを数で縛った**: 2023092 の R1(Fo>4σ) は 1 単位（1.1e-4）、2023413 の H の y は 1e-5、2023253 の wR2・GooF は 1 %（6 節）。
- **指摘に無かった見つけたこと 3 つ**: (i) 1 本目と 2 本目の合成の DELU・RIGU・SIMU・ISOR は何も restraint しない入力で比べていた（`ANIS` が原子の後ろ、原子が結ばれていない）ので、異方性・結ばれた原子の入力に直して比べ直した。4 本とも合った（7 節）。(ii) BASF のある領域の線が 1 本も残らない入力は、shelxl と su が合わない（BASF の su が shelxl 0.13 に対し takanawa 1300 など）ので、takanawa の文言で止めた（7 節）。(iii) 2023092 の R1(Fo>4σ) を 2 本目の節に「takanawa 0.067445」と書いたのは誤りで、測り直すと 0.0674288 だった（6 節）。
- 軽い直し（7 節）と、2 本目の節の書き直し（受け付ける・止める組、分からなかったことの 4・7）をした。

### 2. 自由変数の目標と負の目標（レビューの中 1）

**経路**: `policy.py` の「DFIX with a target that is a free-variable reference or negative」（`_check_partly_fixed`）は、**座標の一部だけ固定の原子**（`10 + p` の形）がある入力の検査で、`_check_atoms` から呼ばれる。HKLF 5 では座標の一部だけ固定の原子を `_check_hklf5` が別に止める（`HKLF 5 with partly fixed coordinates is not verified yet`）ので、この止めは HKLF 5 の restraint の目標とは関係が無い。HKLF 4 と HKLF 5 の restraint の目標は `restraints.compile_distances`（`Target.read`: 絶対値が 15 未満なら数、15 以上なら SHELX の符号化 `10m + p`（|p| ≤ 5 になる m）の自由変数 m の p 倍）が読む。負の DFIX は anti-bump（距離が目標より短いときだけかける）。DANG は符号を無視する。FVAR が足りない参照（`undefined FVAR`）と、符号つきの σ・0 の σ は、HKLF 4 と同じ `ShelxError`。HKLF 5 の policy は `$` つきだけ止めていた（レビューの指摘どおり）。

**比べ**（合成の 2 領域・BASF 0.3、`out/t1a4/r1*.py`、`r7.py`。L.S. 15 と L.S. 0）:

| 形（FVAR の 2 番目の値） | 結果 |
|---|---|
| `DFIX 21 0.02 N1 S4`（5.5） | 全項目が合う（FVAR 2 5.44780、su 0.02370 も） |
| `DFIX 21.5 0.02 N1 S4`（3.6。1.5 倍） | 合う |
| `DANG 21 0.04 N1 S4`（5.4） | 合う |
| `DFIX 21 0.02 N3 O6`（0.99。結ばれた対） | 合う |
| `DFIX 21 0.02 N1 N5 N1 N7 N5 N7`（2.73。1 つの変数で 3 本） | 合う |
| `DFIX 21 …`・`DFIX 31 …`（5.5、4.1。2 つの変数） | 合う |
| `DFIX 24.2 0.02 C2 S4`（0.97。N5 の占有率 `21` と共有。N5 と O6 の PART の 2 つの占有率でも） | 合う |
| `DFIX -2.1 0.02 N3 N7`（距離 2.057 Å より長い目標: 働く）、`-2.0`（短い: 働かない）、`-5.6 … N1 S4` | 合う |
| `DANG -5.5 0.04 N1 S4`、`DANG -21 0.04 N1 S4`（5.6） | 合う（DANG の符号は無視） |
| `DFIX -21 0.02 N3 N7`（2.2、2.1） | **shelxl は FVAR 2 の su を 9.99999 と書く。takanawa は `FVAR 2 is used only by inactive or zero-coefficient distance targets; its su is undefined` で止まる** |

符号化に注意する（`25.6` は m = 3、p = −4.4 と読まれ、FVAR 3 の参照になる）。FVAR に無い番号の参照（FVAR が 2 個で BASF のある入力の `DFIX 31`、FVAR 2 が無い `DFIX 21`）は、shelxl が `** REFINEMENT UNSTABLE **` で止まり、takanawa は `Distance target references an undefined FVAR`（HKLF 4 と同じ `ShelxError`）で止まる。どちらも止まるので比べていない。負の自由変数の DFIX は、変数が目標だけで決まるので距離が目標に届くと働きが止まる（境目）。**takanawa の policy は `DFIX -21 …`（負で |目標| ≥ 15）だけ HKLF 5 で止める**（`takanawa does not support DFIX with a negative target that is a free variable with HKLF 5 yet (line n)`）。試験: 単体（policy が受け付ける形と止める形）、`test_restraint_targets_that_are_free_variables_or_negative_agree_with_shelxl`（`-m slow`、上の 12 形を L.S. 0・15 で）。

### 3. BASF の合計の下限（決定 (c)）

L.S. > 0 の開始値を、各値も合計も −0.2〜1.1 の内だけ受け付ける。`BASF -0.2 -0.2`（合計 −0.4）、`-0.15 -0.15` は `BASF values summing below -0.2 with HKLF 5 and L.S. cycles are not verified yet` で止まる（上限の `summing above 1.1 …` と同じ文言）。`-0.1 -0.1`（合計 −0.2）と `-0.2 0.1` は受け付ける。L.S. 0 はどんな数でも受け付けたまま。試験: `test_policy_stops_at_basf_values_whose_sum_leaves_the_range_in_the_words_of_the_upper_end`、`test_policy_takes_the_starting_values_of_basf_that_were_compared_at_l_s_15` に 4 形。合計の下限を shelxl と比べてはいない（持ち主の決定）。

### 4. DAMP（決定 (d)）

`HKLF5_ACCEPTED` に入れた。合成（2 領域・BASF 0.3、L.S. 15、`out/t1a4/r3.py`、`r3b.py`、`r3c.py`、`r1c.py`）:

| DAMP | HKLF 5 の差（shelxl と takanawa、等方性の原子） |
|---|---|
| なし、`0.7 15`（既定を書く）、`1 5`、`0 15` | 全項目が合う（値の差は 4e-6 以下、su は印字の幅の内） |
| `5`、`5 0.5` | S4 の U の su だけ違う: shelxl 0.00100、takanawa 0.001018（1.8 %、1.8e-5）。ほかの su は合う。値は合う |
| `100 15` | 7 つの U の su が違う: S4 は 0.00073 対 0.000863（18 %）、N1 は 0.00156 対 0.001619（3.8 %）。値は合う |
| `1000 15` | R1(Fo>4σ)・R1(all)、N1 と S4 の y、U の値と su が違う |

異方性の原子（`ANIS` を原子の前）では `DAMP 5 0.5`・`0.7 15`・`1 5` が全項目合う（restraint の DELU・DFIX と一緒でも）。**同じ差は HKLF 4 にもある**: 同じ構造の HKLF 4 データ（`r3c.py`）で、S4 の U の su は DAMP なし 0.00098 対 0.000985、`5 0.5` 0.00096 対 0.000974（1.5 %）、`100 15` 0.00069 対 0.000809（17 %）、`1000` 0.00035 対 0.000462。つまり HKLF 5 の差ではなく、DAMP の su の差（原因は分からない。重い原子の U の su ほど大きい）。差は 5 % を超えないもの（`5 0.5` まで）で受け付け、`100` 以上の差は HKLF 4 と同じなので HKLF 5 でも数の制限はしていない（オーケストレーターに報告: 制限したければ policy の 1 行）。試験: `test_damp_agrees_with_shelxl_up_to_the_known_difference_of_the_su`（`-m slow`、等方性・異方性。S4 の U の su だけ 3e-5 で縛る）、policy の単体。

### 5. P2₁ の極性の軸（決定 (e)、レビューの中 2）

**同じ合成の構造（P2₁ + S の f″ = 0.8）を HKLF 4 で回して対照を取った**（`out/t1a4/r4.py`、`r4b.py`）。HKLF 4 の観測は各指数（Friedel の反対も別の行）の |F(h)|² を同じ尺度・同じ形の noise で作った。L.S. 15、`-t1`、b = 6.358 Å。takanawa − shelxl の y の共通のずれ（全原子で同じ。原子の間の幅は 6e-6 Å = 印字の桁）と、S4 の y の su の差（shelxl − takanawa）:

| noise の seed | HKLF 5 のずれ（Å） | HKLF 5 の S4 の su 差（Å） | HKLF 4 のずれ（Å） | HKLF 4 の S4 の su 差（Å） |
|---|---|---|---|---|
| 1 | +0.00006 | −0.00050 | +0.00019 | −0.00045 |
| 2（試験のデータ） | −0.00038 | −0.00048 | +0.00040 | −0.00046 |
| 3 | +0.00023 | −0.00046 | +0.00044 | −0.00040 |
| 4 | +0.00009 | −0.00058 | +0.00008 | −0.00043 |

S4 の y の su は shelxl 0.00010〜0.00012（分率）、takanawa 0.000178〜0.000212。S4 以外の原子の y の su の差は 0.00015 Å 以下（HKLF 5、seed 2: N1 −0.00004、C2 +0.00004、N3 +0.00015、N5 +0.00008、O6 +0.00008、N7 +0.00004。HKLF 4: 0.0〜0.0001）。ずれの符号は noise で変わる（原点の行がデータで決まるため）。

**結論: HKLF 4 でも同じ大きさの差が出る**（共通のずれは HKLF 5 が 0.00006〜0.00038 Å、HKLF 4 が 0.00008〜0.00044 Å、S4 の y の su の差は HKLF 5 が 0.00046〜0.00058 Å、HKLF 4 が 0.0004〜0.00046 Å）。I-9 の (A)（重い原子 1〜2 個が正規行列の対角の大半を占める入力の極性の su の差、0.0003〜0.0009 Å）の種類で、HKLF 5 の行の重みや BASF の列の問題ではない。仮説を立てる段階にならなかった（HKLF 5 だけの差ではなかった）。**2 本目の節の「D-127 の 3e-5 Å より大きい」は誤り**: spec の 3e-5 Å は、R-4 の前後の takanawa の出力の違い（main との差）で、shelxl との差ではない。shelxl との共通のずれは、HKLF 4 でも 4e-4 Å 程度ある。

試験（`test_other_space_groups_agree_with_shelxl`、P2₁ + f″ の L.S. 15）: 全項目を比べ、y の行だけ大きさで縛る（`POLAR_BOUNDS`: y の差 9e-5、S4 の y の su 1.2e-4、ほかの原子の y の su 5e-5。いずれも分率で、見た値 6e-5、7.6e-5、2.3e-5 のおよそ 1.5 倍）。加えて、y のずれが全原子で同じ（< 1e-5）ことと、共通のずれ 9e-5（0.00057 Å）以下。`test_the_polar_axis_of_hklf4_data_of_the_same_structure_differs_by_as_much` が HKLF 4 の対照を同じ上限で通す（S4 の y の su の差があることも確かめる）。

### 6. 許しを数で縛る（決定 (f)）

`known` を、パターンに大きさの上限を付けた dict にした（`tests/shelxl/test_hklf5.py` の `excused`、`delta_within`、`lines_within`: 上限は絶対値、または shelxl の値の `"n%"`。パターンに当たる項目でも、上限を超える差は失敗）。`known_check`（listing_check の行）も同じ（行の整数は等しく、数は上限の内）。測った差（`out/t1a4/r5.py`）:

- **2023092（L.S. 15）の R1(Fo>4σ)**: takanawa 0.0674288（印字 0.0674）、shelxl 0.0675 と印字。R1(all) 0.0950 と数（2214、3235）は同じ。shelxl の値は 0.06745 以上なので、takanawa との差は 2.1e-5 以上、印字の 1 単位（1e-4）の内。2 本目の節に「takanawa 0.067445（印字の境）」と書いたのは誤りで、**境ではなく 3e-4（相対）の差**。収束した座標・su は合う（.res の BASF は 0.26177・0.09377 と 0.26182・0.09378、su の 5 % の内）。差の原因は調べていない。上限は R1 の行と `final R1` の行を 1.1e-4。
- **2023413（L.S. 0）の H4 y・H7A y**: 0.21303 対 0.2130350、0.31508 対 0.3150850（差は 5.0e-6。.res の 5 桁目の丸め）。上限 1e-5。L.S. 15 では差が出ない。
- **2023253 の wR2・GooF・Restrained GooF**（L.S. 0 と 15 で同じ）: 0.0606 対 0.0610（Δ 4e-4、0.66 %）、0.879 対 0.885（Δ 0.006、0.68 %）。上限 1 %。`cycle wR2`、`cycle GooF`、`final wR2` の行（`before cycle 1`・`16`）も 1 %。
- `KNOWN_FORMAT_15` のコメントの takanawa の時間を 28 s から 18.4 s（`-t1`）に直した。

### 7. 軽い直しと、比べ直したもの

軽い直し:
- `job.py` の自由変数の警告の行（takanawa 独自）: L.S. > 0 の HKLF 5 でも su を出す（`and refinement.hklf5 is None` を外した。HKLF 4 と同じ。値と su は shelxl の `.lst` の FVAR 2（5.44780、0.02370）と同じ）。単体の試験を足した。
- `refine.py` の `cycle()` の held の分岐: HKLF 5 は `_setup` が先に `NotImplementedError` で止めるので届かない分岐を消し、TWIN だけの分岐にした。
- `tests/unit/test_hklf5_rows.py` の使っていない import（`fork_blocks`、`Refinement`）を消し、`test_the_run_at_l_s_15_names_a_group_form_whose_su_is_not_verified_and_goes_on` に名前を直した。
- 古い文書: `normal_eqns.py` の `_refuse_unsupported_corrections` の docstring（twin の observables は入力で止める → 今の経路の一覧）、`data_normal_equations` の docstring（経路の一覧に HKLF 5）、`fork_blocks.py` の先頭（同じ）。
- `policy.py`: `and r.keyword != "CGLS"`（直前の `if` で除いている）を外し、受け付ける restraint のコメントを比べた COD に直した（2023092・2023091・2023094 と合成。2023490・2023362 は HKLF 5 と関係しない既存の止めに当たり、比べていない）。
- 変えたファイルで使っていない import・この枝で足して使っていない関数は無い（`out/t1a4/lint.py` で AST を見た）。

**比べ直したもの（指摘に無かった）**:
1. **DELU・RIGU・SIMU・ISOR**: 1 本目と 2 本目の合成は `ANIS` を原子の後ろに書いたので原子は等方性のまま（shelxl の `.res` は `0 restraints`）、原子が結ばれていない（SIMU 1.7 Å の内に対がない）。DELU・RIGU に至っては何も比べていなかった。異方性（`ANIS` を原子の前）で、結ばれた N3 O6 N7（N3–O6 0.99 Å、O6–N7 1.72 Å）に直した: DELU 3、RIGU 9、SIMU 12、ISOR 12 本の restraint（shelxl の数）。**4 本とも、4 つ合わせても、L.S. 0 と 15 で全項目が合った**。試験を直した（`test_restraints_and_part_agree_with_shelxl`、restraint が 1 本以上あることも確かめる）。COD の SIMU・ISOR は 2023091 で比べていた。
2. **BASF のある領域の線が残らない入力**（レビューの推測）。2 領域（尺度 2 の線が全部 SHEL の外）、同じものを OMIT h k l で、3 領域（領域 3 の線が全部 SHEL の外）を L.S. 15 で shelxl と比べた（`out/t1a4/r6.py`）。BASF の値は合うが **su が合わない**: 2 領域は BASF の su が shelxl 0.13066 対 takanawa 1302、OMIT の形は 0.13673 対 1455、3 領域は BASF 1 の su 0.03895 対 0.07155、BASF 2 は 0.10478 対 0.19272（領域 2 の線は残っているのに BASF 1 の su も 1.8 倍）。線の無い領域の BASF の列は第 1 の領域の列（観測の I）だけになり、尺度の列の写しになるので、方程式が特異に近いと読める。仮説は立てずに止めた（shelxl の特異の扱いは分からない）: `hklf5.Hklf5Set.domains_without_lines`（BASF の値の領域で、残った線が 1 本もない領域）が空でなければ、L.S. > 0 の BASF を精密化する入力を `takanawa does not support a BASF to refine when no line of its domain is left: no line of batch +-n is kept (the file has none, or SHEL and OMIT leave none) for BASF m with HKLF 5 yet` で止める（`job.py`）。L.S. 0 は止めない（BASF を精密化しない）。単体の試験を足した。尺度 2 の線が 3 本だけ残る入力は止めない（BASF の su が shelxl 0.02373、takanawa 0.024181 で 1.9 % 違った。ほぼ特異で su が条件数に敏感。記録だけ）。
3. 2023092 の R1 の値（6 節）、P2₁ の 3e-5 Å（5 節）の、2 本目の節の誤りを直した。

### 8. 試験と Actions

コード（`c1c7e5db`）で回した。その後の変更はコメントの直しと文書だけ（単体は最後の状態でもう一度回した）。

- 単体（`tests/unit`、前台）: **3815 passed**（2 本目の 3795 から 20 増: policy の受け付け・止める形、BASF の合計の下限、領域の線が残らない入力、自由変数の警告の su）。
- slow の全部（`-m slow`、`SHELXL_MEM=2g`、30 分 16 秒）: **650 passed、2 skipped、16 xfailed、0 failed**、警告 1 件（`test_qpeaks_compare.py`、HKLF 5 と関係しない）。HKLF 4 の反転双晶・一般の双晶・EXTI・SWAT・極性の群の slow も落ちなかった（`basf_fractions` への置き換えなど T-1a の変更の影響は無い）。slow は 668 本（2 本目の 663 本から 5 本増: 自由変数・負の目標の 2、DAMP の 2、P2₁ の HKLF 4 の対照 1）。
- 既定の全体（`SHELXL_MEM=2g`、`pytest -q`、1 時間 2 分 12 秒）: **5792 passed、18 skipped、2 xfailed、668 deselected（slow）、0 failed**。警告 5 件は 2 本目と同じ（HKLF 4 の `refine.py` の 0 割り）。
- GitHub Actions（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1a-hklf5`）: run 47028219823（コミット c1c7e5db）で unit (ubuntu-latest)・unit (windows-latest) とも success（7 分 42 秒）。最後のコード（コメントの直しを含む 280adc9e）の run 47040141025 も unit (ubuntu-latest)・unit (windows-latest) とも success（6 分 22 秒）。これ以後は文書だけ。

### 9. 分からなかったこと（この直しで）

1. **2023253 の wR2・GooF の 0.7 %**（7 節）。上限 1 % を付けた（6 節）。
2. **H 型の群の BASF の su**（決定 (a): 警告で名指して受け付ける。2 本目の 2 節のまま）。
3. **BASF の開始値の範囲の境目と、合計の下限**（決定 (c) で持ち主が決めた −0.2。shelxl との比べはしていない。shelxl が発散する開始値は −0.5 と 1.2 の間）。
4. **DAMP の su の差の原因**（重い原子の U の su。HKLF 4 にもある。DAMP 100 以上では HKLF 4 でも最大 17〜18 %、HKLF 5 でも同じで、policy は数の制限をしていない）。
5. **2023092 の R1(Fo>4σ) の 3e-4（相対）の差の原因**（takanawa 0.0674288、shelxl は 0.06745 以上。座標・su・BASF は合う）。
6. **BASF の領域の線が残らない入力と、3 本だけ残る入力の BASF の su**（shelxl の特異に近い扱い。止めた。3 本のときの 1.9 % の差は記録だけ）。
7. **負の自由変数の DFIX**（shelxl は su を 9.99999 と書く。takanawa は止まる。受け付けない）。
8. **成分の線の Debye-Waller の補正**（L1。2 本目の 10 節の 6 と同じ）、**2023362・2023490 の止め**（HKLF 5 と関係しない）、**1 サイクルの速さ**（1.08 秒、shelxl の 4.7 倍）は 2 本目のまま。
9. **P2₁ の極性の軸**は分かった（I-9 の (A) の種類）。shelxl の原点の式そのもの、重い原子の su の式は I-9 のとおり調べていない。

## T-1b（issue takanawa_private#11）: HKLF 5 の .fcf・差フーリエ・Q ピーク

2026-12-03。ブランチ `feat/t1b-hklf5-fcf`（main 3ce7960f から）。D-130 の残り、HKLF 5 の .fcf（LIST 4・6）、`R1 = … for N unique reflections after merging for Fourier` の行、差フーリエ（FMAP 2）の節、Q ピーク（.lst と .res）、`Highest peak`・`Deepest hole` を入れた。T-1a が警告で名指していた 3 つ（`policy.hklf5_warnings`）は外した。基準は shelxl と同じ結果と出力（spec §2、§9、D-87、D-90）。shelxl の行を引くのは合成の入力と COD の入力だけ（CCDC は使っていない）。shelxl は `-t1`、`SHELXL_MEM=2g`。

### 1. 結論

- **.fcf（LIST 4・6）、Fourier の併合の行、差フーリエの節、Q ピークが HKLF 5 でも出る**。合成（2・3・4 領域、BASF あり・なし、N = 1、成分 −1 と観測 2、同じ指数の線の繰り返し、系統消滅・OMIT・SHEL で落ちる群、観測が消滅の群、負の混ぜた Fc²、MERG 0〜4、OMIT s、HKLF の s・sm、P2₁/c・P-1・P2₁2₁2₁・P2₁ + f″）と COD 12 件（調整用 6、調整外 4、restraint/PART 2）で、LIST 4・6 の全部の行、頭、Q ピーク 20 本、`Highest peak`・`Deepest hole`、REM の行、`R1 … after merging for Fourier` の N と R1 が §2 の基準で合った（合わない 3 つは下の 4 節）。
- **T-0 で確かめていなかった点の答え**（2 節）: LIST 6 の併合の重みは **HKLF 4 の Friedel の併合と同じ SHELX の重み**（新しい規則は無い）。`_shelx_F_calc_maximum` は **混ぜた強度の最大の平方根**（LIST 4・6 とも、D-105 の一般の双晶と同じ）。LIST 4 の行の指数は **測定の指数（観測の線の指数、観測が消滅ならグループの最後の消滅でない線の指数）で、書いたまま**、行は **ファイルの順**。T-0 の「0.9977」は、**.fcf の K が FVAR² ではなく、1 回の最小二乗のパスの尺度**であることだった（5 節）。
- **分かったこと（直した）**: L.S. 0 で FVAR が最小二乗の尺度と離れ、モデルが合わない（原子が足りない）とき、shelxl の .fcf の K は `fourier.one_pass_scale`（osf² での 1 回のパス）で、takanawa の `fcf_scale()` は HKLF 4 の素の場合これを使わない。**HKLF 5 は使うように直した**（`refine.py`）。HKLF 4 は同じ差（4.6 %）があり、この節を書いた時は直していなかったが、**持ち主の決定で T-1b の直しで直した**（「T-1b 直し（レビューの後）」の節の 1）。
- **L9 の前提は間違っていた**: T-1a のレビューの L9（6 節の 10）は「shelxl は LIST が無いとき .fcf を書かない」としたが、**shelxl は HKLF 5 でも LIST が無いとき LIST 6 の .fcf を書く**（HKLF 4 と同じ。spec §9.4）。takanawa もそう書く（LIST 1・2 などは policy が止めたまま）。
- 止めたもの・名指すものは増えていない（6 節）。HFIX 137・147 の座標の無い群は D-130 の範囲外のまま止めてある。

### 2. 確かめた shelxl の振る舞い（T-0 の 3.5・3.6 で確かめていなかった点の答え）

実験は `scripts/dev/probe_t1b_fcf.py`（`exp_*`。入力は `out/t1b/exp/`、git の外）。takanawa の .fcf と shelxl の .fcf を `fcf_check.compare`（Fc²・Fo²・σ は 0.05σ、位相は 1°、頭の全部の項目）で比べた。

| 項目 | shelxl（確かめた） | 確かめ方 |
|---|---|---|
| LIST 4 の行の数と順 | **測定行ごとに 1 行**（併合しない）。**ファイルの順**（(l, k, h) の昇順に並べ直さない）。同じ指数が 3 回あれば 3 行。Friedel の反対や等価な指数で書いた線も、書いたままの指数の行 | 指数を無作為な順にし、同じ指数・等価な指数・Friedel の反対の線を足した入力（`exp_list4_order`）。124 行が 124 行、順も指数も線のとおり |
| LIST 4 の行の指数（観測が消滅のとき） | 観測の線が系統消滅で、成分の線が消滅でないとき、**その群の最後の消滅でない線の指数**（T-1a の `Hklf5Set.labels`。Most Disagreeable の表と同じ）。落ちた群（OMIT h k l、SHEL の外、全部消滅）は行が無い。その成分の線は次の群の成分になる（T-1a 直しのとおり） | 消滅・OMIT・SHEL の組み合わせ 13 通りと、観測が消滅の群を含む入力（`exp_list4_dropped`、`exp_cmp_stream`）。LIST 4・6 とも全部の行が合った |
| LIST 4 の Fc² | 群の**混ぜた強度** I = Σ s_j \|F(h_j)\|²（f′・f″ 込み、K で割らない）。**負の混ぜた強度（BASF が負に近いときなど）は 0.00 と書く**（takanawa の `most_disagreeable` の `\|Fc²\|` と星の扱いとは違う） | BASF 0.8・0.7（第 1 領域の尺度 −0.5）の 3 領域（`negative Fc2`）。shelxl は 58 行を 0.00、takanawa は初めそのまま負で書いた（直した） |
| LIST 4 の Fo²・σ | 測定の Fo²・σ を K で割る（K は .fcf の尺度。下の行）。OMIT s で切った値（Fo² < −σ なら −σ） | 全部の入力で 0.002σ 以内 |
| LIST 6 の行 | **Fourier 用の併合のクラスごと**（等価な指数と Friedel の反対が 1 クラス。非中心対称でも）。行の指数はクラスの代表（(l, k, h) が最大。HKLF 4 と同じ `representative(friedel=True)`）。並びは (l, k, h) の昇順。`R1 … after merging for Fourier` の N は LIST 6 の行の数 | 同じクラスに 1〜4 本の線（等価な指数、Friedel の反対）を置いた入力（`exp_list6_weights`、150 クラス）。P2₁/c、P2₁2₁2₁ + f″ の Friedel の対 |
| LIST 6 の併合の重み | **w = Fo²/σ²（Fo² > 3σ）、さもなければ 3/σ**（SHELX の併合。HKLF 4 の MERG と Friedel の併合と同じ）。Fo′² の平均 Σ w Fo′² / Σ w。σ′ = (Σ 1/σ_i²)^(−1/2)（σ_i は σ/K）。**σ′ には \|F0\|²/I の倍率を掛けない**（T-0 の「σ′ も同じ倍率」は違った）。負の平均は 0。 Fo′ の 3σ の判定は生の Fo²・σ | 同上。平均は 0.061 以内（印字の桁）、σ′ は 0.02 以内。T-0 の `Fo′² = Fo²/K × \|F0(h)\|²/I`（F0 は f″ = 0、h は測定の指数）は、そのまま合う |
| LIST 6 の Fc・位相 | Fc = \|F0(代表)\|、位相は F0(代表)（f″ = 0）。測定の指数が成分の指数と違っても、測定の指数（label）の F0 | 全部の入力で 0.01 以内、位相 1° 以内 |
| `_shelx_F_calc_maximum` | **LIST 4・6 とも混ぜた強度の最大の平方根**（全測定行から。負は 0）。HKLF 4 の LIST 6 のように Friedel の対の \|F\| の最大ではない | 合成 40 入力以上、COD 12 件。LIST 6 を HKLF 4 の式にすると 98.16 に対し 117.32（尺度 0.7 を掛けない値）で合わない |
| `_reflns_d_resolution_high` | **残った全部の線の d の最小**（**成分の線を含む**。測定の指数だけではない。**系統消滅の線は数えない**: 観測や成分が消滅の線で、その群が残っていても。「T-1b 直し」の節の 5） | P2₁ + f″ と 3 領域で、測定の指数だけだと 0.8104 対 0.8043、0.7532 対 0.7413 と合わなかった。`Hklf5Set.d_min()`（T-1a の Debye-Waller の下限と同じもの） |
| 頭のほかの項目 | title、`_shelx_refln_list_code`、F(000)（UNIT から）、対称操作、格子、LIST 4 の `_shelx_F_squared_multiplier` は HKLF 4 と同じ書式。`_reflns_number_total` などは shelxl の .fcf に無い | 全部の入力で頭の項目に差無し |
| LIST が無いとき | **HKLF 5 でも LIST 6 の .fcf を書く**（HKLF 4 と同じ。`LIST 6` と同じ内容）。LIST 1・2 は LIST 4・6 でない別の形の .fcf（takanawa は policy が止めたまま） | `exp_nolist`: 無し 572 行（LIST 6 と同じ）、LIST 2 は行 0。**T-1a のレビューの L9 の前提（shelxl は LIST が無いと .fcf を書かない）は間違いだった** |
| .fcf の K | **1 回の最小二乗のパスの尺度**（`fourier.one_pass_scale`: osf² の重みで K = Σ w Fo² Fc² / Σ w Fc⁴）。モデルがデータに合っていれば最小二乗の尺度と区別がつかない。L.S. > 0 は収束した尺度 | 5 節 |
| 差フーリエ | **LIST 6 と同じ Fo′・σ′・F0 の係数 w (Fo′ − \|F0\|) F0/\|F0\|**（w = 1/(1 + (2σ′/\|F0\|²)²)）。格子（FMAP 2 の自動の格子）、`Electron density synthesis` の節、Q ピーク、`Highest peak`・`Deepest hole`、REM の行は HKLF 4 と同じ形。**shelxl 自身の .fcf（LIST 6）から takanawa の `FcfMap` で作った地図が shelxl の `Highest peak`・`Deepest hole` と 0.00 まで合う**（合成 7 通りと COD 12 件）。takanawa の .fcf から作った地図も合う | `own` の比べ（`fourier_check.shelxl_own_rows`） |

T-0 の 3.6 の「takanawa の差フーリエで Fo′ の式と合わせた位置・高さの比べはまだ」は、以上で済んだ（4 節）。

### 3. 実装の形

HKLF 4 の道（`fcf.document` の LIST 4 の行の組み立て、`fourier_data.build`）は変えていない。HKLF 5 の分岐だけを足した。

- **LIST 4**（`fcf.document`）: `Refinement.hklf5.labelled()`（T-1a の `fo_sq` の Fo²・σ を `labels` の指数の下に置いた `miller.array`。指数は重なってよい）の行ごとに、`f_sq_calc = max(ls.fc_sq の行, 0)`、`f_sq_meas = Fo²/K`、`f_sq_sigma = σ/K`。**並べ直さない**（ファイルの順）。
- **LIST 6**（`fcf.document`、`refine._fourier_data_at_scale`）: HKLF 4 と同じ `fourier_data.build`（`fc_sq` は T-1a の混ぜた強度、F0 は label の指数で `KeptFactors` に載せる）。`build` は指数でクラスに併合する（`classes`: 漸近単位に写して Friedel を 1 つに）ので、**行ごとの Fo′ にするために `build` を変える所は無かった**: 重みは 2 節のとおり SHELX の重みで、T-1a の 2.3 の表で「T-1b がここを行ごとの Fo′ にする」とした `fourier_data.py:124-131`・`classes`、`fcf.py` の `classes`・`document` は、**入力の指数を label にするだけ**（`Refinement.fourier_observations()`）で足りた。`Refinement.fourier_observations()` は HKLF 5 のとき `hklf5.labelled()`、そうでなければ `ls.observations.fo_sq`（HKLF 4 は今までどおり）。
- **頭**: `_shelx_F_calc_maximum` は混ぜた強度の最大の平方根（LIST 4・6）、`_reflns_d_resolution_high` は `Hklf5Set.d_min()`。
- **K**（`Refinement.fcf_scale`）: L.S. 0 で osf を入力のまま使うとき（`k_res`）、EXTI・SWAT に加えて **HKLF 5 も `one_pass_scale`**（5 節）。HKLF 4 も、直しのあとは `k_res` があれば全部 `one_pass_scale`。
- **job.py**: HKLF 5 のときの `_difference_map`・Q ピーク・`r1_after_friedel_merging`・`.fcf` を呼ばない分岐と、`_print_difference_map` の早い return を外した。`.fcf` は LIST が無ければ LIST 6（HKLF 4 と同じ）。
- **policy.py**: `hklf5_warnings`（.fcf・差フーリエ・Fourier 併合の 3 つの名指し）を外した。HFIX 137・147 の座標の無い群の `Refused`（差フーリエで回転角を決める。`job.py`、`torsion.place`）は**止めたまま**（D-130 の範囲の外）。Flack・Parsons の名指しは今のまま。
- **dev**: `fcf_check.compare` は、行の指数と順が同じなら**位置で**行を対にする（HKLF 5 の LIST 4 は同じ指数の行が何本もある。HKLF 4 は指数が重ならないので結果は同じ）。`scripts/dev/probe_t1b_fcf.py`（shelxl の実験と比べ。`exp_cmp_*`、`exp_q_*`、`exp_cod`、`exp_time_2023253`）。

### 4. 比べ合わせの結果

規則は 2 節の実験（合成）で決め、**COD の結果を見たあとで変えた規則は無い**（COD を回す前に決めたのは、行の指数・順・Fc²・併合の重み・頭の項目。COD を回したあとに足したのは試験の許し（下の 3 つ）だけ）。.fcf は `fcf_check.compare`（行の指数と順、頭の全部の項目、Fc²・Fo²・σ は 0.05σ（印字の 1 桁を足して）、位相 1°）、Q ピークは `fourier_check`（位置 0.02 Å、高さ 0.02 e/Å³ か 2 %、同じ順、`Highest peak`・`Deepest hole` の括弧の距離、REM の行）で比べた。

#### 4.1 合成（`scripts/dev/probe_t1b_fcf.py` の `exp_cmp_*`、`exp_q_suite`。試験は `tests/shelxl/test_hklf5_fcf.py`）

- **.fcf（LIST 4 と LIST 6、L.S. 0 と 15）**: P2₁/c の 2・3・4 領域、BASF なし（1/N に固定）、N = 1 で成分の線（batch −1）がある入力、成分 −1 と観測 2、P2₁ + f″ の 2・3 領域、P-1、P2₁2₁2₁、同じクラスに 1〜4 本の線（等価な指数、Friedel の反対、同じ指数の繰り返し）を置いた入力（中心対称と P2₁ + f″）、OMIT −3・OMIT 0 55（切り）、HKLF 5 2・`HKLF 5 2 … 3`（s・sm）、MERG 0・1・3・4、系統消滅・OMIT h k l・SHEL で落ちる群、観測が消滅の群、落ちた群の成分を引き継ぐ群の連なり（T-1a の 13 通りと `more_input`）、負の混ぜた強度（BASF 0.8・0.7、L.S. 0 だけ。L.S. > 0 は policy が BASF の合計 1.1 までしか受け付けない）。**行の数・順・指数・頭の全項目・Fc²・Fo²・σ・位相が全部合った**（LIST 4・6 とも。L.S. 15 の P2₁ + f″ も。最初は 3 つ合わなかった: `_reflns_d_resolution_high`（成分の線を含める）、負の Fc² の 0.00、LIST 6 の `_shelx_F_calc_maximum`。2 節）。
- **差フーリエと Q ピーク（原子を 1 つ外したモデル、FMAP 2、PLAN 20、L.S. 0 と 15）**: 2 領域・3 領域（P2₁/c）、BASF なし、同じ指数の線の繰り返し、P2₁2₁2₁ + f″ の 2・3 領域と線の繰り返し。**`Highest peak`・`Deepest hole`、REM の行、Q ピーク 20 本（位置 0.001 Å 以内、高さ 0.00）、`Electron density synthesis` の節と `R1 … after merging for Fourier` の行が合った**。shelxl 自身の .fcf（LIST 6）から作った地図も、shelxl の 2 つの行と 0.00 まで合う。**P2₁ + f″（極性の軸）の L.S. 15 は Q ピーク 1 本が対にならない**: 全部の原子が y に 0.0015（0.009 Å）ずれる（原子の y が全部同じだけ shelxl と違う。I-9 の (A)、D-132 の (e) の種類）ので、Q ピークの位置と高さが 0.01 Å と 0.05 e/Å³ ずれる。この節を書いた時は、大きさが完全なモデルの 0.0004 Å より大きい理由を調べておらず、試験は極性でない P2₁2₁2₁ + f″ で比べた。**「T-1b 直し」の節の 2 で調べた**: 同じモデルの HKLF 4 でも 0.010〜0.012 Å で同じ大きさ（原子を 1 つ外したモデルの収束の遅さ）。HKLF 5 だけの差が 1 つあり（差フーリエの自動の格子が、成分の線を数えず shelxl と違った）、直した。P2₁ + f″ も試験に入れた（大きさで縛る）。
- **モデルが合わない L.S. 0**（原子が 1 つ足りず、FVAR 0.99 が最小二乗の尺度 0.5 から離れている）: K を `one_pass_scale` にして .fcf（LIST 4・6）と地図が合った（5 節）。

#### 4.2 COD（`tests/data/cod/hklf5/`。L.S. 0 と 15。.res の最後の値、FVAR は .res の値）

| 構造 | 区分 | LIST 4 の .fcf | LIST 6 の .fcf | Q ピーク 20 本・`Highest peak`・`Deepest hole`・REM | `R1 … after merging` の N と R1 |
|---|---|---|---|---|---|
| 2023298 2023216 2023413 2023283 | 調整用 | 合う | 合う | 合う（自動の格子が shelxl と同じ） | 合う |
| 2023092 | 調整用（3 領域） | **L.S. 15 で Fc² 0.054σ（限度 0.05σ）** | **L.S. 15 で Fo′² 0.142σ** | 合う | 合う |
| 2023253（63949 行） | 調整用 | 合う | 合う | **自動の格子が shelxl と違う（下）。shelxl の格子では 20/20 合う** | 合う（4779 クラス、0.0471） |
| 2023215 2023222 2022786 | 調整外 | 合う | 合う | 合う | 合う |
| 2022754 | 調整外 | **Fc² が印字の 1 桁（0.01）違う行が 0.143σ（L.S. 15 は 0.111σ）** | 合う | **自動の格子が違う。shelxl の格子では 20/20 合う** | 合う（2718 クラス、0.0337） |
| 2023091 2023094 | restraint/PART | 2023094 は頭の `_cell_angle_gamma` が 90.656 対 90.657 | 同じ | 2023091 は合う。**2023094 は自動の格子が違う。shelxl の格子では 19/20（1 本が打ち切りの同高さの入れ替わり）** | 合う（2023094 8658 クラス、0.0392） |

合わなかった形（全部、HKLF 5 に固有でない）:

1. **自動の格子が shelxl と違う 3 件**（2023253、2022754、2023094）。takanawa の自動の格子（`grids.automatic_grid`）は shelxl の出力に合わせた当てはめで、HKLF 4 の COD でも 34 件中 7 件は shelxl の格子と違う（`qpeaks.md`）。3 件とも `_reflns_d_resolution_high` はクラスの d_min と同じ（成分の線の d で違うのではない）。**shelxl が印字した格子に合わせて takanawa を回し直すと、Q ピーク 20 本は 20/20、20/20、19/20 で合い（高さの差 0.01 e/Å³ 以内、位置 0.005 Å 以内）、REM の行も合う**。自前の .fcf から作った地図が shelxl の行と 0.00 まで合うこと、takanawa の .fcf から作った地図も合うこと（2023253、2023094）から、地図の計算（Fo′ と F0）は合っている。試験は shelxl の格子で比べる（`GRID_NOT_SHELXLS`）。
2. **2023092 の L.S. 15 の .fcf**: 強い反射（σ が Fo² の 0.15 %、Fo² は 5×10⁴）で、2 つのプログラムの 15 サイクル後の状態が su の 0.05 倍まで違う（BASF、尺度。R1(Fo>4σ) の D-132 (f) と同じ差）ので、Fo′² が相対で 1×10⁻⁴（0.142σ）、LIST 4 の Fc² が 0.054σ 違う。試験は大きさで縛る（Fc² 0.06σ、Fo′² 0.15σ。`KNOWN_FCF_15`）。
3. **表示の桁の境目**: 2022754 は Cu Kα の小さな強度（σ が 0.07〜0.19）で、LIST 4 の Fc² の印字の 1 桁（0.01）が 0.05σ より大きい（8 行、0.143σ が最大。L.S. 15 は 4 行、0.111σ）。2023094 は CELL の γ = 90.6565 を shelxl が 90.657、takanawa が 90.656 と書く（半分の境目。HKLF 4 でも同じ）。試験は 0.16σ と、頭の `cell` の項目だけを許す（`KNOWN_FCF_LIST4`、`KNOWN_FCF`）。

#### 4.3 2023253 の速さ（`-t1`、`exp_time_2023253`）

63949 測定行、4779 クラス、234 パラメータ。**LIST 4 の .fcf（3.5 MB）0.27〜0.33 秒、LIST 6 の .fcf 0.25〜0.34 秒、`R1 … after merging` 0.10 秒、差フーリエ（F0 を 63949 行で計算するのを含む）0.34〜0.38 秒**。L.S. 0 の全体は 0.90 秒（FMAP なし）、1.26 秒（FMAP 2、PLAN 20）。L.S. 15 の全体は 14.5 秒（FMAP なし）、14.9 秒（FMAP あり）。T-1a の「1 サイクルの時間 1.08 秒」に比べて、T-1b で足した分は L.S. 15 の 5 % 以内。

### 5. .fcf の尺度 K（L.S. 0）: T-0 の 0.9977 と、HKLF 4 の同じ差

T-0 の 3.5 は、雑音つきの合成（`exp_fcf_list6_noisy`、FVAR 0.99）の LIST 6 で Fo′ の式との比が 0.9977 で一定だったとした。**原因は式ではなく K だった**。shelxl の .fcf の K（Fo²/K、Fo′）は、L.S. 0 で osf を入力のまま使うとき、**osf² の重みでの 1 回の最小二乗のパスの尺度**（`fourier.one_pass_scale`: K = Σ w Fo² Fc² / Σ w Fc⁴、w は osf² での重み）で、FVAR² でも、最小二乗の不動点の尺度でもない。T-0 の `out/t0/exp/` の 4 つの .fcf（`fcf_list6n/list6`、`fcf_list6/list4`、`fcf_list6/list6`、`fourier5/hklf5`）の入力を takanawa で回すと、K をこれにした LIST 4・6 が shelxl の .fcf と全部合う（`fcf_check.compare`）。

- **モデルがデータに合っている入力**（`osf_of` で FVAR を最小二乗の尺度にした入力、L.S. > 0）では 3 つの尺度は区別がつかない（0.1 % 未満）。T-1b の比べ合わせの大部分はこの形。
- **モデルがデータに合わない入力**（原子が 1 つ足りない、FVAR が最小二乗の尺度から離れている）は区別がつく。T-0 の `fourier5/hklf5`（原子を 1 つ外した HKLF 5、FVAR 0.99）は、takanawa の K（最小二乗の尺度 0.862）が shelxl の K（0.8776）より 1.8 % 低かった。**`Refinement.fcf_scale()` は L.S. 0 の osf を入力のまま使うときに `one_pass_scale` を使う条件が EXTI・SWAT だけだったので、HKLF 5 を足した**（`refine.py`）。差フーリエの地図は `fourier_data_at(k_res)` で元から `one_pass_scale` を使っている（Q ピークはもともと合っていた）。
- **HKLF 4 は同じ差があった（この節を書いた時）**: T-0 の `fourier5/hklf4_untwinned`（HKLF 4、原子を 1 つ外した同じモデル、FVAR 0.99）の LIST 4 を takanawa で回すと、Fo²/K が shelxl より 4.6 % 大きい（K が 0.766 と 0.8015）。takanawa の HKLF 4 の `fcf_scale()` が最小二乗の尺度を使うため。この節を書いた時は「HKLF 4 の振る舞いを変えない」ので直さなかった。**持ち主の決定（A）で直した**（`fcf_scale()` の条件を `k_res is not None` だけに。「T-1b 直し」の節の 1）。

### 6. 名指し・エラーにしたもの

- **増えていない**。T-1a が名指していた 3 つ（.fcf、差フーリエ・Q ピーク、`R1 … after merging for Fourier`）は外した。合わない形で書かずに名指す必要のある形は、仮説 4 つの内では出なかった（下の 4 節の 3 つは、HKLF 4 にもある既存の差か、表示の桁の境目で、書いたまま上限を付けて記録した）。
- **今までどおり止めたまま**: HFIX 137・147 の座標の無い群（差フーリエで回転角を決める `torsion.place` が HKLF 5 の測定行に対応していない。`policy.Refused`。D-130 の範囲の外）、LIST 4・6 以外の LIST（policy のエラー）、EXTI（T-1c）、SWAT・SUMP・EADP・SAME・HFIX・CGLS など（T-1a の止める組）（EXTI は T-1c で済んだ）、Flack・Parsons の名指し（D-130。`Warning: classical absolute-structure x and su are not verified for this model` ほか 3 つ。中心対称・反転に感度の無い入力では出ない）。
- **差フーリエの Twin の注意書き**（`Twin difference Fourier map, R1 and Q peaks may differ from SHELXL`）は HKLF 4 の双晶（`twin_components`）だけで、HKLF 5 では出さない（Q ピークが合ったので）。

### 7. 試験と Actions

コードは `d778b560`（T-1b の最後のコード。この後は文書だけ）。

- 単体（`tests/unit`、前台）: **3821 passed**（T-1a 直し 2 の 3815 から 6 増: `tests/unit/test_hklf5_fcf_rows.py` の LIST 4 の行・並び・label・0.00、頭の最大と分解能（成分の線）、LIST 6 の併合の重みと σ′、LIST が無いときの LIST 6、差フーリエの Q1）。T-1a の policy の試験は、名指しが無くなったことの試験に直した。
- 新しい shelxl との比べ（`tests/shelxl/test_hklf5_fcf.py`）: 既定 12 本、slow 105 本（合成の LIST 4・6 の形 28 本、LIST 4 の 0.00 の 4 本、同じ指数の繰り返し（P2₁2₁2₁ + f″）2 本、落ちる群・消滅の群 2 本、切り・MERG・HKLF の s・sm 8 本、差フーリエの合成 12 本と尺度が合わないモデル 1 本、COD の LIST 4 と、LIST 6 + 差フーリエの各 24 本。skip は L.S. 15 の負の混ぜた強度 2 本と、restraint/PART の COD の L.S. 0 の 4 本）。`tests/shelxl/test_hklf5.py` の `assert_agrees` は、全部の入力で .fcf（LIST 4）も比べ、`NAMED`（名指して比べなかった行）を空にした（COD の 12 件が deposit の FMAP のまま `Highest peak`・`R1 after merging` を比べる）。
- slow の全部（`-m slow`、`SHELXL_MEM=2g`、36 分 24 秒）: **749 passed、8 skipped、16 xfailed、0 failed**（T-1a の 650 passed、2 skipped、16 xfailed から 99 増、6 skip 増。skip は L.S. > 0 で policy が BASF の合計を止める入力 2 本と、restraint/PART の COD の L.S. 0 の 4 本）。警告 1 件（`test_qpeaks_compare.py`、HKLF 5 と関係しない）。HKLF 4 の .fcf・差フーリエ（反転双晶・一般の双晶・EXTI・SWAT・極性の群を含む）の slow は 1 本も落ちなかった。
- 既定の全体（`SHELXL_MEM=2g`、`pytest -q`、1 時間 3 分 33 秒）: **5810 passed、18 skipped、2 xfailed、773 deselected（slow）、0 failed**（T-1a 直し 2 の 5792 passed から 18 増: 新しい shelxl との比べの既定 12 本と単体 6 本）。警告 5 件は T-1a と同じ（HKLF 4 の `refine.py` の 0 割り）。
- GitHub Actions（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1b-hklf5-fcf`）: run 47062347842（コミット d778b560）で unit (ubuntu-latest)・unit (windows-latest) とも success（4 分 52 秒・4 分 24 秒）。

### 8. 分からなかったこと

1. **自動の格子が shelxl と違う 3 件**（2023253、2022754、2023094）の格子の規則。`grids.py` の当てはめの限界で、HKLF 4 にもある（4 節）。shelxl の格子を使えば Q ピークは合う。
2. **L.S. 0 で FVAR が 1.0 のとき**（shelxl が osf を推定する。I-25）の .fcf の K は、HKLF 5 でも再現していない（`k_res` が無いので最小二乗の尺度）。
3. （直した）**HKLF 4 の .fcf の K の 4.6 %**（5 節）。持ち主の決定で T-1b の直しで直した。
4. **2023092 の L.S. 15 の .fcf の 1×10⁻⁴（Fo′²）と 0.054σ（Fc²）**: 原因は 2 つのプログラムの収束点の差（su の 0.05 倍まで）としたが、BASF のどれが効くかまでは調べていない。
5. （調べた）**P2₁ + f″ の L.S. 15 で、原子を 1 つ外したモデルの y のずれ**（0.009 Å、完全なモデルの 0.0004 Å より大きい）。「T-1b 直し」の節の 2: HKLF 4 でも同じ大きさ。
6. **観測が消滅の群の LIST 6 の行の指数と F0**: shelxl は最後の消滅でない線の指数（label）の F0 を使うと読める（13 通りで合った）が、shelxl がなぜそうするかは分からない（T-1a の `labels` と同じ推測）。
7. **LIST 6 の併合で、Fo′ の 3σ の判定が生の Fo²・σ か Fo′・σ′ か**: 生で合ったが、すべての行で |F0|²/I が同じ尺度の入力（片方は 1/0.7）では区別が弱い。f″ のある P2₁2₁2₁ の入力（|F0|²/\|F\|² が行ごとに違う）も合ったので、生の判定とした。
8. **LIST 1・2・3・5・7・8 の .fcf** は書かない（policy が止める。LIST 3・5・7・8 は shelxl が書く。T-0 の 3.5）。
9. **EXTI との組**（T-1c。T-1c で済んだ）、**HFIX 137・147 の座標の無い群**（`torsion.place` が測定行の形で回転角を決められるか）、**TWST・ABIN との組**は、この step の範囲外。

## T-1b 直し（レビューの後）

2026-12-03。ブランチ `feat/t1b-hklf5-fcf`。レビュー（Opus。重い誤りは無く、HKLF 4 の出力が変わる道も無い）の指摘 M1・M2・L1〜L9 と、持ち主の決定 2 つの直し。(A) HKLF 4 の L.S. 0 の .fcf の尺度 K も shelxl に合わせて直す。(B) P2₁ の HKLF 5 の差フーリエは、同じモデルを HKLF 4 でも回して比べ、同じ大きさなら I-9 の種類として受け付け、試験を大きさで縛る。shelxl は `-t1`、`SHELXL_MEM=2g`。引く行は合成の入力と COD の入力だけ（CCDC は使っていない）。作業の道具（git の外）は `out/t1b/fix/`。

### 1. HKLF 4 の L.S. 0 の .fcf の尺度 K（決定 A、M1）

- **前の記録**: `ls0-and-sigma0.md` 2.2（FVAR 2.0 と 0.5 で固定点の尺度との差が 0.03 %、基準の内で直さなかった）、`exti.md` の仕様の文案（調整外 seed 109 の対照で 0.032σ）、この文書の T-1b の 5 節（原子が 1 つ足りないモデルで 4.6 %）。モデルがデータに合っていれば区別がつかず、合わないと 4.6 % まで開く。
- **直し**: `Refinement.fcf_scale()` の条件を `if self.k_res is not None:` だけにした（`refine.py`）。`k_res` は `job.py` が入れる: L.S. 0 で入力の osf が 1.0 でないとき（osf²）と、SWAT の L.S. > 0 のあと（FVAR[0]²）。
- **経路ごと**:

| 経路 | `k_res` | 直しの前 | 直しのあと |
|---|---|---|---|
| HKLF 4、L.S. 0、osf ≠ 1.0、EXTI・SWAT なし | あり | 最小二乗の尺度 | **one pass**（変わった。.fcf の Fo²/K（LIST 4）、Fo′（LIST 6）、`R1 = … after merging for Fourier`） |
| 同、EXTI あり | あり | one pass | 同じ |
| 同、SWAT あり（L.S. 0 も L.S. > 0 も） | あり | one pass | 同じ |
| HKLF 5、L.S. 0、osf ≠ 1.0 | あり | one pass（T-1b） | 同じ |
| HKLF 4、L.S. 0、osf = 1.0 | なし（shelxl が osf を推定する、I-25。再現していない） | 最小二乗の尺度 | 同じ |
| HKLF 4、L.S. > 0（SWAT なし） | なし | 最小二乗の尺度 | 同じ（収束した尺度が shelxl の尺度） |
| 反転双晶・一般の双晶 | L.S. 0 は policy が止める（`TWIN requires L.S. 1 or more and MERG 2`）ので takanawa のコマンドでは通らない | — | 開発用の道（`strict=False`）で下の比べ |

- **shelxl との比べ**（T-0 の `fourier5/hklf4_untwinned`: HKLF 4、原子を 1 つ外した 6 原子のモデル、L.S. 0、FVAR 0.99、774 反射。LIST 4 と 6、`R1 … after merging`）:

| | 直しの前 | 直しのあと |
|---|---|---|
| LIST 4 の Fo²（印字の 1 桁を引いた差の最大） | 1.528σ、689 行が基準外 | 0.000σ、0 行 |
| LIST 4 の σ | 0.046σ | 0.000σ |
| LIST 4 の Fc² | 0.004σ | 0.004σ（変わらない） |
| LIST 6 の Fo′²（同） | 1.528σ、689 行 | 0.000σ、0 行 |
| LIST 6 の σ′・\|F0\|・位相 | 合っていた | 同じ |
| `R1 = … for 774 unique reflections after merging for Fourier` | takanawa 0.3160、shelxl 0.3105 | **0.3105（合う）** |
| `Highest peak`・`Deepest hole` | 合っていた（地図は元から one pass） | 同じ |

  反転双晶（`probe_twin_synth.case(79, .3)`）と一般の双晶（`probe_twin_general_refine.make_input()`）の L.S. 0 は、policy が止めるので開発用の道（`job.refine_files(strict=False)`）で、原子を 1 つ外し、FVAR を最小二乗の尺度（0.680、0.767）の 0.8 倍と 1.3 倍にした 4 入力を shelxl と比べた。LIST 4 の Fo²: **直しの前** 反転 2.078σ・1.617σ（347・346 行が基準外）、一般 1.387σ・1.103σ（350・349 行）、**直しのあと 4 入力とも 0.000σ**。LIST 6（0.8 倍）も 0.000σ（反転・一般）。EXTI・SWAT・HKLF 5 は直しの前から one pass で、出力は変わらない。
- **変わった出力**: 上の表の最初の行だけ（HKLF 4、L.S. 0、osf ≠ 1.0、EXTI・SWAT なしの .fcf と `R1 … after merging`）。L.S. > 0 の出力は変わらない（`k_res` が無い）。
- **試験**: 新しい shelxl との比べ `tests/shelxl/test_ls0.py::test_the_fcf_and_the_r1_after_merging_of_a_model_that_does_not_fit_agree_with_shelxl`（HKLF 4 の P2₁/c の合成、原子 1 つ外し、L.S. 0、FVAR 0.99 と 1.4、LIST 4 と 6 の 4 本。**直しの前のコードでは落ちる**: 1.68σ、693 行。5 秒）。単体 `tests/unit/test_exti_weights.py` の `test_fcf_scale_is_the_one_pass_scale_only_with_extinction_at_l_s_0` は前の振る舞い（EXTI なしは最小二乗の尺度）を期待していたので、新しい振る舞いに直した。`ls0-and-sigma0.md` の 2.2 節と `exti.md` の 422 行に「T-1b の直しで直した」と 1 行ずつ足した。slow の全部と既定の全体で落ちた試験は 6 節。

### 2. P2₁ + f″ の HKLF 5 の差フーリエ（決定 B、M2）

同じモデル（P2₁ + f″、原子を 1 つ外す、L.S. 15、FMAP 2、PLAN 20）を HKLF 4 でも回した（`out/t1b/fix/p21.py`: 同じ構造の 1 領域のデータ。HKLF 5 は 2 領域で BASF 0.3）。構造の seed 11・12・13、データの seed 3〜10。

**HKLF 5 だけの差が 1 つあった（直した）**: takanawa の差フーリエの**自動の格子**が、クラスの d_min（測定の指数）で決まっていて、shelxl の格子（成分の線を含む全部の線の d_min、`.fcf` の `_reflns_d_resolution_high` と同じ）と違った。P2₁ の単斜の β ≠ 90° では、領域 2 の指数 (h, −k, −l) の d が領域 1 の (h, k, l) と違う（hl の交差項の符号が変わる）ので、成分の線が測定より細かい d になる。例: seed 12・データ 8 の格子は shelxl が `FMAP 2 2 17`、`GRID -3.571 …`、takanawa が `2 2 16`、`-3.846`（d_min 0.8143 対 0.8033）。格子が違うと、ノイズの弱いピーク（1〜3 e/Å³）の位置が 0.02〜0.04 Å ずれ、`Highest peak`・`Deepest hole` の行も違うことがある。**直し**: `fourier.difference_map` の自動の格子の d_min を `min(クラスの d_min, hklf5.d_min(present_only=True))` にした。takanawa の .fcf から作った地図と takanawa の .res の Q ピークが一致するようになった（直す前は takanawa 自身の .fcf の地図と .res が 0.003（0.02 Å）違った。shelxl は .fcf の地図と .res が同じ）。これは仮説 1 つめで決まった。P2₁2₁2₁ + f″ の 2 領域は、LAW2 が点群の対称操作なので成分の線が測定の線と同じ d になり、この差が出ず、T-1b の比べで見つからなかった。

**直したあとに残る差（HKLF 4 と同じ大きさ。I-9 の種類）**: 全部の原子が y（極性の軸）に同じだけ shelxl と違う。原点が自由な軸の上で、2 つのプログラムが原点の置き場所を変える（D-132 の (e)）。**原子を 1 つ外したモデルでは、完全なモデルの 0.0004 Å より大きく、HKLF 4 でも HKLF 5 でも同じ**:

| 構造 seed・データ seed | HKLF 5 の y のずれ（Å） | HKLF 5 の Q ピークの対 | HKLF 4 の y のずれ（Å） | HKLF 4 の Q ピークの対 |
|---|---|---|---|---|
| 11・3 | −0.0092 | 19/20 | −0.0107 | 20/20 |
| 11・4 | −0.0073 | 19/20 | −0.0115 | 19/20 |
| 11・5 | −0.0038 | 20/20 | −0.0110 | 20/20 |
| 11・6 | −0.0100 | 18/20 | −0.0104 | 19/20 |
| 11・7 | −0.0094 | 17/20 | −0.0109 | 19/20 |
| 11・8 | −0.0076 | 19/20 | −0.0103 | 20/20 |
| 11・9 | −0.0081 | 19/20 | −0.0113 | 20/20 |
| 11・10 | −0.0100 | 20/20 | −0.0120 | 20/20 |
| 12・7〜10 | +0.0004〜+0.0005 | 19〜20/20 | +0.0006〜+0.0007 | 20/20 |

- **y のずれ**: HKLF 5 が 0.004〜0.010 Å、HKLF 4 が 0.010〜0.012 Å（構造 11）。HKLF 5 のほうが小さいか同じで、HKLF 5 で大きいことは無い。構造 12 は両方とも 0.0004〜0.0007 Å。**全原子に共通**（構造 11・データ 3 で、原子どうしの差は HKLF 5 で 0.0001 Å、HKLF 4 で 0.001 Å まで。x・z の差は HKLF 5 で 0.0002 Å、HKLF 4 で 0.0008 Å まで）。
- **.fcf（LIST 6）の位相**: ずれの分（360° × k × dy）だけ違う。構造 11・データ 3 で HKLF 5 は 3.7°、HKLF 4 は 4.3°（k = 7 まで）。Fo′²・σ′・|F0| は合う。
- **Q ピーク**: 強いピークは位置が 0.010〜0.012 Å（y のずれ）、高さは 0.05 e/Å³ 以内（HKLF 4 は 0.03〜0.04）。**対にならない本数は HKLF 5 のほうが少し多い**（構造 11・12 で HKLF 5 は最大 3 本、HKLF 4 は最大 1 本）。対にならないのは弱いピーク（1.4〜3.0 e/Å³。最大の 9〜11 e/Å³ の 1.5〜3 割）で、平らなので、y の 0.01 Å のずれで位置が 0.02〜0.05 Å 動く（例: 構造 11・データ 7 の Q3 2.97 e/Å³ は dx −0.0018、dy +0.0017、dz −0.0045 で 0.05 Å）。HKLF 5 のマップは成分の重なりで雑音が大きいので平らなピークが多いように見えるが、確かめてはいない。HKLF 5 だけの原因は、格子（直した）のほかには見つからなかった。
- **構造 13 は比べない**: L.S. 15 でも収束していない（shelxl も takanawa も `Mean shift/esd` 0.17〜0.18、`Max. shift` 0.024 Å）ので、2 つのプログラムの道が違い、原子どうしが 0.02 Å まで違う（HKLF 5 のデータ 8〜10 で Q ピークが 7〜11/20 しか対にならない。HKLF 4 は 18〜20/20）。§2 の「収束していない値は比べない」（D-41）。
- **結論**: HKLF 5 の P2₁ + f″ の差は、直した格子のほかは HKLF 4 と同じ大きさの I-9 の種類（極性の軸の原点の差）。受け付け、試験は大きさで縛る（`tests/shelxl/test_hklf5_fcf.py::POLAR_MAP`。見た値の約 1.5 倍: y のずれ HKLF 5 0.014 Å・HKLF 4 0.0165 Å、原子どうしの差 0.0005・0.0015 Å、x・z の差 0.0004・0.0012 Å、対にならない Q ピーク 2・1 本、対の位置 0.0175・0.018 Å、高さ 0.075・0.045 e/Å³、位相 5.6°・6.5°。`Highest peak`・`Deepest hole` の行は合う）。構造 11・データ 3 と 構造 12・データ 8 の 2 つを、HKLF 5 と HKLF 4 で比べる（slow、4 本、7 秒）。**格子の直しの試験**は、構造 12・データ 8 の HKLF 5 が直しの前のコードで落ち（`same_grid`）、直したあとで通る。単体の試験 `test_the_automatic_grid_of_the_difference_map_is_that_of_the_resolution_of_all_the_lines`（`tests/unit/test_hklf5_fcf_rows.py`）も、直しの前のコードで落ちる。

### 3. 試験の許しを絞る（L1〜L4）

- **L1（`final R1` の 1 単位）**: `assert_map_agrees` の許しを外して差フーリエの試験を回すと、落ちたのは **2 入力だけ**: 合成の P2₁2₁2₁ + f″ の 3 領域の L.S. 0（shelxl 0.1389、takanawa 0.1390。952 反射の R1(Fo>4σ)、最後の桁の境目）と、COD 2023092 の L.S. 15（0.0675 対 0.0674。D-132 の (f)）。許し（印字の 1 単位 1.1e-4）は `KNOWN_R1` にこの 2 入力として持つ。差フーリエの比べ（skip の 2 本を除く 37 入力）のうち、ほかの 35 入力は行が shelxl と同じ。
- **L2（shelxl の格子で回す道）**: 許し（`only_shelxl`・`only_takanawa` が 1 本）を **2023094 だけ**（`TIED_PEAK`。20 番目と 21 番目が同じ高さ）にした。2023253・2022754 は 20/20。この道でも `Highest peak`・`Deepest hole` の行を shelxl と比べる（`fc.analyse` に shelxl の格子で回した takanawa の標準出力を渡す）。3 件とも通った。
- **L3（頭の `cell`）**: `test_hklf5.py` の `fcf_agrees` の許し（`known["header"]` の語が頭の項目の文字列に入っていればよい）を、`known["cell"]`（`cell` で始まる項目の格子定数の差の最大）にした。2023094 の γ 90.6565 を shelxl が 90.657、takanawa が 90.656 と書く差だけ（0.001）。ほかの項目は許さない。
- **L4（2022754 の LIST 4 の Fc²）**: 0.16σ の許しを、この試験の中だけ、`|ΔFc²| ≤ 0.01` と少し（印字の 1 桁）に絞った（`FC2_PRINTED_UNIT`）。ほかの列（Fo²・σ・頭・行）は通常の基準。比べの道具（`fcf_check`）と §2 の基準は変えていない。

### 4. 軽い直し（L6〜L8）と findings の直し

- **L6**: `fcf.py` の HKLF 5 の分岐（LIST 4 の行、LIST 6 の行）に `assert refinement.extinction is None and swat is None` を足した（EXTI は T-1c。policy が止めているので通常は通らず、T-1c で黙って間違わないための柵）。**T-1c で、EXTI の assert は外した**（SWAT の assert は残した）。
- **L7**: HKLF 5 の LIST 6 で使わない構造因子（`full` と Friedel の相手 `mates`）を計算しない（`parts="F0"` だけ。ヘッダの最大は混ぜた強度から）。**.fcf は 18 ファイルで 1 バイトも変わらない**ことを、`cmp` で確かめた（L7 と L9・L5 の直しの前後。HKLF 5 の合成 12 = 3 つの構造 × L.S. 0・3 × LIST 4・6、HKLF 4 の LIST 4・6 の 2、COD 2023298・2023216 の LIST 4・6 の 4。`out/t1b/fix/gen_fcf.py`）。2023253（63949 行）の LIST 6 の速さは、F の直接和が 2 回減る分だけ速くなる（測っていない）。
- **L8**: 使っていない import を消した: `test_hklf5_fcf.py` の `re`・`Path`、`fcf_check.py` の `math`（main からあった）、`test_exti_weights.py` の `flex`（同）。変えたほかのファイルには無い（ast で確かめた）。
- **findings**: この節の前の T-1b の節を、1 節の結論、2 節の `_reflns_d_resolution_high` の行、3 節の K、4.1 の P2₁、5 節の HKLF 4、8 節の 3・5 を直した。T-0 の 3.5 節の「σ′ も同じ倍率」に、T-1b で違った（σ′ に倍率を掛けない）と足した。

### 5. 確かめるだけの 2 つ（L9・L5）。どちらも違い、直した

- **L9（`_reflns_d_resolution_high` に消滅の線が入るか）**: P2₁/c の合成（`out/t1b/fix/l5_l9.py`）。系統消滅の線 (12, 0, 13)（d 0.483、データは 0.900）を、**観測**にした群（成分は消滅でない）と、**成分**にした群（観測は消滅でない）を作り、LIST 4・6 の頭を比べた。shelxl は**消滅の線を数えない**: 0.8033（消滅でない成分の線 (h, −k, −l) の d）。takanawa は 0.4834（`Hklf5Set.d_min()` が観測の線も成分の線も系統消滅を区別せず数えていた）。消滅でない成分の線なら shelxl も数える（0.4983、対照）。観測も成分も消滅の群と、消滅の観測 1 本の群は、群ごと落ちるので初めから同じ。**直し**: `Hklf5Set.d_min(present_only=True)` を足し、.fcf の頭と差フーリエの自動の格子に使う（T-1a の Debye-Waller の下限の `d_min()` は今のまま。消滅の線の F は 0 で、shelxl が下限を何の d で決めるかは確かめていない）。仮説 1 つで決まった。試験 `test_the_resolution_of_the_header_does_not_count_an_absent_line_as_shelxl_does`（3 形 × LIST 4・6。直しの前に消滅の 2 形が落ち、対照は通る）。
- **L5（同じクラスに混ぜた強度 I > 0 の行と I ≤ 0 の行が混ざる入力）**: 作れた。第 1 領域の尺度が負（BASF 0.8・0.7 で 1 − 1.5 = −0.5。L.S. 0 だけ。policy は L.S. > 0 で合計 1.1 までしか受け付けない）にして、単独の領域 1 の線（I = −0.5 \|F\|² < 0）と、同じクラス（Friedel の反対）の成分つきの線（I > 0）を 160 対作った（`l5`）。**shelxl は I ≤ 0 の行をクラスの併合から外す**（Fo′² の平均の重みにも σ′ の和にも入れない）。takanawa は I ≤ 0 の行を `ratio = 1`（Fo′² = Fo²/K）のまま平均に入れていて、LIST 6 の Fo′² が最大 31σ、σ′ が 0.975σ、`R1 … after merging` が 0.3458 対 0.4223 と違った。I ≤ 0 の行だけのクラスは、shelxl も takanawa も書かない（115 クラス）。**直し**: `fourier_data.build(skip_unusable=True)`（HKLF 5 のときだけ。HKLF 4 は今のまま、`ratio = 1` で平均に入れる）。直したあと LIST 4・6、`R1 … after merging` が全部合った（Fo′² の差 0.015σ）。仮説 1 つ（外す）で決まった（`out/t1b/fix/l5_diag.py` で 4 つの候補式を shelxl の値と比べ、「I > 0 の行だけ」が 167.39・74.21 と一致した）。試験 `test_a_class_with_a_measurement_of_a_non_positive_mixed_intensity_has_only_the_others_in_list_6`（LIST 4・6）と、単体 `test_a_measurement_of_a_non_positive_mixed_intensity_is_not_one_of_its_class_for_hklf5_data`。HKLF 4 で同じことが起きる入力（混ぜた強度が 0 に近い行と、そうでない行が同じクラスにある）は、極性の群の Friedel の対のほかには作れず、確かめていない。

### 6. 試験と Actions

コードの最後は `bb541d41`。そのあとの `bdd4b93b` は試験の許し（2022754 の Fc²）の 1 つと docstring、`baaf3657` は probe の script（`scripts/dev/probe_t1b_fix.py`）と findings だけ。

- **単体**（`tests/unit`、前台）: **3822 passed、1 failed** → 失敗は `test_exti_weights.py` の `test_fcf_scale_is_the_one_pass_scale_only_with_extinction_at_l_s_0`（EXTI なしの HKLF 4 が最小二乗の尺度という前の振る舞いを期待していた。決定 A で変えたので、新しい振る舞いに直した）。直したあと、この 1 本も通る（3823 passed）。T-1b の 3821 から 2 増（格子、`build(skip_unusable)` の単体）。
- **slow の全部**（`-m slow`、`SHELXL_MEM=2g`、36 分 32 秒）: **752 passed、1 failed、8 skipped、16 xfailed**（T-1b の 749 passed から、失敗 1 本を数えて 4 増: slow に足した P2₁ + f″ の 4 本）。**失敗 1 本は `test_cod_hklf5_fcf_list_4_agrees_with_shelxl[2022754-0]`**: L4 で絞った印字の 1 桁の許しが、最も強い反射（Fc² 18812.21 対 18812.23、σ 15.28 なので 0.001σ）で 0.02（印字の 2 桁）になった。強い反射の Fc² の相対 1e-6（2 桁の丸め）を許しに足した（`PRINTED_RELATIVE`）。この 1 本だけを L.S. 0・15 で回し直して 2 本とも通った。**決定 A の直しで落ちた slow は無い**（HKLF 4 の L.S. 0 の osf ≠ 1.0 の入力は、FVAR をデータの尺度にしている入力が大部分で、尺度の差が 0.03 % の内）。T-1b と同じ警告 1 件（`test_qpeaks_compare.py`）。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、1 時間 2 分 44 秒、最後の直し `bdd4b93b` で）: **5824 passed、18 skipped、2 xfailed、777 deselected（slow）、0 failed**（T-1b の 5810 passed から 14 増: `test_ls0.py` の 4、I ≤ 0 の行の 2、消滅の線の分解能の 6、単体 2）。警告 5 件は T-1b と同じ（HKLF 4 の `refine.py` の 0 割り）。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1b-hklf5-fcf`）: run 47096532920（コミット bb541d41）で unit (ubuntu-latest)・unit (windows-latest) とも success（3 分 15 秒・4 分 51 秒）。最後のコード・試験のコミット baaf3657 の run 47112634468 も ubuntu・windows とも success（3 分 45 秒・5 分 33 秒）。

### 7. 分からなかったこと（T-1b 直しの後）

1. **自動の格子が shelxl と違う 3 件**（2023253、2022754、2023094）の規則（T-1b の 8 節の 1 のまま。格子の d_min の直し（成分の線）では変わらなかった。この 3 件は成分の線の d が測定の d_min と同じ）。
2. **L.S. 0 で FVAR が 1.0 のとき**（shelxl が osf を推定する。I-25）の .fcf の K は再現していない（`k_res` が無いので最小二乗の尺度）。
3. **2023092 の L.S. 15 の .fcf の 1×10⁻⁴（Fo′²）と 0.054σ（Fc²）、R1(Fo>4σ) の 1 単位**: 収束点の差（su の 0.05 倍まで）としたが、BASF のどれが効くかは調べていない。
4. **P2₁ + f″ の原子を 1 つ外したモデルの L.S. 15 の y のずれ（HKLF 4 でも 0.010〜0.012 Å）**: 完全なモデルの 0.0004 Å より大きい理由（収束の遅さと見ている）は、サイクルを増やして調べていない（構造 13 は L.S. 15 でも両方とも収束していない）。I-9 の種類として受け付けた。
5. **P2₁ + f″ の HKLF 5 のほうが HKLF 4 より、弱い Q ピークで対にならない本数が少し多い**（最大 3 本対 1 本）理由。マップの雑音が大きいためと見ているが、確かめていない。
6. **I ≤ 0 の行を外す規則（L5）の境目**: 混ぜた強度が 0 に近い正の行（ZERO_F² = 1e-8 より大きく、ごく小さい）の扱い。shelxl が外すのは「0 以下」か「ある下限より小さい」かは、合成で作れたのが負の混ぜた強度だけなので、確かめていない（takanawa は `ZERO_F²` を下限にしている。HKLF 4 の「全部の行が下限より小さいクラスを書かない」と同じ値）。HKLF 4 で同じ形（極性の群の Friedel の対で一方の \|F\| が 0）は作っていない。
7. **Debye-Waller の下限（T-1a）の d_min が、系統消滅の線を数えるか**: .fcf の頭と格子は数えない（L9）と決まったが、T-1a の下限（`Hklf5Set.d_min()`）は今のまま（数える）。消滅の線の F は 0 で、下限は原子の U が下限より下かどうかだけに効くので、確かめていない。
8. **反転双晶・一般の双晶の L.S. 0 の `R1 … after merging`**: policy が L.S. 0 の TWIN を止めるので、開発用の道の .fcf（LIST 4・6）は shelxl と合ったが、.lst の行は比べていない。

## T-1c（issue takanawa_private#12）: HKLF 5 と EXTI

2026-12-04。ブランチ `feat/t1c-hklf5-exti`（main 5c624b3e から）。D-130 の残り、EXTI を HKLF 5 の混ぜた強度に掛け、BASF と同時に精密化する。HKLF 4 の出力は変えていない（EXTI・双晶 + EXTI・.fcf・差フーリエを含む。slow の全部で確かめた。7 節）。基準は shelxl と同じ結果と出力（spec §2、§9、D-87、D-90）。shelxl の行を引くのは合成と COD の入力だけ（CCDC の 2333601・2506278 は使っていない）。shelxl は `-t1`、`SHELXL_MEM=2g`。

### 1. 結論

- **EXTI を HKLF 5 で精密化できる**。smtbx の C++ はもともと、混ぜた強度 I（消衰前）と**観測の行の指数**から m を作って I に掛ける（`least_squares.h` の `process_twinning` のあと）ので、値（Fc²）は変更なしで合う（**観測が消滅の群を除く**: shelxl はそこで観測の行でなく**ラベル**（最後の消滅でない線）の指数から作る。T-1c 直しの M1 で `Refinement` が作り直す）。足りなかったのは、(1) 正規方程式の行の連鎖（(m + m³)/2 と EXTI の列）、(2) .fcf の消衰前の Fc²・Fo²/(K m)・σ/(K m)・`_shelx_F_calc_maximum`、(3) LIST 6 の併合の重み、(4) policy の `HKLF5_NOT_YET` と `fcf.py` の assert（`EXTI`）で、これだけを足した（3 節）。
- **BASF の列にも連鎖 (m + m³)/2 を掛ける**（HKLF 4 の双晶と同じ）。掛けない形は BASF の su が 3.7 % 違う（2 領域の合成 L.S. 15: shelxl 0.00318、掛けた形 0.00318、掛けない形 0.003061）。D-132 の (b) の列（観測が \|batch\| = 1 のとき尺度 1 の成分を入れない）に m がどう入るかは、この連鎖を列ごと掛ける形で、成分が -1 と観測 2 の形・3 領域・N = 1・BASF なしも合った。
- **LIST 6 の併合の重みに m を掛ける**（この step では `fourier_data.build(weight_by_multiplier=True)`、HKLF 5 だけ。T-1c 直しの決定 A で旗をやめ、HKLF 4 も同じ）: shelxl は Fo²/(K m)、σ/(K m) で併合するので、重みは Fo²/σ² m（Fo² > 3σ）か 3 m/σ。同じクラスの行が別の混ぜ方（単独の行と成分つきの行）だと m が違うので、EXTI が強いと効く（EXTI 0.5 の合成: Fo′² が 0.47σ 違う → 0.0001σ。EXTI 0.05 では `R1 … after merging` の印字の境目 0.0171495 対 shelxl 0.0172 → 0.0171526）。HKLF 4 にも同じ規則があると見られたが、効きが 0.013σ（P2₁ + f″、EXTI 0.5）で §2 の基準の内だったので、この step では変えなかった（6 節）。持ち主の決定 A（2026-12-04）で HKLF 4 も変えた（T-1c 直し）。
- **BASF の無い HKLF 5 + EXTI（全領域 1/N に固定）は shelxl と合った**（2・3 領域、P2₁/c と P2₁ + f″、L.S. 0 と 15）。HKLF 4 の双晶で止めている「EXTI と固定の分率」（`TWIN with EXTI and fixed fractions is not verified yet`）は、HKLF 5 では受け付ける（HKLF 4 の policy は変えていない）。
- **比べ合わせ**: 合成（2・3 領域、BASF あり・なし、成分 −1 と観測 2、N = 1、P2₁/c・P-1・P2₁2₁2₁・P2₁ + f″ の別の seed、フィルタ、消滅の観測、restraint）と COD 4 件（2023391、2023478、2022623、2022817）が L.S. 0 と 15 で §2 の基準で合った（LIST 4・6 の .fcf、差フーリエと Q ピーク、`R1 … after merging` も）。許しを足したのは 2022623 の最も強い反射の Fo²/(K m) 0.053σ（限度 0.06σ）だけ。**調整外の 2022814**（P2₁、11357 行）は L.S. 0 が合い（H18 の z の印字の境目 1 単位だけ。wR2 は 0.1304 対 0.1305 で compare の帯の内）、**L.S. 15 は BASF が su の 0.08 倍違い**（shelxl 0.1151、takanawa 0.1152。限度 0.05 倍）、その結果 LIST 4 の Fc² が 0.9σ、LIST 6 の Fo′² が 5.7σ 違う。**EXTI を外した同じ入力でも同じ大きさの差がある**（8 節の 1）ので、EXTI の組の差ではなく、記録して試験は大きさで縛った。
- 受け付ける組は D-132 の組 + EXTI（`_check_extinction` の規則はそのまま。FMAP 2 の後ろの数だけ HKLF 5 では許す）。止めたのは、混ぜた強度が負で 1 + 0.001 x I λ³/sin 2θ が正でなくなる入力（5 節）。SWAT・SUMP・EADP・SAME は止めたまま。

### 2. 確かめた shelxl の振る舞い

実験は `scripts/dev/probe_t1c_exti.py`（`exp_*`。入力は `out/t1c/exp/`、git の外）と `tests/shelxl/test_hklf5_exti.py`。データは `scripts/dev/hklf5_synth.py` の `hklf5(extinction=x)` で、群ごとの混ぜた強度 I に、観測の行（最後の行）の指数の d から m を作って掛け、ノイズを足したもの（成分の線の指数は別の d: P2₁/c の LAW2 は (h, −k, −l) で、単斜の β ≠ 90° では d が違う。LAW3 の 3 領域はもっと違う）。

| 項目 | shelxl（確かめた） | 確かめ方 |
|---|---|---|
| m の作り方 | **混ぜた強度 I と観測の行の指数の θ**（成分の指数ではない）。**観測が消滅で最後の消滅でない線が測定のときは、その線の指数 = ラベルの θ**で、これは最小二乗・.fcf・LIST 6・R1・Most Disagreeable・Analysis of variance の分解能の群の全部で同じ（T-1c 直し、M1。この表を書いたときは .fcf でだけ確かめていて、最小二乗は観測の行の指数だった）。I に m を掛ける。T-0 の 3.4 の確かめを、成分の d が違う形（LAW2 の P2₁/c、3 領域の LAW3）の noisy な合成で L.S. 0 と 15 の全部の項目（R1・wR2・GooF・原子・su・BASF・EXTI・.lst の表・.fcf・Q ピーク）で再確認。ノイズ無し L.S. 0 は R1 = 0.0000 | 2・3 領域、成分 −1 と観測 2、N = 1、P2₁ + f″（Friedel の対）。消滅の観測の群と落ちる群（OMIT h k l、SHEL、消滅）も L.S. 0 で合った |
| EXTI の値と su | L.S. 15（真の値 0.05 から始めた 2 領域の合成）で `0.04725(830)` 対 `0.04725(831)`（開始値 0.03 の試験も全項目合う）。.res は WGHT → EXTI（小数 6 桁）→ BASF → FVAR の順（HKLF 4 の双晶と同じ）。.lst の表は BASF の行が先、EXTI が次の番号 | 2 領域の合成。`.res` の行の順・桁は `agrees()` で比べた |
| 重みの b の項 | b·K·m·P（HKLF 4 と同じ。Fo²/(K m)、σ/(K m)、消衰前の I で作った重みを Fo² の尺度に戻した形） | wR2・GooF・Most Disagreeable（Fo²/(K m)、消衰前の Fc²、Fc(max)）が合う |
| BASF の列 | **連鎖 (m + m³)/2 を BASF の列にも掛ける**。掛けないと BASF の su が 3.7 % 小さい | 2 領域の合成 L.S. 15（BASF 0.30088、su 0.00318 対 0.003061）。成分 −1 と観測 2、3 領域、N = 1、BASF なしの形も、掛けた形で合う |
| .fcf LIST 4 | Fc² は**消衰前の混ぜた強度**（負は 0.00）、Fo² と σ は Fo²/(K m)、σ/(K m)（m は混ぜた強度とラベルの指数から）、`_shelx_F_calc_maximum` は**消衰前の混ぜた強度の最大の平方根** | 全部の入力で頭の項目に差無し、Fc²・Fo²・σ は 0.05σ の内（下の例外のほか） |
| .fcf LIST 6 | Fo′² = Fo²/(K m) \|F0\|²/I、σ′ = (Σ m²/σ²)^−½/K、**併合の重みは Fo²/σ² m か 3 m/σ**（Fo² > 3σ の判定は生の Fo²・σ）、Fc と位相は T-1b のまま | EXTI 0.5 の P2₁/c 2 領域 L.S. 0: 重みに m 無し 0.47σ 違い、m あり 0.0001σ。同じ入力で `R1 … after merging` 0.022860 → 0.022920。P2₁ + f″（EXTI 0.05）の `R1 … after merging` 0.0171495（印字 0.0171、shelxl 0.0172）→ 0.0171526（0.0172） |
| L.S. 0 の 1 回の尺度 | EXTI なしと同じ（osf² の重みに m を入れる）。D-100・D-133 の式が HKLF 5 でそのまま合う | osf ≠ 1 の L.S. 0（`osf_of` の値）の .fcf・R1 after merging・差フーリエが全部の合成と COD で合う |
| BASF の無い形 | 全領域 1/N に固定したままで、混ぜた強度に m を掛ける。EXTI の su・R1・.fcf が合う | 2 領域（1/2）、3 領域（1/3）、P2₁ + f″ の 2・3 領域、L.S. 0 と 15 |
| 負の混ぜた強度 | L.S. 0、BASF 0.8・0.7（第 1 領域の尺度 −0.5）、EXTI 0.05: m は負の I からそのまま作り、` *` の表・Fc² 0.00 を含めて合う。**1 + 0.001 x I λ³/sin 2θ が負になる EXTI（0.3 以上）では shelxl は wR2 = NaN で異常終了（rc 139）**。takanawa も NaN になる | `exp_negative_nan`。5 節 |
| EXTI + restraint | DFIX・SADI・DANG・FLAT、異方性の DELU・RIGU・SIMU・ISOR（合成の restraint の目標は T-1a と同じ）が L.S. 0 と 15 で合う。COD 2022623 の DFIX も合う | `test_restraints_with_exti_agree_with_shelxl` |
| FMAP | `fmap 2 53`（コードの後ろの数。COD 2023478・2022814 の .res にある）は shelxl が自動の格子（警告つき）で回す。HKLF 4 + EXTI の policy は数つきを止める（変えない）。HKLF 5 + EXTI では数つきを許す | COD 2023478・2022814 が合う |

### 3. 実装の形

- **`normal_eqns.hklf5_rows`**: 行を作ったあと、`extinction_gradient(extinction, h, I, grad)` を呼ぶ（h は測定のラベルの指数: 観測の行の指数で、観測が消滅の群ではその群の最後の消滅でない成分の指数〔T-1c 直し、M1。この step の最初は観測の行の指数だった〕、I = Σ s_j I_j の混ぜた強度）。列は全部に (m + m³)/2、EXTI の列に I dm/dx（`extinction_gradient` の中）。BASF の列は連鎖の**前**に入れる（連鎖が掛かる）。`_refuse_unsupported_corrections` の「HKLF 5 + EXTI は未確認」を外した（SWAT との組・Debye-Waller の補正との組は止めたまま）。fork の子（`accumulate`）は同じ関数を使う。
- **`refine.py`**: smtbx の目的関数（`build_up`）は EXTI の m を混ぜた強度と観測の行の指数で作る（観測が消滅の群はラベルの指数で作り直す。T-1c 直し、M1）ので、`_extinction_weights`（重みの作り直し）・`_statistics`・`_extinction_r1`・`most_disagreeable`・`variance_arrays`・`weighting._data` は HKLF 4 の双晶と同じ位置の道でそのまま使える（`fo.indices()` は測定の指数）。`_fourier_data_at_scale` は EXTI の枝に `skip_unusable` と `weight_by_multiplier` を HKLF 5 のとき渡す。**`_extinction_weights` に、HKLF 5 で m が数でないとき（混ぜた強度が負で 1 + 0.001 x I λ³/sin 2θ ≤ 0）の `ValueError`**（5 節）。
- **`fourier_data.build`**: `weight_by_multiplier`（既定 False。HKLF 5 だけ True）。T-1c 直しの決定 A で旗をやめ、m を掛ける。
- **`fcf.py`**: HKLF 5 の LIST 4 は混ぜた強度を `extinction_multipliers` で消衰前に戻し、m を `extinction.compute(ラベルの指数, 消衰前の I)` で作って Fo²/(K m)、σ/(K m)。LIST 6 は `refinement.fourier_data()`（EXTI の枝）。頭の最大は消衰前の混ぜた強度。SWAT の assert は残した。
- **`policy.py`**: `HKLF5_NOT_YET` から EXTI を外し、`HKLF5_ACCEPTED` に足した。EXTI の規則（`_check_extinction`）は HKLF 4 と同じ（AFIX・HFIX の番号、SUMP・SAME・XNPD・EXYZ・CGLS、自由変数・一部だけ固定の U・座標）。FMAP は HKLF 5 のとき数つきを許す（`fmap_numbers`）。**HKLF 4 の双晶の `TWIN with EXTI and fixed fractions` は変えない**。
- **dev**: `compare.py` の R1(Fo>4σ) の再計算は、EXTI + HKLF 5 のとき混ぜた強度を使う（双晶と同じ）。`fourier_check.takanawa_peaks_against_own`（弱いピークの比べ）。`hklf5_synth.hklf5(extinction=x)`、`exti_multiplier`。

### 4. 比べ合わせの結果

規則は 2 節の合成で決め、COD は規則を決めたあとで回した（COD を見て足したのは、FMAP の数つきを HKLF 5 + EXTI で許す policy の 1 行、2022623 の許し 0.06σ、2022814 の限度だけ。LIST 6 の併合の重みの m は、COD の前に合成で決めた）。試験は `tests/shelxl/test_hklf5_exti.py`（78 本。slow 69 本、既定 9 本）と `tests/unit/test_hklf5_rows.py`・`test_hklf5_reading.py` の追加。

#### 4.1 合成（L.S. 0 と 15。EXTI の真値 0.05、L.S. 15 の開始値 0.03）

| 入力 | 結果 |
|---|---|
| P2₁/c の 2 領域、3 領域、BASF なし（2 領域 1/2、3 領域 1/3） | 全項目が合う（R1・wR2・GooF・原子と su・EXTI と su・BASF と su・.res の EXTI/BASF/FVAR の順と桁・.lst の各節・Most Disagreeable・LIST 4 の .fcf） |
| 成分 −1 と観測 2、N = 1（成分あり） | 合う |
| P2₁ + f″ の 2 領域、3 領域、BASF なし（原子の y の共通のずれ T-1a の大きさ） | 合う（Flack・Parsons は名指し） |
| 別の構造・seed（P-1、P2₁/c の別の seed の 3 領域、P2₁2₁2₁ + f″ の 2・3 領域） | 全部合う（規則をこれらに合わせていない。調整外） |
| フィルタ（OMIT h k l の観測・成分、SHEL、OMIT 2θ、OMIT s、HKLF の s）、消滅の観測の群、落ちる群の成分の引き継ぎ（L.S. 0） | 合う |
| restraint（DFIX・SADI・DANG・FLAT、DELU・RIGU・SIMU・ISOR）、L.S. 0 と 15 | 合う |
| 負の混ぜた強度（L.S. 0、EXTI 0.05） | 合う |
| LIST 6、差フーリエと Q ピーク 20 本、`Highest peak`・`Deepest hole`、REM（2 領域、3 領域、BASF なし、P2₁2₁2₁ + f″ の 2・3 領域。L.S. 0 と 15） | 合う。**2 領域の L.S. 0 だけ、6 番めの Q ピーク（高さ 0.73 の雑音）が shelxl の .res と 0.035 Å 違う**（高さは 0.01 e/Å³）が、shelxl 自身の LIST 6（小数 2 桁）から作った地図は takanawa の位置と同じ（20 本全部が対になる）ので、shelxl の内部の精度の差で、試験は `weak_peak` で名指して許す |
| 強い EXTI（0.5）の LIST 4・6 | 合う（重みに m を掛けた形） |

#### 4.2 COD（`tests/data/cod/hklf5/`。.res の最後の値、FVAR は .res の値。L.S. 0 と 15）

| COD | 区分 | 全体（R1・wR2・GooF・原子・su・EXTI・BASF・.lst・Q ピーク） | LIST 4 | LIST 6・Q ピーク |
|---|---|---|---|---|
| 2023391（Pbnm、30 パラメータ） | 調整用 | 合う | 合う | 合う |
| 2023478（P2₁/c、`fmap 2 53`） | 調整用 | 合う | 合う | 合う |
| 2022623（P2₁/c、DFIX 3、Cu Kα。FREE の行を除く） | 調整用 | 合う | L.S. 15 で Fo²/(K m) が 1 行 0.053σ（限度 0.05σ。許し 0.06σ） | 同じ行 0.053σ |
| 2022817（C2/c、MERG 0） | 調整用 | 合う | 合う | 合う（自動の格子が shelxl と違う: 52 対 51 節点。shelxl の格子で比べる） |
| 2022814（P2₁、非中心対称、11357 行、315 パラメータ） | **調整外** | L.S. 0: 合う（H18 の z の印字 0.40629 対 0.40628 の 1 単位だけ。wR2 は 0.1304 対 0.1305 で compare の帯の内）。**L.S. 15: BASF 0.1151 対 0.1152（su 0.0013 の 0.078 倍）**。EXTI・原子・su は合う | L.S. 15: Fc² 0.90σ（269 行）、Fo²/(K m) 0.75σ（71 行） | L.S. 0: 合う（自動の格子が違う: 40 対 39 節点）。L.S. 15: Fo′² 5.7σ（182 行）、`R1 … after merging` 0.0614 対 0.0613 |

2022623 の許し: 最も強い反射 (2 0 0)（Fc² 1.6×10⁵、m 0.22、σ が Fo² の 6×10⁻⁴）の Fo²/(K m) が相対 3×10⁻⁵ 違う。EXTI の値が 1×10⁻⁶（su の 0.0006 倍）違うだけで、m の相対 3×10⁻⁵ になる（dm/m ≈ −0.47 dx/x）。次の行は 0.025σ。

**2022814 の差は EXTI の差ではない**: 同じ入力から EXTI を外した制御で、BASF 0.11678 対 0.11689（差 1.1×10⁻⁴）、LIST 6 の Fo′² 4.7σ（179 行）。LIST 4 の Fc² が 0.9σ 違うのは、BASF の 1×10⁻⁴ が混ぜた強度を (I2 − I1) × 10⁻⁴（Fc² 499 の行で 0.47、σ は 0.52）変えるため（Fc² 499.08 対 499.55）。

#### 4.3 2022814 の時間（11343 測定行、315 パラメータ、この Mac、8 コア、`scripts/dev/probe_t1c_exti.py exp_time_cod`。FMAP・PLAN・LIST なし、他の作業なし）

| 実行 | shelxl `-t1` | takanawa `-t1` | takanawa `-t8`（既定） |
|---|---|---|---|
| L.S. 0 | 1.06 秒 | 1.04 秒 | 0.67 秒 |
| L.S. 15 | 2.42 秒 | 7.00 秒 | 3.16 秒 |
| 1 サイクルあたり（(L.S. 15 − L.S. 0) / 15） | 0.091 秒 | 0.397 秒 | 0.166 秒 |

takanawa `-t1` は shelxl の 4.4 倍、`-t8` は 1.8 倍。T-1a の 2023253（63949 行、234 パラメータ）の 1 サイクル（4.7 倍・1.3 倍）と同じ大きさ。EXTI を足した分（行ごとの `extinction_gradient`）は、サイクル全体の小さい分。

### 5. エラーにしたもの・名指したもの

- **新しく止めた**: HKLF 5 + EXTI で、混ぜた強度が負で 1 + 0.001 x I λ³/sin 2θ が正でなくなり、m が数でない測定が 1 つでもある入力。`takanawa does not support HKLF 5 data with EXTI when the extinction multiplier of a measurement is not a number: the mixed intensity of the measurement at (h, k, l) is negative enough to make 1 + 0.001 x I lambda^3 / sin 2 theta not positive; not verified`（`Refinement` の `ValueError`）。shelxl 自身が wR2 = NaN で異常終了する（rc 139）入力。EXTI 0.05 の負の混ぜた強度（BASF 0.8・0.7）は合うので、止めない。
- **前から止まっている（T-1c の範囲の外）**: `FREE`（2022623 の `FREE O2 H7`。HKLF 5 の policy が止める。比べ合わせではその行を除いた入力を両方のプログラムに渡した）、.hkl の 33 桁め以降（2022814 の方向余弦。波長の列として読むので `Unsupported`。両方のプログラムに 32 桁までを渡した。shelxl は全行のままでも 32 桁で切っても同じ R1・wR2・GooF（0.0482、0.1305、1.053）を出す）。EXTI の組で止まるもの（`_check_extinction`、HKLF 4 と同じ）: 自由変数（PART の占有率の自由変数を含む）、AFIX 138（HKLF 5 の AFIX の一覧にはあるが EXTI の一覧に無い）、AFIX 13 と 33・83・147・163 の併用、SUMP・SAME・XNPD・EXYZ・CGLS、一部だけ固定の U・座標、2 つ目の EXTI。SWAT・SUMP・EADP・SAME は HKLF 5 で止めたまま。
- **名指しのまま**: Flack・Parsons（2022814。D-130）、`Analysis of variance` の K（EXTI のとき。`** Warning: Analysis of variance: with EXTI the K of the groups is not verified … **`）。

### 6. HKLF 4 にもある同じ差（この step では変えなかった。T-1c 直しの決定 A で変えた）

- LIST 6 の併合の重みの m: shelxl は HKLF 4 でも Fo²/(K m)、σ/(K m) で併合する（P2₁ + f″ の HKLF 4、MERG 2、EXTI 0.5: Friedel の対の m が違う。重みに m 無しの takanawa の Fo′² は 0.013σ 違い、m を掛けると 0.0000σ）。§2 の基準（0.05σ）の内なので、「HKLF 4 の出力を変えない」に従って**変えなかった**。変えるなら HKLF 4 の EXTI の LIST 6 と `R1 … after merging` の出力が小さく変わる（EXTI が強く Friedel の対の強度が大きく違う入力で効く）。持ち主の判断。

### 7. 試験と Actions

コードと試験の最後の変更は `a8f4d3b6`（fork の試験。`tests/unit/test_fork_blocks.py` に EXTI の COD 2023478 を足した）。slow の全部はその前の `55a0deab` で回した（`a8f4d3b6` は単体の試験の追加だけ）。そのあとは findings だけ。その後の直し（レビュー後）は次の節 `T-1c 直し`。

- **単体**（`tests/unit`、前台）: **3847 passed**（T-1b 直しの 3823 から 24 増: `test_hklf5_rows.py` の EXTI の列の中心差分 6 本と m が数でない入力 1 本、`test_hklf5_reading.py` の policy 15 本（EXTI を受け付ける 8、止める 7、L.S. 0 の osf 1 つ、止める表から EXTI を外して 1 減）、`test_fork_blocks.py` の EXTI の行 2 本）。
- **slow の全部**（`-m slow`、`SHELXL_MEM=2g`、42 分 32 秒）: **822 passed、8 skipped、16 xfailed、0 failed**（T-1b 直しの 753 passed から 69 増: `test_hklf5_exti.py` の slow 69 本）。HKLF 4 の EXTI（反転双晶・一般の双晶 + EXTI、非中心対称の EXTI、L.S. 0 の EXTI）・SWAT・極性の群の slow は落ちなかった。HKLF 4 の出力は変わっていない。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、1 時間 3 分 24 秒、最後のコード・試験のコミット `a8f4d3b6` で）: **5857 passed、18 skipped、2 xfailed、846 deselected（slow）、0 failed**（T-1b の 5824 passed から 33 増: 単体 24 と `test_hklf5_exti.py` の既定の 9 本）。警告 5 件は T-1b と同じ（HKLF 4 の `refine.py` の 0 割り）。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1c-hklf5-exti`）: run 47162991800（コミット 634e19a9）で unit (ubuntu-latest)・unit (windows-latest) とも **success**（3 分 31 秒・5 分 0 秒）。

### 8. 分からなかったこと

1. **2022814（P2₁、11357 行）の L.S. 15 の BASF が su の 0.08 倍違う**（shelxl 0.1151、takanawa 0.1152。収束している）。EXTI を外しても同じ（0.11678 対 0.11689）。仮説 4 つで決まらず、記録して止めた: (1) EXTI（外した制御で同じ）、(2) f″（DISP を 0 にしても 0.11507 対 0.11517）、(3) 群の形（2022814 は成分 −1 と観測 2 が 8638 群、単独 batch 1 が 1339、batch 2 が 1366。合成の P2₁ + f″ で同じ形を作ると BASF は 0.11365 対 0.113647 で合う。EXTI ありでも合う）、(4) サイクル数（L.S. 40 でも同じ）。OMIT s の切りを変えても（`OMIT 0 55`: 0.11672 対 0.11697、`OMIT -10`: 0.11446 対 0.11457、`OMIT 0 180`: 0.11573 対 0.11583）差は残る。負の Fo² は 5.3 %（Fo² < −σ が 1.95 %）で 2023253（6.5 %、0.5 %）に近いが、T-1a の 2023253 の wR2 の 0.7 % の差（D-131 の (4)）とは別に見える（BASF の差で、`OMIT 0 55` で合わない）。L.S. 0 の wR2 が 0.1304 対 0.1305（印字の 1 桁）なのと関係するかは分からない。**持ち主に任された判断（2026-12-04）で、今の縛り（BASF 1.2e-4 = su の 0.09 倍、LIST 4 の Fc² 1.0σ、LIST 6 の Fo′² 6.0σ、`R1 … after merging` の印字 1 単位）のまま受け付けて記録する。この直しでは原因を調べていない。** 調べていない候補（レビューが挙げたもの）: (a) L.S. 0 の wR2 の 0.1304 対 0.1305 を shelxl の LIST 4 から外で計算し直して差の出どころを見る、(b) WGHT 0 0 にして重みの違いを外す、(c) L.S. 1 の shift の大きさを shelxl と takanawa で比べる（収束した点でなく途中の差）、(d) 負の Fo²（5.3 %）を除いた入力で差が消えるか、(e) 実データに似せた合成（群の形、負の Fo² の割合、反射の数）で再現するか。
2. **2022814 の自動の格子が shelxl と違う**（L.S. 0: 40 対 39 節点、2022817: 52 対 51 節点）: 格子の当てはめ（`grids.py`）の既知の限度（HKLF 4 でも 34 件中 7 件）。shelxl の格子で比べると合う。
3. **LIST 6 の併合の重みに m を掛ける形は、HKLF 5 では EXTI 0.5 の合成の 1 つの入力で決めた**（2 領域、P2₁/c と P2₁ + f″ の HKLF 4）。ほかに、重みを 3σ の判定の前に m で割る形（Fo²/m > 3σ/m。同じ判定）と m を掛けない形を比べ、後者が合わない。m が違う行が同じクラスにある実データ（2023391 などの EXTI が弱い入力）では差が見えない。
4. **shelxl が 1 + 0.001 x I λ³/sin 2θ ≤ 0 のとき異常終了する理由と、EXTI が小さいとき負の I でも続ける境目**: 境目は I の値と θ で決まり、実データでは起きない（負の混ぜた強度が大きいのは BASF の合計が 1 を超える入力）。
5. **L.S. 15 の EXTI の su の末桁**: 2022623 の EXTI の値の 1×10⁻⁶ の差（su の 0.0006 倍）が強い反射の Fo²/(K m) で 0.053σ になる。EXTI の収束点の差と見ているが、調べていない。
6. **観測が消滅の群（ラベルが成分の指数）の EXTI の m**（この step の時点）: ラベル（最後の消滅でない線）の指数から作る形が shelxl と合った（合成 L.S. 0。.fcf の LIST 4 だけで確かめ、最小二乗は観測の行の指数のままだった）が、COD に例が無い（2022814・2023391・2023478・2022623・2022817 は観測が消滅の群が無いか、あっても EXTI の効きが弱い）。**T-1c 直しの M1 で最小二乗も含めてラベルに合わせた**（合成で強い EXTI、L.S. 0 と 15）。COD の例は今も無い。

## T-1c 直し（レビューの後）

2026-12-04。ブランチ `feat/t1c-hklf5-exti`（`119c2227` の後）。Opus のレビューの指摘（中 1 件の M1、軽い 4 件の L2〜L5）と持ち主の決定 A（HKLF 4 の LIST 6 の併合の重みにも m を入れる）。shelxl は `-t1`、`SHELXL_MEM=2g`。実験は `scripts/dev/probe_t1c_fix.py`（`exp_m1`、`exp_m1_three`、`exp_a`。入力は `out/t1c/exp/`、git の外）。比べた shelxl の行を引くのは合成と COD の入力だけ。

### 1. 結論

- **M1: shelxl は、観測の行が消滅の群の m を、最小二乗でも .fcf でも、ラベル（群の最後の消滅でない線）の指数から作る。** 前の takanawa は最小二乗・統計量・Most Disagreeable の m を観測の行の指数（smtbx の `observations` の最後の線）で作り、.fcf と LIST 6 だけラベルで作っていたので、同じ測定に 2 つの m があった。**1 つの規則（ラベル）にそろえた**。4 つの仮説は要らず、最初の比べ（下の 2.1）で決まった。
- M1 の直しで、ほかに 2 つ shelxl に合った。(a) **BASF の列**: 観測が消滅で、ラベルが尺度 1 の成分のとき、列の「観測の役」をラベルがする（前は消滅の観測の線で、強度 0 で尺度 1 の成分を入れなかったので、BASF とその su が合わなかった）。**EXTI の無い HKLF 5 でも同じで、前の takanawa は BASF が su の 0.2 倍・su が 10 % 違った**（2.3）。(b) **Analysis of variance の分解能の群**: ラベルの d で分ける（前は観測の行の d）。
- **決定 A: LIST 6 の併合の重みの m を、HKLF 4 でも掛ける**（`weight_by_multiplier` の旗をやめた）。強い EXTI（0.5）の P2₁2₁2₁ + f″ MERG 2 で LIST 6 の Fo′² が 0.087σ（L.S. 0）・0.103σ（L.S. 15）shelxl と違い（§2 の基準 0.05σ の外）、0.004σ になった。MERG 3・中心対称は変わらない。EXTI の弱い COD（HKLF 4、非中心対称 4 件）は出力が 4 桁で変わらない。
- 軽い直し: L2（弱いピークの許しに高さ 1.1 e/Å³ と順位の縛り）、L3（使われていない行と同じ値の条件式を消した）、**L4（`EXTI` の数なしと EXTI + DAMP を shelxl と比べ、`DAMP 5 0.5` の su の差だけ大きさで縛って受け付けた）**、L5（findings の 2022814 の L.S. 0 の wR2 の記述）。
- 2022814 の BASF の差は、持ち主に任された判断で、今の縛りのまま受け付けた（原因は調べていない。5 節）。

### 2. M1: 観測が消滅の群の m

#### 2.1 比べ合わせ（`exp_m1`）

入力: P2₁/c（d_min 1.0、`hklf5_synth.absent_observation_groups`）、BASF 0.3、EXTI 0.5。140 群 = 通常の群 100（成分 batch −2 と観測 batch 1）+ **観測が消滅（h 0 l、l 奇数、d 0.95〜1.5）の群 40**（成分は batch −1 と −2 を交互。成分は強い低角（d > 2.2）の反射なので、ラベルの d と観測の行の d が大きく違う）。Fo² は K m I（I は混ぜた強度）で、m をラベルの d で作ったもの（`label`）と観測の行の d で作ったもの（`observation`）の 2 通り。ノイズ無しで見た。

| Fo² の m | shelxl（L.S. 0） | 前の takanawa（L.S. 0） | shelxl（L.S. 15、EXTI 開始 0.3） | 前の takanawa（L.S. 15） |
|---|---|---|---|---|
| ラベルの d | wR2 = 0.0000、GooF = 0.000（R1 0.0162 は入力の osf が takanawa の前の値で、尺度が 3 % ずれているため） | wR2 0.0818、GooF 0.82、R1 0.0396 | R1 = wR2 = 0、EXTI 0.500002、BASF 0.3 | R1 0.0327、wR2 0.0642、EXTI **1.046**、BASF 0.2935（データの値に収束しない） |
| 観測の行の d | wR2 0.0913、GooF 0.87 | wR2 0.0001 | R1 0.0151、wR2 0.0352、EXTI 0.114、BASF 0.307（合わない） | R1 = wR2 = 0（EXTI 0.49996） |

**shelxl が R1・wR2 = 0 に収束するのはラベルの d で作ったデータで、観測の行の d で作ったデータは合わない**ので、shelxl の最小二乗の m の指数はラベル。.fcf は T-1c の 1 本目で（LIST 4 の Fo²/(K m)）ラベルと分かっていた。L.S. 0 の R1・Most Disagreeable・Analysis of variance・LIST 4・LIST 6、`R1 … after merging` も、ラベルで合う。

#### 2.2 直し

- **`Refinement` の `_extinction_weights`**（smtbx の `build_up` の直後）: 観測が消滅の測定（`Hklf5Set.relabelled()`: `label_lines != measurement_lines`）の m I を、smtbx の m（観測の行の指数）から I を戻して、ラベルの指数の m で作り直す（`extinction.multipliers_of_intensity`）。`ls.fc_sq`・`ls.extinction_multipliers`・重み・スケール・目的関数が作り直した値になる。**WGHT の b が 0 のときも作り直す**（前は b = 0 だと smtbx のままで早く返っていた。合成の入力の WGHT は b = 0 で、最初の直しでは L.S. 0 の R1 が合うのに L.S. 15 が合わなかった原因はこれだった）。観測が消滅の測定が無い入力（HKLF 4 を含む）では何も変わらない。
- **`normal_eqns.hklf5_rows`**: EXTI の連鎖（(m + m³)/2 と EXTI の列）の指数をラベルの指数にした。**BASF の列の観測の役**（`first_domain`）をラベルにした: 観測が消滅で、ラベルが尺度 1 の成分のとき、尺度 1 の線の合計の代わりに「ラベルの強度」を引く（観測が消滅でないときは前と同じ）。`Hklf5Set.label_component`（ラベルが群の何番めの成分か。観測の行なら −1）を足した。
- **`Refinement.extinction_indices()`**（観測の行、HKLF 5 ではラベルの指数）を `most_disagreeable`・`variance_arrays`・`weighting._data` が使う。`variance_arrays` の d（Analysis of variance の分解能の群）は HKLF 5 でラベルの d。`dev/compare.py` の R1(Fo>4σ) の再計算も同じ指数を使う。
- `.fcf`・LIST 6・差フーリエは前からラベル（`Hklf5Set.labelled()`）で、最小二乗の m と同じになった。

#### 2.3 比べ合わせの結果（直したあと）

| 入力（L.S. 0 と 15、ノイズつき） | 結果 |
|---|---|
| 上の 140 群、`label`（成分 −1 と −2 の両方、−1 だけ、−2 だけ） | R1・wR2・GooF・EXTI と su・BASF と su・原子と su・.lst の表・LIST 4・Most Disagreeable・Analysis of variance が shelxl と合う（compare の 70 項目すべて）。EXTI 0.5 で、観測が消滅の 40 群のラベルの m（0.34〜1.0）と観測の行の m の差は平均 11 %、最大 84 %。試験 `test_the_multiplier_of_a_measurement_with_an_absent_observation_is_made_from_its_label_as_shelxl_does`（既定）。前のコードでは落ちる |
| 同じ群、Fo² を観測の行の m で作った（データに合わない） | 合う（どちらのプログラムも同じ悪い当てはめ）。slow の試験 |
| 3 行の群: [成分 −2、消滅の成分 −1、消滅の観測]（ラベルは最初の線）、[成分 −2、成分 −1 か −2、消滅の観測]（ラベルは 2 つめの線） | L.S. 0 と 15 で 70 項目すべて合う。slow の試験 |
| LIST 6・FMAP 2・PLAN 20（7 番めの原子が無い模型）、EXTI 0.5、60 群が消滅の観測 + 通常の群 400 | L.S. 0 と 15 で合う。L.S. 15 だけ、弱い反射（−6 3 5。Fc 0.38 対 0.37 の印字）の Fo′² が 0.082σ（EXTI が 1e-4、BASF が 2e-5 違う。Fo′² = Fo²/(K m) |F0|²/|Fc|² が Fc の印字の半単位を拡大する）で、この入力・この項目だけ 0.1σ に縛った |
| **EXTI の無い HKLF 5**、観測が消滅で成分が batch −1 の群 40（L.S. 15、ノイズつき、`exp_m1 15 none`） | BASF 0.29761(406) 対 新 0.29761(407)、**前 0.29677(446)**（su の 0.2 倍、su が 10 % 違い）。shelxl の BASF の列の規則は、ラベルを観測の役にしたものと分かる。**EXTI の無い HKLF 5 の BASF の列が、この形（観測が消滅で成分が尺度 1）だけ変わった**（前は未確認の形で、COD と既存の合成の入力には無い。slow の全部で変わっていない） |

前のコードで落ちること: 上の既定と slow の試験のうち、`absent_observation` の 4 本（ラベル・観測の行の m、L.S. 0・15）と地図の形 2 本が前のコードで落ちた。3 行の群の試験は前のコードで確かめていない。

### 3. 決定 A: LIST 6 の併合の重みの m（HKLF 4）

`fourier_data.build` は、重みを Fo²/σ² m（Fo² > 3σ）か 3 m/σ にする（`extinction_multipliers` が無いときは m = 1 で同じ）。比べ（`exp_a`、強い EXTI 0.5 の合成。7 番めの原子が無い模型、LIST 6、FMAP 2、PLAN 20。LIST 6 の Fo′² の最大の差（印字の単位を許す前の σ）と `R1 … after merging`（shelxl の印字 / 前 / 後）、最高ピークと最深の穴）:

| 入力 | L.S. | Fo′² の差 前 → 後 | `R1 … after merging` | 最高ピーク・穴 |
|---|---|---|---|---|
| P2₁2₁2₁ + f″、MERG 2（Friedel 対が別の行） | 0 | **0.0868σ → 0.0035σ** | 0.1516 / 0.1515 / 0.1516 | 穴の y 0.0729 → 0.0728（shelxl 0.0728） |
| 同 | 15 | **0.1029σ → 0.0044σ** | 0.1475 / 0.1474 / 0.1475 | 変わらない |
| P2₁2₁2₁ + f″、MERG 3（1 クラス 1 行） | 0・15 | 0.0043σ・0.0026σ、前後で同じ | 同じ | 同じ |
| P2₁/c（中心対称） | 0・15 | 0.0005σ・0.0028σ、前後で同じ | 同じ | 同じ |
| P2₁ + f″（極性の軸。L.S. 0 だけ） | 0 | 0.0403σ → 0.0078σ | 0.2412 / 0.2412 / 0.2412 | 同じ |
| 反転双晶（P2₁2₁2₁、BASF 0.3、FMAP は policy が止める） | 15 | EXTI 0.5: 0.0083σ → 0.0036σ。EXTI 2: **0.0332σ → 0.0005σ** | 0.0119 同じ | — |
| 一般の双晶（test_general_twin.py の形） | 15 | EXTI 0.5: 0.0062σ → 0.0027σ。EXTI 2: 0.0130σ → 0.0028σ | 0.0112・0.0119 同じ | — |

**HKLF 4 の出力が変わるのは、同じクラスに m の違う行が 2 つ以上ある形だけ**（非中心対称の MERG 2、双晶）で、いずれも shelxl に近づく（離れた入力は無い）。MERG 3・中心対称は変わらない。EXTI のある COD（HKLF 4、非中心対称: 2242514 P2₁2₁2₁、2241992 P2₁、2244173 Pca2₁、2237875 Cc。deposit の弱い EXTI で m は 1 に近い）の LIST 6・`R1 … after merging`・最高ピークと穴は **前後で 4 桁同じ**（Fo′² の最大 0.0125σ・0.0400σ・0.0094σ・0.0105σ、2241992 の Q ピークの対が合わないのは前から: exti.md）。slow の全部で HKLF 4 のほかの出力が変わっていないことは 6 節。

試験 `tests/shelxl/test_exti_list6_merge.py`: P2₁2₁2₁ + f″ MERG 2（L.S. 0 と 15、既定。前のコードで落ちる）、MERG 3・P2₁/c（slow、変わらない）、P2₁ L.S. 0（slow）、反転双晶・一般の双晶（EXTI 2、slow。Fo′² の差を 0.01σ に縛る。前のコードは 0.033σ と 0.013σ で落ちる）。単体: `tests/unit/test_fourier_data.py` の m を掛けた重み（前のコードで落ちる）。`docs/findings/exti.md` の .fcf の所に 1 行足した。

### 4. 軽い直し

- **L2**: `tests/shelxl/test_hklf5_fcf.py` の `assert_map_agrees` の `weak_peak` の許しに、対にならなかったピークの高さ（1.1 e/Å³ 以下。見た値 0.73 の約 1.5 倍）と順位（4 位以下）の縛りを足した。
- **L3**: `test_the_fcf_with_a_strong_exti_agrees_with_shelxl` の使われていない `ins` と osf の置き換えを消した（`run_fcf` が作る）。`tests/unit/test_hklf5_rows.py` の `step = 1e-6 if … else 1e-7 if … else 1e-7` を `1e-6 if … else 1e-7` にした。
- **L4**: policy が受け付ける `EXTI`（数なし、開始値 0）と EXTI + DAMP を、HKLF 5 の合成（P2₁/c の 2 領域、EXTI 0.05）で L.S. 0 と 15 で比べた（`test_exti_without_a_number_and_exti_with_damp_agree_with_shelxl`、slow）。`EXTI` 数なしと `EXTI` + `DAMP 1 5` は全項目が合う。`EXTI` + `DAMP 5 0.5` は L.S. 15 で、EXTI の無い HKLF 5 の DAMP が持つ su の差（S4 の U の su 3 %）と同じ種類で、S4 の U の su 3e-5、O6 の U の su 2.2e-5、EXTI の su 1e-4（1.3 %）の差が出る。**この 3 項目をその大きさで縛って受け付けた**（止めてはいない）。
- **L5**: 1 節と 4.2 節の 2022814 の L.S. 0 の記述に、wR2 が 0.1304 対 0.1305（compare の帯の内）であることを足した（8 節の 1 とそろえた）。

### 5. 2022814 の BASF の差（記録）

L.S. 15 の BASF が su の 0.08 倍違う（shelxl 0.1151、takanawa 0.1152）のは、持ち主に任された判断（2026-12-04）で、今の縛り（BASF 1.2e-4 = su の 0.09 倍、LIST 4 の Fc² 1.0σ、LIST 6 の Fo′² 6.0σ、`R1 … after merging` の印字 1 単位）のまま受け付けた。**この直しでは原因を調べていない。** 調べていない候補（レビューが挙げたもの。8 節の 1 にも同じ）: L.S. 0 の wR2（0.1304 対 0.1305）を shelxl の LIST 4 から外で計算し直す、WGHT 0 0 にする、L.S. 1 の shift を比べる、負の Fo²（5.3 %）を除いた入力、実データに似せた合成。M1 の直し（ラベルの m、BASF の列）は 2022814 の結果を変えない（2022814 には観測が消滅の群が無い。slow の全部で同じ縛りで通ること）。

### 6. 試験と Actions

コードと試験の最後の変更は `82534412`（L2〜L4）。そのあとは findings だけ。

- **単体**（`tests/unit`、前台）: **3851 passed**（前の 3847 から 4 増: `test_hklf5_rows.py` に観測が消滅の形（BASF の列の中心差分、EXTI の列の中心差分）と「m・d がラベルの指数で作られる」試験、`test_fourier_data.py` に m を掛けた併合の重み）。
- **slow の全部**（`-m slow`、`SHELXL_MEM=2g`、43 分 37 秒）: **843 passed、8 skipped、16 xfailed、0 failed**（前の 822 passed から 21 増: `test_hklf5_exti.py` の slow 14 本 = 観測の行の m の入力 2、3 行の群 4、地図の形 2、`EXTI` 数なしと DAMP 6、`test_exti_list6_merge.py` の slow 7 本）。警告 1 件（`test_qpeaks_compare.py::test_list_on_takanawas_grid[2244034]` の「Q ピークの表がもう違わない。KNOWN から外す」）は T-1c の 1 本目の slow の全部にもあった（この直しの前から）。**HKLF 4 の EXTI（一般の双晶 + EXTI、反転双晶 + EXTI、非中心対称の EXTI、L.S. 0 の EXTI）、COD の HKLF 4・HKLF 5 の全部（EXTI の無い HKLF 5 の 12 件、EXTI のある 5 件を含む）が落ちなかった**。BASF の列の規則（観測が消滅の群）と Analysis of variance の d のラベルへの変更は、既存の入力の結果を変えていない。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、最後のコード・試験のコミット `82534412` で）: **5865 passed、18 skipped、2 xfailed、867 deselected（slow）、0 failed**（1 時間 3 分 23 秒。T-1c の 1 本目の 5857 passed から 8 増: 単体 4 と、既定の新しい試験 4 本 = `test_hklf5_exti.py` の観測が消滅の群 2、`test_exti_list6_merge.py` の P2₁2₁2₁ + f″ MERG 2 の 2）。警告 5 件は前と同じ。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t1c-hklf5-exti`）: run **47208006788**（コミット `82534412`）で unit (ubuntu-latest) **success**（4 分 56 秒）・unit (windows-latest) **success**（5 分 32 秒）。

### 7. 分からなかったこと

1. **shelxl の BASF の列の、観測が消滅の群の規則**は、見た形から決めた: 観測が消滅のとき、列の「観測の役」（尺度 1 のときに尺度 1 の成分を入れない側）はラベルがする。確かめたのは、ラベルが batch −1（尺度 1）の成分 1 つ、batch −2 の成分 1 つ、3 行の群（ラベルが最初の線で尺度 2 〔2 行めが消滅の成分〕、ラベルが 2 つめの線で尺度 1 か 2）。**ラベルが尺度 1 の成分で、ほかにも尺度 1 の成分がある群**（`Hklf5Set.groups_not_verified` の形と観測が消滅の形の組）は比べていない（現在の規則では、ラベル以外の尺度 1 の成分を引かない）。
2. **COD に観測が消滅の群を持つ EXTI の例が無い**ので、M1 の規則は合成だけで確かめた（強い EXTI の合成。最小二乗・.fcf・LIST 6・差フーリエ）。
3. **Analysis of variance の分解能の群の d をラベルの d にした**（`variance_arrays`）。EXTI のある入力（2.3）と、EXTI の無い同じ形の入力（`exp_m1 15 none`、観測が消滅の群 40）の両方で、shelxl の群の人数（14 15 13 14 14 14 14 15 13 14）・GooF・K が合った（前は観測の行の d で、人数も 15 13 14 14 14 14 16 12 14 14 と違った）。**残る差**: 群の境目の印字が 0.01〜0.03 違う（前からの名指し「境目の規則は 10 のうち 9 まで」）のと、EXTI の無い入力で群 1 の R1 が 0.028 対 0.031（人数・GooF・K は同じ。ほかの群の R1 は合う。EXTI のある入力では群 2 と 7 が 0.001）。原因は調べていない（この表は listing の比べで名指しの扱い）。
4. **2022814 の BASF の差**（5 節）。
5. **LIST 6 の併合の重みの m を、決定 A で HKLF 4 の双晶・非中心対称に入れたが、COD の例（EXTI が弱い）では前後で出力が変わらない**ので、強い EXTI の実データでの確かめは無い。

## T-2（issue takanawa_private#13）: TWST

2026-12-06。ブランチ `feat/t2-twst`（main 200623f7 から）。shelxl 2025/1、`-t1`、`SHELXL_MEM=2g`。入力と shelxl の出力は `out/t2/exp/`（git の外）。道具は `scripts/dev/probe_t2_twst.py`（`PYTHONPATH=src env/bin/python scripts/dev/probe_t2_twst.py <家族>` で shelxl を回し、TWST なしの出力との違いを出す。`cmp <家族>` は同じ入力を takanawa で回して比べる）。試験は `tests/unit/test_twst_selection.py` と `tests/shelxl/test_twst.py`。

### 1. 結論

- TWST は 1 つの数として読み（四捨五入して符号を落とす）、`.res` に書いたまま写す。`Reflection statistics` の見出しと数、su の n_F が TWST で決まる。R1・wR2・GooF・.fcf・.res（`TWST` の行を除く）・.lst のほかの節は変わらない。
- 規則は 1 つ: **BASF の行があり、HKLF 4 では TWIN の n > 0、HKLF 5 では領域があるとき、TWST k（k ≥ 1）は成分 k の反射、TWST 0 は全成分の反射を数える。BASF が無い、n < 0、TWIN が無い HKLF 4 では TWST の値は使われない（全成分、TWST 0 の見出し）。成分に反射が 1 本も無いと、見出しを書いて止まる**。
- HKLF 4 の TWIN（反転双晶、一般の双晶 A の n = 2 と n = −4、B の n = 3）は、BASF あり・なしで確かめた全部を受け付ける。HKLF 5 は 2 領域の全部、3 領域以上は TWST 0・1・既定と、観測がすべて batch 1 の入力（COD 2023413 の形）の TWST k ≥ 2 を受け付ける。**3 領域以上で、観測に batch 1 以外がある入力の TWST k ≥ 2 は、shelxl の数が規則どおりにならないので takanawa の文言でエラー**（2 節の 7、COD 2023092 は shelxl が TWST 2・3 で「反射が無い」と止まる）。
- TWST の値が su を変えるのは n_F（Laue 群で数えた反射の数）を通して。takanawa の su もそれに合わせた（反転双晶は n_F が変わらないので su も変わらない）。
- 止まった条件は 1（全部済み。試験の件数と Actions は 6 節）。

### 2. 確かめた shelxl の振る舞い

入力の家族（`probe_t2_twst.py` の `FAMILIES`。出力は `out/t2/*.txt`）。HKLF 4 の双晶の .hkl は、完全なデータの 65 % の線を残した（`thin`。完全だと TWST 0 の数が全成分とそろって見分けられない）。L.S. は 3（su は収束したモデルのもの）。

| 家族 | 入力 | TWST |
|---|---|---|
| inversion | P2₁2₁2₁ + S の f″、`TWIN` 単独と `TWIN -1 0 0 0 -1 0 0 0 -1 2`、BASF あり・なし | なし、0、1、2、3、−1 |
| general | A（`0 1 0 1 0 0 0 0 -1`、n = 2 と n = −4、a = b、P2₁2₁2₁）と B（`0 -1 0 1 -1 0 0 0 1`、n = 3、六方、P-1）、BASF あり・なし | A: なし、0、1、2、3（n = −4 は 4、5 も）、−1。B: 4 まで |
| hklf5 | P2₁/c の 3 領域（LAW2、LAW3）と 4 領域、BASF あり・なし、複合の群 60 %、片方の領域だけの線 15 % | なし、0〜5 |
| exti | 反転双晶・一般の双晶 A・HKLF 5 の 2 領域（BASF あり・なし）に EXTI | なし、0〜3 |
| format、format2 | 反転双晶と HKLF 5 の 3 領域に、数でない・数が無い・2 つ・小数・負・2 桁と 3 桁の TWST | 59 通り |
| places、unit | TWST を TWIN の前、HKLF の後、2 回、小文字、続き行、原子の間、UNIT・SFAC・CELL の前に置く | 18 通り |
| gap、gap2〜gap9 | HKLF 5 の領域・線の並びを変えて、TWST k の数え方と止まりを調べた（7 節） | 2・3 |

1. **TWST で変わるもの**。TWST なしの出力との diff（.lst、標準出力、.res、.fcf。日時・名前・`TWST` の行・時間の行を除く）で変わるのは、(a) `Reflection statistics` の見出しと 7 行、(b) **su**（OSF、BASF、原子の su と、そこから作る `Mean shift/esd` の行）が TWST 0 の一般の双晶と HKLF 5 で、(c) 非中心対称の HKLF 5 の Flack の classical の su と Parsons の行（takanawa は書かずに名指す）だけ。R1・wR2・GooF・.fcf・.res の BASF と座標・Q ピークは変わらない。
2. **見出し**。BASF の行があり、n > 0 の TWIN（HKLF 4）か HKLF 5 のとき、TWST なしは `twin component 1 only (TWST 1 set)`。TWST 0 は `all twin components combined (TWST 0 set)`、k は `twin component k only (TWST k set)`。それ以外（BASF なし、n = −4、TWIN なしの HKLF 4）は TWST の値が何でも `all twin components combined (TWST 0 set)`（TWST 3 でも 5 でも止まらない）。`BASF 0` と書けば BASF の行はある。欄は Fortran の 2 桁（`component 1`、`component10 only (TWST10 set)`、100 以上は `component** only (TWST** set)`）。
3. **HKLF 4 の数え方**（inversion、general の全部で合った）。成分 k の指数は `law_k · h`（`law_1` は単位、n > 0 は M の累乗 M^(k−1)、n = −4 は I、M、−I、−M）。k ≥ 1 は成分 k の指数の集合、TWST 0 は全成分の指数の集合（反転双晶は h と −h で、非中心対称ではデータが完全でないと found の点群の数が増える）を、点群の漸近単位に写して数える（MERG 2 の非中心対称は Friedel 対が別。系統消滅の指数は HKLF 5 にならって除く（HKLF 4 の受け付ける法則では、消滅する指数は消滅する指数に写るので数に差が出ず、shelxl の振る舞いは観察できない））。`possible` の列はその集合の d_min までの数（HKLF 4 と同じ `reflection_statistics`）。例（反転双晶、データ 224 指数、Laue 171）: 成分 1・2 は点群 224、Friedel 対 53、TWST 0 は点群 276、Friedel 対 105、Laue は同じ 171。一般の双晶 A（n = 2）は成分が 224 218（d の 2 列）で TWST 0 が 315 303（Laue 171 167 → 223 215）、B は 171 166 で TWST 0 が 454 439。
4. **HKLF 5 の数え方**。TWST k（k ≥ 1）は |batch| = k の線（観測も成分も、符号は問わない）の指数、TWST 0 と BASF なしは全部の線。T-0 の 3.8 節と同じ。2 領域は合成・COD で全部合った。3 領域以上は 7 節。
5. **TWST の読み**。数は 1 つ。四捨五入して（半分は 0 から離れるほうへ: 0.4 → 0、0.5 → 1、1.49 → 1、1.5 → 2、2.5 → 3）符号を落とす（−2 は 2、−0.5 は 1）。`TWST`（数なし）、2 つ、`2(1)` は `** WRONG NUMBER OF NUMERICAL PARAMETERS **`、`abc` は `** ATOM NAMES NOT ALLOWED **`。`2e0`・`1D0` は shelxl も `WRONG NUMBER …` で止まる（takanawa は他の命令と同じ `D/E exponent … is not allowed` で止める。文言は違う）。TWST は UNIT より前に置くと `** UNIT MISSING **`（shelxl で見たのは `UNIT MISSING` だけ。takanawa は UNIT の数の判定（SFAC と合わない `WRONG NUMBER`）も TWST の所で出す。これは shelxl では確かめていない。TWIN も同じだが、takanawa の TWIN はこの判定を持たない。この step では TWIN は触っていない）。HKLF の後の TWST は読まれない。2 つあれば最後が効く。小文字（`twst 0`）も読み、`.res` には書いたまま写す。`=` の続き行は他の命令と同じ。TWST の行は `.res` で TWIN の次、WGHT の前に出る（書いた順。BASF は FVAR の前に移る）。
6. **su**。su は n_F = `Reflection statistics` の集合の Laue 群の found の数で割る（su² ∝ 1/(n_F − p)）。TWST 0 の一般の双晶 A（n = 2）は Laue 171 → 223 で BASF の su 0.00961 → 0.00822（比 0.855 = √((171−30)/(223−30))）。B は Laue 171 → 454 で OSF の su 0.01724 → 0.00992（0.575 = √((171−31)/(454−31))）。HKLF 5 の 3 領域の TWST 2 は 774 → 528 で BASF の su が 1.222 倍（√((774−31)/(528−31))）。takanawa が前から持っていた「n < 0 か BASF なしの一般の双晶は成分の指数の和集合で数える」は、同じ規則の特別な場合だった。
7. **3 領域以上の TWST k ≥ 2**。規則（|batch| = k の線）が合う入力と合わない入力がある。合う: 複合の群（成分 −4、−3、−2、観測 1）だけの入力（COD 2023413 の 4 領域、合成の 3 領域。TWST 2、3、4。k の線が 1 本も無ければ止まる）。合わない: (a) 合成の 3 領域（複合 (−3, −2, 1) の群に、観測だけの batch 2 と 3 の線を末尾に足した入力）の TWST 3 は shelxl 508 442、規則 539 467（成分 −3 の 488 に観測 3 の 121 行が足す新しいクラス 51 のうち 20 しか数えない。4 領域は TWST 3 が 508 442、TWST 4 が 509 442、規則 539 467 と 539 468。TWST 2 は 528 516 で規則どおり）。(b) COD 2023092（3 領域、成分 −2 が 545 行、観測 2 が 1026 行、観測 3 が 1578 行）は、**TWST 2・3 のどちらも shelxl が `No reflections with given TWST component number` で止まる**（規則は 976 403、986 405）。(c) 合成で、(−3, 1) の群だけのファイルの末尾に batch 2 の観測 10 行: 群が 321 までは数える（10 8）が、322 群からは止まる（群の末尾に batch 1 の単独の線を 1 本足しても止まり、batch 2 の観測を 1 本足しても止まらない。batch 2 の観測を先頭か途中に置けば 330 群でも数える）。(d) 2 領域は 330 群と 600 群（新しい指数の観測 40 行）で 370、640 と規則どおり。仮説は 4 つで尽きた: ① |batch| = k の線の指数（上の (a)(b)(c) で外れる）、② 負の行だけ（T-0 の 2 領域で 458 に対し shelxl 506 で外れる）、③ ファイルの先頭 L 行まで（どの L でも (508, 442) にならない）、④ 観測 k の行の先頭 m 本（m = 52 で 508 439、56 で 511 442 で、(508, 442) の m が無い）。規則が見つからないので、**3 領域以上で、観測に batch 1 以外がある入力の TWST k ≥ 2 は takanawa の文言でエラー**にした（TWST 0・1・既定は数える）。

### 3. 実装の形

- `shelx/insfile.py`: `InsFile.twst`（最後の TWST の数、HKLF の前）。数は他の命令と同じ `_numbers_of`（1 個だけ）で読み、`check_unit`。`shelx/policy.py` の `NOT_YET` から TWST を外し、HKLF 5 の `HKLF5_ACCEPTED` に足した。`shelx/build.py` と `build_iotbx.py` の読んで捨てる表から外した。`.res` は書いたまま写す（`write_res` は変えない）。
- `reflections.py`: `twst_number`（四捨五入と符号）、`twst_selection`（成分か全部か）、`twin_laws`（TWIN の成分の行列）、`hklf4_twst`（成分と、n を超えるか）、`twin_statistics_set`（その指数の集合）、`laue_count`。`reflection_statistics` から `friedel_by_twin` を外した（反転双晶の TWST 0 も同じ集合で数える。前の特別な場合と同じ数になる）。
- `hklf5.py`: `statistics_set` と `n_f` の引数を `with_basf` から成分（None で全部）に替えた。`twst_lines`（線の数。0 で止まる）、`twst_not_verified`（3 領域以上のエラー）。
- `listing.py`: `twin_component(k)`（2 桁の欄）。`listing_values.py`: `twin_heading`、`hklf5_twst`、`reflection_statistics_of`・`hklf5_statistics_of`（統計と見出しと止まるか）。
- `job.py`: `TwstStop`。見出しを書いて止め（`.res` は空のまま、`.fcf` は触らない: shelxl が `.fcf` を空にするのは最初のサイクルの前で、古い 8 バイトの `.fcf` が残った。`_empty(fcf_file)` を止まる判定のあとにした）、空行・エラー・時間の行（全部 0）・枠を shelxl の順に書く。「TWST 0 は未確認」の警告は、検証できたので外した。
- `refine.py` の `su_scale`: 双晶の n_F を統計の集合の Laue の数にした（前の `representative` で和集合を作る分岐を置き換え、1 回だけ計算する）。HKLF 5 は `hklf5.n_f` に成分を渡す。

### 4. 比べ合わせの結果

- **合成（HKLF 4 の双晶）**: `tests/shelxl/test_twst.py` の `test_hklf4_twst_agrees_with_shelxl`（反転双晶 3 形、A の n = 2 と n = −4、B、BASF あり・なし、TWST の 3〜7 値。種 79）と、別の種（11、構造が違い、セルが大きい）の `…_for_another_structure`。見出しと 7 行（`lrc.differences`）、su（パラメータと原子。1 %）、`.res` の TWST 行と命令の順が合った。**既知の差**: B（n = 3、BASF なし）の原子 C6 の y の su が shelxl より 2 %（0.00505 対 0.00495。約 0.0006 Å = 0.0001 × b（6.308 Å））。TWST なしでも同じ差があり、この step より前からある（L.S. 3 の入力（probe の `gen_B3_nobasf_twstnone`）で、main の src と、この step の src の takanawa の出力が同じ 0.00495。shelxl は 0.00505）。試験の入力（L.S. 5、種 79）では、どの su も 1 % 以内だったので、許しは置いていない。
- **合成（HKLF 5）**: 2 領域（BASF あり・なし、TWST なし・0・1・2・3・−2、L.S. 0 と 15）、3 領域（TWST 0・1・4）、4 領域（0・5）、EXTI（TWST なし・0・2、L.S. 15）、P2₁ + f″、複合の群だけの 3 領域（TWST 0・2・3、L.S. 0 と 15 で su まで）、線の無い成分の止まり。`assert_agrees`（統計・su・.fcf・.res・.lst の節・Q ピーク）が通った。
- **TWIN なしの HKLF 4**: TWST 0・1・3・−1 でも出力が変わらず、classical の Flack x の行が shelxl と合う（Parsons は名指し）。
- **TWST の書き方**: 17 通りの数、数でない・数なし・2 つ・su 付き、UNIT の前、最後が効く、HKLF の後（`test_twst.py`）。
- **COD（`-m slow`、`tests/data/cod/hklf5/`、L.S. 2）**: 規則を決めるのに使った 2023298（2 領域、TWST なし・0・1・2・3）、**調整に使わなかった**確かめ用 2023215（2 領域、なし・0・2・3）、2022754（0・2）、2023413（4 領域、なし・0〜5）、2023092（3 領域、なし・0・1・4。2・3 はエラーの試験）。統計・su・止まり・`.res` が合った。2023092 の su は D-132 (a) の差（BASF の su が 5 %、原子の su が 1 %）があるので、この入力だけ su を 6 % で比べる（TWST が変える量は 10 % 以上）。その差は TWST 0 の su とそうでない su の両方に乗るので、比（su(TWST 0) / su(TWST なし)）も確かめた。shelxl と takanawa の比は 1 % 以内で合う（印刷の 5 桁の分を足す。su 0.005 以上の 8 個は 0.17 % 以内、小さい su は印刷の桁の分で 2 % 程度まで）。

### 5. エラーにしたもの・名指したもの

- 3 領域以上の HKLF 5 で、観測に batch 1 以外がある入力の TWST k ≥ 2（上の 2 節の 7）。文言は `takanawa does not count TWST k for HKLF 5 data of N domains that have measurements of a batch other than 1: SHELXL's number of reflections is not verified for them`。
- TWST の値が数でない・数なし・2 つ・su 付き・指数の書き方・UNIT の前: 前からある `insfile` のエラー（文言は shelxl と同じ。指数の書き方だけ shelxl と文言が違う）。
- Flack・Parsons: 双晶と HKLF 5 では前から書かずに名指す（D-107）。TWST が変える classical の su は、名指す入力にしか効かない。
- ABIN は `NOT_YET` のまま。

### 6. 試験と Actions

コードの最後の変更は `22db7095`（TWST の成分に線が無いときは数えの確かめより先に止める。そのあとは findings だけ）。

- **新しい試験**: `tests/unit/test_twst_selection.py` 15 本（TWST の読み、見出しの表、`.res` の写し、止まり、su の n_F、HKLF 5 の見出しと止まりと 3 領域のエラー、TWST なしとの出力の比べ）、`tests/shelxl/test_twst.py` 148 本（既定の 124 本。slow の 24 本は COD）。既存の単体 3 ファイルは引数の替え（`with_basf` → 成分、`friedel_by_twin` の削除、警告の削除）に合わせて直した（基準は緩めていない）。
- **単体**（`tests/unit`）: **3912 passed**（T-1c の 3851 から 61 増）。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、`22db7095` で）: **6041 passed、27 skipped、2 xfailed、891 deselected（slow）、0 failed**（1 時間 14 分 38 秒。T-1c の 5865 passed から 176 増）。skipped の 27 のうち 9 は `test_twst.py` の L.S. 15 の組（止まりと大きい入力は L.S. 0 だけで比べる）。
- **slow の全部**（`-m slow`、`22db7095` で）: **867 passed、8 skipped、16 xfailed、0 failed**（44 分 47 秒。T-1c の 843 passed から 24 増: COD の TWST）。
- 途中の既定の全体（`089249f1`）で 3 本が落ち、直した: 3 領域・4 領域で成分が領域の数を超える入力が「数えは確かめていない」のエラーで止まっていた（止まりを先にした。`test_hklf5_twst_beyond_three_domains_stops_before_the_refusal_of_the_counts`）、単体の比べが時間の行（0.00 と 0.01）で落ちた（試験の比べから時間の行を外した）。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t2-twst`）: run **47652039699**（コミット `22db7095`）で unit (ubuntu-latest) **success**（4 分 23 秒）、unit (windows-latest) **success**（4 分 55 秒）。findings を足した最後のコミット `1a4b5807` でも run **47663855119** が両方 success（ubuntu 3 分 11 秒、windows 6 分 54 秒）。

### 7. 分からなかったこと

1. **3 領域以上の HKLF 5 の TWST k ≥ 2 で、観測に batch 1 以外がある入力の数え方**（2 節の 7）。COD 2023092 が shelxl で止まる理由、321 群と 322 群の境、観測 3 の線の一部しか数えない理由は、仮説 4 つで決まらなかった。
2. TWIN は `UNIT` より前に置くと shelxl が `UNIT MISSING` で止まる（TWST と同じ）が、takanawa の TWIN はこの判定を持たない（触っていない）。
3. 指数の書き方（`2e0`）の文言の違いは、TWST に限らない共通の差。
4. 断り（3 領域以上の HKLF 5 で TWST k ≥ 2）と止まりの判定は、OMIT・SHEL などで落とした後に残った線で行う。batch 2 以上の観測を SHEL などが全部落とした入力と、3 領域以上で k ≤ 領域の数の領域に線が無い入力の止まりは、shelxl と比べていない。
5. L.S. > 0 で線の無い領域を TWST が指すときは、既存の `domains_without_lines` の断りが TWST の止まりより先に出る（どちらも止まる）。

## T-3（issue takanawa_private#14）: ABIN 単独

2026-12-07。ブランチ `feat/t3-abin`。`ABIN` 単独（係数 1、減衰なし。`ABIN`、`ABIN 1`、`ABIN 1 1`、`ABIN -1`、`ABIN 1 0` は同じ。`ABIN 0` は .fab を読まない）、中心対称、HKLF 4 で、Fc² = k²|F + A + iB|² を精密化し、.lst・標準出力・.fcf・差フーリエ・.res を shelxl と同じにした。道具は `scripts/dev/probe_t3_abin.py`（`exp_*`: `errors`、`errors_ls`、`coverage`、`duplicates`、`layouts`、`terminators`、`phases`。出力は `out/t3/exp/`、git の外）。

### 1. 結論

- **部品**: A + iB を足すのは smtbx の最小二乗の `f_mask`（HKLF 4 の双晶なしは測定行の指数 1 つに足せば足りる。2 節）。takanawa の DW の補正（`dwcut`）がすでに同じ口を使っている（`delta`）ので、補正と足し合わせて 1 つの `f_mask` にする。行（微分）は DW と同じ `corrected_observable_grad`（F に A + iB を足してから 2Re(F\* ∂F)）。.fab の読みと類への写しは新しい `src/takanawa/abin.py`、類への写しは cctbx の `miller.array.map_to_asu`（複素数データの位相を動かす部品）。
- **shelxl の読み方で T-0 に無かったもの**（3 節）: .fab は Fortran の list-directed 読み（1 行 5 つの数、足りない行は次の行から取る、6 つめ以降は読まない）。**A + iB の類への写しは、類の「代表の指数」（.fcf が書く最大の (l, k, h)）に固定する**。代表の指数の反対（−h）の行は共役（h と −h が固有操作で結ばれる帯は、3 節の規則 (c)）。**B が 0 でない .fab は実物（COD 2023116、2023343。SQUEEZE の出力）にある**ので、この規則が要る。
- **LIST 6 と差フーリエの F0 は F0 + A（B は捨てる）**、Fo′² の割る数は |F + A + iB|²（4 節）。
- **範囲**: 受け付けるのは上の形、中心対称（原点が対称心）、HKLF 4、双晶なし。n1 が −1・0・1 以外、n2 ≥ 2 か整数でない、LATT < 0、HKLF 5、TWIN、BASF、SWAT、CGLS、HFIX 137・147（座標なしの CH3・OH）との組と、U が DW の下限より下の原子があるときはエラー。EXTI は受け付ける（合成で L.S. 0 と 8 が合った）。
- **COD**: 5 件の .fab はすべて SQUEEZE の出力で、L.S. 0 は 5 件とも shelxl と合う（調整用 3 件、確かめ用 2 件）。L.S. 3 は 4 件が合い、**2023116 だけ N2・N3 の U が shelxl と 0.001〜0.002 ずれる**（7 節の 1。説明が付かなかった。直しの後は、測った差を縛りにして、.lst・.fcf・Most Disagreeable の表・差フーリエも比べる。9 節）。
- **レビューの後の直し**（9 節）: U が DW の下限より下の原子と ABIN の組はエラーにした（比べていない）。**B ≠ 0 で h と −h が固有操作で結ばれる帯（P2₁/c・C2/c の h0l など）は、行が代表の指数 r にあれば共役、−r にあれば行そのまま**に直した（前の版は「どの指数でも共役」で、行を −r に書くと shelxl と合わなかった）。B ≠ 0 は 8 つの群 × 行の指数 4 通りで shelxl と合う（**2026-12-22 の注**: このうち 6 つの群の入力はモデルに f″ の原子が無く、共役を逆にしても Fc² が変わらない入力だった。f″ をモデルと `.fab` の両方に入れて比べ直すと、4 つ以上の指数の帯などで下の規則が shelxl と違った。「ABIN と HKLF 5」の 3 節で規則を決め直し、実装を直した）。
- 大きい変更なので、レビュー（Opus、high）が要る。

### 2. 部品の選び方

- **smtbx の `f_mask`** は `least_squares.py:55-90`。C++ の `accumulate_reflection_chunk` が、反射 `i` の複素数 `f_mask[i]` を測定行の指数の F に足してから |F|² を取る（T-0 の 2 節）。HKLF 4 の双晶なしでは、1 反射に 1 つの指数しか無いので、これで足りる（双晶・HKLF 5 は成分の指数に足せないので、この step の外）。takanawa の今の道（`refine.py` の `StableLeastSquares.build_up` が DW の `delta` を `f_mask` に入れ、`normal_eqns.corrected_observable_grad` が `f = f_calc + delta[row]` で微分を作り直す）に ABIN の A + iB を足すだけで済む。**自前の行は新しく作らない**。
- **BLAS-3 の行**: `data_normal_equations` の `accumulate` は、ブロックの `delta`（DW の差か A + iB。両方ある入力は止める）と列の補正（DW だけ）を作る。EXTI の連鎖律は `abs(f_calc + delta)²` で、SWAT の `swat_gradient` と同じ道。fork の経路（`fork_blocks`）は `abin_f` を閉じ込めた関数をそのまま分けるので、変更は無い（COD 2023116 の `-t1` と `-t4` が同じ結果、試験にした）。
- **F が要る所**: .fcf（LIST 4・6）、差フーリエ、`Most Disagreeable`、`wR2`、WGHT の提案は、`ls.fc_sq`（smtbx が `f_mask` を足したもの）か `fourier_data.structure_factors`（構造に `_takanawa_abin` を付けて A + iB を足す）で F を作る。この 2 つ以外に F を作る所は `torsion.py`（座標なしの CH3・OH の差フーリエ。A + iB を足すか確かめていないので、ABIN との組はエラー）と `absolute_structure.py`（非中心対称のみ）。
- **cctbx の部品**: `miller.array.map_to_asu()` は複素数のデータを asu に動かすとき位相（`exp(−2πi h·t)`）を掛ける。中心対称の 16 の群（原点が対称心の P-1、P2₁/c、C2/c、R-3:H、I4₁/a:2、Fddd:2、Pbca、P4₂/n:2、I4/m、Ia-3d。原点が対称心でない I4₁/a:1、P4/n:1 も）で、cctbx の構造因子の直接の和と比べて 5e-13 まで合う（`probe_t3_abin.py phases`。系統消滅の指数は直接の和が不定なので除く）。単体試験は 10 の群（`test_a_line_at_any_index_of_a_class_gives_the_true_factor_at_every_index_of_it`）。
- **使わなかった**: `sym_equiv_indices` で自前に類を数える形（`map_to_asu` で足りた）。

### 3. 確かめた shelxl の振る舞い（T-0 の 3.9 に無かったもの）

実験は `probe_t3_abin.py` の `exp_errors`、`exp_errors_ls`、`exp_coverage`、`exp_duplicates`、`exp_layouts`、`exp_terminators`。合成は P2₁/c の 7 原子（5 つがモデル、2 つが .fab）、`-t1`。

**.fab の読み**（自由書式。`3I5,2F10.2`、`3I4,2F8.2`、`3I4,2F10.4`、空白区切りは同じ。これらと、タブ・コンマ区切り・CRLF・`1.0E+02` と `1.0D2`・整数の指数を `1.0` と書いたもの・先頭と途中の空行・`0 0 0` の無いもの・`0 0 0` だけで数の足りない終わりは同じに読む）:

- 1 行 5 つの数を **list-directed の read** で取る。1 行が 4 つの数なら、5 つめを次の行の最初の数から取り、**その行の残りは捨てる**（4 つの行の次の 1 行が読まれず、その類が足りないと shelxl が言った）。6 つ以上ある行は 5 つめまでで、余りは読まない（余りが語でもよい）。ファイルの終わりが 1 つの read の途中なら、そこで読みを止める（3 つの数の `0 0 0` で終わる、2・3・4 つの数の最後の行で終わるファイルは、どれもそのまま走った）。
- **`0 0 0` の行**（h = k = l = 0、A と B は何でも）で読みを止める。**そのあとの行は読まない**（COD の .fab には PLATON の SQUEEZE の報告の行が付いている）。
- 数でない語（`abc`）と、桁のつながった固定書式（`-1234.56-5678.12`）では shelxl が落ちる（終了コード 127、.lst と .res が空、標準出力は `Data:` の行までで切れる）。takanawa は ` ** name.fab line n: 'x' is not a number **`（takanawa の文言。shelxl のものは無い）で止める。整数でない指数（`1.5`）は shelxl が受け付けて何と読むか分からなかったので、エラーにした。
- **同じ類の行が 2 つ以上あるとき、最後の行が効く**（同じ指数の 2 行も、同じ類の別の指数の 2 行も。`exp_duplicates`: 悪い行を前に置くと wR2 0.0009、後ろに置くと 0.0703）。

**止まり**（`exp_errors`、`exp_errors_ls`、`exp_coverage`）:

- `name.fab` が無い: 標準出力は `Systematic absence violations:` の行、空行、` ** CANNOT OPEN FILE name.fab **`、空行で終わる（終わりの枠もない）。name.lst は「Unit-cell contents」の表で終わる（エラーの行はない。原子の表も `Final Structure Factor Calculation` もない）。name.res と name.fcf は空にする。
- 類が足りない: **データが使う類**（併合した unique）にだけ .fab の行が要る。系統消滅の類、SHEL と OMIT の 2θ の外の類、`OMIT h k l` が除いた類は要らない（`exp_coverage`）。足りない類の数 n を ` ** TERMINATED BECAUSE n PARTIAL STRUCTURE FACTORS MISSING **` に書き、その前に最初の 20 の類を ` No partial structure factors A and B for reflection%4d%4d%4d`（.fcf の順、l, k, h の昇順。指数は代表の指数）で書く（n が 20 より小さければ n 本）。
  - 標準出力: `Systematic absence violations:` の行のすぐ後に 20 行、空行、エラー、空行、（shelxl の `Please cite` の段落）、枠。
  - name.lst: **L.S. 0** は原子の表、`Final Structure Factor Calculation for …`、`Total number of l.s. parameters = …` の行のあとに 20 行、空行、エラー、空行 3 つ、`Time profile in seconds`（全部 0）、枠。**L.S. ≥ 1** は ` Least-squares cycle   1   Maximum vector length = …` の行のあとに 20 行、以下同じ。
  - **name.res は .res の形で書く**（入力の原子を .res の書式で。WGHT と FVAR を原子の前に、`HKLF 4` の行まで。END はない）。name.fcf は空にする。
- 空の .fab、`0 0 0` だけの .fab も、足りない類の数は全部（563）。

**位相と B**（`exp_*` ではなく COD 2023116・2023343 と合成の P2₁/c で）:

- 中心対称の合成の .fab は、原点が対称心なら B = 0 で、.fab の行をどの同値な指数に書いても同じ（T-0）。**COD の SQUEEZE の .fab は B が 0 でない**（2023116 は 7804 行のほとんど、|B| の最大 8.7。2023343 は 8065 行、最大 0.47。2023248・2023273 の B は 0.00）。B の位相の規則は shelxl に合わせた（下）。
- **規則**（2 つの段。読むと逆に見えるが逆ではない: **行 → 代表の指数では共役あり、代表 → データの指数では共役なし**）。類の代表の指数 r（`reflections.representative`、.fcf が書く最大の (l, k, h)）で A + iB を決める。(a) 行の指数が r から群の**固有の操作（回転と螺旋。det +1）**で動くなら、行の値に並進の位相を掛けたもの、(b) 行の指数が −r から動くなら（−1 を含む操作）、行の値の**複素共役**に位相を掛けたもの。**群の反転も共役**にする（群の反転は F(−h) = F(h)（原点が対称心の構造）だが、A + iB には Friedel の則 A(−h) + iB(−h) = A − iB を使う）。(c) **h と −h が固有の操作（回転と螺旋）で結ばれる類**（反転を除いた群の中心対称の帯。P2₁/c と C2/c の h0l、Pbca・I4₁/a・Fddd・P4₂/n の hk0 など。帯の指数は 2 つか 4 つ）は、行から r へ着く操作が 2 つある（固有操作と、反転を含む操作）。**shelxl が後に当てる方が効く**と見える（試験は 3 つの実験に合う）: 行が r にあれば**共役**（反転を含む操作）、行が −r にあれば**行そのまま**（固有操作。位相は並進から）、帯の中のほかの指数（2 つの帯に無い、4 つの帯のとき）は共役。（前の版は「帯ではどの指数に書いても共役」で、合成の P2₁/c で B ≠ 0 の h0l の行を −r に書くと 44 反射が shelxl と合わなかった。T-3 直しの M3 で直した。9 節。**この (c) の「帯の中のほかの指数は共役」は、4 つ以上の指数の帯で shelxl と違った。規則は「ABIN と HKLF 5」の 3 節の「書かれた SYMM の最後の操作」に置き換えた（2 つの指数の帯の結果は同じ）。**）
  - COD 2023116（R-3 の六方軸、B ≠ 0）で、この規則の前は 1053 行の Fc² が最大 11.9σ ずれ、後は全部合った（LIST 4 と 6、差フーリエとピーク）。
  - 反射のデータの指数 h（cctbx の asu）での A + iB は、r のものを群の操作（**反転は共役なし**。F と同じ）で h に動かしたもの（`PartialFactors.at`）。F(h) が r の F と位相だけ違うので、|F(h) + A + iB(h)| = |F(r) + A + iB(r)|。
- **LIST 6 と差フーリエの F0**（f″ = 0 の構造因子）は **F0 + A**（B は捨てる）。位相は 0 か 180°（shelxl の LIST 6 は、中心対称の群ではどの類も 0.0 か 180.0）。LIST 4 の Fc² と最小二乗の |F + A + iB|² には B を入れる。LIST 6 の Fo′² の割る数 |F|² は、最小二乗の Fc²（B 込み）。2023116（Br の f″ = 2.46）で .fcf の位相が 1709 行で合わなかったのが、これで全部合った。
- **L.S. > 0 の su**: n1・n2 がないので FVAR の列は増えない。共分散は A + iB を定数として組む（原子の su は shelxl と 1 % 以内、合成と COD の合う入力）。

**T-0 の「分からなかったこと」への答え**:

- 3（.fab に Friedel の対の両方があるとき）: **中心対称の群**では上の規則（反転は共役、最後の行が効く）。非中心対称はこの step の外（エラー）。
- 4（B の係数）: 中心対称では上のとおり。
- 5（.fab の書式の限界）: 列がくっつく固定書式は shelxl が落ちる（上）。タブ・CRLF・終わりの行の有無は上。
- 6（L.S. > 0 の su）: n1・n2 なしの単独で、上。n1・n2 ありはエラー。

### 4. 実装の形

- **`src/takanawa/abin.py`**（新）: `read(text)`（上の読み。整数でない指数と数でない語は `FabError`）、`PartialFactors(indices, values, crystal_symmetry)`（原点が対称心の群だけ。`at(indices)` と `missing(indices)`。持ち物は「反転を除いた群（`build_derived_acentric_group()`）の asu」の鍵と位相の表。代表の指数の類を `reflections.representative` で決め、その結果を指数の列ごとに 6 つまで覚える）。
- **`refine.py`**: `Refinement(abin=…)`。`abin_f` = データの指数での A + iB（複素数の配列）を `ls.abin_f` と `ls.f_mask` に入れる。DW の補正と ABIN の両方がある入力は `build_up` でも止める（M2 の後。和は作らない）。構造に `_takanawa_abin` を付ける。HKLF 5・TWIN との組は `NotImplementedError`。`_setup`（入力のとき、各サイクルの始め、最後の統計）で、U が DW の下限より下の原子（`_held`）があると `NotImplementedError`（「ABIN with an atom whose U is below the floor of the Debye-Waller exponent (N1) is not verified yet」。HKLF 5 と同じ出し方。M2）。
- **`normal_eqns.py`**: ブロックの `delta` は DW の差か A + iB（両方ある入力は止める。`delta is None` で今までの行）。TWIN・HKLF 5・SWAT・DW の補正との組は `_refuse_unsupported_corrections` が止める（行の道に ABIN の `delta` を足すのは、補正が無いときだけ）。
- **`fourier_data.py`**: `structure_factors` が F に A + iB を、F0 に A だけを足す（`_takanawa_abin` のある構造）。`fcf.py`・`fourier.py` は変更なし。
- **`job.py`**: `refine_files(fab_path=…)`。`.ins` のあと、`on_model` のあと（セルの内容の節のあと）で .fab を開く（無ければ `FabOpenStop`）、読み、データの類と比べ（足りなければ `AbinStop`: .res を .res の形で書き、`run` が name.lst と標準出力を上の形で書く）。`policy.abin_used(ins)`。
- **`shelx/policy.py`**: `NOT_YET` から ABIN を外し、`_check_abin`（`ABIN_NOT_YET` = SWAT・BASF・CGLS）。**`shelx/build.py` の `NOT_APPLIED` から ABIN を外した**（今は効かせる）。`build_iotbx.py` の `_IGNORED_BY_IOTBX` は iotbx が ABIN を無視することの表なので、ABIN も EXTI・SWAT と同じく残した（iotbx の道は開発用）。
- **開発用の道具**: `compare.compare`、`listing_check.run_both`、`listing_format_check.run_both`、`fourier_check.run`・`run_takanawa` に `fab_text`（name.fab の中身）。

### 5. 比べ合わせの結果（`-t1`、shelxl 2025/1）

**合成**（`tests/shelxl/test_abin.py`。7 原子のうち 5 つがモデル、2 つが .fab、データは全部。統計・su・.fcf（LIST 4・6）・.lst の節と行・Most Disagreeable の表・差フーリエとピーク。「確かめた」は L.S. 0 と 8 の両方。ただし**組の表（DFIX から EXTI まで）の L.S. 8 は統計とパラメータだけ**（.fcf・.lst・表は L.S. 0 だけ。`test_the_commands_that_go_with_abin_agree_with_shelxl` の `check=ls == 0`）。表の行ごとに範囲が違う）:

| 入力 | 結果 |
|---|---|
| P2₁/c（seed 7）、`ABIN`、LIST 6、FMAP 2・PLAN 20、L.S. 0・8 | 合う（全部） |
| `ABIN 1`、`ABIN 1 1`、`ABIN -1`、`ABIN 1 0`、`ABIN 1 -1`（L.S. 4）、`ABIN 0`（L.S. 0、.fab 無し） | `ABIN` と同じ結果、shelxl と合う |
| .fab の書式 4 つ（3I5,2F10.2・3I4,2F8.2・3I4,2F10.4・自由書式）、余分な類、空行、`0 0 0` 無し、`0 0 0` に数と SQUEEZE の報告が付く、タブと CRLF | 合う |
| 同じ類の 2 行（同じ指数の 2 行・同じ類の別の指数の 2 行）の順 3 通り | 最後の行が効く（shelxl と合う） |
| 6 つの群（P2₁/c・P-1・C2/c・R-3:H・Pbca・I4₁/a:2）× 行の指数 4 通り（asu・反対・代表・ランダムな同値）、L.S. 0（LIST 4、ノイズなし） | 合う（wR2 0.000） |
| 6 つの群（P-1・C2/c・R-3:H・Pbca・I4₁/a:2・Fddd:2）、L.S. 0・8（LIST 6、ノイズあり） | 合う（I と F の格子は .fcf の symmetry の行の書き方の差だけ。ABIN の差ではない） |
| B ≠ 0（seed 11、除いた原子に f″）、P2₁/c、L.S. 0・8（行は asu の指数） | 合う（h0l は共役、7 節の 2） |
| B ≠ 0（seed 11）、8 つの群（P2₁/c・C2/c・R-3:H・P-1・Pbca・I4₁/a:2・Fddd:2・P4₂/n:2）× 行の指数 4 通り（asu・反対・代表・ランダムな同値）、L.S. 0（LIST 6、.fcf と .lst も） | 合う（9 節。規則 (c) の直しの後。I・F の格子は .fcf の symmetry の行の書き方の差だけ） |
| f″ のある S がモデルにある、P2₁/c、LIST 6、FMAP、L.S. 0・8 | 合う |
| DFIX・SADI・DANG、ANIS + SIMU・DELU・RIGU・ISOR、PART と自由変数の占有率、SHEL・OMIT h k l・OMIT s、DAMP、HKLF s、MERG 3、WGHT、EXTI 0.03（L.S. 0・8） | 合う |
| HFIX（座標のない riding H。COD 2023248 から H と AFIX を外したもの）、L.S. 0・3 | 合う（H の座標は 5 桁めの表示の境のみ） |
| 止まり: .fab 無し、空、20 %、3 類、`0 0 0` だけ（L.S. 0・3） | 標準出力・.lst の行・エラー・.res（入力の写し。`created by` の行だけ違う）・.fcf（空）が shelxl と同じ |
| 止まりの数え方: SHEL、OMIT h k l、OMIT の 2θ で外れる類には行が要らない。10 類足りなければ 10 | shelxl と同じ |

**COD**（`tests/data/cod/abin/`、`-m slow`。.res の最後の値で、FVAR はそのまま。LIST 6、FMAP 2、PLAN 20 を足す。`L.S. n 0 m` は `L.S. n` に書き直す）:

| COD | 空間群 | 使い方 | L.S. 0 | L.S. 3 |
|---|---|---|---|---|
| 2023248 | P-1 | 調整用 | 合う | 合う |
| 2023273 | P-1 | 調整用 | 合う | 合う |
| 2023116 | R-3:H（B ≠ 0） | 調整用 | 合う（.fcf・差フーリエ・Q ピークも） | **N2・N3 の U が 0.001〜0.002 ずれる**（7 節の 1） |
| 2023029 | P2₁/c | **確かめ用** | 合う（Q の 16 番めと 17 番めの弱いピークが入れ替わる） | 合う（同じ） |
| 2023343 | I2/a（B ≠ 0） | **確かめ用** | 合う（.fcf の symmetry の行の 1 つの書き方） | 合う（同じ） |

- 確かめ用の 2 件では、規則や許しを直していない。
- 2023029 の弱いピーク（0.53 e/Å³、位置が 0.1 Å）は、shelxl 自身の .fcf の地図なら takanawa のピークの一覧と合う（D-51 の形）。
- 2023343 の .fcf の `symmetry` は、`SYMM 0.5-X,+Y,-Z` と I 格子の和 `-x+1, y+1/2, -z+1/2` を shelxl は `-x+1`、takanawa は `-x` と書く（ABIN と関係ない。HKLF 4 の I2/a でも同じ）。
- fork の経路: 2023116 を `-t1` と `-t4`（反射 × パラメータが 300 万で、ブロックは 4 つ）で L.S. 2 まで回して、R1・wR2・GooF が同じ、原子の座標が 2e-6 以内で同じ（`test_the_forked_blocks_give_the_same_result_with_abin`）。

### 6. 受け付ける組とエラーにする組

- **受け付ける**: `ABIN`、`ABIN ±1`、`ABIN 1 n2`（n2 ≤ 1 の整数）、`ABIN 0`（.fab を読まない）、`ABIN 0 n2`（同）。LATT > 0（原点が対称心）、HKLF 4。AFIX・HFIX（座標のあるもの、座標のない 13・23・43 など。座標のない 137・147 は下）、DFIX・DANG・SADI・SIMU・DELU・RIGU・ISOR・FLAT、PART と占有率の自由変数、SHEL、OMIT h k l、OMIT の 2θ と s、HKLF の s、MERG 3、DAMP、WGHT、EXTI。
- **エラーにする**（takanawa の文言、`policy`）: `ABIN n1` の n1 が −1・0・1 以外、`ABIN n1 n2` の n2 ≥ 2 か整数でない、数でない語、3 つ以上の数、2 つの ABIN、LATT < 0、HKLF 5、TWIN、BASF、SWAT、CGLS。`job`: 中心対称でない群、座標のない CH3・OH（HFIX 137・147。差フーリエで回転角を決めるとき A + iB を足すか確かめていない）。`refine`（`_setup`）: **U が DW の下限より下の原子（`dwcut` の補正）があるとき**（補正の差と A + iB を一緒に F に足す形を shelxl と比べていない。入力にあるとき、サイクルで下がったときのどちらも。M2）。下の層（`normal_eqns._refuse_unsupported_corrections`）は ABIN と SWAT・DW の補正・双晶成分の組を止める。`abin`: 原点が対称心でない中心対称の群（LATT > 0 では起きない）、数でない・整数でない行。
- **SWAT**: ABIN と一緒に L.S. 0 は shelxl と合った（blank 行の差だけ）が、L.S. > 0 は SWAT の g・U が決まるデータ（SWAT で作ったデータ）で比べていない（`SWAT 0.8 5` の g が精密化の途中で 1 を超えて止まった）ので、エラーのまま。
- ABIN と EXTI の組は、合成の P2₁/c の L.S. 0 と 8 で .fcf（LIST 6）と差フーリエまで合った。HKLF 4 の EXTI の既存の規則（`policy._check_extinction`）はそのまま効く。

### 7. わからなかったこと

1. **COD 2023116 の L.S. > 0**（`SIMU` の N2・N3）。.res の最後の値から回すと、takanawa の最初のサイクルで N3 の U22 が −0.53 su 動く（shelxl は全部 0.04 su 以内で、そこが収束した点）。L.S. 3 でも 12 でも、takanawa は 0.1497 で止まり、shelxl は 0.1513（shelxl の N2 U22 は 0.09621、takanawa は 0.09714。su は 1e-3 ほど）。調べたこと: (a) ABIN なしの同じ入力は L.S. 12 で全部合う、(b) ABIN で SIMU を外すと合う、(c) A と B を 0 にすると合い、.fab を 0.25 倍・0.5 倍・0.75 倍にしても差は 5e-4 以下（0.25・0.5 倍は符号が逆。0.9 倍で 1.4e-3、1.0 倍で 1.6e-3、1.1 倍で 1.4e-3: **差は倍率に連続に増える**。9 節の 1）、(d) B だけを 0 にしても同じ差、(e) takanawa の微分は中心差分と合う（単体試験）。合成の L.S. 8 の結果も shelxl と合うが、合成はモデルと .fab で真の構造がそろって残差が雑音だけなので、shelxl の微分の形（A + iB を含む F で作るか）までは決めない。F だけで作る微分（A + iB なし）にしても N3 U22 は 0.14966 から 0.14972 で、shelxl の 0.15126 に寄らなかった（9 節の 1）、(f) 2023116 での微分の数値の確かめは、ABIN の有無によらず同じ列（113〜125）が合わないので使えなかった、(g) restraint の重みを 0.92 倍にすると N3 U22 は近づくが N2 U22 の行き過ぎ（rms 0.00027 より小さくならない）。(h) .fab を 0.75 倍・0.9 倍・1.0 倍・1.1 倍にしたときの N3 の U22 − N2 の U22 は、shelxl が 9.90σ、10.79σ、11.01σ、10.84σ、takanawa が 9.90σ、10.39σ、10.50σ、10.42σ（σ は SIMU の 0.005）。**9 節の 1 で、前の見立て（SIMU の偏差が 10σ を超えると shelxl の restraint の引きが弱くなる）を、σ を 0.002〜0.02 に振った 12 点と、ABIN なしの入力（N1–N3 の SIMU、Br1–Br2 の SIMU）で確かめた。偏差が 10σ をまたいでも差は急に出入りせず、ABIN なしでは偏差が 12σ に達しても収束した点では shelxl と合う（L.S. 3 の途中だけ差が出る入力はある）。この差は ABIN の入力にだけ収束した点で見え、原因は分からない**。試験は、測った差に少し余裕を足した縛り（N3 の x が 1.5e-5、N2・N3 の U が 2.1e-3、GooF と wR2 が最後の 1 桁、.lst の R1、.fcf の Fc²、Most Disagreeable の表の Fc²）の下で、.lst・.fcf・表・差フーリエまで比べる。その差は ABIN が使う入力にだけ見えた既知の差として残す。
2. **h と −h が固有の操作（回転と螺旋）で結ばれる帯**（P2₁/c と C2/c の h0l、Pbca・I4₁/a・Fddd・P4₂/n の hk0 など）の共役は、合成の B ≠ 0（8 つの群 × 行の指数 4 通り、L.S. 0、9 節）で確かめた。実物では、B ≠ 0 の 2023343（I2/a）の h0l が L.S. 0 で合う（行の指数が r か −r かは調べていない）。**COD 2023029（P2₁/c）は B が 0.00 に見えるので、共役の規則は見分けられず、「矛盾しない」までしか言えない**。2023343 の 0k0 は、2 回軸が b なので帯でなく（帯は k = 0 の h0l だけ）、映進面で −h に移るふつうの類（規則 (a)・(b)）。ほかの帯（P2、P2/m の帯、立方）は比べていない。
3. **shelxl が整数でない指数（`1.5`）をどう読むか**（受け付けて走った）。takanawa はエラー。
4. **座標のない CH3・OH（HFIX 137・147）と ABIN**: 差フーリエで回転角を決めるとき shelxl が A + iB を足すかは確かめていない（エラー）。
5. **非中心対称の ABIN**、**n1・n2**、**HKLF 5・TWIN との組**、**CGLS**、**SWAT の L.S. > 0** は、この step の外。
6. **LATT < 0 で SYMM に反転がある入力**（原点が対称心でない群を含む）は、LATT で止めた。shelxl が Friedel を併合するか、A + iB の位相をどう扱うかは確かめていない。
7. 同じ入力の L.S. 3 の COD 2023116 の `.fcf` の `_shelx_F_calc_maximum` は 1090.77（shelxl）と 1090.81（takanawa）。1 の差の影響で、試験は 0.05 までの差を許す（直しで 0.1 から締めた）。
8. （記録だけ）Fortran の list-directed 読みでは、`1,,3` の空の値（null）は「その変数を変えない」、`/` は記録の終わりになる。takanawa の `_SEPARATORS = [\s,]+` は連続のコンマを 1 つにまとめ、`/` を数でない語として止めるので、この 2 つは shelxl と読み方が違いうる。実物の .fab には出ない（SQUEEZE の出力は空白区切り）。
9. （記録だけ）`abin.PartialFactors` が `FabError`（原点が対称心でない群）を出すと、job では汎用の `Stop` になり、ほかの断り（`policy.Refused`）と出方が違う。LATT > 0 では起きないので実害は無い。

### 8. 試験と Actions

コードの最後の変更は `86511a37`（`abin.py` の docstring だけ。その前の `35a53a44` までが動くコード）。そのあとは findings。

- **新しい試験**: `tests/unit/test_abin_factors.py` 48 本（.fab の読み、10 の群の類への写し、共役と帯の規則、最後の行、足りない類、政策、A + iB を足した行の中心差分、止まり、精密化の戻り、差フーリエ）、`tests/shelxl/test_abin.py` 95 本（既定 49 本、slow 46 本。COD は 5 件 × L.S. 0・3、fork の `-t4`、HFIX の riding H、合成の群と組）。`tests/unit/test_twst_selection.py` は `ABIN` が `NOT_YET` にないことに直した（基準は緩めていない）。
- **単体**（`tests/unit`）: **3960 passed**（T-2 の 3912 から 48 増）。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、`35a53a44` で）: **6138 passed、27 skipped、2 xfailed、938 deselected（slow）、0 failed**（1 時間 10 分 55 秒。T-2 の 6041 passed から 97 増）。
- **slow の全部**（`-m slow`、`86511a37` で）: **914 passed、8 skipped、16 xfailed、0 failed**（49 分 10 秒。T-2 の 867 passed から 47 増）。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t3-abin`）: run **47720911817**（コミット `bfb3d8f7`）で unit (ubuntu-latest) **success**、unit (windows-latest) **success**。
- 途中で直したこと: 単体の試験の名前が `tests/shelxl/test_abin.py` と同じで集めきれなかった（`test_abin_factors.py` に替えた）、2023029 の弱い Q ピーク（比べ合わせの 1 本の組合せの入れ替わり）を他の入力と同じ形（高さと順位で縛る）で受け付けた。

### 9. T-3 直し（レビューの後。Opus 5.5、high、M1〜M3、L1〜L8）

2026-12-07。レビューの H（誤った結果）は無かった。直したこと、増やした比べ合わせ、2023116 の差を決める実験（shelxl は `-t1`、1 回 6 秒ほどで、実験は合わせて 32 回。見積もりの 10 回程度より多いが、1 回が短いので広げた）。

**9.1 M1: 2023116 の L.S. 3 の縛り**。前は `check=False` で、.lst・.fcf・Most Disagreeable の表を比べず（比べるのは `compare` と地図だけ）、縛りは x が 2.1e-3（a = 36.3261 Å で 0.076 Å）、wR2 が 1.1e-3（4 桁の印字の 11 末桁）で、報告の「.fcf を 0.2σ に上限を付けて受け付ける」とも食い違っていた。今は `check=True` で全部比べ、測った差に少し余裕を足した縛りだけを許す（`KNOWN_116`）:

| 項目 | shelxl | takanawa | 差 | 縛り | Å・単位で |
|---|---|---|---|---|---|
| N3 x（分率） | 0.740141 | 0.740151 | 1.0e-5 | **1.5e-5** | 0.00036 Å → 縛り 0.00054 Å（前は 0.076 Å） |
| N2・N3 の U（U22 が最大、N3 U22 0.15126 と 0.14966） | | | 1.6e-3 | 2.1e-3（前と同じ） | Å² |
| GooF | 1.031 | 1.032 | 1 桁 | 1.1e-3 | |
| wR2 | 0.0974 | 0.0975 | 1 桁 | **1.1e-4** | `compare` の印字の帯の中なので、使われない上限（前は 1.1e-3） |
| R1(Fo>4σ) | 0.0397 | 0.0397 | 0 | （外した。前は 1.1e-4） | |
| name.lst の `R1 = … for 7804 unique reflections after merging for Fourier` | 0.0563 | 0.0564 | 1e-4 | 1.1e-4 | |
| name.fcf の Fc² | | | 許しの外で最大 0.107σ（72 行） | 0.12σ（前は 0.2σ で、使われていなかった） | |
| name.fcf の F_calc maximum | 1090.77 | 1090.81 | 0.04 | 0.05（前は 0.1） | |
| Most Disagreeable の表（50 行）の Fc² | 3384.41 と 687.31 | 3406.24 と 682.87 | 0.65 %（2 行） | 0.7 % | |

Fo²・σ・位相・差フーリエ・Q ピーク・.lst の節と書式は、縛りなしで合う。N3 の x 以外の x は縛りなし（`compare` の許しの中）。縛りの値は `tests/shelxl/test_abin.py` の `KNOWN_116` にある。

**9.2 M2: DW の補正と ABIN の組**。U が DW の下限より下の原子（`_held`）があると、補正の差と A + iB を一緒に `f_mask` に足す道（`delta + abin_f`）に入るが、shelxl と比べていない。**HKLF 5 と同じ形で、`Refinement._setup` で `NotImplementedError`**（`ABIN with an atom whose U is below the floor of the Debye-Waller exponent (N1) is not verified yet`）。`_setup` は入力のとき、各サイクルの始め、最後の統計の前に走るので、サイクルで U が下がった原子もそこで止まる。`build_up` の `delta + abin_f` は消して、同じ組を `NotImplementedError` にした（`ls.dw_correction` が入っていれば）。単体の試験（`test_an_atom_whose_u_is_below_the_floor_of_the_debye_waller_exponent_is_refused_with_abin`）: U = −0.2 の原子の入力、`job.run` の標準出力の ` ** NotImplementedError: … **`、ABIN なしの同じ原子は走る、`_held` を入れた後の `_setup`。**L5**: `normal_eqns._refuse_unsupported_corrections` に ABIN と SWAT、ABIN と DW の補正の組の守りを足した（試験 `test_the_rows_refuse_the_corrections_that_were_not_compared_with_abin`）。

**9.3 M3: B ≠ 0 で、行の指数をどう書いてもよいか**。合成（seed 11、除いた S 原子に f″ = 0.8、行は書いた指数での真の A + iB）で、行の指数（asu・反対・代表・ランダムな同値）× 群を L.S. 0 で、統計・.fcf（LIST 6）・.lst まで比べた（`test_b_different_from_zero_at_any_index_of_the_class_agrees_with_shelxl`、slow）。

| 群（d ≥ 1.1 Å の反射の数） | 帯（h と −h が固有操作で結ばれる指数）の反射の数（帯の指数の数） | asu | 反対 | 代表 | ランダム |
|---|---|---|---|---|---|
| P2₁/c（427） | h0l、54 反射（2 つ） | 合う | **前は 44 反射が合わない** → 直して合う | 合う | **前は合わない** → 合う |
| C2/c（479） | h0l、40 反射（2 つ） | 合う | **前は合わない** → 合う | 合う | **前は合わない** → 合う |
| R-3:H（239） | 無い | 合う | 合う | 合う | 合う |
| P-1（1909） | 無い | 合う | 合う | 合う | 合う |
| Pbca（477） | 14 反射（2 つ）と 91 反射（4 つ） | 合う | 合う | 合う | 合う |
| I4₁/a:2（240） | 15 反射（4 つ） | 合う | 合う | 合う | 合う |
| Fddd:2（122） | 7 反射（2 つ）と 20 反射（4 つ） | 合う | 合う | 合う | 合う |
| P4₂/n:2（482） | 30 反射（4 つ） | 合う | 合う | 合う | 合う |

（直す前の合う・合わないは、直す前の実装で P2₁/c・C2/c・R-3:H を回した結果。ほかの 5 群は直した後に初めて回した。I・F の格子は .fcf の symmetry の行の書き方の差だけ許す。）

**合わなかった原因（仮説は 1 つで済んだ）**: 帯の類では、行の指数が代表 r なら shelxl は行の**共役**を使い、行が −r なら行を**そのまま**使う。前の実装は「帯ではどの指数でも共役」で、行を −r に書くと合わない（P2₁/c の h0l、44 反射、Fc² の差は最大 8σ）。合成の B ≠ 0 では −r の行の値は F_omit(−r) = F_omit(r) で、shelxl はそれをそのまま r の値にしている（r に着く操作が 2 つあり、固有操作の方を後に当てているように見える）。`PartialFactors.__init__` で、帯の類（反転を除いた群の類が h と −h で同じ）の行が −r の指数にあれば、共役にせず行の値に位相を掛けて表に入れるようにした。帯の中のほかの指数（4 つの帯の r・−r 以外）は共役のままで、ランダムの行がそこにある反射（Pbca 49、I4₁/a:2 9、Fddd:2 9、P4₂/n:2 17）も合う。実物（2023343 の I2/a、2023116 の R-3:H）も L.S. 0・3 で合ったまま。単体の試験 `test_a_class_whose_proper_operations_carry_h_to_minus_h_takes_the_conjugate_of_a_line_at_its_representative_only` を直した。

**範囲**: 確かめたのは上の 8 つの群と、実物の R-3:H・I2/a・P-1・P2₁/c（B = 0.00）。立方、六方の P6₃/m などの帯、4 つより大きい帯は比べていない（spec の「どの指数でもよい」は、B = 0 ならどの中心対称の群でも、B ≠ 0 なら上の 8 つの群で確かめた、と書く）。

**9.3 の比べ直し（2026-12-22、issue #9 の 2 つめの直し）**: 上の表の入力は、**R-3:H・P-1・Pbca・I4₁/a:2・Fddd:2・P4₂/n:2 では、モデルに S が無く（S は `.fab` の側だけ）、F が実数で、共役を逆にしても Fc² が 0.000σ しか変わらなかった**。この 6 つの群の「合う」は、B ≠ 0 の規則の確かめになっていなかった（P2₁/c と C2/c は S が両側にあり、最大 3.4σ で見分けられた。C2/c の「B ≠ 0 で確かめた」はそのまま本当）。f″ を両側に入れた入力（S の f″ 3、共役を逆にすると Fc² が 30〜86σ 変わる）で 8 つの群 + P6₃/m・Pa-3 を L.S. 0 で比べ直した（HKLF 4、行の指数は asu・反対・代表・ランダム）: **前の規則は Pbca・I4₁/a:2・Fddd:2・P4₂/n:2・P6₃/m・Pa-3 で shelxl と合わなかった**（52 本の試験のうち 26 本）。規則を決め直し（「ABIN と HKLF 5」の 3 節）、52 本が合う。P2₁/c・C2/c・R-3:H・P-1 は前の規則でも合う。

**9.4 2023116 の L.S. > 0 の差（7 節の 1）を決める実験**。前の見立て（SIMU の偏差が 10σ を超えると shelxl の restraint の引きが弱くなる）を 3 つの実験で確かめた。どれも 2023116 の .res の最後の値、L.S. 3（または 12）、`ABIN` あり（実験 2 は無し）、`compare` で比べる。

1. **N2–N3 の SIMU の σ を振る**（`SIMU 0.01 σ 2 N1 N2 N3`、.fab は 1.0 倍。偏差は N3 の U22 − N2 の U22 を σ で割ったもの）:

| σ（st） | shelxl の偏差 | takanawa の偏差 | N3 U22 の差（shelxl − takanawa） | 合わない項目 |
|---|---|---|---|---|
| 0.002 | 14.70σ | 7.85σ | 0.00554 | 49 |
| 0.003 | 11.43σ | 9.20σ | 0.00282 | 33 |
| 0.004 | 10.995σ | 10.05σ | 0.00190 | 19 |
| 0.0045 | 10.998σ | 10.32σ | 0.00173 | 14 |
| 0.005（前と同じ） | 11.010σ | 10.50σ | 0.00160 | 7 |
| 0.0053 | 11.004σ | 10.58σ | 0.00152 | 6 |
| 0.0056 | 10.996σ | 10.62σ | 0.00148 | 5 |
| 0.0058 | 10.998σ | 10.64σ | 0.00149 | 6 |
| 0.006 | 10.988σ | 10.65σ | 0.00148 | 5 |
| 0.008 | 10.52σ | 10.39σ | 0.00085 | 4 |
| 0.012 | 9.13σ | 9.11σ | 0.00020 | 3 |
| 0.020 | 6.73σ | 6.73σ | −0.00004 | 1 |

**shelxl の偏差は σ が 0.004〜0.006 の間 11.0σ に張り付き**（takanawa は 10.05〜10.65σ で、σ とともに上がる）、σ が小さいほど差が大きく、σ が大きく（偏差が 10σ を下回る 0.012 以上）なると消える。差は偏差が 10σ をまたぐところ（σ = 0.008〜0.012）で急に出入りせず、滑らかに減る。**.fab の倍率でも同じ**（σ = 0.005 の固定、偏差と差）:

| .fab の倍率 | shelxl の偏差 | takanawa の偏差 | N3 U22 の差 | N2 U22 の差 | 合わない項目 |
|---|---|---|---|---|---|
| 0.25 | 7.16σ | 7.22σ | −0.00048 | −0.00015 | 4 |
| 0.5 | 8.52σ | 8.57σ | −0.00030 | −0.00010 | 2 |
| 0.75 | 10.03σ | 9.91σ | 0.00028 | −0.00033 | 3 |
| 0.9 | 10.84σ | 10.39σ | 0.00138 | −0.00084 | 7 |
| 1.0 | 11.01σ | 10.50σ | 0.00160 | −0.00092 | 7 |
| 1.1 | 10.86σ | 10.42σ | 0.00139 | −0.00084 | 6 |

（前の記録の「0.75 倍で合う」は、偏差が同じ 9.9σ だったことで、`compare` の許しを超える項目は 3 つある。差は 3e-4 以下。）

2. **ABIN なしで偏差が 10σ を超える入力**。同じ .res から ABIN の行と .fab を外す。
   - 元の SIMU のまま（L.S. 3）: N2・N3 の U が 7e-4 以下ずれる（7 項目。L.S. 12 では全部合うと前の作業者が確かめた）。
   - `SIMU 0.01 σ 2.5 N1 N3`（N1–N3 は 2.30 Å、U22 の差 0.088。N1 N2 N3 の SIMU と入れ替え）: L.S. 3 は σ = 0.002 で shelxl が N3 − N1 の U22 を 23.3σ、takanawa が 5.7σ（233 項目が合わない）、σ = 0.003 で 12.5σ と 6.7σ（66）、σ = 0.004 で 8.8σ と 7.3σ（40）、σ = 0.005 で 7.61σ と 7.65σ（28、wR2 の帯の外）、σ = 0.01 で 7.61σ と 7.60σ（2）。**L.S. 12 では σ = 0.003（6.49σ）も 0.004（7.12σ）も、すべての項目が合う**。つまり ABIN なしの差は**収束していない途中のサイクル**（偏差が一時的に 10σ を超えるとき、shelxl の方が遅く下がる）だけで、収束した点には出ない。
   - `SIMU σ σ 14 BR1 BR2`（12 Å 離れた 2 つの Br。U33 の差 0.025 で偏差が大きく、データが決める）: **偏差が 12.3σ（U33、σ = 0.002）でも shelxl 12.335σ と takanawa 12.268σ（0.07σ の差）で、L.S. 3 も 12 も合う**。σ = 0.003（8.3σ）と 0.005（5.0σ）も合う。

   → **収束した点で偏差が 10σ を超えても、ABIN なしでは shelxl と takanawa は合う**。2023116 の差（L.S. 3 でも 12 でも出る）は、ABIN の入力にだけ見えた。ABIN と関係のない SIMU（既存）の差は、再現しなかった。

3. **shelxl の .lst を .fab の倍率 0.75・0.9・1.0 で行ごとに比べる**: 節・行の種類は同じで、新しい行（restraint の警告、`Disagreeable restraints` の見出しの変わり目など）は 0.9 倍にも 1.0 倍にも出ない。違うのは数値と、`Disagreeable restraints before cycle` に載る restraint の値だけ（N2–N3 の U22 は 0.75 倍で −0.0502、0.9 倍で −0.0542、サイクル 1 の前は −0.0551）。.lst に閾値の手がかりは無い。（レビューの案の 3、F だけで作る微分は、takanawa の `corrected_observable_grad` を `linearisation.grad_observable`（A + iB なし）に替えて 2023116 の L.S. 3 を回した: N3 U22 は 0.14966 から 0.14972 で、shelxl の 0.15126 に寄らない。**微分の形の差ではない**。）

**結論**: 閾値の差（10σ を超えると shelxl が引きを弱める）ではなく、ABIN の入力にだけ収束した点でも出る、restraint が強く張る（N3 の偏差が 11σ）ほど、A + iB が大きいほど増える差。原因は分からない（仮説: 微分に A + iB を入れない（外れ）、偏差の 10σ の閾値（外れ）、ABIN なしの SIMU の差（収束した点では出ない））。**takanawa の SIMU・restraint の振る舞いは変えていない**。2023116 の L.S. > 0 は、9.1 の縛りの下の既知の差として受け付ける。A + iB が入る行や restraint との組に由来するかもしれず、追うか（別の issue にするか）はオーケストレーターが決める。

**9.5 軽い直し**。L1: 7 節の 2 の「0k0」と「2023029 で確かめた」を直した（2 節）。L2: 3 節の規則に「行 → 代表は共役、代表 → データの指数は共役なし」を並べて書き、`PartialFactors` の docstring も同じに直した。L3: 7 節の 1 の (e)。L4・L6: 7 節の 8・9。L7: 5 節の表の頭に L.S. 8 の範囲の注。L8: 試験の名前 `…_in_six_groups`、止まりの数え方の試験の assert を「どちらにも TERMINATED が無い」に直した。L0: `fourier_data.structure_factors` は ABIN が無いと A + iB を足さない（出力は 1 ビットも変わらない）。

**9.6 試験と Actions（直しの後）**。コードの最後の変更は `82480973`（コメントだけ。動くコードは `a249a629`・`e13f6774` と `fourier_data.py` の L0 まで）。

- **新しい試験**: 単体 `test_abin_factors.py` に 2 本（U が DW の下限より下の原子と ABIN、ABIN と SWAT・DW の補正の下の層の守り）、帯の試験 1 本を直した。`tests/shelxl/test_abin.py` に slow の 32 本（B ≠ 0 × 8 つの群 × 行の指数 4 通り）。2023116 の L.S. 3 は `check=True` と `KNOWN_116` に替えた（本数は同じ）。基準を緩めた試験は無い（M1 は締めた）。
- **単体**（`tests/unit`）: **3962 passed**（3960 から 2 増）。
- **既定の全体**（`SHELXL_MEM=2g`、`pytest -q`、`82480973` で）: **6140 passed、27 skipped、2 xfailed、970 deselected（slow）、0 failed**（1 時間 9 分 16 秒）。
- **slow の全部**（`-m slow`、同じコミット）: **946 passed、8 skipped、16 xfailed、0 failed**（51 分 20 秒。914 から 32 増）。
- `tests/shelxl/test_abin.py`: 既定 49 本、slow 78 本。
- **GitHub Actions**（`workflow_dispatch`、`gh workflow run tests.yml --ref feat/t3-abin`）: run **47752729003**（コミット `5eda268f`、コードは `82480973` と同じ）で unit (ubuntu-latest) **success**、unit (windows-latest) **success**。

## ABIN と HKLF 5（issue #9 の 0.4.0 の 2 つめ）

2026-12-22。ブランチ `feat/abin-hklf5`（`feat/same-parts` から）。HKLF 5 のデータに `ABIN`（name.fab の A + iB）を使えるようにした。道具は `scripts/dev/probe_abin_hklf5.py`（`exp_*`。入力は `out/abin5/`、git の外）、試験は `tests/shelxl/test_abin_hklf5.py` と `tests/unit/test_abin_factors.py`（末尾の節）。`plan-0.4.0.md` の 1 の見立て（検査を外すだけで計算は合う）は、L.S. 0・15 の合成と COD で確かめられた。足りなかったのは次の 3 つ。(1) `.fab` に無い類を名指しで止める所が、行ごとの数え方（下の 2 節）、(2) 組の系統消滅の行が A + iB を取らないこと、(3) 中心対称の群で B ≠ 0 のとき、代表の指数の反対の指数にある行は共役を取ること（下の 3 節）。

### 1. 結論

- **式**: Fc² = k² Σ xₖ |F(hₖ) + A(hₖ) + iB(hₖ)|²。各行（成分も、観測も）が自分の指数の A + iB を取る。`ABIN` と `BASF` の組、`EXTI`、`TWST` との組も合う。TWIN との組は shelxl が `** ILLEGAL TWIN/HKLF COMBINATION **` で止めるのを、ABIN があっても同じ所（`.fab` を開く前）で止める。
- **C++ のカーネル（`native_rows`）でだけ動く**。HKLF 5 の行（成分の指数ごとの A + iB）はカーネルの `abin_lines` が作る。カーネルが無い環境（`scripts/build_native.sh` をしていない）では、反転双晶と ABIN の組の前例どおり、`Refinement` が `NotImplementedError("ABIN with a TWIN or HKLF 5 data needs takanawa's C++ kernel (scripts/build_native.sh)")` で止める（`job.run` の出力では ` ** NotImplementedError: … **`）。配る実行ファイルはカーネルを持つ。
- **`.fab` に無い類**（2 節）、**系統消滅の行**、**同じ類の行が 2 つ以上**（後が効く）、**中心対称で B ≠ 0**（3 節。4 つ以上の指数の帯、6 回軸、立方も。**規則を 3 節で決め直した。HKLF 4 にも違いがあり、直した**）を、shelxl と同じにした。
- 比べ合わせ（5 節）: 合成の 7 つの形、L.S. 0・15 とも shelxl と合う（極性の群は I-9 の差。4 節）。COD は 5 構造（6 入力）で一部を `.fab` に移し、L.S. 0・15 とも合う（2022814 の BASF の 1e-4 は ABIN なしでも同じ既知の差）。
- 変えた所: `policy.py`（`_check_abin` の HKLF 5 の検査と BASF の除外を外した。`HKLF5_ACCEPTED` に `ABIN`。HKLF 5 の TWIN は ABIN の検査から外した）、`job.py`（`ValueError` を TWIN のときだけにした。HKLF 5 の足りない類の数え方と名前。止まりの .res に BASF）、`refine.py`（`NotImplementedError` を「カーネルが無いとき」に替えた）、`native_rows.py`（`usable` の `hklf5 and abin_f` を外した。行の A + iB に `lines=True`）、`normal_eqns.py`（`_refuse_unsupported_corrections` の HKLF 5 の分）、`abin.py`（`absent`、`at(lines=…)`、`missing` が系統消滅を除く。**中心対称の群の規則は 3 節のとおり書き直した。`PartialFactors(…, symm=ins.symm)`**）、`listing.py`（`(twin component n)`）、`job.py`（止まりの name.res に EXTI と BASF を WGHT の後に書く。HKLF 4 の反転双晶も）。

### 2. `.fab` に無い類（shelxl の振る舞い。`exp_missing`、`exp_missing_lines`、`exp_missing_filtered`）

HKLF 4 は併合した類ごとに 1 度、代表の指数で数えた（T-3）。**HKLF 5 は行ごと**:

- 数える対象は、**残る群（SHEL・OMIT・系統消滅で落ちなかった群）の行**で、成分の行も観測の行も。数は**行の数**（同じ類の 2 行は 2）。名前は**行の指数を書いてあるとおり**（代表の指数ではない）、**ファイルの順**（群の中は成分が先、観測が後）。最初の 20 を ` No partial structure factors A and B for reflection  -6  -4  -1 (twin component  2)` の形で書き、数は全部を `** TERMINATED BECAUSE n PARTIAL STRUCTURE FACTORS MISSING **` に書く。
- 行の **batch の絶対値が 2 以上**なら ` (twin component  n)`（`%2d`。成分の行も、batch 2 以上の観測の行も）。batch 1 の行には付かない。
- **系統消滅の指数の行は類を要求しない**（`.fab` に行が無くても止まらない）。**その行に A + iB を足さない**（`.fab` にその類の行があって 300 や 300 + 40i を書いても、足さない: Fc² が 0 のときと同じ。`exp_absent`）。takanawa も `abin.PartialFactors.at` が系統消滅の指数に 0 を返し、`missing` が除く。
- **落ちた群の行は要らない**: SHEL の外の観測、`OMIT h k l` が当たった測定の群。ただしその群の**成分の行は、T-1a の規則のとおり次の群に残り**、次の群が残れば要る（SHEL の外の観測の群の成分の類を消すと、shelxl は次の群の行として名指しした）。SHEL の外の成分の行だけ（観測は中）なら、その行は要らない。
- **同じ類の行が 2 つ以上のとき、最後の行が効く**（成分の指数の類でも。`exp_duplicates`: 悪い行（300）が先なら R1 0.0000、後なら 0.0194、shelxl も takanawa も）。
- **R_free があるとき**（2026-12-23。`L.S. n -m`、HKLF 4 だけ。`rfree.md` の 1.5 節）: 求めるのは**精密化に使う反射の類だけ**。外した反射だけが入る類（ゾーンの反射）の行が無くても止まらない（外した反射には A + iB を足さない）。反転双晶でも、名指す数と順は使う反射の類（2 行ずつ、成分 2 が先）。shelxl と同じ（P2₁2₁2₁、外した反射だけ・使った反射だけ・両方の類を 3 つずつ抜いた入力。`test_rfree.py`）。
- 止まりの出力（標準出力、name.lst、name.res、name.fcf）は HKLF 4 と同じ形。**name.res は BASF の開始値を、完了した .res と同じ位置（WGHT の後、`BASF   0.30000`）に書く**（takanawa は入力の位置のまま書いていたのを直した）。

### 3. 中心対称で B ≠ 0（`.fab` の A + iB が複素数のとき。2 つの指数の帯より多い類も）

`.fab` を SQUEEZE のものとして B = 0 の中心対称の群で作ると、行の指数の書き方に関わらず A + iB は実数で、上の式で足りる。f″ のある部分（B ≠ 0）を `.fab` に入れると、行の指数 g から類の別の指数 h へ A + iB を運ぶ規則が効く。HKLF 5 は同じ類の行が ±h を含む全部の指数にあり得て、HKLF 4 は代表の指数 r（.fcf が書く最大の (l, k, h)）で引く。

**前の版（bf3fd85）の規則と、その確かめの足りなかった所**。T-3 の規則（行 → 代表の指数は、固有の操作なら位相つき、反転を含む操作なら共役。h と −h が固有操作で結ばれる 2 つの指数の帯は、行が r なら共役、−r ならそのまま、帯のほかの指数は共役）に、HKLF 5 では「行が代表の指数の反対側にあれば共役」を足した。**4 つ以上の指数の帯は「触らない」とした**（docstring と、C2/c を「B ≠ 0 で確かめた」とした記述は、下の入力の問題と合わせて直した）。

**見分けられる入力（これが前の確かめに無かった）**。モデルの F が実数だと |F + A + iB| = |F + A − iB| で、共役を取ったか取らないかは Fc² に出ない。T-3 の 9.3 の 8 つの群（seed 11、S の f″ 0.8、`.fab` に S、モデルに S 無し）のうち、**R-3:H・P-1・Pbca・I4₁/a:2・Fddd:2・P4₂/n:2 の 6 つはモデルに S が無く、共役を逆にしても Fc² は 0.000σ しか変わらなかった**（P2₁/c と C2/c は S がモデルにもあり、最大 3.4σ、0.5σ を超える反射が 52 と 70）。今回は **モデルの原子 1 と `.fab` の原子 6 の両方を S にし、S の f″ を 3 にした**（`hklf5_synth.structure(elements={0: "S", 5: "S"}, anomalous=3.0)`、`test_abin.BOTH_SIDES`）。共役を逆にしたときの Fc² の変化は、d ≥ 1.1 Å の反射で最大 P2₁/c 47σ、C2/c 47σ、R-3:H 38σ、P-1 30σ、Pbca 65σ、I4₁/a:2 33σ、Fddd:2 44σ、P4₂/n:2 86σ（0.5σ を超える反射は 4 分の 3 ほど。σ は 0.03 Fo² + 2、データの最大が 3000）。shelxl を回す前にこれを takanawa で計算して確かめた。

**実験**（`probe_abin_hklf5.py exp_band`。出力は `out/abin5/band/`、git の外。L.S. 0、LIST 4）。
- HKLF 5: 類の**全部の**指数に 1 行ずつ（観測、batch 1、強度は全構造の真の値）、`.fab` は類に 1 行で、書く指数 g は類のどれか（run ごとに回す: 4 通り）。値は g での真の A + iB。shelxl の .fcf の Fc² が |F + T(h)|² か |F + conj T(h)|²（T は h での真の A + iB、F はモデル）かを、行ごとに読む。どちらとも 0.5σ 以内で見分けられない行は数えない。**どちらにも合わない行は 0**（位相も合っている）。
- HKLF 4: 同じ構造の HKLF 4 + ABIN（類に 1 行、データの行を類のどの指数に書いても）。.fcf が書く指数は類の代表の指数 r で、**データの行の書き方によらない**（3 群で確かめた）。r での Fc² が真の値か共役かを読む。
- `.ins` の SYMM の順を入れ替えた形と、SYMM の何行かを反転との積（−R、−t）で書いた形（群は同じ）。

**規則（shelxl の観察）**。`.ins` の恒等操作と SYMM の行を、**書かれた順**に並べ、各行にその反転との積を添える。**g を h に運ぶ操作のうち、並びの最後のもの**が使われる。**使われた操作が「書かれた行と反転の積」の方なら A + iB は共役、書かれた行そのものなら共役なし**。値には、その操作の並進の位相（F(gR) = F(g) exp(−2πi g·t)）が掛かる。固有の操作と反転を含む操作の両方が g を h に運ぶ帯の類（P2₁/c・C2/c の h0l、Pbca の hk0、六方の群の六つの指数の帯、立方の面の帯など）では、並びの後の方が決める。2 つの指数の帯の「行が r なら共役、−r ならそのまま」はこの規則の特別な場合（P2₁/c は恒等、反転、2₁、c の順で、g → g は恒等と c の後の c、g → −g は反転と 2₁ の後の 2₁）。
- **HKLF 5**: 行の指数 h の A + iB は、類の行（指数 g）をこの規則で h に運んだもの。
- **HKLF 4**: データは代表の指数 r にまとまる。r の A + iB は行を r に運んだもの（規則）、データの指数（cctbx の非対称単位）へは r から群で運ぶ（位相だけ、共役なし。F が同じ位相だけ違うので |F + A + iB| は類のどの指数でも同じ）。

**裏づけ**（候補は、操作の並べ方 4 通り（SYMM の順に各操作と反転の積を隣に、全部の固有操作の後に全部の反転の積、その逆、反転の積を先にした隣り合わせ）× 先に着いた操作が効く・最後に着いた操作が効く × 指数の運び方の向き（g R = h と h R = g）の 16 通りで、同じ観察に当てた。**0 不一致は上の規則だけ**（隣り合わせの 2 通りは、同じ操作の対が g を h に運ぶことは無いので同じ結果）。「最後が効く」は P2₁/c・C2/c・Pbca の観察で決まり、「向き」は 4 回軸のある群（P4₂/n:2、I4₁/a:2、I4/m は逆向きが 72〜136 行ずれる）で決まった。仮説の数の上限（5）には達していない）:

| 群 | HKLF 5 の見分けられた行（run 4 回 × 順 1 通り） | 不一致 |
|---|---|---|
| P2₁/c、C2/c、Pbca | 3016、3488、6336 | 0 |
| P4₂/n:2、I4₁/a:2、P6₃/m（調整に使っていない） | 6800、3520、8072 | 0 |
| Fddd:2、I4/m、R-3:H（同） | 1600、3632、2928 | 0 |
| Pa-3、Ia-3d、Fm-3（d ≥ 1.6 Å。SYMM の順を 3 通りに入れ替え、1 通りごと） | 1110、462、318 | 0 |

SYMM の行を並べ替えた入力（Pbca、I4₁/a:2、P6₃/m は 3 通り、Pa-3・Ia-3d・Fm-3 は 3 通り。P2₁/c は SYMM が 1 行で順が無い）で、規則に「書かれた順」を使うと不一致 0、「並べ替える前の順」を使うと 18〜128 行が合わず、「最初の操作が効く」にすると 36〜174 行が合わない。SYMM の行の半分を反転との積で書いた入力（P2₁/c、Pbca、I4₁/a:2、P6₃/m）も不一致 0（共役を決めるのは「書かれた行の反転との積かどうか」で、行列式ではない: 行列式で決めると 210〜1040 行が合わない）。HKLF 4 は 12 群全部で、行の見分けられた 18〜232 本（群ごと）が規則どおり（不一致 0）。SYMM の一部だけを書いた入力（閉包の操作を補う）は shelxl が `** … LATT/SYMM **` で止める（`.ins` に全部の操作が要る）。

**非中心対称の群（同じ規則が成り立つ。2 回目のレビューの指摘）**: 帯（h と −h を固有の操作が結ぶ類。P2₁ の h0l、P2₁2₁2₁ の hk0・h0l・0kl、P4 の hk0 など）で、f″ がモデルと `.fab` の両方にあるときは、規則（恒等と SYMM の行に、反転との積として **Friedel の反対側** を添え、最後の操作が効き、反転との積なら共役）が同じように成り立つか shelxl で確かめた（`exp_band`、`BOTH_SIDES`、中心対称で決めた規則を最初に当てた。**仮説は 1 つで済んだ**）。値が決まるのは、固有の操作なら真の A + iB（h）、反転との積なら「−h の真の A + iB の共役」（Friedel の則。中心対称では F(−h) = F(h) なので同じ）。HKLF 5（類の全部の指数に 1 行、`.fab` は Friedel の対を 1 類として 1 行）と HKLF 4（データの全部の反射。Friedel の対は別々の反射）で、見分けられた行（見分けられない行は数えない）と不一致:

| 群 | HKLF 5 | HKLF 4 | 不一致（最後の操作） | 不一致（最初の操作） |
|---|---|---|---|---|
| P2₁、C2、P2₁2₁2₁、P4（規則を当てただけ） | 1468、756、1460、1476 | 737、381、370、381 | 0 | 32〜402 行 |
| P4₁2₁2、R3:H、P6₁、P2₁3（調整に使っていない。SYMM の順は 1 通り） | 1220、457、1370、1314 | 157、155、230、115 | 0 | R3:H だけ 0、ほかは 18〜524 |

どちらにも合わない行は 0。「向き」（h R = g）は P4・P4₁2₁2・P2₁3 で 3〜64 行ずれ、g R = h が決まる（中心対称と同じ）。SYMM の順を入れ替えた入力でも 0（P2₁2₁2₁、P4、P4₁2₁2 は `tests/shelxl` の試験にした）。

**takanawa の実装**: `abin.PartialFactors(indices, values, crystal_symmetry, symm=ins.symm)`、**中心対称も非中心対称も同じ道**（`_operations`: 恒等と SYMM の行を書かれた順に。`_carry`: 行の指数から対象の指数への最後の操作と、それが反転との積かどうか、位相は書かれた行の exp(−2πi g·t) で、反転との積なら位相をかけた値の共役）。類は、行の指数の像（SYMM の各行と、その反転との積）の最大の (l, k, h) で数える（Friedel の対は 1 類。`.fab` の同じ類の行は最後が効く）。HKLF 5 は `at(h, lines=True)`、HKLF 4 は行を代表の指数 r（中心対称は反転込み、非中心対称は固有の操作だけで決めた最大の (l, k, h)）に運び、r からデータの指数へは固有の操作の位相だけで移す（共役なし）。`symm` が無い（`None`）と、恒等だけの群のほかは `ValueError`、SYMM が群の操作を全部は与えないと `FabError`（shelxl も止める）。`_opposite_to_representative`、`_proper`、`_table`、`_classes`、`_lookup` は無くなった。
- 前の規則との違い: 2 つの指数の帯（P2₁/c、C2/c）と帯の無い群（P-1、R-3:H）は同じ結果。**4 つの指数の帯（Pbca、I4₁/a、P4₂/n、Fddd）、六方（P6₃/m）、立方（Pa-3 など）では前の規則が shelxl と違った**（前の規則は帯のほかの指数を「共役」にしていた）。
- **HKLF 4 への影響**（前の規則 bf3fd85 と今の規則（= shelxl）の A + iB が、データの反射で違う数、Fc² の差、そのときの R1 と wR2。上の入力、d ≥ 1.1 Å、L.S. 0、雑音 3 % と 2 カウント、`.fab` の行を asu の指数、代表の指数、ランダムな同値の指数に書いた 3 通りのうち asu と random。f″ は S の 3 e と大きい）:

| 群 | 書き方 | 違う反射 / 全部 | 差の最大（σ） | 前の R1 / wR2 | 今（shelxl）の R1 / wR2 |
|---|---|---|---|---|---|
| Pbca | asu | 6 / 477 | 64 | 0.0389 / 0.2435 | 0.0368 / 0.2373 |
| Pbca | random | 34 / 477 | 148 | 0.0485 / 0.3024 | 0.0434 / 0.2744 |
| I4₁/a:2 | asu | 4 / 240 | 111 | 0.0171 / 0.0850 | 0.0151 / 0.0505 |
| Fddd:2 | asu | 3 / 122 | 119 | 0.0376 / 0.2381 | 0.0345 / 0.2349 |
| P4₂/n:2 | asu | 10 / 482 | 26 | 0.0213 / 0.1335 | 0.0201 / 0.1268 |
| P6₃/m | random | 13 / 388 | 106 | 0.0485 / 0.3002 | 0.0430 / 0.2696 |
| Pa-3 | random | 16 / 174 | 196 | 0.0489 / 0.2487 | 0.0379 / 0.1915 |
| P2₁2₁2₁ | asu | 6 / 955 | 30 | 0.1050 / 0.4217 | 0.1042 / 0.4202 |
| P2₁2₁2₁ | random | 51 / 955 | 30 | 0.1020 / 0.4072 | 0.0986 / 0.4011 |
| P4 | asu | 23 / 976 | 11 | 0.0845 / 0.3559 | 0.0835 / 0.3542 |
| P4₁2₁2 | random | 59 / 482 | 93 | 0.0924 / 0.4252 | 0.0829 / 0.3937 |

P2₁/c、C2/c、R-3:H、P-1、P2₁、C2、R3:H は違う反射が 0（結果は変わらない）。P6₃/m と Pa-3 の asu は 0、representative は Pa-3 だけ 4 反射。違うのは**帯の類（h と −h を固有の操作が結ぶ類）だけ**で、ふつうの類は前の規則と同じ。**f″ が `.fab` の部分とモデルの両方にあるときだけ**。差の大きさは f″ に比例する（ここは S の f″ 3 e。実物の SQUEEZE の B はこれより小さい）。公開済みの版の誤りの直しにあたる（`packaging/changes.md` の 0.4.0 の Corrected）。

**3.1 古典的 Flack x と Parsons x（3 回目のレビューの指摘。直した）**。前の版は、非中心対称の HKLF 4 + ABIN で、f″ が `.fab` の部分にもモデルにもあるとき、古典的 Flack x が shelxl と約 0.03（1.6 su）、Parsons x が 0.01 違い、既知の差として受け付けていた（`test_abin.py` の `known_check`・`known_format`。「shelxl は −h の A + iB を別の所から取る」と書いた）。レビュー役が、残っていた shelxl の出力から原因を 2 つ計算で示し、確かめて直した。詳しい表は `absolute-structure.md` の「0.4.0: ABIN の古典的 Flack x」「0.4.0: Parsons の繰り返し」。
- **古典的 Flack x**: 反転した構造の因子を、F(−h) + **A + iB の −h の値**（`partial.at(−h)`）にしていた。shelxl は F(−h) + **h の A + iB の複素共役**（Friedel の則）に合う。「別の所から取る」のは、この共役だった。`absolute_structure.ordinary` が `np.conj(partial.at(h))` を使う。保存してあった shelxl の 25 入力（帯の入力 12、`fodiff` 5、極性 8）で、x と su が印字の桁まで合う（前は P2₁2₁2₁ で 0.176(30) 対 0.199(34)、P2₁3 で 0.513(97) 対 0.648(110)、P4₁2₁2 で 0.045(15) 対 0.153(28)、最大 0.135）。P2₁ の雑音ありの入力は shelxl も takanawa も 0.263(20)、P2₁2₁2₁ は 0.230(23)。f″ が `.fab` の部分に無ければ（SQUEEZE の密度）、A + iB の −h の値は h の値の共役なので、前と同じ。
- **Parsons x**: 当てはめの繰り返しを、「傾き 1 から収束まで」から「**傾き 0 から、ちょうど 10 回**」にした。**ABIN の無い入力でも効く**（公開済みの 0.3.0 にあった差）。収束が遅いデータ（雑音が σ より大きい、帯の合わない行）では、10 回目の傾きと収束した傾きが違う。収束まで繰り返すと shelxl と x が 0.001〜0.02 違い、**ABIN の無い合成の入力 7 でも、10 回目だけが合う**（37 入力の 37 が 10 回で合い、収束した値が合うのは 15）。su は 10 回目が出発した残差と重みで作る（38 入力の su が印字と全部同じ。10 回目に求めた傾きの残差で作ると R3:H の入力で 237 対 239）。実データ（COD 19、保存した 6）は 12〜32 回で落ち着き、10 回目との差は x で 0.00024 以下。
- 試験: `tests/unit/test_abin_flack.py`、`tests/unit/test_absolute_structure.py` の `test_parsons_fit_stops_after_ten_steps…`（どちらも直しを外すと落ちる）、`tests/shelxl/test_abin.py` の B ≠ 0 の試験で、非中心対称の群の絶対構造の行の許しを外したもの（P2₁、C2、P2₁2₁2₁、P4、P4₁2₁2、R3:H。asu・反対・代表・ランダムの書き方と SYMM の順を替えた入力）。前の作業者が許しを外して回したとき（古典的 Flack の直しの前）は 30 本落ちた。

**3.2 反転双晶 + ABIN の成分 2（直した）**。`TWIN`（反転）+ `BASF` で、成分 2 の因子 F(−h) に足す A + iB を、`.fab` の −h の値（`at(−h)`）にしていた。shelxl に合うのは **h の A + iB の共役**（上の古典的 Flack と同じ）。`native_rows.abin_lines`（最小二乗）と `fcf.document`（LIST 4 の混ぜた Fc²。最小二乗とは別に計算している）の 2 か所を直した。HKLF 5 の行（成分の指数で当てる今の規則）は変えていない。`.ins` の `TWIN` は ABIN と一緒には反転双晶しか受け付けない（policy）ので、他の法則の規則は無い。
- **入力**: `BOTH_SIDES`（モデルの原子 1 と `.fab` の原子 6 が S、f″ 3 e）、d ≥ 1.1 Å、seed 11、データは反転双晶 0.3 の雑音あり（3 % + 2 カウント。成分 2 は、表の数字では部分の**真の F(−h)**（f″ を含む）で作った。shelxl の試験 `test_abin.case` は成分 2 を |F(−h) + conj(A + iB at h)|² で作る。どちらでも P2₁2₁2₁・P4₁2₁2・P2₁3 は合う）、`TWIN`・`BASF 0.2`・`ABIN`、L.S. 10。
- **L.S. 10**（`compare` の全項目。直す前は takanawa が R1 0.1083、wR2 0.3497、GooF 3.385、BASF 0.426）:

| 群 | 前の規則（takanawa）| shelxl | 今 |
|---|---|---|---|
| P2₁2₁2₁ | R1(Fo>4σ) 0.1083、wR2 0.3497、GooF 3.385、BASF 0.4259(27)（51 項目のうち 42 が合わない） | 0.1009、0.3272、3.143、0.56081(2212) | **51 項目全部合う** |
| P4₁2₁2（調整外） | （比べていない）| 0.1002、0.3353、3.331 | R1・wR2・パラメータ・全原子が合う。GooF 3.332（1 桁。`test_abin_hklf5` と同じ境目の差） |
| P2₁3（調整外） | （比べていない）| — | **全項目合う** |
| P4（極性）| 0.0589、0.2205、2.061、BASF 0.412 | 0.0764、0.2598、2.45、BASF 0.4468 | 下 |
| P2₁（極性）| — | 0.0905、0.293、2.686、BASF 0.5376 | 下 |

- **.fcf（LIST 4）の Fc² を L.S. 0 で**: shelxl の L.S. 0 と takanawa（policy は TWIN の L.S. 0 を断るので、`job.refine_files(strict=False)`）の混ぜた Fc²。**前: P2₁2₁2₁ で 207 行（955 行のうち）が最大 16.7σ、P4 で 53 行が最大 18.9σ 違った**（帯の反射。違いは `fcf.document` が成分 2 を A + iB の −h の値で作っていた分）。**今: 最大 0.004σ と 0.002σ、0 行**。ヘッダの `F_calc maximum` も合う。
- **極性の群（P2₁、P4）**: 上の「入力」のデータ（`.fab` に Friedel の対の両方の行があり、f″ のある部分は対の片方の共役ではない）では、モデルが当てはまらない（BASF が 0.3 から 0.54〜0.59 に行き、R1 0.07〜0.09）。極性の軸の原点（shelxl は S1 を固定、takanawa は D-127 の行）が両者で違うので、R1 が 0.0764 対 0.0589 のように開く。**データを、モデルが作る形（`.fab` は Friedel の対に 1 行、データは 成分 1 が |F + A + iB|²(h)、成分 2 が |F(−h) + conj(A + iB at h)|²、自分の規則で作った）にすると**（`out/abin5/fix3/twin_cons2.py`、git の外）、P4（seed 11、L.S. 10）は R1 0.0157、wR2 0.0581、GooF 0.533、パラメータ 22、restraint 1 が shelxl と同じで、違うのは極性の軸の座標だけ（S1 z 0.61396 対 0.613977、su 2e-5 対 8.2e-5。ほかの su の差は 1e-5 以下）、P2₁ も R1 0.0201、wR2 0.0786、GooF 0.698 が同じで、S1 y su が 2e-5 対 1.0e-4、N4 y が 0.830932 対 0.830980（0.0005 Å）。**ABIN と極性の軸の既知の差（`POLAR_BOUNDS`）の範囲**で、規則の違いではない。この 2 群は試験にしていない。
- **試験**: 単体 `tests/unit/test_abin_flack.py`（P2₁2₁2₁ の L.S. 10 が shelxl の R1・wR2・GooF・BASF に合う。.fcf の Fc² が最小二乗の Fc² と同じ。どちらも直しを外すと落ちる）。shelxl は `tests/shelxl/test_sponge_combinations.py` の `test_abin_with_an_inversion_twin_and_f_double_prime_on_both_sides_agrees_with_shelxl`（P2₁2₁2₁、P4₁2₁2、P2₁3。`agree` の全部。LIST 4 の .fcf を含む）。`test_abin.case` の反転双晶のデータは、成分 2 を |F(−h) + conj(A + iB at h)|² で作る（f″ が部分に無ければ前と同じ数）。

### 4. 比べ合わせの結果（`-t1`、shelxl 2025/1）

`tests/shelxl/test_abin_hklf5.py`（合成は 7 原子のうち 5 つがモデル、2 つが `.fab`。データは全体の構造で、領域の線 `hs.hklf5`。`test_abin.agree` の全部: 統計、パラメータ、BASF と su、.lst の節と行、最も合わない反射の表、.fcf（LIST 6、LIST 4、LIST なし）、差フーリエと Q ピーク）:

| 入力 | L.S. 0 | L.S. 15 |
|---|---|---|
| P2₁/c、2 領域（BASF 0.3）、雑音 3 %・2 カウント | 合う | 合う |
| P-1、P2₁2₁2₁（f″）、3 領域の P2₁/c | 合う | 合う |
| P2₁（f″。極性）、P4（f″。極性） | 合う | 座標・su が I-9 の範囲（下） |
| P2₁/c で `.fab` 側の S が f″（B ≠ 0） | 合う | 合う |
| P2₁/c、LIST 4 と LIST なし | 合う | 合う |
| EXTI（データに消衰 0.05。P2₁/c、P2₁2₁2₁ + f″、3 領域） | 合う | 合う（開始値は 0.6 倍） |
| TWST 0・1・2（2 領域）、0・1（3 領域） | 合う | 合う |
| 系統消滅の観測の群、同 + EXTI | 合う | 合う |
| SHEL、OMIT h k l（観測・成分）、OMIT の 2θ、OMIT s、HKLF の s | 合う | （L.S. 0 だけ） |

- **極性の軸（P2₁ は y、P4 は z）**: 原点を決める行が shelxl と takanawa で違う（spec D-127、I-9）。ABIN のないときは構造全体が軸に沿って同じだけ動く（座標 6e-5 まで）が、**ABIN があると `.fab` の A + iB の位置が決まっているので、原子ごとに違う量だけ違う**（**測った値**、L.S. 15、HKLF 5: P2₁ の y で最大 1.3e-4 = 0.0008 Å（su の 0.3 倍）、S4 の y の su は shelxl 2e-5 に対し takanawa 1.8e-4（差 1.6e-4 = 0.0010 Å）、ほかの原子の y の su の差は 2.7e-5 まで、x は 3.1e-5 = 0.0002 Å、z は 6e-6; P4 の z で 7.2e-5 = 0.0007 Å、S2 の z の su は shelxl 5e-5 に対し takanawa 2.4e-4（差 1.9e-4 = 0.0018 Å）、ほかの原子の z の su の差は 4.3e-5 まで、x・y は 7e-6 以下）。**同じ構造を HKLF 4 のデータにして ABIN をつけると同じ大きさ（逆の向き）で違う**（P2₁ の y で最大 2.4e-4 = **0.0015 Å**、S4 の y の su の差 1.4e-4、ほかの y の su の差 3.0e-5、x 3.7e-5、z 1.3e-5; P4 の z で 5.0e-5 = 0.0005 Å、S2 の z の su の差 9.7e-5。`test_the_polar_axis_with_abin_differs_as_much_for_hklf4_data`）ので、HKLF 5 のせいではない。L.S. 3・6 でも 1e-4 台で、L.S. 40 と 100 でも同じ（収束の差ではない）。**既知の差として受け付ける**（オーケストレーターの判断。ABIN の無い極性の群の前例（D-127）と同じ種類（軸の原点の置き場所の差）だが、**2〜4 倍大きい**: ABIN の無いときは全部の原子が同じだけ動き座標 6e-5 まで、ここは 1.3e-4〜2.4e-4 で原子ごとに違う）。試験の許しは、測った値の 1.5 倍までを目安にした（`POLAR_BOUNDS`: S の su 2.5e-4、ほかの y の su 4.5e-5、x・z の su 1e-5、y 2e-4、z 1e-4、.fcf の Fc² は 0.12σ。前の版は S の su 2.5e-4 の根拠を測っておらず、ほかの su の許しも 6e-5 と 4e-5 と緩かった）。
  - `sponge-combinations.md` の HKLF 4 + ABIN の記録（極性の軸の座標 6e-6）と大きさが違うのは**入力の違い**: あれは seed 5 の P2₁（モデルに S が 3 つ）で、同じ測り方（L.S. 15）で今回も y の差 4.8e-6（su の差 6e-6）だった。ここの P2₁（seed 7、モデルに S が 1 つ（S4））は、**雑音なしのデータなら差は 3e-7** で、雑音のあるデータで 1e-4 台になる。軸の原点を shelxl がほとんど動かさない S の数と、データの雑音で大きさが変わる、極性の軸の差（D-127）の別の入力での大きさ。
- **止まりと数え方**（2 節）: 試験 `test_the_lines_that_name_fab_has_no_class_for_are_named_as_shelxl_does`（9 形）、`test_the_lines_of_the_groups_that_are_dropped_or_absent_are_not_asked_for_as_in_shelxl`（7 形）、`test_a_class_that_only_a_component_has_…`。標準出力・name.lst の行、数、枠、name.res、name.fcf が shelxl と同じ。
- **TWIN**: `TWIN`、`TWIN -1 0 0 0 -1 0 0 0 -1`、`TWIN 1 0 0 0 -1 0 0 0 -1 2` とも ILLEGAL で、標準出力・name.lst とも同じ。
- **SHEL の試験の入力**: 限界をまたぐ群（観測は中で成分が外、またはその逆）は、成分が次の群に残るので、データに合わない群ができる。そのとき `最も合わない反射の表` の Fo² が 0.1 %（Error/esd が 4 %）shelxl と違う（`Recommended WGHT` も 0.07 %）。**ABIN のない同じ入力（全体の構造）でも同じ差**で、HKLF 5 + SHEL の L.S. 0 の、ABIN と関係ない差として記録し、試験は群をまたがない入力にした。

**COD**（`tests/data/cod/hklf5/` の 5 構造、6 入力。どれも ABIN の規則を作るのに使っていない。`.res` の最後の値、L.S. 0 と 15、LIST 6、FMAP 2、PLAN 5。一部の原子を `.ins` から抜き、その A + iB（f′・f″ は入れない。SQUEEZE のものが密度だから）を、データの全部の行の指数で `.fab` に書いた）:

| COD | 空間群 | 抜いたもの | L.S. 0 | L.S. 15 | 抜く前との R1 / wR2（L.S. 0、takanawa） |
|---|---|---|---|---|---|
| 2023283 | P2₁/n | 硝酸イオン（4 原子）。Ni の錯体のそば。5 batch | 合う | 合う | 差 1e-4 以下 |
| 2023298 | P2₁/c | ヨウ化物イオン（1 原子） | 合う | 合う | R1 の差 2e-4、wR2 の差 0.0045（I の f′・f″ が無い） |
| 2023298（f′・f″ つき） | 同 | 同（B ≠ 0） | 合う | 合う | R1 の差 3e-4、wR2 の差 0.003（3 節の規則の分） |
| 2022623 | P2₁/c | 10 原子の陽イオン（H 4 つ）。EXTI | 合う | 合う | R1 の差 5e-4、wR2 の差 9e-4（f′・f″ が無い） |
| 2022817 | C2/c | 15 原子の分子。EXTI | 合う | 合う | 差 1e-4 以下 |
| 2022814 | P2₁ | 2 つの分子の 1 つ（34 原子）。極性。EXTI | 合う | BASF が shelxl 0.11497、takanawa 0.11507（0.08 su。限度 1.2e-4）。LIST 6 の Fo′² が 5.5σ（165 行） | 差 1e-4 以下 |

- **2022814 の L.S. 15 の差は ABIN の差ではない**。BASF の 1e-4 は T-1c で見つけた同じ構造の既知の差（EXTI・f″・ABIN のないものでも同じ）で、LIST 6 の Fo′² の 5.5σ（`|F0|²/I` の I に BASF が入る）は、**同じ構造の全体（ABIN なし）を同じ試験で回しても 5.7σ（182 行）**。許しは `KNOWN_COD`（BASF 1.2e-4、`R1 after merging` 1 印字単位、Fo′² 6.0σ）。
- 2023283 の `X-H distances` の行は、TEMP 19.85 の表示（shelxl 19.8、takanawa 19.9）。ABIN と関係のない既知の差（`test_hklf5.KNOWN_FORMAT`）。
- 抜く前との差の理由: `.fab` に f′・f″ を入れないのが主（2023298 は f″ = 1.8 の I を抜いた）。f′・f″ を入れた 2023298 でも wR2 が 0.003 違うのは、3 節のとおり shelxl の規則（Friedel の則）が真の F とは違う値を作るため（T-3 の「行を代表の指数でない所に書くと wR2 は 0 にならない」と同じ）。

### 5. 受け付ける組、エラーにする組、止めたまま

- **受け付ける**: `ABIN`、`ABIN ±1`、`ABIN 1 n2`（n2 ≤ 1）、`ABIN 0` と HKLF 5 + BASF（`BASF` は HKLF 5 では ABIN の組から除かない）、`EXTI`、`TWST`、restraint・AFIX の HKLF 5 で受け付ける形。
- **止めたまま**: `CGLS`、`SWAT`、`SUMP`・`EADP`・`SAME`（`HKLF5_NOT_YET`）。`ABIN n1`（n1 ≥ 2）と `ABIN n1 n2`（n2 ≥ 2）。LATT < 0 の SYMM の対称心。U が DW の下限より下の原子（HKLF 5 のものが先に止める）。座標のない CH3・OH（HFIX 137・147）と差フーリエ。`.fab` の整数でない指数。カーネルが無い環境。

### 6. 分からなかったこと

1. **shelxl が操作を選ぶ内部の仕組み**: 3 節の規則は観察に合う形（SYMM の書かれた順、最後の操作、反転との積が共役）で、shelxl の記述ではない。SYMM の一部しか書かない入力は shelxl が止めるので調べられない。centring の並進と SYMM の順の組は、centring を除いて考えて合った（C2/c、I4₁/a:2、Fddd:2、Ia-3d、Fm-3）。
2. **中心対称の群で B ≠ 0 の `.fab` の実物の HKLF 5**（SQUEEZE の B ≠ 0 の実物は HKLF 4 の 2 つ（COD 2023116、2023343）で、規則は合成の入力で決めた。実物の `.fab` の値は群の対称の分だけ一致するとは限らないが、規則は「行の値を、決まった操作で運ぶ」だけなので、運んだ先の値は行の値で決まる）。
3. 極性の群の差（上）。ABIN があるときの原点の決まり方は、shelxl の行の中身を見ていない。
4. （**直した**）HKLF 4 + 反転双晶で `.fab` に行が足りないときの名指しと数。止まりの name.res の EXTI・BASF の位置を見たときに見つけた。shelxl は、`.fab` に行の無い反射（Friedel の対のどちらかの行があれば足りる。takanawa も同じ）ごとに **−h（成分 2、` (twin component  2)` が付く）を先、h（成分 1）を後に 2 本**名指しし、数も本数（P2₁2₁2₁ で反射 2 つを落とすと 4。帯の反射も 2 本）。反射の順は .fcf の順（l, k, h の昇順）。takanawa は反射だけ名指しして数えていた。`job._classes_without_partial_factors(…, twinned=…)` で直し、`test_the_classes_without_a_line_of_an_inversion_twin_are_named_as_shelxl_does`（3 群 × 4 形）が shelxl と同じ（標準出力・name.lst の行、数、枠。30 反射では 20 本だけ名指し）。止まるかどうかは直す前から同じだった（`exp` の手順は `out/abin5/twinnames2/`、git の外）。

5. （**直した**）非中心対称の HKLF 4 + ABIN で f″ が `.fab` の部分にもモデルにもあるときの古典的 Flack x（約 0.03）と Parsons x（0.01）の差と、そのあとの絶対構造の行の違い。原因は 3.1 のとおり 2 つ（反転した構造の A + iB の取り方、Parsons の繰り返しの回数と出発）で、どちらも shelxl の観察に合わせて直した。Parsons の直しは ABIN の無い入力にも効く（公開済みの 0.3.0 にあった差）。反転双晶 + ABIN の成分 2 も同じ規則（3.2）。**残る差**: 極性の群（P2₁、P4）の反転双晶 + ABIN + f″ で、極性の軸の原点（shelxl は 1 原子を固定、takanawa は D-127 の行）。モデルが当てはまるデータでは軸の座標だけの差（3.2）。

### 7. 試験と結果

- **新しい試験**（最初の実装 + 2 回の直し）: `tests/shelxl/test_abin_hklf5.py` 133 本のうち、最初の 90 本に、`test_every_index_of_a_class_with_b_not_0_agrees_with_shelxl`（14 群 × 2）、`…order_of_the_symm_lines…with_hklf5`（14 群）、STOP の name.res（EXTI・BASF）1 本を足した。`tests/shelxl/test_abin.py` は HKLF 4 の B ≠ 0 を両側 f″ の入力にして 16 群 × 4 通りの書き方、`…order_of_the_symm_lines…with_abin`（8 群 × 2）、反転双晶の名指し（3 群 × 4 形）、STOP の name.res（4 形）。単体 `tests/unit/test_abin_factors.py`: 規則の素朴な実装との比べ（19 群 × 2）、`lines=` の試験、`symm` の試験 3 本ほか。直した試験: `test_the_combinations_that_were_not_compared_are_refused`（「ABIN と HKLF 5 は止まる」を、受け付けるに）。**前の規則（bf3fd85）では、中心対称の HKLF 5 の新しい試験 21 本のうち 18 本、HKLF 4 の 52 本のうち 26 本が合わなかった**（上の 3 節）。
- **回した試験**（`SHELXL_MEM=2g`、`-m "slow or not slow"`、shelxl 2025/1）: `test_abin.py` 191 本 + `test_abin_hklf5.py` 133 本は **324 passed、0 failed**。`test_sponge_combinations.py` 117 本 + `test_twst.py` 149 本は **249 passed、17 skipped（CCDC のデータが無い 8 本と、`test_twst.py` が元から飛ばす 9 本）、0 failed**。単体（`tests/unit`）**4428 passed、3 skipped**。`-m slow` の全部は回していない（オーケストレーターが回す）。CCDC のデータがあるときの反転双晶 + ABIN の試験は、shelxl の待ちが長く（1 本 20 分以上）、回していない。
- **試験の許しを足した所**: 極性の群の座標・su（`POLAR_BOUNDS`、`POLAR_FCF`）、2022814 の L.S. 15（`KNOWN_COD`）、2023283 の表示（TEMP）、非中心対称の HKLF 4 + f″ の P2₁ の弱い反射の Fo′² 0.3σ、P4₁2₁2 の HKLF 5 の GooF（印字 1 桁）。基準そのものは緩めていない。**非中心対称の HKLF 4 + f″ の Flack x と絶対構造の行の許し（`known_check`・`known_format`）は、3 回目のレビューの指摘で直したので外した**（3.1）。HKLF 5 の群の `known_absolute` は、takanawa が HKLF 5 の絶対構造の行を書かず名指すための許しで、別のもの。
