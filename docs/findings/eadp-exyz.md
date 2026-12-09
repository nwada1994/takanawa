# EADP と EXYZ（一般位置の原子、段階 3 の step 21）

2026-11-07、stage3/eadp-exyz。shelxl の観察と、実装・比べ合わせの記録。仕様の変更ではない（spec の文案は最後）。

## 2026-11-07 のレビューへの対応

- 1（落ちる slow の試験）: `h_cod_2020000`、`h_cod_2023004` は xfail（strict、step 22）。パラメータの数は 1 サイクルの試験で確かめる。`h_cod_2243923_eadp` を SLOW に入れた。（COD の節）
- 2（WGHT と FVAR の位置）: REM、空行、PART、AFIX を挟む 4 つの形を shelxl で確かめた。takanawa のコードは直さなかった（4 件とも一致。main は 4 件とも不一致）。`res-layout.md` §4 を書き直した。
- 3（比べ合わせが 2 つめ以降の原子を見ていない）: 直した。`insfile.read(..., apply_shared=False)` で shelxl と takanawa の .res を各原子の行のまま比べる。直したあとの数は「比べ合わせ」の「直したあとの比べ」。
- 4（負の自由変数の U が 2 つめ以降の原子）: 直した。群のどの原子に負の自由変数の U があってもエラー（shelxl では確かめていない）。
- 5（極性の空間群の EXYZ）: 混合サイトを P 1 21 1 と P n a 21 で 2 つの seed ずつ比べた。shelxl と合わなかったので、極性の空間群（原点が連続に動く群）の EXYZ をエラーにした。ただし、何も共有しない対照でも、同じ種類の差が出た（「極性の空間群」の節）。
- 6（COD 2022811 の入れ替え）: 理由を「調整外の入力」に書いた。
- 見直し（同日の 2 回目のおすすめと意見の直し）: 1 NPD の試験は .res の各原子の行を読む（`apply_shared=False`）。等方性の C9 を U = 0.03 にして、共有した U の 1 回の効きと原子ごとの効きを分けた（shelxl と合った。−0.0005 は下限の内で動かない、と直した）。2 極性の節は、対照の見出し、EXYZ の su の差（C1 で 15〜19%）と対照（4〜8%）の I-9 との切り分け、origin fixing の重みを原因と読めない文言（`build.py`、`compare_eadp_exyz.py`、拒否の文言）。3 xfail は 2023004 を TWIN と BASF の理由に、両方が最後まで走ったことを xfail の外で確かめる試験を入れた。4 意見は、smtbx の検出が 2 つめ以降の原子だけを見ること、UserWarning（「黙って」ではない）、「最初の原子なら」の限定、WGHT と FVAR の位置の注で古くなっていた `res-layout.md` の記述。
- 意見: `followers_of_u`・`followers_of_site` を消した（使っていなかった）。riding U と異方性の親の EADP は shelxl と同じ MIXED の文言で止まる。`build` で、同じパラメータを 2 つの constraint が縛るときを（smtbx は後の constraint を捨てて UserWarning を出すだけなので）`model.unsupported` にした。`test_linear_constraints.py` の弱い assert を直した。EXYZ の 2 つめ以降の原子の座標は、`resolve` で最初の原子のものに移すので、結合表は移したあとの座標で作られる。shelxl がどちらで結合を決めるかは確かめていない。

## 観察の条件

shelxl 2025/1、`-t1`、`SHELXL_MEM=2g`、1 本ずつ。初めの値を見る観察は `DAMP 0.7 0.000000001`（shift をほぼ 0 に抑える）と `L.S. 1`。6 原子の P-1（`probe_restraints_survey.micro()`、U は原子ごとに違う）と、`scripts/dev/eadp_synth.py` の合成構造（P2(1)/c などの空間群、鎖状の結合、乱数の seed）を使った。観察のスクリプトは `scripts/dev/probe_eadp_exyz.py`、出力は `out/eadp-exyz/obs/`（git 外）。観察の shelxl は約 170 回、比べ合わせ（`compare_eadp_exyz.py`）の shelxl は約 100 回（回数は途中で作り直したものを含む概数）。仮説は 1 つの問いにつき 3 つ以内。バイナリの解析、内部の数表の取り出しはしていない。

## shelxl の観察

### 名前の解決（EADP、EXYZ とも同じ）

restraint の名前の規則（`shelx/restraints.py` の `Resolver`、13-1）とそのまま同じに読まれた。

| 入力 | 結果 |
|---|---|
| `EADP C1 C2`、`eadp c1 c2` | 2 原子の群。大文字小文字は問わない |
| `EADP C1 C2 C3`（命令の中の順を入れ替えた 6 通り） | 3 原子の群（43 パラメータ） |
| `EADP C1 C2` と `EADP C2 C3` | 1 つの群（C1 C2 C3、43）。つながる |
| `EADP C3 C4` と `EADP C1 C3` | 1 つの群（C1 C3 C4、43） |
| `EADP C1 C2` と `EADP C3 C4` | 2 つの群（43） |
| `EADP C1 C1`、`EADP C1`、`EADP`（名前なし） | 何も起きない（55 のまま）。エラーも警告もない |
| `EADP C1 C1 C2`、`EADP C1 C2 C1`、同じ命令を 2 回 | `C1 C2` の群 |
| `EADP C1 > C3` | C1 から C3 までの原子（ファイルの順）。範囲の中の H は入れない（`EADP C3 > C4` の間にメチルの H があっても混在のエラーにならない） |
| `EADP C3 < C1` | `** < NOT ALLOWED HERE **` |
| `EADP C1 ZZ` | `** No match for ZZ in EADP **` |
| `EADP 0.1 C1 C2` | `** WRONG NUMBER OF NUMERICAL PARAMETERS **` |
| `EADP $C` | `** $C NOT ALLOWED HERE **` |
| `EADP C1 LAST` | `** INCORRECT USE OF > OR < SYMBOLS IN EADP INSTRUCTION **` |
| `EADP_1 C1 C2`（残基がない） | `No match for C1 C2 in EADP_1` |
| 残基のあるファイルで `EADP C1 C2`（残基 0 にその名前がない） | `No match`。`EADP_1 C1 C2` は残基 1 の中、`EADP_LIG C1 C2` と `EADP_* C1 C2` はクラスの残基ごとに 1 つずつの群（2 つの群で 43）、`EADP C1_1 C1_2` は残基をまたぐ |
| 名前が 2 つの PART にある（C2 が PART 1 と PART 2） | `EADP C1 C2` は C1、C2^a、C2^b の群（3 原子）、`EADP C2` だけでも C2^a と C2^b の群、`EADP C1 C2^a`、`C2^b` はその PART だけ |
| 命令の位置（FVAR の前、原子の間、原子の後） | どれでも効く（原子の間に置くと、その時点で読んだ原子だけでなく全体を見る） |
| `EADP C1 C2_$1`（EQIV の対称等価） | エラーも警告もなく何も起きない（55 のまま） |
| `EXYZ C1 C2_$1` | shelxl が戻ってこない（3 分以上。止めた） |

EXYZ の名前の解決も同じ（群の数、順、範囲、PART、残基を同じ入力で確かめた）。takanawa は同じ `Resolver` で読み、`$C`、`LAST`、`_$n` は未確認としてエラーにする（`$C` と `<` は shelxl と同じ文言）。

### 初めの値（どの原子の値が全部に入るか）

- **ファイルの順で最初の原子**の値が群の全部に入る（命令の中の順は関係ない）。`EADP C2 C1`、`C3 C2 C1`、`C2 C3 C1`、`C2 C1 C3`、`C3 C1 C2` はどれも C1 の値。原子を `C3 C1 C2` の順にファイルへ並べ替えると C3 の値（命令が `C1 C2 C3` でも `C3 C1 C2` でも）。等方性の原子（U が 1 つ）でも、EXYZ の座標でも同じ。連結した群（`C3 C4` と `C1 C3`）は、つながった全体でファイルの順の最初。
- 仮説は 3 つ（命令の中の最初、命令の中の最後、ファイルの順の最初）で、3 つめだけが全部の入力に合った。
- **U の符号も最初の原子のものが全部に入る**（20-1 の組）。
  - 最初の原子が `21.0`（FVAR 2 の係数 1）なら、群全体が FVAR 2 につながる（C1 と C2 の U11 が FVAR 2 と同じ値で、FVAR 2 の su は単独のときの約 0.6 倍）。
  - 2 つめ以降の原子の符号（`21.0`、`31.0`、`10.025`）は**捨てられ**、エラーも警告もない。その FVAR だけが使っていたなら、その FVAR は使われないパラメータになる（su 9.99999、パラメータの数にだけ入る）。
  - 最初が固定（`10.025`）なら群全体が固定。最初が自由で 2 つめが固定なら、固定は捨てられて自由。
  - 全部の Uij が固定の異方性の原子、等方性の固定の U（`10.03`）でも同じ。
  - .res には、最初の原子の符号が**全部の原子**に書かれる（C2 の `31.0` は `21.0` に書き換わる）。
- 等方性と異方性の混在: `** MIXED ISOTROPIC/ANISOTROPIC EADP INVOLVING C2 **`。名前は、ファイルの最初の原子と種類が違う最初の原子（`C2^b` のように PART つき）。EXYZ は混在を気にしない。
- 負の自由変数の U（`-21.0`、FVAR 2 = 0.97）が最初の原子にあると、群の FVAR 2 は**普通に精密化された**（FVAR 2 = 0.97092、esd 0.00083、U11 = 1 − FVAR 2 = 0.02908）。20-1 で観察した単独の `-21.0`（FVAR は動かず、esd 9.99999）とは違う。理由は分からない。この形は takanawa ではエラーのまま。

### パラメータの数、su、.lst、.res、shift の名前

- パラメータの数: 異方性の群 1 つで 6 つ減り（2 原子で 49、3 原子で 43）、等方性は 1 つ、EXYZ は 3 つ（2 原子で 52）。連結した群は全体で 1 つ。EADP と EXYZ の同じ組は 9 つ（46）。
- su: 群の全部の原子に同じ su（`.lst` の原子の表の座標と Uij の行）。Ueq の su も同じ。
- shift の表（`N value esd shift/esd parameter`）の名前: 群の**最初の原子**（ファイルの順）の名前。他の原子の行はない。パラメータの番号は、他の原子の欄を飛ばして続く。等方性でも `U11 C1`。
- .res: 命令は元のまま、元の位置の行に残る（`EADP C1 C2 =` の継続行も、`!` の注釈も、小文字も元のまま）。各原子には群の共通の値（と最初の原子の符号）が書かれる。
- **WGHT と FVAR は、入力の FVAR の位置にかかわらず、最初の原子より前にある最初の RESI・PART・群を開く AFIX の直前、なければ最初の原子の直前に書かれる**（REM、空行を挟む 4 つの形を 2026-11-07 に shelxl で確かめた。`res-layout.md` §4）。入力が `FVAR`、`EADP`、原子の順なら EADP が WGHT と FVAR の前に出る。REM、SIZE、DFIX でも同じ（REM と DFIX は `test_res_layout.py` の fvar-then-rem、fvar-then-dfix。SIZE は試験に入れず、2026-11-07 に手で確かめた）。
- **EXYZ と `L.S. 0` の組は shelxl が戻ってこない**（2 つの入力、FVAR 1.0 以外の 2 つの値でも。`L.S. 1` では普通に終わる）。EADP だけの `L.S. 0` は普通。

### 組み合わせ

- restraint（DFIX、SADI、DELU、SIMU、ISOR、RIGU）: 群のパラメータの数だけが変わり、restraint の数は変わらない。constraint が restraint に加わることはない（GooF の式の独立の検証ではない）。
- riding H の親が EADP の群にあると、H の U は群の Ueq の定数倍（`H` の U = 1.5 × Ueq(C3) = 0.04789 で、C3 の群が C2 と共有した U から）。EXYZ の親は、親が別の原子の座標に移り、H は新しい親の場所に作り直された（shelxl は止まらない）。EXYZ に H（riding の座標）が入ると、H が親と同じ位置に置かれて `BAD AFIX 137 CONNECTIVITY OR PART NUMBERS` で止まる。riding U の H 同士の EADP（`EADP H3A H3B`）はパラメータの数を変えない。riding U の H と親（異方性）の EADP は混在のエラー。
- 占有率の自由変数: EADP の群で PART 1（`21`）と PART 2（`-21`）を共有する、EXYZ と EADP で同じ座標に 2 つの元素を置く（混合サイト、C と N に `21` と `-21`）。どちらも普通に精密化され、SUMP（2 つの FVAR の和）も同じ。
- 2 つの原子が同じ座標で U が別々（EXYZ だけ）の混合サイトは、U が縮退し、shelxl は終わらないことがある（`EXYZ C1 N9` だけ、1 入力）。

## 実装

### smtbx の部品か一次変換か

smtbx の `shared_u`（`shared_u_star`・`shared_u_iso`）と `shared_site` を使い、20-1 の一次変換（`linear_constraints.py`）はそのまま、符号の関係（自由変数、固定）にだけ使う。二重に登録しない。

- 部品を使うと独立変数そのものが減る（`n_independents`）。正規方程式、共分散（`covariance_matrix(jacobian_transpose)` は全パラメータの組へ J^T V J で戻す）、DAMP と shift の上限（独立変数ごと）、restraint の行（`jacobian_transpose` を通る）は main の道をそのまま通り、共有した原子には同じ su が出る。一次変換で組むと、符号のない群にも強制的に縮約の道を通すことになり、20-1 で残っている「restraint の無い大きい DAMP の su の差」（I-22）が EADP だけの入力にも出る。
- 符号つきの U は 20-1 の `u_transform` が独立変数の Jacobian から作る。群の 2 つめ以降の原子の符号は入力の時点で最初の原子のものに書き換えるので、`u_transform` は**最初の原子の行だけ**を作る（2 つめ以降の行を足すと同じ式が重なって従属になる）。最初の原子の U の列は共有した独立変数を指すので、式はそのまま群の全部に効く。

### 入力の読み方

- `shelx/shared.py`: `insfile.read` の最後（`resolve`）で EADP・EXYZ を読み、群を作る。restraint の `Resolver` を使い、数・`$`・`LAST`・対称等価・`<` を確かめ、つながる群を併合する。群の 2 つめ以降の原子の `u`（EADP）と `site`（EXYZ）を最初の原子のものに置き換えるので、モデル・.res・点検は群のパラメータをそのまま見る。`ins.shared_u`・`ins.shared_sites`（最初の原子が先頭）、`ins.shared_refused`（riding U、または負の自由変数の U を持つ原子を含む EADP、固定・自由変数の座標を含む EXYZ。置き換えずに残し、policy が断る）。MIXED の判定は残す前に行うので、riding U と異方性の親も shelxl と同じ文言で止まる（2026-11-07）。`insfile.read(text, apply_shared=False)` は置き換えをしない（比べ合わせが .res の各原子の行を読むため）。
- `build.py`: `shared_site`・`shared_u` を、他の constraint より先に登録する（riding H が親の座標を使うので。smtbx の約束）。群の U が全部固定なら登録しない。
  - 同じパラメータを他の constraint が縛ると、smtbx は `ConflictingConstraintWarning`（UserWarning）を出して後の constraint を捨てる。`_conflicting_constraints` は、reparametrisation を一時の構造（`deep_copy_scatterers`）で組み、その警告を `model.unsupported` にする（2026-11-07）。元の構造で組むと scatterer の flag が変わり、refine の占有率の点検が違う結果になった（`test_unused_fvar_count.py` の 3 件と `test_sump_rows.py` の 1 件が通らなくなった）。
  - 極性の空間群（原点が連続に動く群。`n_origin_fixing` と同じ判定）の EXYZ も `model.unsupported`（2026-11-07。「極性の空間群」の節）。
- `refine.py`: `_verify_parameter_relations` を各サイクルの後（上限・下限の処理のあと）に入れた。群の U が等しいこと、EXYZ の座標が等しいこと、符号つきの U の欄（自由変数 × 係数、固定）がその値のままであること（許容 1e-8 の相対と 1e-9 の絶対）を確かめ、崩れたら原子・サイクル・欄を示してエラーで止める。等方性の群の U の下限・上限（smtbx が 0.0001 と 1.0 に戻すのを、shelxl の -0.001 と 2.0 へ直す処理）は、群のすべての原子に効くようにした（`_iso_parameter`）。
- `write_res.py`: WGHT と FVAR を、入力の FVAR の位置ではなく最初の原子（RESI・PART・AFIX の群）の直前に書く。

### エラーのまま残した形

policy（`takanawa` コマンドで止まる）:
- EADP: riding U（`U = -T`）を含む、AFIX 群の原子を含む、負の自由変数の U を群のどの原子に持つ（2026-11-07。前は最初の原子だけを見ていた。2 つめ以降の原子の符号は群に入れる時に捨てられるので、捨てる前の各原子の U で見る）。
- EXYZ: 固定または自由変数の座標を含む、AFIX 群の原子を含む、AFIX 群の親を含む、`L.S. 0`（shelxl が戻らない）。
- 両方: `$C`（shelxl と同じ文言）、`LAST`、EQIV の対称等価。

モデル（`build.unsupported`、`takanawa` コマンドで止まる）:
- 特殊位置の原子を含む EADP・EXYZ。
- EXYZ の群の 2 原子の間の DFIX・DANG・SADI・SAME（距離が 0 で向きがない）。
- 極性の空間群（原点が連続に動く群。P 1、P 1 21 1、P n a 21 など）の EXYZ（2026-11-07）。EADP は止めない（「極性の空間群」の節）。
- 同じパラメータを 2 つの constraint が縛る組（smtbx は後の constraint を捨て、UserWarning を出すだけ。2026-11-07）。群の最初の原子は、この検出の対象外（smtbx の `constrained_parameters` は 2 つめ以降の原子だけを返す）。最初の原子の AFIX 群は policy が断る（EADP と EXYZ）。riding U と負の自由変数の U は、EADP で policy が断る。

## 出力（L-2、L-3）に渡すこと

- 原子の表の su: 共有した原子には同じ su を出す（`compare.takanawa_su` は `covariance_matrix_and_annotations` が全パラメータの組へ J^T V J で戻した分散から取り、共有した原子に同じ値が出る。shelxl の表と 1 % 以内で合った）。座標の su は EXYZ の全原子に同じ、Uij・Ueq の su は EADP の全原子に同じ。
- shift の行（`Mean shift/esd ... for U11 C1` と `Max. shift = ... for C1`）の名前は、群の**ファイルの順で最初の原子**。`Refinement._parameter_names()` が返す。
- パラメータの番号（`N`）は、群の 2 つめ以降の原子の欄を飛ばして続く。`n_parameters`、`Total number of l.s. parameters` は `n_independents + 1 + 使われない FVAR` で、群を 1 つと数えた値（shelxl と全入力で一致）。
- `.res` と標準出力の `parameters refined using` も同じ数。
- EXYZ の群のとき、結合表（L-3）で距離 0 の対をどう扱うかは未確認（shelxl が EXYZ の親の riding H を止めずに作る入力もある。ここでは AFIX 群の親の EXYZ をエラーにした）。

## 比べ合わせ

`scripts/dev/compare_eadp_exyz.py`（`list`、`run NAME...`、`run tuning`、`run heldout`）。合成の入力はそれぞれ、.ins の記述するモデル自体から作った反射（雑音 3 %）を使う（EADP・EXYZ の入力では、原子が共有しているものを共有した真値のデータ）。`takanawa.dev.compare` の基準（spec §2）で収束後の値を比べた。`tests/shelxl/test_eadp_exyz_shelxl.py` に 16 本を入れた。遅い COD は別に 9 本（値の 5 本、うち 2 本は xfail、両方が最後まで走ったことの 2 本、件数の 2 本）。

2026-11-07 のレビューで、比べ合わせが .res の 2 つめ以降の原子を見ていないことが分かった（`insfile.read` が `shared.apply` で群の 2 つめ以降の値と符号を最初の原子のものに置き換えてから比べていた）。`insfile.read(..., apply_shared=False)` で、shelxl と takanawa の .res を各原子の行（値と符号）のまま比べるように直した。

### 直したあとの比べ（2026-11-07）

- 16 本の QUICK（`t_eadp2` 127 項目、`t_eadp_order` 105、`t_eadp_chain` 120、`t_eadp_iso3_rev` 41、`t_exyz_same_site` 146、`t_exyz_iso` 49、`t_fvar_first` 135、`t_fvar_second` 131、`t_fixed_first` 127、`t_restr_all` 129、`t_riding_eadp` 105、`t_disorder_eadp` 152、`h_eadp_pbca` 146、`h_exyz_p1` 122、`h_fvar_pbca` 151、`h_disorder_pbca` 142）: 基準外 **0**。項目数は直す前と同じ。
- 調整用の入力の追加: `t_fvar_both` 135 / 0、`t_fixed_second` 131 / 0、`t_fvar_iso_first` 46 / 0、`t_fvar_all_fields` 123 / 0、`t_eadp_iso2` 41 / 0、`t_exyz_rev` 146 / 0、`t_exyz_equal_occ` 138 / 0、`t_exyz_mixed_ls3` 146 / 0、`t_eadp3_rev` 120 / 0（項目数は直す前と同じ）。
- 調整外の COD: `h_cod_1566848_eadp` 314 / 0、`h_cod_2023204_eadp` 242 / 0、`h_cod_2243923_eadp` 133 / 0（項目数は直す前と同じ）。
- 変わらなかった: `t_eadp_exyz_ls1`（1 サイクルの混合サイト）は 149 中 117 が基準外で、直す前と同じ（1 サイクルだけの比べは使わない、と前に書いた）。`t_fvar_neg_first`（最初の原子に負の自由変数の U）は断る（前と同じ）。
- 2 つめ以降の原子の符号（例: `t_fvar_second` の C2 の `21.0` は群の符号に書き換えられる）は、shelxl の .res と takanawa の .res で同じ。この入力では直す前の比べでも見えていた差はなかった。

### 極性の空間群（2026-11-07、レビューの指摘 5）

P 1 21 1（極性の軸 b）と P n a 21（極性の軸 c）で、混合サイト（C1 と N99、占有率 `21`/`-21`、`EXYZ C1 N99`、`EADP C1 N99`）を乱数の seed 2 と 3 で作り、収束後の値を比べた（`compare_eadp_exyz.py` の `p_exyz_*`。今は takanawa が止めるので、この数は直す前の実行のもの）。shelxl と takanawa は、極性の軸の座標と su で合わなかった。

| 入力 | 項目 | 基準外 | 基準外の主な行（shelxl / takanawa） |
|---|---|---|---|
| `p_exyz_p21`（P 1 21 1、seed 2） | 150 | 11 | 全原子の y 座標（C1 0.669811 / 0.669802、C2 0.444874 / 0.444865）、y の su（C1 0.00016 / 0.000134） |
| `p_exyz_pna21`（P n a 21、seed 2） | 154 | 8 | 全原子の z の su（C1 0.00034 / 0.00029）。座標は許容内 |
| `p_exyz_p21_s3`（seed 3） | 151 | 14 | y 座標（C1 0.107808 / 0.107854）、y の su（C1 0.00026 / 0.000212） |
| `p_exyz_pna21_s3`（seed 3） | 153 | 16 | z 座標（C1 0.535361 / 0.535398）、z の su（C1 0.00034 / 0.000285） |

対照（混合サイトを入れない元の構造）:

| 入力 | 項目 | 基準外 | 基準外の主な行 |
|---|---|---|---|
| `p_eadp_p21`（EADP だけ、C1 と C2） | 136 | 15 | y 座標（C1 0.669642 / 0.669656）、y の su（C1 0.00019 / 0.000179） |
| `p_eadp_pna21`（EADP だけ） | 137 | 8 | z の su（C1 0.00039 / 0.000369） |
| `p_plain_p21`（何も共有しない） | 134 | 13 | y 座標（C1 0.669629 / 0.669647）、y の su（O3 0.00011 / 0.000101） |
| `p_plain_pna21`（何も共有しない） | 137 | 8 | z の su（C1 0.00039 / 0.000374） |

- 差は極性の軸に沿う（P 1 21 1 は y、P n a 21 は z）。座標は、見た原子で同じ向きの平行移動に見える。大きさは、EXYZ の入力で 9e−6（seed 2）と 4.6e−5、3.7e−5（seed 3）、何も共有しない対照で 1.8e−5。su は 4〜20 %。
- 何も共有しない対照でも、同じ種類の差が出る。EXYZ だけの差とは言えない。原点の差は `docs/findings/shift-rule.md` §9（極性の原点は未解決、製品化の判断は変えない）と `tests/shelxl/test_cod.py` の KNOWN の I-9（極性の軸に沿う重原子の su）に記録がある。同じ種類と見られる（確かめてはいない）。
- su の差（極性の軸）: EXYZ の入力では C1 で 15〜19%、EXYZ の無い対照では 4〜8%（shelxl を基準にした差。表の値は 2 けたなので、丸めの幅を含む）。I-9 は、EXYZ が無くても極性の方向の重い原子の su が数 %〜20% 違うと記録している。EXYZ の差は I-9 の範囲に入るので、EXYZ の寄与と I-9 は切り分けられていない（確かめていない）。
- smtbx の `origin_fixing.h` は、各 scatterer の重みを、その scatterer の site 成分に足す（`add_to`）。共有した座標には 2 原子分の重みが集まる（コードを読んだ結果）。対照にも同じ種類の差があるので、これが差の原因かは確かめていない。指示どおり原因は追わない。
- 扱い: 指示のとおり、極性の空間群の **EXYZ** は止める（`build` の `unsupported`、`_polar_origin_with_shared_sites`）。EADP は止めない（原点の行は U を含まない。何も共有しない対照と同じ差の範囲なので、極性の群そのものの扱いは I-9 のまま）。P 1 も同じ判定で止まる（3 方向が浮く群。P 1 は観察していない）。
- 試験: `tests/unit/test_shared.py` の `test_exyz_in_a_polar_space_group_is_refused_by_the_model`（P 1 21 1 の EXYZ は止まり、EADP と P -1 は止まらない）。

### 調整用の入力（規則や選び方を決めるのに使った入力）

P2(1)/c の合成構造（`eadp_synth.py`、seed 1〜3）。括弧は比べた項目の数と基準外の数。

- EADP の異方性: 2 原子（127 / 0）、3 原子で命令の順が逆（120 / 0）、つながる 3 つの命令（120 / 0）、ファイルの順を入れ替えた入力（105 / 0）、範囲 `C1 > C3`（120 / 0）。
- EADP の等方性: 2 原子（41 / 0）、3 原子で逆順（41 / 0）。
- EXYZ と EADP の混合サイト（C と N、占有率 `21` と `-21`、FVAR 2）: 異方性（146 / 0）、等方性（49 / 0）、逆順（146 / 0）、占有率が等しい（138 / 0）、3 サイクル（136 / 0）、混合サイトの 3 サイクルと 5 サイクル（146 / 0 と 146 / 0）。
- 20-1 との組（自由変数の U、固定の Uij）: 最初の原子が `21.0`（135 / 0）、2 つめが `21.0`（131 / 0）、2 つとも別の自由変数（135 / 0）、複数の欄（123 / 0）、固定の最初・2 つめ（127 / 0、131 / 0）、等方性の自由変数の最初・2 つめ（46 / 0、45 / 0）。
- restraint（鎖状の 8 原子）: DFIX（129 / 0）、DELU（129 / 0）、SIMU と ISOR（129 / 0）、RIGU（129 / 0）、SADI（129 / 0）、全部（129 / 0）、群の中の原子の間の DELU・SIMU・RIGU・ISOR（129 / 0）、等方性の DFIX（45 / 0）。
- riding H（HFIX 23・43・137）: 親が群にある（105 / 0）、親が群の最初（105 / 0）、AFIX 43 と 137（104 / 0）。
- 占有率の自由変数: PART 1・2 の無秩序で 2 つの部分の U を共有（152 / 0）、同じ名前の 2 つの PART（152 / 0）、SUMP つき（154 / 0）、SADI つき（152 / 0）。
- 混合サイトでの restraint: SADI（C2 から C1 と N99 への距離、146 / 0）、SIMU と ISOR（146 / 0）。同じ座標の 2 原子の間の DELU と RIGU は、takanawa が距離 0 の対としてすでにエラーにしている（`DELU pair has zero separation`）。
- `L.S. 0`（89 / 0）、`L.S. 3`（127 / 0）。
- 非正値のしきい値: 一般位置の 2 原子（GP1、GP2）の U が非正値で、shift を止めた 1 サイクルと 3 サイクル。shelxl も takanawa も群の 2 原子に最初の原子の U を下限・上限で直した値（0.7495 0.5 0.7495 0 0.7505 0）を書き、NPD の原子の一覧と個数の行が合った（XNPD .01 でも。異方性 8 本、`test_eadp_npd_shelxl.py`）。等方性の群（C6 と C9。C6 の U = −0.45、−0.0005、2.5、C9 の U = 0.03。1 サイクルと 3 サイクル）は、shelxl も takanawa も群の U（C6 の値）だけを直し、C9 もその同じ値になった。−0.45 は −0.001（1 サイクルと 3 サイクル）、2.5 は 2.0、−0.0005 は下限 −0.001 の内なので動かない（C9 も −0.0005）。C9 の 0.03 は残らない。原子ごとに直す形なら C9 は 0.03 のまま残るので、この 4 本で区別できる（同じファイル、2026-11-07 の直しで C9 を 0.03 にした）。統計（R1 など）は NPD の入力では EADP の無い同じ入力でも shelxl と合わない（spec §8.7 4）ので比べていない。空きの場所に置いた 2 原子（密度のない場所で U が上限へ向かう入力）は、EADP の無い対照でも 2 つのプログラムが合わない（対照で 111 項目と 36 項目が基準外）ので、使わなかった。

基準外が出たのは次の 2 つで、どちらも EADP・EXYZ の規則の差ではない。
- 混合サイトの 1 サイクルだけ（`t_eadp_exyz_ls1`、`t_eadp_exyz_ls1_far_osf`）: 149 項目中 117（OSF の初めの値が収束値に近くても）。FVAR 2 の su が 0.03 と大きい、ほぼ縮退した正規方程式の初めの一歩で、座標の差は約 0.5 su。3 サイクルと 5 サイクルでは基準外 0 になる。EADP も EXYZ も無い入力（`t_plain_ls1_far_osf`）の 1 サイクルで、osf の初めの値が収束値から遠いときも 108 項目が基準外になるので、1 サイクルだけの比べは使わない。
- `EADP` の最初の原子に負の自由変数の U（`-21.0`）: shelxl は FVAR を精密化し、takanawa は最初から止めるので比べていない（上の観察）。

### 調整外の入力（規則や選び方を決めるのに使っていない入力）

空間群・seed・原子の並びを変えた合成: P b c a、P -1、C 2/c、P 2(1)2(1)2(1)（`h_` の入力）。

- EADP: P b c a で 3 原子（146 / 0）、P -1 で 2 つの群（73 / 0）、C 2/c で原子の順を入れ替えた 2 原子（129 / 0）、P 2(1)2(1)2(1) の範囲（129 / 0）、等方性の P -1（37 / 0）と P b c a でつながる 2 つの命令（50 / 0）。
- EXYZ と EADP: P b c a（161 / 0）、P -1 で逆順（122 / 0）、C 2/c の等方性（49 / 0）。
- 20-1 との組: P b c a で U22 の自由変数（151 / 0）、P -1 で U11 と U33 が固定（105 / 0）。
- restraint（DELU と SIMU）: P 2(1)2(1)2(1)（140 / 0）。
- riding H（HFIX 23）: P b c a（124 / 0）。
- PART の無秩序: P b c a（SADI つき、142 / 0）、P -1 の等方性（52 / 0）。
- COD の実データ（`tests/data/cod`、ACTA を外し、親が riding H を持つ異方性の原子の EADP を足した）: 1566848（EADP C2 C4 C5、314 / 0）、2243923（EADP C11 C12、133 / 0）、2023204（EADP C3 C5 C8、242 / 0）。いずれも収束後。
- COD 2022811 を 2023204 に替えた理由（fb70e00、2026-11-07 に記録）: 2022811（C 1 2/m 1）は spec §2・D-51 の C2/m の鏡映面上の CH3 に既知の差があり、比べ合わせの行がそれで基準外になる。EADP の規則の差とは切り分けられない。加えて、EADP の原子が特殊位置に来て止まる（build の特殊位置の拒否）。そのため、EADP を 3 原子に足せる 2023204 に替えた。

### COD の 2020000 と 2023004（EADP の実データ）

2026-11-10 の step 22b の結果と、元の AFIX 群を残した 2020000 の比較は [negative-part.md](negative-part.md) を参照。以下は step 21 当時の記録。

どちらも収束後の比べは**できなかった**。外した命令と理由:

- 2020000（EADP 27 行、100 原子、PART -1・-2）: ACTA を外した。それでも takanawa が riding の群（AFIX 13・23・33・43）で `BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C112 BONDS TO C212 O112 O212`（PART -1 と -2 の原子が互いに結合とみなされる）で止まる。これは EADP の行を除いた入力でも、main でも同じ。そこでその AFIX の群と H 原子を外した。外すと takanawa は動くが**収束しない**（15 サイクルで shelxl は最大 shift/su 0.033、takanawa は 4.7 で、PART -2 の原子が約 4 サイクルの周期で振動する。EADP つきで 60 サイクル走らせても同じ。EADP の行を除いた入力も 40 サイクルまで収束しない）。1 サイクルでは 974 項目中 841 が基準外、EADP の行を除くと 981 項目中 856 が基準外で、同じ程度（I-31 と同じ種類の、負の PART と SAME を含む入力の収束の差と思われる。原因は調べていない）。PART を正（PART 1・2）に読み替えても同じ（20 サイクルで 917 項目中 303 が基準外、Restrained GooF は shelxl 1.528、takanawa 1.67）。2 サイクルでは Restrained GooF 以外の統計は合い、パラメータは 946 項目中 420 が基準外（約 1.5 倍の su 以内の差）。
- 2023004（EADP 4 行、65 原子、TWIN と BASF）: ACTA、TWIN、BASF を外した（双晶の則なしの精密化になり、報告されたモデルではない）。takanawa が O-H の群（AFIX 147）で `O1 NOT BONDED TO SUITABLE ATOM FOR AFIX` と止まる（EADP の行を除いた入力でも、main でも同じ）ので、その 2 つの群と H 原子を外した。外した入力では R1 が約 0.15、wR2 約 0.45 の収束しないモデルで、60 サイクル後も shelxl の最大 shift/su は 1.28 のまま同じ値を繰り返し、takanawa は 6.6 だった。1 サイクルの比べは 786 項目中 640（EADP の行を除くと 789 項目中 650）、2 サイクルは 774 項目中 530 が基準外で、これも EADP の有無で変わらない。

この 2 構造の EADP の部分（群の値が同じ、パラメータの数が同じ: 2020000 は 326 で shelxl と一致、2023004 は 341 で一致）は、数が合っただけで、値の一致は確かめていない。

試験（2026-11-07）: `h_cod_2020000`、`h_cod_2023004` は値の比べを `xfail(strict)` にした（step 22。負の PART の問題は持ち主の決定で step 22 へ。2023004 の理由は TWIN と BASF を外したこと）。両方が最後まで走ったことは、xfail の外の `test_cod_not_converging_runs_to_the_end_in_both` で確かめる（値の試験と同じ実行を使う。止まると「takanawa finished」などの行になる）。パラメータの数は、1 サイクルの `h_cod_2020000_ls1`（326）と `h_cod_2023004_ls1`（341）で確かめる（`test_cod_parameter_count_with_eadp_agrees_with_shelxl`。収束は要らない）。`h_cod_2243923_eadp` は SLOW に入れた（133 / 0）。

## 全体の試験

2026-11-07 のレビューの直しを入れたコミット（7551e9f）で `PYTHONPATH=src env/bin/python -m pytest -q`（`-m 'not slow'` が既定）: **3640 passed、18 skipped、2 xfailed、failed 0**（523 は slow で選ばれない）、33 分 44 秒。直す前（b69e8bd）は 3631 passed、520 deselected。増えた 9 本は、`test_shared.py` の 5 本（後ろの原子の負の自由変数、riding U と異方性の親の MIXED、`apply_shared=False` の読み、極性の EXYZ の拒否、同じパラメータを 2 つの constraint が縛る組）と、`test_res_layout.py` の 4 本（REM・空行・PART・AFIX を挟む形）。slow の 3 本は、`h_cod_2243923_eadp` と件数の試験 2 本。

警告 5 件（`refine.py` の `invalid value encountered in divide`、`test_stop_read.py` の atom 行の試験）は main でも同じ（main の同じ試験で 5 件）なので、この変更の前からある。

直す前の 3631 は、main（e3b8a56）の 3516 passed に、新しい試験の 115 を足した数だった。

shelxl が戻ってこない入力（EXYZ と `L.S. 0`、EXYZ の `C2_$1`）を `takanawa.dev.shelxl.run` で回すと、`subprocess` の timeout では apple/container の VM が止まらず、CPU を 1 つ近く使い続ける。観察に使った `probe_eadp_exyz.py` は新しい形で `start_new_session` と `killpg` で止めるが、この作業中は古い形で回した分が残った（`container list` で見え、`container stop <id>` で止める）。

## main とのバイト比較

EADP・EXYZ の無い 7 入力（`scripts/dev/bytes_eadp_exyz.py`、`out/eadp-exyz/bytes/`）で、main（e3b8a56）とブランチの `.res`、`.lst`、標準出力を、日時と経過時間の行を除いて比べ、全部一致した。入力は、異方性と等方性の合成 P2(1)/c、restraint 6 種を同時に使う鎖、riding H（HFIX 23・137）、20-1 の自由変数 U、PART の無秩序、COD 1566848。もう 1 入力は**意図した違い**で、FVAR と原子の間に DFIX と REM がある入力は、WGHT と FVAR を原子の直前に書くようにした（shelxl に合わせた。上の観察）ので `.res` の WGHT と FVAR の位置が main と違う。

2026-11-07 のレビューの後に回し直した（`.res` の書き方と比べ合わせの直しを含む）: 一致 7（上の 7 入力すべて、COD 1566848 を含む。`.lst` と標準出力も一致）、意図した違い 1（`fvar_before_other_instructions`、`.res` の WGHT と FVAR の 2 行が REM の後へ動く。日時の行を除くと、ほかの行は同じ）。

## spec の文案

オーケストレーター向けの案（まだ仕様ではない）。

- §5 の `EADP, EXYZ` の行（今は「エラー」/「[段階 3]」）:
  - 内容: 一般位置の原子の EADP・EXYZ を受け付ける（D-91）。原子名は restraint と同じ規則で読む（残基 `_n`・`_LIG`・`_*`、範囲 `A > B`（範囲の中の H は入れない）、PART `^a`、名前が複数の PART にあれば全部）。複数の命令の一覧は、同じ原子があればつなぐ。群の「ファイルの順で最初の原子」が値と U の符号（自由、固定、自由変数）を決め、他の原子の符号は shelxl と同じく黙って捨てる（その自由変数は使われない FVAR になる）。EADP の等方性と異方性の混在、`<`、`$C`、数、名前の誤りは shelxl と同じエラー。名前のない EADP・EXYZ と 1 原子の一覧は何もしない。
  - 未確認としてエラー: 特殊位置の原子、riding U（`U = -T`）、AFIX 群の原子、群のどれかの原子が負の自由変数の U を持つ EADP、固定・自由変数の座標を含む EXYZ、AFIX 群の親を含む EXYZ、`L.S. 0` の EXYZ（shelxl が戻ってこない）、EXYZ の群の 2 原子の間の DFIX・DANG・SADI・SAME、極性の空間群（原点が連続に動く群）の EXYZ（極性の軸の座標と su が shelxl と合わず、EXYZ の無い対照にも同じ種類の差がある。I-9 と切り分けられず、確かめていないので止める。数は「極性の空間群」の節の 4 入力のもの。su の差は EXYZ で C1 の 15〜19%、対照で 4〜8%）、同じパラメータを 2 つの constraint が縛る組（群の 2 つめ以降の原子だけを検出する。最初の原子は policy が受け持つ）、`LAST`、対称等価（`_$n`）の名前。
  - 状態: [済]（step 21）。
- §6.1（D-94）: EADP・EXYZ は smtbx の `shared_u`・`shared_site` で独立変数を減らし（ファイルの順で最初の原子が参照）、20-1 の一次変換は群の最初の原子の符号（自由変数、固定の欄）にだけ使う。各サイクルの後に、群の U が等しいこと、EXYZ の座標が等しいこと、符号つきの U の欄がその値のままであることを確かめ、崩れたら原子・サイクル・欄を示して止める。`_verify_parameter_relations` は EADP の無い入力（20-1 の coded U）にも効く（符号つきの U の欄は群の有無によらず確かめる）。
- §9.1（.res）: EADP・EXYZ の行は元のまま残し、各原子に群の値と最初の原子の符号を書く。WGHT と FVAR は、入力の FVAR の位置にかかわらず、最初の原子より前にある最初の RESI・PART・群を開く AFIX の直前、なければ最初の原子の直前に書く（shelxl の挙動。`res-layout.md` §4 の追記、2026-11-07 に REM などを挟む形を確かめた）。
- §8.7: 共有した U の下限・上限と NPD の持ち上げは、群の原子ごとではなく共有した U に効く（一般位置の 2 原子、XNPD つきで shelxl と一致。等方性の群では U の違う 2 原子（C9 の U = 0.03）も、共有した U の値になる）。
- §13.1: D-91 の段階 3 の一覧から EADP・EXYZ（一般位置）を済にする。特殊位置の原子との組は 22 に残す。
- §13.2: 収束しない実データ（COD 2020000・2023004）は、EADP の行を除いても takanawa が収束しない、または riding の群で止まる（EADP と無関係）。負の PART を含む入力の収束の差（I-31 と同じ種類と思われる）として記録する。値の比べは xfail（step 22）、パラメータの数と、両方が最後まで走ったことは試験で確かめる。
