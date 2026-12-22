# R_free（`L.S. n -m`、`L.S. n -1`、正の nrf。issue #9）

`L.S.`・`CGLS` の 2 つめの数 nrf。shelxl 2025/1（`-t1`）で見て、takanawa は shelxl と同じにした（2026-12-22）。調べの始まりは `plan-0.4.0.md` の 2 節。nrf = 0 の入力の結果と出力は変えていない。R_complete（`-g`、`-m` の起動の引数）は範囲の外。

## 1. shelxl で見たこと

### 1.1 nrf の 3 つの意味

| nrf | 振る舞い |
|---|---|
| 正 | 初めの nrf サイクルは ANIS を掛けない（1.7 節）。ANIS の無い入力では何も変わらない |
| −m（m ≥ 2） | 平均したあとの反射の m、2m、3m … 番目を精密化から外す（1.2 節） |
| −1 | `.hkl` の行の負のバッチ番号を使う（1.6 節） |

### 1.2 外す反射の選び方

平均したあと（MERG 2 は Friedel の相手を別に、MERG 3 は合わせて）の反射を、`.fcf` の順に並べ、**m、2m、3m … 番目**（1 から数える）を外す。`.fcf` の順は、類の代表（類の中で (l, k, h) が最大の指数。`fcf.representative`）の l、k、h の昇順。対称心の無い群でも同じで、Friedel の相手とは別々に選ばれる。OMIT h k l や SHEL で消えた反射、系統的な消滅の反射は並びに入らない（残った反射を数える）。

前の調べ（COD 2243923、2244034）の m = 2・3・7・10・20 に加えて、今回 m = 3・10・20 を COD 11 本（P1、P-1、P2₁/c、Pn、C2、Cc、Pca2₁、Pna2₁、P2₁2₁2₁、Pbca、R-3）と、合成の入力（反転双晶、EXTI、SWAT、ABIN、一般の双晶、CGLS）で確かめた。**規則（選び方、su の n_F、Flack、`-1`、ANIS）を決めるのに見たのは** 2243923、2244034 と、Flack と su の n_F を見た 2244206、2243787、2243994。**使っていないのは** 2023475、2023600、2023450、1571068、2023085、2023477。MERG 3 の P1（COD 2244034）は、外れた反射の数と R1(Free) の数が shelxl と同じ（236 と 240。R1 の値の差は MERG 3 そのものの差で、nrf の無い入力にもある）。

### 1.3 出力

外した反射があるとき（外した数が 0 でも `L.S. n -m` なら書く）:

- **標準出力・`.lst`・`.res` の REM**: `R1(Free) = 0.0384 for 436 Fo > 4sig(Fo) and 0.0388 for all 442 data`（R1 の行の**前**。`.res` は `REM ` を付ける）。外した反射が 0 本のときは `R1(Free) = 0.0000 for 0 Fo > 4sig(Fo) and 0.0000 for all 0 data`。
- **`.lst` だけ**: R1(Free) の前に 2 行（前後に空行 1 つ）。` Nfree(I>2sig)    436   Sum|Fo-Fc| 0.160237E+03   Sum(Fo) 0.417383E+04` と ` Nfree(all)       442   Sum|Fo-Fc| …`。数は `%7d` と `%10d`、和は Fortran の E 形式（`0.160237E+03`）。**和は Fc の尺度**（`.fcf` の Fo²/K と Fc²）で、R1 そのものは尺度によらない。0 本のときは 0 の 3 つ。
- **`Sigma-A = 0.9969 for reference set and 0.9975 for working set, ratio = 0.9994`**: `Principal mean square atomic displacements` の表と `atoms may be split and … NPD` の行の後（標準出力にもある）。外した反射が 1 本以上のときだけ。**式は見つからなかった**（4 節）。
- `.fcf`: LIST 4 は全部の反射を書き、外したものの印が `x`（ふつうは `o`）。**LIST 6 は外した反射を書かない**（類の全部の反射が外れた類は行が無く、一部が外れた類は残りの反射から作る。P1 の m = 10 で 2408 の類が 2352 になり、減った 56 は全部の反射が外れた類）。ただし**ヘッダの `_shelx_F_calc_maximum` と `_reflns_d_resolution_high` は外した反射も数える**（LIST 4 も LIST 6 も）。
- `Most Disagreeable Reflections`: 外した反射も入り、行の頭に `*`（99 行か 50 行の中に数える）。外した反射の重みは重みの式（`.ins` の WGHT a b、尺度 K）、Error/esd の平均 <wD²> は**精密化に使った反射だけ**の平均。`Fc/Fc(max)` の Fc(max) は**全部の反射**の最大。
- wR2・GooF・R1・重みの提案（WGHT）・フーリエ（`R1 = … for N unique reflections after merging for Fourier`、Q ピーク）・`Analysis of variance` は、精密化に使った反射だけ。Analysis of variance の組の境目は、使った反射の十分位（shelxl の `.fcf` から計算すると、外した反射を入れない場合が shelxl の境目に 8/9 合い、全部の反射の場合は 5/9）。
- 標準偏差（su）: n_F（Friedel の相手を 1 つと数えた反射の数）は**外した反射も入れた全部**の数。使った反射だけの n_F で takanawa が su を作ると、shelxl より大きく出た: 比（takanawa / shelxl）は P1 の m = 10 で 1.0138、m = 3 で 1.108、P2₁2₁2₁ の m = 3 で 1.107、R-3 の m = 10 で 1.058。√((n_F,全部 − p) / (n_F,使った − p)) が 1.0139、1.108、1.058 で、全部の反射を使うと 1.000 になる。限度 limse の掛かる途中のサイクルも、この su を通して変わる（これで P1 の最終の値も合った）。
- 古典の Flack x: 精密化に使った反射で当てはめ、su の自由度（n_F）だけ全部の反射で数える（P1 の m = 10 で 0.007(15) は shelxl と同じ）。**Parsons の x**: 外した反射も含めた対（`from 1889 selected quotients` は nrf = 0 の数と同じ）。外した反射の Fc² は、精密化で得たモデルから。
- `Reflection statistics`、`Unique reflections, of which … suppressed`、`Data:`、`Reflections read`: nrf = 0 と同じ（全部の反射の数）。

### 1.4 L.S. 0

同じ（`R1(Free)` の行、Nfree、`.fcf` の `x`、表の `*`）。osf が 1 でない入力は、nrf = 0 の L.S. 0 と同じ尺度の扱い（`spec` §8.1）。

### 1.5 外した反射の Fc

LIST 4 の Fc² と R1(Free) は、最終のモデルの F から（EXTI は Fo²/m と補正前の Fc²、SWAT は A²|F|²、双晶は成分を混ぜた強度）。**ABIN だけは、外した反射の Fc に `.fab` の A + iB を足さない**（shelxl は足さない。A + iB が大きく効く入力では R1(Free) が 0.36 と大きくなる）。`.fcf`（LIST 4 の `x` の行）、表の行の Fc²、R1(Free)、Nfree の和が全部その値で shelxl と合う。takanawa も同じにして、`Warning: the free reflections of R_free have no A + iB …` と書く。

### 1.6 `-1`: バッチ番号

`.hkl` の行の列 29〜32（I4）の整数。**同じ反射の等価な測定の全部が負のとき**、その反射を外す（COD 2243923 の 116 の類で）:

| 負の番号を付ける測定 | shelxl が外した反射 |
|---|---|
| 類の全部 | 116 / 116（P2₁2₁2₁ の Friedel の相手を別にした類は 420 / 423。残りの 3 つは平均後に無い類） |
| 最初の 1 つだけ、最後の 1 つだけ、最初以外の全部、前半だけ | 0 |

- 番号は −1 でなくてよい（−2 も外す）。正の番号（5）は外さない。番号の無い行（28 桁まで）は外さない。
- 書式: `%4d`、左詰め（`-1  `）、列 29 から `' -1'`、タブ+`-1` は負と読む。列 30 から右詰めにして 33 桁に延びる（`'   -1'`）形は数として読まれず、外さない（iotbx の `batch_numbers` も同じ）。takanawa は iotbx の読み（`reflections.read_batch_numbers`）をそのまま使う。
- 外した反射が 0 本でも、R1(Free)・Nfree の行は書く（`Sigma-A` の行は書かない）。
- 仮説は 3 つで決まった（全部 / 最初 / 最後 …）。

### 1.7 正の nrf（ANIS）

`L.S. n nrf`: **サイクル 1〜nrf は ANIS を掛けず（等方性のまま）、nrf + 1 から ANIS を掛ける**。最終の構造因子の計算も 1 サイクルと数える（n ≥ nrf なら異方性）。確かめ（COD 1573263、等方性にして ANIS を付けた入力）:

| `L.S.` | 各サイクルのパラメータ | 最終の計算 | REM |
|---|---|---|---|
| `4 0` | 94 × 4 | 94 | 94 |
| `4 1` | 44、94、94、94 | 94 | 94 |
| `4 2` | 44、44、94、94 | 94 | 94 |
| `4 4`（nrf = n） | 44 × 4 | **94**（最終の計算だけ異方性） | 94 |
| `4 9` | 44 × 4 | 44 | 44 |
| `6 2` | 44、44、94 × 4 | 94 | 94 |

ANIS で変わる原子は、その時の等方性の U から丸い原子の Uij（`anis.md` の 3 節）。takanawa はこれと同じパラメータの数と、収束した値になる（`L.S. 8 2`、`10 3` で shelxl の全部の値が合う）。途中のサイクルの値は shelxl と違う（`D-10`、ANIS の直後のサイクルの wR2 は 0.1035 と 0.1185）。`nrf = n` と、ANIS の原子の U が固定・自由変数につながるとき、DELU・SIMU・ISOR・RIGU・EADP との組は shelxl と比べていないので止める。

## 2. takanawa の実装

- `rfree.py`（新）: 選び方（`free_mask`）、バッチ番号（`batch_free_mask`）、`FreeSet`（全部・精密化に使う・外した反射）、R1(Free) の数え方（`statistics`）、行の形（`nfree_lines`、`r1_free_line`）、Sigma-A と ABIN の警告。
- `job.refine_files`: 平均のあとで分け、`Refinement` には精密化に使う反射を渡す（`Refinement.free` に外した反射）。`reflection_statistics` と ABIN の欠けた因子の検査は全部の反射。L.S. の後に `final.free = refinement.free_statistics(r1_scale)`。
- `Refinement`: `free_statistics`（外した反射の Fc²。`fcf.calculated_intensities` の写し）、`most_disagreeable(…, with_free_flag)`（外した反射を表に入れて星を付ける）、`_n_f_of_su`（全部の反射）、`apply_delayed_anis`（正の nrf の ANIS）。
- `fcf.py`: LIST 4 の行の計算を `calculated_intensities` にまとめ（nrf = 0 の結果は変わらない）、外した反射の行（`x`）と、ヘッダの最大と分解能に外した反射を入れる。
- `absolute_structure.ordinary`: 古典の Flack x と Parsons の x の反射の分け方（1.3 節）。
- `listing`、`job._final`、`write_res.tail_lines`: 行。`policy._check_nrf`: 受け付ける形と止める形。
- 開発の道具: `dev/listing_check`（R1(Free)・Nfree・Sigma-A の種類）、`dev/fcf_check`（状態の印）。

## 3. 比べの数（shelxl 2025/1、`-t1`）

`tests/shelxl/test_rfree.py`（通常 3 本、`-m slow` で 27 本。2026-12-22 に全部通った）:

- COD 11 本の m = 3・10・20、L.S. 0 と 4〜6 サイクル: 統計と全部の原子（座標、U、su。`compare`）、`Reflection statistics` 以下の節、R1(Free) と Nfree の数と値（数は同じ、R1(Free) は最後の桁の 1 まで、和は Σ|Fo| が 1e-4、Σ|Fo−Fc| が 1 %）、`.fcf`（LIST 4 の印 `x` を含む）、`Most Disagreeable` の表（99 行の行と値）、差フーリエの Q ピーク。
- 反転双晶、EXTI、反転双晶 + EXTI、SWAT、ABIN（A + iB 無しの癖を含む）、3 成分の一般の双晶、CGLS 300、nextra 20 との組、OMIT -4 と OMIT 2 0 0、HFIX 137 の CH3 と OH（L.S. 0 −10、位置 0.1 Å）、MERG 3 の数。
- `-1`: 全部の等価な測定に負 / 一部だけ（2 組）、書式（iotbx）。
- 正の nrf: `L.S. 8 2`、`10 3`（全部の値）、`6 9`（ANIS が働かない）、サイクルごとのパラメータの数。

## 4. 見つからなかったこと・記録だけ

- **Sigma-A の式**。shelxl の 10 本の `.lst`（外した反射が 2 本、5 本、100 本あまり）の値に合わせて仮説を試した: 振幅 |Fo|、|Fc| と、分解能の殻（1・5・10・20 の殻、等しい数）で規格化した E の、補正しない相関・補正した相関・積の平均・1 − 残差の比（重み 1 と 1/σ²）。いちばん近いものでも 0.0007〜0.0009 離れ、4 桁の値に合わなかった（P1 の m = 10 の 0.9969 と 0.9975 に対して、補正しない相関の 0.9992 と 0.9993）。外した反射が 2 本のとき 0.9992 と 0.9997、5 本のとき 0.9999 と 0.9997。持ち主の判断が要る点: 行を書かず警告で名指す（`Warning: the Sigma-A line … is not written`）形のままにしてよいか。
- 古典の Flack x の su は、n_F を全部の反射にすると shelxl より 0.2〜0.7 % 小さい（P2₁2₁2₁ の m = 3 で 0.1023 と 0.103）。nrf = 0 の入力にも COD では古典の Flack の差がある（COD 2243787 で x が 0.004、2243994 で 0.003）。記録だけ。
- Parsons の選んだ商の数が m = 3 で 1 つ違う入力がある（2243787 で 3000 と 3001、2244034 で 1886 と 1885）。境目の 3σ の差で、nrf = 0 の入力にもある。
- Q ピークの弱い極大（0.22 e/Å³、ノイズ）の位置が 0.03 Å 動くのは、nrf = 0 の L.S. 0 にもある（2023475）。
- 極性のある群（C2、Cc）で、原点を決める行（`spec` §8.1、D-127）のために、極性の軸に沿った座標と su が、外した反射があると shelxl と 0.1 su ほど違う（2023450 の ZN01 y で 7e-6、2243787 の BR1 z で 5e-6。su は 7e-5 と 1.1e-4）。nrf = 0 でも su は違う。
- 2023085 の H01（自由に精密化した水素、U の su が 0.014）の U の su が 1.5 % 違う（1 % の限度の外。nrf = 0 では合う）。
- `Analysis of variance` の組の境目は、`variance.py` の規則（9/10 が合う）のため、外した反射のある入力では値が 1〜2 つ違うことがある（P1・R-3 の m = 10 で 23 の値のうち 3 つ）。組の数と、組に入る反射が精密化に使った反射だけであることは合う。

## 5. 止めたままの形（`takanawa does not support … yet`）

- `nrf` が整数でない（`L.S. 4 -2.5`、`4 1.5`）。
- `nrf < 0` と HKLF 5（外す反射の選び方を比べていない）。
- 正の nrf で ANIS がある入力のうち、`nrf` = サイクル数、ANIS の原子の U が固定（10.04）や自由変数（21.0）、DELU・SIMU・ISOR・RIGU・EADP との組。
