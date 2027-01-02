# 反射と重み、EXTI、BASF の残りの形（0.6.0、issue #11）

公開の構造にあって takanawa が止まっていた形を、SHELXL 2025/1（`-t1`）の出力に合わせた調べ。調べの入力は合成
（`tests/shelxl/probe.py` とその非中心版、データは下の各節）と COD の CIF に入っている `.res` と hkl（番号だけを書く）。

## 1. `LIST 0`、数の無い `LIST`、`LIST 1`

指示では `LIST 0` の例とされた COD 4033323、2240596、4128130 の .ins は、`LIST`（数なし）である。
takanawa が数の無い `LIST` を「LIST 0」と名指して止めていた。

確かめたこと（合成の入力、`name.fcf` の list code を見た）:

| 入力の LIST（最後のものが効く） | ACTA なし | ACTA あり |
|---|---|---|
| 無し | 6 | 4 |
| `LIST 0`（`LIST 4`、`LIST 6` のあとでも） | 6 | 4 |
| `LIST`（`LIST 6` のあとでも） | 4 | 4 |
| `LIST 4`、`LIST 6` | その数 | その数 |

- **`LIST 0` は .fcf を書かないのではない**。何も書かないのと同じ（書かれる）。数の無い `LIST` は `LIST 4`。.res、.lst には行がそのまま写る。ほかの出力は変わらない。
- **`LIST 1`**: `LIST 6` と同じ行（Friedel の対を平均した類、代表の指数、(l, k, h) の順）で、1 行が
  `index h k l fobs F fcalc Fc 位相`（空白 1 つ区切り、F と Fc は小数 2 桁、位相は 1 桁）。F = √max(Fo'², 0)（Fo'² は `LIST 6` の値。負は `0.00`）、Fc = |F0|。**見出しも末尾の行も無い**。
  `LIST 1` でも ACTA の CIF と .lst は `LIST 4` と同じ（入力の写しの行だけが違う）。
- COD 4035151、4342381（`LIST 1`）: .fcf の行と指数は一致し、F と Fc の差は最大 0.01（印字の 1 単位）。4033323、4128130（`LIST`）: LIST 4 の .fcf が `fcf_check` で一致。
- `LIST 2、3、5、7、8、9` は止めたまま（issue #12）。`LIST 2` は `h k l Fo² σ 数` の見出しの無い形、`LIST 3` は別の見出しの CIF 形で、1 のように自然には出ない。
- 調べの中で見た、この変更の前からある CIF の差（main でも同じ）: COD 4342381 の K–C の結合と角が SHELXL の CIF にあって takanawa に無い。4128130 の `_diffrn_reflns_theta_min` が 3.130 と 3.123。

## 2. `MERG 0`、`1`、`3`、`4`

P2(1)2(1)2(1) と P2(1)/c の合成データ（同じ指数を繰り返したもの、対称同価と Friedel 対を混ぜたもの、系統消滅、`OMIT`、`SHEL`）で SHELXL の出力から決めた。比べは `tests/shelxl/test_merg_compare.py`。

### 何を平均するか
- `MERG 0`: 何も平均しない。指数はファイルに書いてあるまま。系統消滅は除く（違反の表の指数も書いてあるまま）。
- `MERG 1`: 何も平均しない。指数は同価の中の代表（(l, k, h) が最大のもの。非中心対称では Friedel 対は別）に置き換える。
- `MERG 2`（既定）: 対称同価を平均。`MERG 3`: Friedel 対も平均（中心対称では `MERG 2` と同じ）。
- `MERG 4`: `MERG 3` に加えて全元素の f'' を 0 にする。CIF の `_atom_type_scat_dispersion_imag` も 0.0000。.res の `DISP` は書いてあるまま。非中心対称で `ACTA` があると SHELXL は「ACTA requires MERG <3 ...」で止まる（takanawa も同じ）。

### `OMIT h k l`
- `MERG 0`: 書いた指数と同じ指数の測定だけを除く（同じ指数の測定はすべて）。
- `MERG 1`: `MERG 2` と同じで、代表の指数を書いたときだけその同価の組を除く。

### 数と表示（`MERG 0`、`1`）
- 精密化、R1、wR2、GooF、`_reflns_number_total`、`_refine_ls_number_reflns` は測定の数。
- su の n_F と古典的 Flack の su の自由度は、Friedel 対もまとめた独立反射の数（測定を 2 回書いても su は変わらない）。
- `Reflection statistics`、完全度、`_reflns_Friedel_*` は独立反射の組で数える。
- 標準出力の `Data:` の行と消滅の違反の行は無い。.lst は `Data suppressed, R(sigma)` だけで、R(int) と不一致の反射の表は無い。CIF の `_diffrn_reflns_av_R_equivalents` は `?`。
- LIST 6 の .fcf と差フーリエは、他の MERG と同じく Friedel の組に平均する。
- LIST 4 の .fcf は、`MERG 0` がファイルの順、`MERG 1` が代表の指数に置き換えたファイルの順を 623 行（ベクトル長）ごとに区切って、各区切りを (l, k, h) の順に並べたもの。

### Flack（`MERG 0`、`1`）
- 古典的な当てはめ: すべての測定を、それぞれ h と −h の |Fc|² と比べる。
- Parsons: Friedel の片側ごとに、Fo² と Fc² がどちらも自分の σ の 3 倍以上の測定だけを重み 1/σ² で平均し（σ は (Σ1/σ²)^−1/2）、両側にそういう測定がある対の商を使う。`MERG 2` の併合の重みではない。

### 残る違い
- `MERG 1` の LIST 4 で、同じ指数の測定どうしの順が SHELXL と違うことがある（SHELXL の並べ替えは安定でなく、規則は分からない）。値の組は同じ。SHELXL の Fc² は、同じ指数でも測定ごとに最後の桁（0.01）が違うことがある。
- 測定を 2 回書いた入力の 1 つで、収束後の GooF が 0.829（SHELXL は 0.830）。境目の丸めの違い。

### 受けないもの
`MERG 0`、`1`、`4` と `TWIN`、`ABIN`、`MERG 0`、`1` と R_free（`L.S. n -m`）は、比べていないので止める。HKLF 5 はこれまでどおり（併合しない）。

## 3. `WGHT a b c d e f` の 6 つの数

P2(1)/c の合成データ（`tests/shelxl/probe.py`）の `L.S. 0` と `L.S. 4` で、値を変えて SHELXL の出力から決めた。比べは `tests/shelxl/test_wght_extended_compare.py`。

### 重みの式

s = sin(θ)/λ、P = f·max(Fo², 0) + (1 − f)·Fc² として

    w = q / [σ²(Fo²) + (a P)² + b P + d + e s]

q は c = 0 なら 1、c > 0 なら exp(c s²)、c < 0 なら 1 − exp(c s²)。takanawa は Fo² の尺度で計算し、b P は K m、d + e s は (K m)² を掛ける（K は尺度、m は EXTI の倍率）。`EXTI`、`SWAT`、TWIN、HKLF 5、R_free、`BLOC`、CGLS で同じ式が使え、差フーリエ（重みを使うのは尺度の 1 回の当てはめだけ）も同じ。GPU の経路は a と b の重みしか作らないので、この形があるときは使わない（CPU で解く）。

### 表示

- .lst の重みの行は、c = d = e = 0 で f = 1/3 のときは今までの 1 行。それ以外は 2 行（`Weight = [    1.00 +    0.00 * exp (    0.00*s^2 ) ] / [ sigma^2(Fo^2) + 0.0000 +   0.50*P + (0.0300*P)^2 + 0.0000*s ]` と `where s = sin(theta)/lambda  and  P = Max (  0.33333*Fo^2, 0 ) + 0.66667*Fc^2`）。括弧の中は c の符号で 1/0、0/1、1/−1。欄に入らない数は Fortran の `*`。
- CIF の `_refine_ls_weighting_details`: c > 0 は分子が `exp[2.0000(sin\q/\l)^2^)]`（`^2^` のあとの余分な `)` も SHELXL のまま）、c < 0 は `{1-exp[...]}`。分母の項は 0 でないものだけを書き、負の値は `-` でつなぐ。f が 1/3 でないときは `P=(0.2000Fo^2^+0.8000Fc^2^)`。
- .res の `WGHT`（入力の値）: a は常に書き、そのあとは末尾の 0 を落とす。f が 1/3 のときは書かない。f が 0 のときも落とす（既定でないのに書かないのは SHELXL の癖）。f が他の値なら 6 つ全部。

### 次の WGHT の提案

探索の P には入力の f を使い、c、d、e は使わない（出力を固定した格子の試しで決めた）。c と d の入力では b が 0.001 まで一致する。e と f の入力では a が 0.0002、b が 0.02 まで違うことがある（格子の刻みの数段。初めの値の式の仮説を多数試したが、全部の入力に合うものはなかった）。

## 4. `EXTI`・`SWAT` と `FMAP -2`、自由変数

- `FMAP -2`（穴も Q ピークに並べる）は、`EXTI`・`SWAT` があっても `FMAP 2` と同じ地図で、SHELXL と合う。受ける条件を広げるだけで済んだ。
- 自由変数: U に結んだ自由変数（孤立原子の U など）と占有率の自由変数は、`EXTI`・`SWAT` の有無で扱いが変わらない（HKLF 4 と HKLF 5）。U に結ぶと takanawa は行列を小さくする道（`linear_constraints.py`）を使い、その道では `EXTI`・`SWAT` の行（.lst、.res、CIF の su）が出なかったので、縮めた行列の番号で取るようにした。`SWAT` では、最終の su の行列は別の物（`covariance_ls`）で、これもその物の共分散を使うようにした。座標に結んだ自由変数は、補正の有無にかかわらず今も止まる。固定（10+p）を混ぜた非等方 U・座標と `EXTI`・`SWAT` の組は、比べていないので止めたまま。
- 比べは `tests/shelxl/test_correction_free_variables_compare.py`（U の自由変数、占有率、`FMAP -2`、`EXTI`・`SWAT`）。COD では 2243250、2240596（`FMAP -2` と `EXTI`）と 7249421（U の自由変数と `EXTI`）が合った。CIF の結合・角の欠けや順の違いは `FMAP 2` の main でも同じで、この変更のものではない。7249421 の CIF の `_chemical_formula_sum` は C43.80（SHELXL は C43.81）で、和の丸めの境目。
