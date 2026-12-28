# HKLF の変換行列 (issue #11、spec D-167)

`HKLF n s r11 r12 r13 r21 r22 r23 r31 r32 r33 sm m` の行列、sm、m を SHELXL 2025/1 (Mac arm64、`-t1`) で調べた結果と、takanawa の扱い。入力は合成データと COD の構造で、`.hkl` を行列の逆で変換して HKLF に行列を置き、行列なしの計算や takanawa と比べた。

## 1. 行列の向きと数の個数

- h' = R h で、`r11 r12 r13` が R の 1 行目。自分の転置と違う順列行列で確かめた (行の向きなら単位行列の入力と同じ結果、転置なら R1 が 0.8)。
- HKLF の行の数 (n を含む) は 1、2、10〜14 個を読む。3〜9 個と 15 個以上は `** WRONG NUMBER OF NUMERICAL PARAMETERS **`。10 個なら r33 = 1。数のない `HKLF` は SHELXL が異常終了する (takanawa はこれまでどおり `no HKLF instruction`)。
- sm は絶対値が使われる (-3 は 3 と同じ)。0 なら sigma が 0 になり、0.1 に置き換わる。takanawa は負の sm で sigma が負になっていたので直した。
- m (13 番目) と 14 番目の数は、HKLF 4 では `.lst`、`.res`、`.fcf`、CIF が何も変わらない (batch 番号の有無、MERG 0 でも同じ)。HKLF 5 でも m = 3 は結果を変えない。takanawa は受け付けて、効かないと警告する。

## 2. 行列式

- |det| < 0.01 で `** HKLF MATRIX SINGULAR **`。`diag(0.0099,1,1)` と 0.1 倍の単位行列 (det 0.001) は止まり、`diag(0.01,1,1)` は通る。命令を読む段階で止まる (`.hkl` が無くてもこの文が先)。終了コードは 0、`.res` は空になる。
- det < 0 は止まらず、`Read instructions and data` の直後の端末と `.lst` の HKLF の行の後に `** Warning: HKLF matrix changes hand of axes **`。
- det は 1 でなくてよい。

## 3. 整数にならない指数

- h'、k'、l' と最も近い整数との差の**絶対値の和**が 0.2 を超える反射を捨てる。残す反射は丸める。
- h' は単精度で `r11*h + (r12*k + r13*l)` を作り、1000 を足して引いた値で判定している (指数 1 つなら境目は約 0.199982)。この式は境目の近くの乱数 72000 反射のうち 71999 個で SHELXL と一致した。残る 1 個は再現していない。
- `Reflections read` に数えられ、`rejected` にも入る。最初に ` %8d  Reflections with non-integral indices rejected` と書く。指数の範囲、Max. 2-theta、R(int) には入らない。
- MORE 3 では `Why rejected` に `%6.2f%6.2f%6.2f%12.2f%10.2f     non-integral transformed indices` (h'、s 倍した Fo^2、s と sm を掛けた sigma、理由ごとに 50 行まで) を、SHEL や OMIT の行とファイルの順に混ぜて書く。
- 理由を数える順は non-integral、sin(theta) > 1、SHEL、OMIT、消滅則。
- h' が 0 のときの符号は、macOS の SHELXL が `-0.00` (R の行に負の数があるとき。takanawa も同じ)、Linux の SHELXL が `0.00`。値は同じ。

## 4. sin(theta) > 1

- SHELXL は sin(theta) > 1 の反射を行列の有無にかかわらず捨てる (`Reflections with sin(theta) > 1 rejected`、MORE 3 の理由は `sin(theta) greater than 1`)。
- takanawa にはもともとこの扱いがなく、行列のない入力の出力を変えないため、**行列があるときだけ**捨てる。行列のないときの差は残っている。

## 5. 変換の前か後か

| もの | 指数 |
|---|---|
| `OMIT h k l`、`OMIT s 2theta`、`SHEL`、消滅則、MERG、TWIN | 変換後 |
| `.fcf` (LIST 4、6)、`.lst` の表、CIF の指数の範囲と数、R_free | 変換後 |
| `.fab` (ABIN) | 変換後 (ファイルの指数のままでは `No partial structure factors` で止まる) |
| CIF に埋め込む `.hkl` | 変換前 (ファイルそのまま) |

- CIF の `_diffrn_reflns_number` は読んだ数から rejected を引いた数。行列を書く CIF の項目はない。
- `.res` は HKLF の命令を写すが、`=` で続けた行は**1 行目だけ**を写し、続きを落とす。takanawa は全部の行を写す (この差は残す)。

## 6. 0 0 0 に移る反射

`diag(0.1,1,1)` で (1,0,0) のような反射は h' = (0.1,0,0) で残り、丸めると 0 0 0 になる。SHELXL は普通の反射として数える (merge 後の数が 1 増える)。takanawa は `takanawa does not support an HKLF matrix that takes a reflection to 0 0 0` で止まる。ファイルの終わりの行 0 0 0 は変換前の指数で見る。

## 7. HKLF 5

- 行列は全部の行 (component の行も) にかかる。単位行列は何も変えない。
- 整数にならない行は、群を作る前に捨てる。component の行はその行が消えるだけで、`read` にも `rejected` にも入らず、non-integral の数と MORE 3 の一覧にだけ出る。観測の行 (正の batch 番号) が捨てられると、その前の component の行は次の群に入り (その行を消したファイルと同じ)、`read` と `rejected` の両方に数える。
- N (BASF がないときの 1/N の N) は捨てる行も含めた全部の行から決まる。
- takanawa は、変換後に sin(theta) > 1 の行がある入力と、捨てた結果ファイルが component の行で終わる入力を断る (SHELXL の動きを確かめていない)。

## 8. takanawa の実装

- HKLF 4 の変換は `reflections.transform_array` の 1 か所で、`prepare` と、batch 番号の R_free (`job.py`) が通る。C++ の読み込みでも同じ配列を受けるので両方の道に効く。HKLF 5 は `hklf5.prepare` が行の単位で同じ `transform_indices` を使う。
- 行列の行列式と警告は、`.ins` を読んだ直後に見る (`job._check_hklf_matrix`)。
- 行列のない入力と単位行列の入力の出力は、この変更の前と 1 字も違わない (時刻、使ったメモリー、`.res` の checksum を除く。COD の 100 あまりの構造の `.res`、`.lst`、`.fcf`、CIF、端末を比べた)。
- 例外は sm が負の入力だけ。0.5.0 は sigma が負のまま計算し、警告なしに Fo > 4sig の数などが SHELXL と違った (2022811 で 1739 と 1736)。

## 9. 照合

`tests/shelxl/test_hklf_matrix_compare.py`、`tests/unit/test_hklf_matrix.py`。

- COD 4034172 (入力のまま。`HKLF 4 1 0 0 0.5 0 -1 0 1 0 0`、ファイルの約半分が整数にならない、TWIN、restraint): R1 0.0479、5184 反射、439 パラメーター、`_diffrn_reflns_number` 10700 が公表値と SHELXL に一致。`.lst` の反射の部分、`.fcf` の指数と順、CIF の反射の項目も一致。差は S1 の y の su の末位 1 だけ。
- COD の構造に順列、鏡映、1/2 や 1/3 の入った行列、det = 1/2 の行列を置いた場合 (OMIT、SHEL、MERG 2、LIST 4、LIST 6、ACTA、TWIN、ABIN、HKLF 5、R_free の両方の形): 反射の部分と `.fcf` の指数は一致し、数値は単位行列の入力と同じ範囲。
- COD 1540551 は手元の CIF が途中で切れていて (`.hkl` の終わりがなく、`+L.dfx` も無い)、収束もしないので公表値とは比べていない。同じデータを先に変換して行列なしで走らせると、takanawa と SHELXL の差は行列ありのときと同じ値になる。

### 行列と無関係と分かった差 (単位行列の入力でも同じ)

- 極性の軸の重い原子の su (D-127 の行): 2243994、2244034、2243787。
- `.lst` の GooF や wR2 の末位 1: 1571068、2022811、2243994、2023298 ほか。
- 2023092 の R1(Fo>4sig) 0.0675 と 0.0674。
- TWIN の 2108362 の `_diffrn_reflns_theta_min` (SHELXL 1.159、takanawa 1.689)。
- 反射が 1 つも残らない入力 (`NO REFLECTION DATA`) では、takanawa の端末に `Read instructions and data` の行がない。
