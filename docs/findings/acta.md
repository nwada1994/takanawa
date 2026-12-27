# ACTA を読んで精密化を続ける（2026-12-22、issue #9、D-148）

持ち主の決定（2026-12-21、0.5.0 まで）: ACTA のある .ins を止めず、「CIF は書かない」と警告して精密化を続ける。0.6.0 からは `name.cif` を書き、この警告は無い（issue #11、D-162、`cif-output.md`。以下の「CIF は書かない」は当時のこと）。0.3.0 までは ACTA のある .ins は `.res` を空にして止まり、終了コードは 0 だった。

shelxl 2025/1（`-t1`）で、ACTA の有無だけが違う入力を比べ、ACTA が変えるものを調べた。takanawa は CIF 以外の全部を shelxl に合わせた。調べの道具は `scripts/dev/probe_acta.py`、試験は `tests/unit/test_acta_reading.py`（単体）と `tests/shelxl/test_acta.py`（shelxl との比べ）。

## 1. 調べ方

- COD の 82 構造（`tests/data/cod`。HKLF 5 が 17、TWIN/BASF、EXTI、ABIN、SHEL、OMIT、restraint、PART を含む）。deposit の .res から、ACTA が暗黙に入れるもの（BOND、CONF、HTAB、MPLA、RTAB、LIST、FMAP、PLAN、GRID、WPDB、SIZE）を除き、L.S. 3 にした入力を 3 通りに回した: そのまま、`ACTA` を足したもの、ACTA の代わりに `BOND`・`FMAP 2`・`LIST 4` を足したもの。.ins の ACTA の数、NOHKL、前後の命令との組は、COD 2243923（Cu、d_min 0.836 Å）で 150 通りほど。
- 合成の入力（`tests/shelxl/probe.py`。P2₁/c、riding のメチル、2 か所に分かれた水。データは各反射が 1 回ずつ）。

## 2. ACTA が変えるもの

結果は、82 構造で ACTA は **`BOND`・`FMAP 2`・`LIST 4` を書いたのと同じ**で、そのほかに 3 つの違いがある。精密化の座標・U・占有率・su・R1・wR2・GooF・`.res` の原子の行は、ACTA の有無で変わらない（`.res` の違いは ACTA の行、`REM Highest difference peak` と Q 行だけ）。

| ACTA が変えるもの | 内容 |
|---|---|
| BOND | 名前のない `BOND` を書いたのと同じ（`BOND $H` ではない）。入力に `BOND $H`、`BOND 1` などがあれば、それがそのまま効く（表は 1 つ）。`BOND C1` や `BOND C1 C2` のように名前のある行だけがあっても、ACTA の分の表が書かれる |
| FMAP | `FMAP` が無いとき `FMAP 2`（軸なし、格子は shelxl が決める）。PLAN の既定は 20 個。`FMAP 2 53`、`FMAP -2`、`FMAP`（数なし）、`GRID`、`PLAN n`、`PLAN -n` は、入力の命令がそのまま効く。`FMAP` が何行かあれば最後のもの |
| LIST | `LIST` が無いとき `LIST 4`（`name.fcf` が LIST 4 の形）。`LIST 6` などがあればそれ。何行かあれば最後のもの |
| `Reflection statistics` | 2 つめの列（CIF: full）の d が変わる。ACTA が無いと 0.833 Å（sin θ/λ = 0.6）。ACTA だけだと、データが 0.833 Å まで届かないとき（d_min が 0.833 より大きい）d_min（2 つの列が同じになる。82 構造のうち 5 つ）、届くときは 0.833 のまま。`ACTA 2θ` では、CELL の波長で d = λ/(2 sin(2θ/2))。データの d_min より小さい（2θ がデータの端より大きい）ときは d_min。180 以上は d_min。見出しの `d > 0.836A (CIF: full)`（`d >88.339A` のように 10 Å 以上は空白なしの `%6.3f`）と、found / possible と Friedel 対の行の 2 つめの列が変わる |
| 標準出力 | `** Cell contents from UNIT instruction and atom list do not agree **` が標準出力にも出る（ACTA が無いと name.lst だけ。`unit.md`）。位置は `Systematic absence violations` の行の次 |
| 標準出力と name.lst | 入力のどの反射にも同値の反射が無いとき（読んだ反射の数 = 独立な反射の数。R(int) 0.0000）、` ** WARNING: Input data appear to be merged: CIF file will be incomplete **`。標準出力では `Read instructions and data` の次の警告の並びのあと、`Data:` の前。name.lst では `Systematic absence violations (I>3sig(I)) before merging` の行と `Inconsistent equivalents` の間（前後に空行 1）。2243923 のデータで、独立な反射だけにすると出て、同値の反射が 1 つ入ると出ない。HKLF 5 と ACTA の無い入力には出ない |

ACTA が入れないもの: CONF、HTAB、MPLA、RTAB、WPDB、SIZE（入力にあれば効くが、ACTA は足さない）。Q ピークの表（PLAN）は FMAP 2 のあとの既定のもの。`.cif` の中身は `cif-output.md`（ACTA が無ければ takanawa も書かず、前からある `name.cif` には触らない）。`NOHKL` は CIF の中身だけを変える（`.lst`、`.fcf` に違いは無い）。

ACTA の読み方:

- `ACTA`、`ACTA 2θ`、`ACTA NOHKL`、`ACTA 2θ NOHKL`、`ACTA NOHKL 2θ`（大文字小文字は問わない）。ACTA の行は全部読まれ、**最後のもの**が効く（`ACTA 50` のあとの `ACTA` は数なし）。HKLF のあとの ACTA は読まれず、効かない（`ACTA FOO` を置いても止まらない）。
- UNIT の前に置くと `UNIT MISSING`（TWST と同じ）。
- 2θ は 1 以上（1 は d = 88 Å）。1 未満は `PARAMETER OUT OF RANGE`。数が 2 つ（`ACTA 50 60`、`ACTA 50(2)` の su も 1 つ）は `WRONG NUMBER OF NUMERICAL PARAMETERS`。数でない語、2 つめの NOHKL、`NOHK` は `ATOM NAMES NOT ALLOWED`。`ACTA 1e6` は shelxl では数が 2 つの扱い（`WRONG NUMBER ...`）。takanawa は指数の書き方を前から受けつけない（`syntax.md`）ので、別の文で止まる（既知の差）。

## 3. 止まる形

読み込みが終わってから（HKLF の行のあと、反射を読む前）、次の順に調べて、最初のもので止まる。`.res` は空、古い `name.fcf` は残る。DFIX の `No match`、`CANNOT OPEN FILE x.hkl`、空の .hkl より前に止まる。標準出力と name.lst の行は ` ** … **` の 1 行だけ。

| 順 | 条件 | 文 |
|---|---|---|
| 0 | 対称心の無い空間群（LATT が負）で MERG 3 か 4 | `ACTA requires MERG <3 for non-centrosymmetric space group` |
| 1 | 最後の L.S./CGLS が CGLS（`CGLS 0` も） | `CGLS incompatible with ACTA` |
| 2 | L.S. の数が 0、または L.S. も CGLS も無い（`L.S. 0 0 0` も） | `L.S. 0 incompatible with ACTA` |
| 3 | 最後の FMAP の code が 2 でない（3、4、5、6。`-3`、`3.5` も 3） | `FMAP  3 incompatible with ACTA`（`FMAP` と数字の間に空白 2 つ。`%2d`） |

順 0 は 2026-12-27 に足した（issue #11）。CGLS、L.S. 0、FMAP 3、HKLF 5 のどれと重なってもこの文が出ることを SHELXL で 1 本ずつ見た。対称心のある群の MERG 3、4 は止まらない。0.5.0 は MERG 3 を警告つきで受け付けていた。

`L.S. -2` は 2 サイクル走る（takanawa は負の数を前から受けつけない、D-58）。ACTA の数の誤りは読み込みの途中で、その行で止まる（shelxl の name.lst の写しもその行までで終わる。takanawa は HKLF の行まで写す。文は同じ）。

## 4. takanawa の動き

- 精密化が終わると `name.cif` を書く（`cif-output.md`）。`.res` には ACTA の行がそのまま残る。0.5.0 までは代わりに「CIF は書かない」の警告 1 行を出した。
- 暗黙の BOND、FMAP 2、LIST 4 は、`ins.acta` を見て使う側（`job._bond_tables`、`fourier.settings`、`job.list_code`）が足す。`ins.records`（`.res` に書く元）には足さない。
- `Reflection statistics` の d は `reflections.cif_full_d(ins)` と `reflection_statistics(…, full_d)`。上の CIF: full の 2 つめの列は、d_min が限界以上なら 1 つめと同じ。
- 止まる形は `policy.acta_conflict`（読み込みの文は `insfile._read_acta`）。

## 5. 比べた結果

- 82 構造: ACTA = BOND + FMAP 2 + LIST 4 は、.lst、.res、.fcf、標準出力が時刻とメモリを除いて同じ。例外は上の 3 つ（CIF: full の d（5 構造）、Cell contents の標準出力（1 構造）、merged の警告（合成の入力））。
- takanawa と shelxl（`tests/shelxl/test_acta.py`）: 通常の 2 件（COD 2243923 と 2023085 に ACTA だけを足したもの）と slow の 49 件が通る（51 件、約 6 分）。ACTA だけを足したもの（COD 2243923、2023085、合成、HKLF 5 の 2023092、双晶 2020017、EXTI の 2023023、d_min が 0.833 より大きい 2023450 と 2023137、糖 2244206 ほか）、ACTA の数（50、100、52.5、40 NOHKL、NOHKL 60、1000）、命令との組（BOND $H、BOND C1、FMAP 2 53、PLAN 5、PLAN -5、LIST 6、CONF と HTAB、GRID、MORE -1）、deposit の命令と ACTA をそのまま残したもの、止まる 12 形（文、.res が空、古い .fcf が残る）。見たのは .lst の形（`listing_format_check`）、反射の節、BOND の表、highest peak と deepest hole、Q ピークの数、ACTA の行、`.fcf`（LIST 4 の見出し・順・Fo²・σ）、標準出力の ` ** ` の行。
- 精密化が数サイクルの入力では、BOND の値と Fc² が shelxl と 0.05σ ほど違う（収束していないための差。収束した入力の比べは前からの試験）。BOND の表の、等距離の結合の並びと対称操作の番号は、前からの警告（`connectivity equal-distance order not verified` など）が出るとき行の順を比べず、各原子の距離の並びで比べる。

## 6. 既知の差と、していないこと

- FMAP の code の範囲: shelxl は `FMAP 0`、`FMAP 1`、`FMAP 7` 以上、`FMAP 0.5`、`FMAP -1.5`、`FMAP 6.9` を ACTA の有無にかかわらず `PARAMETER OUT OF RANGE` で止める（`FMAP 1.9`、`-6` は通る。丸めの規則は分からない）。takanawa は前から FMAP の範囲を調べず、ACTA が無ければ警告で続ける。ACTA があれば code が 2 でないので `FMAP  n incompatible with ACTA` で止める（文が違う）。
- `L.S.` に数のない行が `L.S. 5` のあとにあるときの扱いは、確かめていない。
- ACTA と同時の `EXTI`/`SWAT` の警告（`Extinction (EXTI) or solvent water (SWAT) correction may be required` は shelxl が標準出力に出す。takanawa は条件が分からず、別の警告を出す。前から）。
- CIF の中身と `ACTA` の `NOHKL` は `cif-output.md`。
- **`Input data appear to be merged` の条件は 1 構造で決めた**: 「入力のどの反射にも同値の反射が無い（読んだ反射の数 = 独立な反射の数）」は、COD 2243923 のデータ（独立な反射だけにすると出る、同値の反射を 1 つ入れると出ない）と、合成の入力で見て決めた。shelxl 自身の条件は分かっていない。同値の反射が一部にだけある入力、MERG の値（0、1、3）、Friedel の対だけが組になる入力、拒否された反射のある入力では確かめていない（`listing_values.appears_merged`）。
- **ACTA と一般の双晶**（0.4.0 で、一般の双晶の差フーリエを shelxl と比べて合ったので、この省略は無くなった。`GENERAL_TWIN_UNVERIFIED` は空で、`"FMAP"` を入れれば以下の振る舞いが戻る）: ACTA が暗黙に入れる `FMAP 2` は、一般の双晶（`policy.is_general_twin`）では確かめていない。書いた `FMAP` は双晶の確認（`_check_twin`）で止まるが、ACTA は警告にするという持ち主の決定なので、**精密化は止めず**、暗黙の FMAP 2 が要る出力（差の地図、highest peak と deepest hole、Q ピーク）だけを出さず、警告 ` ** Warning: ACTA implies an FMAP 2, which is not verified with this TWIN: no difference map is calculated, so there are no highest peak, deepest hole or Q peaks (line N) **` で名指しする。BOND の表と `LIST 4` の `.fcf` は出す。判定は `policy.general_twin_refuses_fmap` の 1 か所（一般の双晶が FMAP を受け付けるようになったら、`policy.GENERAL_TWIN_UNVERIFIED` から `"FMAP"` を外せば、書いた FMAP の拒否と、この省略が一緒に無くなる）。shelxl で比べていない（shelxl は FMAP 2 を計算する。takanawa が出さないのは、一般の双晶の差の地図を確かめていないため）。試験は `tests/unit/test_acta_reading.py`。
