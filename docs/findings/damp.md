# DAMP: 対角の倍率と既定値（step 12d）

2026-10-25、`stage5/damp`（main d7e5993 から。main は a6a259d で spec v1.29）。spec D-55、decisions D53。
shelxl は SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。出力だけを読み、バイナリの解析・コードの流用はしない。

## 1. 結論

- shelxl は DAMP `damp limse` で、正規行列の対角を **(1 + damp/1000)** 倍する（式は I-28 で shelxl の
  出力と合わせて確かめた。`findings/i28-shift-scale.md` §5: DAMP 0、0.7、100 で、1 + damp/1000 の誤差は
  最大 5e-6）。ここでは既定の補い方を確かめ、takanawa の倍率を直した。
- DAMP の行が無いとき、数が足りないとき（`DAMP`、`DAMP 5`）は、足りない数を **damp 0.7、limse 15** とする。
- takanawa は damp を入力の単位のまま `ins.damp` と `Refinement.damping` に持ち、scitbx の
  `damping_value` に渡すところだけで 1000 で割る。既定は (0.7, 15)。

## 2. shelxl での既定の補い方

合成の入力: `tests/shelxl/probe.py` の `ins_text(ls_cycles=2)`（P2(1)/c、Mo Kα）。非 H 原子
（CO1、O1、N1、C1〜C3、O2A、O2B）の座標を、Cartesian の正規乱数（標準偏差 0.02 Å、seed 28）で
ずらした。データは真の構造から `hkl_text(d_min=0.8, seed=1)` で作った。DAMP の行は
`shelxl.edited(..., add=[行])` で FVAR の前に入れた。2 サイクル分の parameter 表（value、esd、
shift/esd）を比べた。ずらしたので limse が効く（1 サイクル目の最大 shift/esd 21.67 → 15.00、
2 サイクル目 15.07 → 15.00）。

| DAMP の行 | 比べた相手 | 表の差（最大） |
|---|---|---|
| なし | `DAMP 0.7 15` | 同一（値 0、shift/esd 0） |
| `DAMP` | `DAMP 0.7 15` | 同一 |
| `DAMP 0.7` | `DAMP 0.7 15` | 同一（limse 15 を確認） |
| `DAMP 5` | `DAMP 5 15` | 同一（limse 15） |
| `DAMP 5` | `DAMP 0.7 15` | shift/esd 0.04 違う |
| `DAMP 0 15` | `DAMP 0.7 15` | shift/esd 0.006 違う |
| `DAMP 0.0005 15` | `DAMP 0 15` | 同一 |
| `DAMP 0.7 1000` | `DAMP 0.7 15` | 表が違う（limse の縮みが無い） |
| `DAMP 0.7 5` | `DAMP 0.7 15` | 表が違う（1 サイクル目の縮みが 21.67 → 5.00） |

`DAMP 0.7 15` と行なしと `DAMP` は、この入力で表の全数字が同じ。damp 0.7 と 0（または 0.0005）の
違いは shift/esd で 0.006 あり、表で区別できる。このため、既定の 0.7 はこの比べで確かめられている。

## 3. 対角の倍率（takanawa）

- `tests/unit/test_damp.py`: scitbx の `do_damping` に入る前後の対角の比が `1 + damp/1000` に
  なることを、damp 0、0.7、5、100 で確かめた。`job.refine_files` の経路（行なし、`DAMP`、
  `DAMP 5`、`DAMP 0 15`）でも、入力の値が同じ倍率で対角に入ることを確かめた。
- 旧い単位（`damping_value=self.damping` のまま）に戻すと、この試験は 6 件落ちる（確かめた後、戻した）。
- 1 サイクルの最大 shift/esd（`DAMP 5` の probe、§2 と同じ入力）:
  旧 takanawa（1 + damp）9.959、新 takanawa 14.997、shelxl 11.250。
  shelxl の 11.250 は 14.997 に shelxl の 0.75 倍を掛けた値（11.248）とほぼ合う。0.75 倍は
  I-28 の shift の規則で、D-10 により製品には入れない。

## 4. shelxl との比べ（spec §2、L.S. 10、比べ合わせの `compare.compare`）

不合格の行の数（直す前 → 直した後）。DISP は両方とも shelxl の ACTA から学んだ値（spec §6.3）。

| 入力 | 直す前 | 直した後 | 残る行 |
|---|---:|---:|---|
| 2243994、`DAMP 0.7 15` | 2 | 2 | CU1 z su、N2 z su（印字の丸めの幅の外） |
| 2244206、DAMP の行なし | 0 | 0 | — |
| 2023249、`DAMP 0.7 15` | 19 | 19 | PART の O1B'、O1B" の su と FVAR 2 の su（同じ行。値の変化は 1e-5 以下） |
| 2243994、`DAMP 0.7 15`、DISP をゼロに | 257 | 32 | すべて z 座標だけ（約 8e-5 そろってずれる。極性の原点の既知の差、decisions D53） |
| 1566848、1573263、2023085（DAMP の行なし） | 0 / 0 / 0 | 0 / 0 / 0 | — |
| 2333601（restraints を外す、L.S. 10） | 2502 | 2507 | 変更前から収束していない（§5） |

- `DAMP 0.7 15` を書いた 2243994 で 258 行と記録されていた数（`shift-check` の
  `out/shift/validation/2243994/d0.7_l15/result.json`、`current_final_checks`）は、DISP を
  ゼロにした probe の入力で出たもの。spec §2 の比べ（CIF の DISP）では、直す前も 2 行である。
  DISP をゼロにした同じ入力を今回の比べで回すと 257 行（直す前）→ 32 行（直した後）。
  直す前の 257 行には R1、wR2、GooF、x、U の行も入る。直した後は z の行だけ。

## 5. main との出力の差（.res と .lst）

`takanawa` を `-t1` で、同じ `.ins`（比べ合わせの DISP を入れたもの）から、変更前（d7e5993）と
変更後（34444dc）で回した。

- 1566848、1573263、2023085、2244206（DAMP の行なし）: .res も .lst も、時刻を除いて同じ。
- 2243994（`DAMP 0.7 15`）: .res の 55 原子のうち 22 原子の行が変わり、最大 1e-5（CU1 の U23）。
  FVAR は同じ。最終の wR2 0.0787、GooF 1.062 は表示の桁で同じ。
- 2023249（`DAMP 0.7 15`）: .res の 6 行が変わり、最大 1e-5（O1B"）。FVAR 2 が 2e-5 変わる。
  最終の統計は同じ（wR2 0.2423、GooF 1.052）。
- 2333601（restraints を外す、L.S. 10）: .res の 293 原子すべてが変わる。最大は 1 つの U22 で
  大きく動く（0.1 Å² を超える。値は CCDC の構造のため除いた）。FVAR の変化は小さい。最終の wR2、GooF は同じ。
  shelxl の値に近づいたのは 293 原子中 89 原子で、残りは遠ざかった。この構造は収束していない
  （変更前から shelxl と合わない）ので、差はこの経路の違いとして記録する。

## 6. 試験

- 通常（`-m 'not slow'`、tests/unit、tests/regression、tests/shelxl を 3 組、tests/test_*.py）:
  1879 passed、18 skipped、2 xfailed、0 failed（main は 1864 passed。新しい試験は 15 件：
  `tests/unit/test_damp.py` 9 件、`tests/unit/test_insfile.py` 6 件）。
- slow（同じ組）: 494 passed、16 xfailed、**1 failed**。
  `tests/shelxl/test_npd_cod.py::test_extreme_u_with_the_shifts_off_goes_where_shelxl_puts_it[2244157-1-1]`
  （main では通る。§7）。

## 7. 2244157 のシフトを止めた試験の失敗（未解決）

試験は `DAMP 0.0005 0.000000001`（L.S. 1）で shift を止め、限界の極端な U（`npd_scenarios.odd_u(...,
extreme=True)`）を shelxl と比べる。変更前は、この入力の 19 原子の U がすべて shelxl と一致していた。

| 対象 | DAMP 0 | DAMP 0.0005 | DAMP 0.7 | DAMP 5 |
|---|---|---|---|---|
| shelxl、O5 の U23 | -0.11413 | -0.11413 | -0.11413 | -0.11413 |
| 変更前の takanawa（1 + damp） | -0.11411 | -0.11413 | -0.11413 | -0.11413 |
| 変更後の takanawa（1 + damp/1000） | -0.11411 | -0.11411 | -0.11413 | -0.11413 |

- 変更前は、DAMP 0.0005 を 1.0005 倍として使っていたので一致していた。変更後は 1.0000005 倍で、
  O5 の U23 が 2e-5 ずれ、試験の許容 1.1e-5 を超える。
- 原因の見立て: この系は正規行列がほぼ特異な方向を持つ。shift の上限は su の比（1e-9）で掛かるが、
  その方向の生の shift は大きい（生の最大 |shift|: 変更前 219、変更後 2974）。縮めた後の生の最大は
  8.5e-8（変更前）と 1.2e-6（変更後）で、後者はその方向の U を 1e-5 台で動かす。shelxl は
  DAMP 0、0.0005、0.7、5 のどれでも同じ値で、減衰を変えても U が変わらない。takanawa は減衰が
  小さいとき、この方向の U が動いてしまう。**これは未確認の見立てで、shelxl の内部の扱いは調べていない。**
- 試験の許容は変えていない。`DAMP 0.0005` の入力を `DAMP 0.7` などに換える案は、試験の
  設計を変えることなので、持ち主・オーケストレーターの判断にする。
- **オーケストレーターの判断（2026-10-25）**: `npd_scenarios.shifts_off()` の入力を
  `DAMP 0.7 0.000000001` にした。もとの `DAMP 0.0005` は takanawa の古い単位（対角 1.0005 倍）で
  書かれたもので、shift を止めるのは limse の 1e-9 のほう。shelxl の既定の damp 0.7 で、
  shelxl の値は変わらず（上の表）、takanawa も一致する。試験の許容は変えていない。
  COD 2244157、`odd_u(seed=1, extreme=True)`、L.S. 1、`DAMP 0.0005 0.000000001` で、
  O5 の U23 が shelxl と 2e-5 異なる差は、**既知の差として残す**。原因は上の見立て（ほぼ特異な
  方向）で、確かめていない（shelxl がこの方向をどう扱うかは調べていない。D-50 の数値安定化の
  判定にはかからない大きさ）。
  `tests/shelxl/probe.py` の合成の入力の `DAMP 0.0005 0.000000001` は、試験が通るので変えていない。

## 8. 残ったこと

- `scripts/dev/probe_blas3_design.py` の 177 行と 227 行は `r.damping` を分数として使う。
  `Refinement.damping` は入力の単位になったので、この開発の probe は減衰が 1000 倍になる。
  触ってよい一覧に無いので直していない。直すなら `r.damping / 1000`。→ オーケストレーターが直した。
- `docs/findings/npd.md` の「シフト止め」の `DAMP 1000000 15` は、shelxl では対角が (1 + 1000) 倍に
  なるだけで、shift をゼロにするものではない（非対角は変わらないので、shift が一律に 1/1001 になる
  わけでもない）。その記録の shelxl の結果はそのまま。
- `docs/findings/blas3-design-matrix.md` の「`Refinement` の既定値（damping 0.0005）」は、
  今の既定（0.7）に読み替える。
