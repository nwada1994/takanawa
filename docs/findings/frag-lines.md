# FRAG ... FEND の中の命令（step 13、stage 2）

SHELXL 2025/1（`-t1`、SHELXL_MEM=2g、1 本ずつ）で、`tests/shelxl/probe.py` の合成構造に、使われない FRAG の塊（`FRAG 17 1 1 1 90 90 90`、断片の原子 2 個、`FEND`）を入れて確かめた（2026-10-27）。比べのスクリプトは `scripts/dev/probe_frag_lines.py`、出力は `out/frag-lines/`（git に入れない）。

比べ方: 各命令を 3 通りに入れた。`frag` は塊の中、`out` は塊の外（HKLF の前）、`base` は塊だけ。保存した出力を `probe_frag_lines.py --classify` で判定した（shelxl は回し直さない）。判定は次の 4 つ。
- 止まった: .res が書かれなかった。
- 計算結果が変わった: 原子（.res の座標、占有率、U）、統計の行（R1、wR2、GooF）、サイクル数のどれかが base と違う。
- 警告だけ違う: 計算結果は同じで、警告の行だけ違う。
- 転記だけ違う: 計算結果は同じで、.res か .lst の文字だけ違う（作成時刻、入力の写し。.lst の入力の写しは除いて比べた）。

## 1. 命令ごとの shelxl の振る舞い

| 命令（塊の中） | shelxl（塊の中） | 同じ命令を塊の外に置いたとき（保存出力の判定） |
|---|---|---|
| `L.S. 0` | 止まる（`** L.S.   NOT ALLOWED IN FRAG...FEND SECTION **`、.res なし） | 計算結果が変わる（原子、統計、サイクル数） |
| `WGHT 0.1` | 止まる | 計算結果が変わる（原子、統計） |
| `OMIT 1 0 0` | 止まる | 計算結果が変わる（原子、統計） |
| `SHEL 999 1.2` | 止まる | 計算結果が変わる（原子、統計） |
| `DFIX 1.6 C1 C2` | 止まる | 計算結果が変わる（原子、統計） |
| `DFIX 21.5 C1 C2` | 止まる | 計算結果が変わる（原子、統計）。警告 `0 atoms may be split and 1 atoms NPD` も出る |
| `SAME C1 C2` | 止まる | 転記だけ違う（.res に SAME の行が写り、作成時刻が違う）。計算結果は同じ |
| `SADI C1 C2 C2 C3` | 止まる | 計算結果が変わる（原子、統計） |
| `FMAP 2 garbage` | 止まる | 外でも止まる（`ATOM NAMES NOT ALLOWED`。takanawa も非数の語で止める） |
| `ACTA` | 止まる | 警告だけ違う（`Input data appear to be merged: CIF file will be incomplete`）。計算結果は同じ |
| `HKLF 4`（2 つ目） | 止まる（`HKLF NOT ALLOWED ...`） | 確かめていない（塊の中の HKLF は 1.2 で確かめた） |
| `FRAG 18 ...`（塊の中に塊） | 止まる（入れ子は許されない） | 確かめていない |

断片の原子（`Cf1 1 0.2 0.3 0.4 11.0 0.03` のような行）は命令ではなく、読まれて止まらない。外の原子と同じ名前（`C1`）の断片の原子は、塊の中なら重複にならず（`DUPLICATE ATOM` は出ない）、外に置くと `DUPLICATE ATOM C1 IN RESIDUE 0 WITH PART NUMBER 0` で止まる。

結論: shelxl は塊の中の命令を効かせも無視もせず、**止まる**。したがって takanawa も、塊の中に命令があれば止める。塊の外の命令の効き目は、この作業の結論に要らないので、上の表は参考にとどめる。

### 1.1 AFIX、PART、RESI、REM、空行、FEND の無い FRAG

`probe_frag_lines.py --boundary` で、塊の中に置いた。`base` は断片の原子 2 個だけの塊。

| 塊の中の行 | shelxl | takanawa |
|---|---|---|
| `AFIX 0`（原子の前、後） | 止まる（`AFIX NOT ALLOWED IN FRAG...FEND SECTION`） | 拒否（塊の中の命令） |
| `AFIX 23`（原子の前、後） | 止まる | 拒否 |
| `PART 1` | 止まる（`PART NOT ALLOWED ...`） | 拒否 |
| `RESI 1 LIG` | 止まる（`RESI NOT ALLOWED ...`） | 拒否 |
| `REM something` | 止まらない。計算結果は base と同じで、.res に `REM something` の行が HKLF の前に写る（転記だけ違う） | 通す。モデルは base と同じ（insfile が塊を飛ばす） |
| 空行 | 止まらない。計算結果は同じで、.res に空行が写る（転記だけ違う） | 通す。モデルは同じ |
| FEND の無い FRAG（HKLF まで続く） | 止まる（HKLF が塊の中の命令、`HKLF NOT ALLOWED ...`） | 拒否（`no HKLF instruction` も出る） |

### 1.2 インクルード（`+`、`++`）

shelxl は確かめていない。takanawa は、インクルードを塊の中でも外でも拒否する（`takanawa does not read include files yet`）。

## 2. 直したこと

- `src/takanawa/shelx/insfile.py`: `fragment_ids(records, skip)` で、FRAG から最初の FEND までの行を 1 か所で決める（入れ子の FRAG は深さを増やさず、HKLF は区切りにしない）。policy と restraints の両方がこれを使う。
- `src/takanawa/shelx/policy.py`:
  - `check()` は塊の中に命令が 1 つでもあれば、最初の 1 つを `does not read instructions inside a FRAG ... FEND block; shelxl stops there` で拒否する。塊の中の行は他の検査（`_check_afix_zero`、`_check_fourier` の FMAP・GRID・PLAN、DEFS の照合）からも飛ばす。
  - インクルードの拒否は、塊を飛ばす処理より前に行う。塊の中の `+extra.ins`、`++extra.ins` も拒否する（直す前は塊に入って黙って通っていた）。
  - DEFS の照合は、塊の中の DEFS を数えない（塊の中の DEFS が外の SIMU を「DEFS with SIMU」で止めていた）。
- `src/takanawa/shelx/restraints.py`: `read_instructions` は、塊の中の HKLF では走査を終えない（insfile と同じ境界）。直す前は、塊の中の HKLF で止まり、外の DFIX を取らなかった。
- 実際の入力（`tests/data/cod` の COD と、CCDC の 2 件）には FRAG の塊がない（grep で確かめた）ので、振る舞いは変わらない。AFIX m > 16 の断片を使う入力は、塊の中が原子だけなら今までどおり `fits FRAG fragments` で止まる。
- `scripts/dev/probe_frag_lines.py --classify`: 保存した出力で、上の 4 つの判定をする。

## 3. 試験

- `tests/unit/test_policy.py`:
  - 上の命令を塊の中に置くと 1 つのエラー（FRAG の拒否）になること。断片の原子だけの塊と重複名は拒否しないこと。外に置いた同じ命令は FRAG の拒否にならないこと。
  - `+extra.ins` と `++extra.ins` を塊の中に置くと拒否されること。
  - 塊の中の DEFS が外の SIMU の照合に入らないこと。
  - 塊の中の HKLF の後の DFIX が、restraints の読みで取られること。
  - REM と空行は、モデルが塊なしと同じであること。
  - FEND の無い塊は HKLF まで続き、拒否されること。
- `tests/shelxl/test_frag_lines.py`（shelxl が要る）: 塊の中の 10 命令（AFIX、PART、RESI を含む）で、shelxl が `NOT ALLOWED IN FRAG...FEND SECTION` で止まり、takanawa が同じ入力を拒否すること。REM と空行では shelxl が止まらないこと。

## 4. .res の書き出し（shelxl との違い。直していない）

- shelxl の .res は FRAG ... FEND を書かない。
- takanawa の `write_res` は、塊の中の断片の原子、FRAG、FEND、REM を元の行のまま書く（`write_res.py` の `out.extend(record.lines)`）。COD と CCDC の入力には塊がないので、比べには影響しない。出力を変える直しは今回しない（`hfix-merge.md` の記録と同じ）。

## 5. 残し方

- 判定は、保存した出力に対して行う（`--classify`）。.lst は入力を写すので、写しの行は判定から除き、作成時刻の行も除く。
- HKLF の後の行は今までどおり読まない。
- 確かめていないもの: 塊の外の 2 つ目の HKLF、塊の中の入れ子 FRAG の外での効き目、インクルードの shelxl での振る舞い。
