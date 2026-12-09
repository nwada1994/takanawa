# UNIT：セルの内容の警告と F(000)（1-2、2026-10-12）

shelxl 2025/1、`-t1`、SHELXL_MEM=2g。合成の P -1（LATT 1、C と N を一般位置と特殊位置に置く）と .hkl（Fo² = 100 + 7(h² + k² + l²)）で、UNIT と原子の組み合わせを変えて確かめた。比べ合わせは `tests/shelxl/test_unit_compare.py`（16 件）、実装は `job.cell_contents_warning`、`fcf.f000_from_unit`。

## 1. shelxl の挙動

### 1.1 警告の場所と文言

- 「Cell contents from UNIT instruction and atom list do not agree」は **name.lst にだけ** 出る。標準出力には出ない（B と B2 の二回で確かめた）。
- 出る場所は、反射の統計（`R(int)` の行）の後、精密化の前。
- 行の形は ` ** Cell contents from UNIT instruction and atom list do not agree **`（先頭の空白 1 つ、`listing.stars` と同じ）。
- 続く「Unit-cell contents from UNIT instruction and atom list resp.」と SFAC ごとの表（UNIT の値と原子の数）は説明文と表なので写さない（AGENTS.md）。

### 1.2 比べる条件

- **元素（SFAC の項）ごとに比べる。** 合計が同じでも、内訳が違えば警告（UNIT 1 3 に対して C 1、N 1 は警告。UNIT 2 2 なら警告なし）。
- **許容は絶対値 0.1**（元素ごとの数の差）。占有率 0.96（差 0.08）と 0.955（差 0.09）は警告なし、0.94995（差 0.1001）は警告。UNIT 20 で差 0.5（2.5%）も警告になるので、相対の許容ではない。
- **原子の数 = sof × Z**（Z は格子あたりの一般位置の数）。特殊位置でも同じ式で数える（COD の 5 構造は、どの元素も sof × Z で UNIT と一致し、sof × 多重度では一致しない。レビューの指摘で確かめた）。
- **既定の sof（11.0）を特殊位置に書いた場合は、その位置の割合（多重度）で数える。** 反転中心の C（P -1、多重度 1）は UNIT 1 で一致、UNIT 2 は警告（shelxl で確かめた）。PART が負の原子は、既定の sof でも sof × Z で数える（2 回軸の上の PART −1 の 3 入力で確かめた。L-6a、`listing-format.md` §4）。
- **sof を明示した特殊位置**: 反転中心の C を sof 0.5（10.5）にすると sof × Z = 1。UNIT 1 で一致（警告なし）、UNIT 2 は警告（shelxl で確かめた）。
- 実装は、モデルの占有率ではなく .ins の sof を使う（`fcf.atom_contents`）。モデルの占有率は、`build` が特殊位置で sof を割っていて、riding H の一部（COD 2022811 の H2A、2244157 の H8A。sof 0.5 の特殊位置）で占有率 × 多重度が sof × Z の半分になるため。
- Q ピーク（HKLF より前）: (sof − 10) × Z で数える。**未確認**（特殊位置の Q の数え方は shelxl で確かめていない）。
- **占有率が半端な場合**: 0.5 の C が一般位置に 2 個（合計 2）は UNIT 2 で一致、警告なし。
- **H の欠落**: UNIT に H があって原子に H が無い（C 2 H 2 に対して C だけ）は警告。原子に H があって UNIT の H が 0 も警告。H の例外はない。
- **Q ピーク**: HKLF より前に書いた Q は、その SFAC の原子として数える（Q 1 個を足して UNIT 4 なら一致、UNIT 2 なら警告）。END より後の Q（.res の Q ピーク）は読まないので数えない。
- 警告は 1 回だけ（元素が複数食い違っても 1 行）。

### 1.3 F(000)

- .fcf の `_exptl_crystal_F_000` は UNIT から取る。UNIT と原子が食い違っても UNIT の値（B で UNIT 4、原子 2 個なら 24.00。.lst の「V = … F(000) = …」も同じ値）。
- 計算: Σ（UNIT の値 × 元素の電子数）、SFAC の順。ラベル CO はコバルト。
- 16 件すべてで、.fcf の F(000) が shelxl と一致（`test_unit_compare.py`）。

### 1.4 止まる場合（D-34、2026-10-12）

shelxl 2025/1、`-t1`。合成の P -1（C 1 個、C と N の 2 個）で、UNIT を無くす、少なく、多くする、HKLF の後に置く、を試した。

- UNIT が無い: 標準出力と .lst に ` ** UNIT MISSING **`。精密化せず止まる。終了コード 0。
- UNIT の個数が SFAC の個数と違う（少ない、多い、SFAC が 1 つで UNIT が 2 つ）: 標準出力と .lst に ` ** WRONG NUMBER OF NUMERICAL PARAMETERS **`。終了コード 0。
- .res は空になる（.ins を開けたあと、どのエラーでも同じ）。**.fcf は残す**: 古い .fcf は 8 バイトのまま残った。読み込みの段階で止まるため（`command-line.md` の「止まる段階と name.fcf」）。
- 比べ合わせ: `tests/shelxl/test_unit_compare.py`（UNIT の文言と判定の時点）、`tests/shelxl/test_stop_read.py`（.fcf と .res）。

### 1.5 原子の数から計算した F(000) の誤り（直した）

- 旧 `fcf.f000`（原子から数える）は、特殊位置の原子の数え方が違っていた（P -1 の反転中心の C で 12 電子と数えた。正しくは 6）。今は `fcf.atom_contents` の sof × Z（既定の sof 11.0 の特殊位置は多重度）で数える。UNIT を使うので通常は効かない（UNIT の個数が合わないときの予備）。PART が負の原子は、既定の sof でも sof × Z で数える（L-6a、`listing-format.md` §4）。
- 通常は UNIT を使うので、このフォールバックは UNIT の個数が合わないときだけ効く。

### 1.6 判定の時点、REPEATED UNIT、DISP、反射（2026-10-12、2 回目）

shelxl 2025/1、`-t1`。§1.4 と同じ合成の入力で、UNIT の位置と個数、原子の行、L.S. と CGLS の位置を変えて確かめた。実装は `insfile.resolve`（`check_unit`）、`reflections.read_hklf4`。比べ合わせは `tests/shelxl/test_unit_compare.py` と `test_stop_read.py`。

- **判定の時点**: UNIT の有無と個数は、最初の原子の行、または最初の L.S. か CGLS の行の、どちらか早いほうで見る。有無を先に、個数をその後に見る。L.S. が無い入力も、最初の原子の行で見る。
  - UNIT より前にある原子の行は、その行が正しくても UNIT MISSING になる（UNIT を原子の後ろに置いた入力）。UNIT より前の未定義の SFAC 番号の原子も、UNIT MISSING が先。
  - L.S. の後にある UNIT の行は、L.S. の時点ではまだ無いので UNIT MISSING。L.S. の後の未定義の SFAC 番号の原子より、UNIT の判定が先。
  - 個数が違うときは、L.S. より後の未定義の SFAC 番号の原子より WRONG NUMBER が先。L.S. が無く最初の原子で判定する入力でも、個数の判定は原子の文言より先。
  - CGLS の行は、L.S. と同じく判定の時点になる。
- **REPEATED UNIT   INSTRUCTION**（語の間に空白が 3 つ）: 2 回目の UNIT の行で、その場で止まる。判定より前でも後でも同じ。個数の違う UNIT があり、L.S. より後に 2 回目の UNIT があるときは、L.S. の時点の WRONG が先。.hkl が無くても REPEATED が先。
- **UNIT の後ろ**: HKLF より後の UNIT は読まれない（UNIT が無いときは UNIT MISSING のまま）。
- **DISP の個数**: 読んだ時点で止まる。文言は ` ** WRONG NUMBER OF NUMERICAL PARAMETERS **`（行番号と説明は付かない）。L.S. より前にあれば DISP の文言が先、後にあれば UNIT MISSING が先。
- **原子の行の文言**: 未定義の SFAC 番号と、項目の足りない行（FOO 1 のような未知の命令も。英字 4 文字以内の語は原子の名前として読まれる）は ` ** BAD ATOM OR UNKNOWN INSTRUCTION **`。
- **反射**: 0 件（0 0 0 の行だけ、空のファイル）は ` ** NO REFLECTION DATA **`（標準出力と .lst の両方）。AFIX の連結の誤りより先に出る（`command-line.md`）。
- **.hkl と .ins が無い**: ` ** CANNOT OPEN FILE x.hkl **` は標準出力だけ（.lst には出ない）。.ins が無いときも同じ。UNIT の判定は .hkl を開く前に行われる。
- **未確認**: 字句解析（lexer）が拒む行（英字 4 文字を超える語など）が UNIT の判定より前にあるとき。takanawa は字句解析を全体へ先にかけるので、その行の文言が先に出る。L.S. も UNIT も無い入力で、原子が無いとき。

## 2. takanawa の実装

- `fcf.f000_from_unit(ins)`: UNIT が SFAC の個数と同じときの Σ UNIT × 電子数。それ以外は None。`fcf.document` は None なら `f000_from_atoms` に戻す。
- `job.cell_contents_warning(model)`: 元素（SFAC）ごとに、`fcf.atom_contents`（.ins の sof × Z。既定の sof 11.0 の特殊位置は多重度）と、HKLF より前の Q（(sof − 10) × Z、未確認）を足し、UNIT と比べる（許容 0.1）。UNIT の個数が SFAC と違うときは比べない（strict の実行では `insfile.resolve` が止めるので、ここには来ない。§1.6）。PART が負の原子は、既定の sof でも sof × Z で数える（L-6a、`listing-format.md` §4）。
- `job.refine_files(..., warn_lst=...)`: 警告を .lst だけに出す。`refine_files` の中で、反射の統計（`on_data`）の直後、精密化の前に出す。`JobResult.warnings` にも入る。`Listing.lst_stars` が .lst だけの ` ** ... **` 行を書く。
- UNIT の判定（有無、REPEATED、個数）は `insfile.resolve` の `check_unit`（§1.6）。読み込みの中で、原子の行と L.S. の行を読むときに行うので、その文言は `ShelxError`（行番号を付けない）で出る。UNIT の値は `ins.unit`、原子の SFAC 番号は `ins.atoms` の `sfac`。
- 「読み込みの段階」の止まり方と name.fcf は `command-line.md` の「止まる段階と name.fcf」。

## 3. 確かめた範囲

- 合成の試験 16 件（§1.2 の全部。H、特殊位置、半端な占有率、Q の前後、許容の境目、元素ごとの食い違い、総数だけの食い違い）。
- COD 13 構造は、F(000) を .fcf で shelxl と比べる（`test_fcf_compare.py`、`docs/findings/fcf.md` §4）。
- §1.4、§1.6 の止まる場合は `test_unit_compare.py`、`test_stop_read.py` で shelxl と比べた（2026-10-12、2 回目）。
- 未確認: Q ピークに FVAR の占有率（sof が 21 など）を付けた場合（今は 1 として数える）。H の AFIX を伴う場合の警告（原子は ins にあるので同じ数え方になるはず）。
