# .res の書式: TITL の下の行、空行、AFIX 0（D-27、D-33、spec §9.1、I-20）

SHELXL 2025/1（`/usr/local/bin/shelxl`、`-t1`）で、小さな P -1 の構造（C 3 個、`centring_hkl` の反射、`L.S. 0`）の入力を変えて確かめた（2026-10-12）。比べ合わせは `tests/shelxl/test_res_layout.py`（8 件と、shelxl が takanawa の .res を読む 1 件）、単体の規則は `tests/unit/test_write_res.py`。実装は `shelx/write_res.py` の `write(..., res_name=...)`（`job.refine_files` が .res の名前を渡す）。

## 1. TITL の下の 2 行

- shelxl は TITL の直後の 2 行を、次の形で書き直す: `    <name>.res`（.res の名前）と `    created by SHELXL-2025/1 at HH:MM:SS on DD-Mon-YYYY`。入力に同じ行があっても、名前と時刻は書き直される（入力の `    layout.res` と `    created by SHELXL-2025/1 at 10:00:00 on 01-Oct-2026` は、出力では `    x.res` と新しい時刻になった）。
- TITL の下の字下げの注釈（`    an indented comment`）は消える。
- 旧い SHELXL（2016 など）の .res は、TITL の下が 1 行（字下げが 1 桁の ` shelx.res created by SHELXL-2016/4 …`）のことがある。COD の 1567881 がその例。比べ合わせ（§4）では TITL の下の行を比べから外している。

## 2. 空行

### 2.1 規則

shelxl は、空行（空白だけの行を含む）を次のように書く。下の観察は 36 通りの入力で確かめた。

1. **連続する空行は 1 行にまとめる。** 空白だけの行と空の行が続いても（字下げの注釈が間に挟まっても）、1 行の空行になる。
2. **区切り**: 空行を書いたあと、次の空行を書くには、その間に区切りが必要。区切りになるのは、原子以外の命令（SFAC、DISP、UNIT、L.S.、PART、AFIX など）と、REM の行。
3. **区切りにならないもの**: 原子の行（C1 の後の空行と C2 の後の空行では、2 つ目が消える）、WGHT と FVAR（shelxl はこの 2 つを最初の RESI・PART・AFIX の前、なければ最初の原子の前に書き直すので、その前の空行とは区切られない。§4）、字下げの注釈（消えるだけで区切りにならない）。
4. TITL は区切りになる（TITL の下の空行は書かれる）。ファイルの先頭の空行も書かれる。
5. HKLF より後の空行は書かれない。HKLF の後は、shelxl が 4 行の空行と REM の統計を書く（`write_res.tail_lines`）。

### 2.2 観察の例

下の表は、shelxl の出力の行の並び（数値は省く）。WGHT と FVAR は、§4 の位置に書くので、表では省く。

| 入力（L.S. の後から HKLF まで） | 出力（同じ並び） |
|---|---|
| C1、空白 3 行、C2 | C1、空 1、C2 |
| C1、空白、字下げの注釈、空白、C2 | C1、空 1、C2 |
| C1、空白、C2、空白、C3 | C1、空 1、C2、C3（2 つ目は消える） |
| 空白、C1、空白、C2 | 空 1、C1、C2（2 つ目は消える） |
| 空白、C1、空白、C2、空白、C3 | 空 1、C1、C2、C3 |
| C1、空白、PART 0、空白、C2 | C1、空 1、PART 0、空 1、C2（PART が区切り） |
| C1、空白、REM、空白、C2 | C1、空 1、REM、空 1、C2（REM が区切り） |
| C1、空白、AFIX 0、空白、C2（AFIX が開いていない） | C1、空 1、空 1、C2（AFIX 0 は消える） |
| C1、C2、空白、空白、HKLF | C1、C2、空 1、HKLF |
| TITL、空白、CELL（TITL の直後） | TITL、名前、created、空 1、CELL |

### 2.3 takanawa の実装（`write_res.write`、res_name を渡したとき）

- 空行（空白だけを含む）: 区切りの後に、まだ空行を書いていなければ空行を 1 つ書く（`blank_written`）。
- 字下げの注釈: 書かない。区切りにもしない。
- REM の行（字下げでない注釈）と命令: 書いたあと区切る（`blank_written = False`）。ただし WGHT と FVAR は区切りにしない。
- 原子の行: 区切りにしない。

## 3. AFIX 0

- 開いている AFIX（直前の AFIX が 0 でない）を閉じる AFIX 0 は書く。`AFIX 2` の後の `AFIX 0` は残り、その次の `AFIX 0` は消えた（2 回目は書かれない）。
- 開いていない AFIX 0（AFIX が無い、または前の AFIX 0 の後）は消える。消えた AFIX 0 も区切りとして働く（その後の空行は書かれる）。
- COD と CCDC の 20 件の shelxl の .res にある AFIX 0 は 356 件すべてが開いた AFIX を閉じるもので、開いていない AFIX 0 は 1 件もなかった（集計は 2026-10-12）。
- 注（別件）: AFIX 43 のように結合の条件を満たさない入力では、shelxl は `BAD AFIX 43 CONNECTIVITY OR PART NUMBERS` で止まる。takanawa は smtbx の `InvalidConstraint` を ` ** InvalidConstraint: … **` として止まり、文言が違う。今は直していない（spec §5 の AFIX の扱い、I-11 に近い）。

## 4. WGHT と FVAR の位置（2026-10-12、2 回目。2026-11-07 に REM などを挟む形を追記）

shelxl 2025/1、`-t1`。P -1 の炭素 3 個の入力（`tests/shelxl/test_res_layout.py` の形）で、入力の WGHT と FVAR の位置を変えて確かめた。

- 最初の原子より前に RESI、PART、または群を開く AFIX（AFIX 0 を除く）があれば、WGHT と FVAR は、その並びの最初の行の直前に書かれる。RESI と PART と AFIX の順番は問わない（PART と AFIX、AFIX と RESI）。
  - 間に REM があっても、RESI の直前（`RESI`、`REM`、C1 の並びで、WGHT と FVAR は RESI の前）。
  - 空行は WGHT の前に残る（空行、RESI、C1 の並びで、空行、WGHT、FVAR、RESI）。
- RESI、PART、AFIX が無く、REM だけがあれば、WGHT と FVAR は最初の原子の直前（REM の後）。
- 入力の WGHT が RESI の後にあっても、WGHT と FVAR は RESI の前に書かれる。
- 入力の FVAR が RESI の後にあると、その FVAR は元の位置には書かれず、WGHT と FVAR が RESI の前に書かれる。
- **入力の FVAR の位置は、書かれる位置を決めない**（2026-11-07）。FVAR が RESI・PART・AFIX より前にあっても、その位置には書かれない（前は「RESI より前なら元の位置」と書いていたが、REM を挟むと動くことを確かめた）。shelxl の出力（`tests/shelxl/test_res_layout.py` の fvar-rem-resi-before-first-atom など、4 件。takanawa と一致し、main は 4 件とも合わなかった）:
  - `WGHT 0.1 0`、`FVAR 0.5`、`REM x`、`RESI 1 ABC`、C1…: REM、WGHT、FVAR、RESI、C1…。
  - `WGHT 0.1 0`、`FVAR 0.5`、`REM x`、`PART 1`、C1…: REM、WGHT、FVAR、PART、C1…。
  - `WGHT 0.1 0`、`FVAR 0.5`、`REM x`、`AFIX 2`、C1…、`AFIX 0`: REM、WGHT、FVAR、AFIX 2、C1…、AFIX 0。
  - `WGHT 0.1`、`FVAR 0.5`、空行、C1…: 空行、WGHT、FVAR、C1…（WGHT と FVAR は空行の後へ動く）。
- 最初の原子より後の FVAR は、WGHT と FVAR を最初の原子の前に書かせる（後の FVAR は書かれない）。
- AFIX 0 は、最初の原子より前にあれば消える。

takanawa は `write_res.write` で、最初の RESI・PART・AFIX（群を開くもの）の直前、なければ最初の原子の直前に、WGHT と FVAR を書く。入力の FVAR の行は書かない。比べ合わせは `tests/shelxl/test_res_layout.py` の「resi-before-first-atom」、「fvar-rem-…」、「fvar-blank-…」など、WGHT と FVAR の位置を見る件。

## 5. 確かめた範囲（COD と CCDC の .res の書き戻し）

shelxl が書いた .res の 20 件（COD 19 件、CCDC 2 件）を、`write_res.write`（res_name を渡す）で書き戻し、TITL から HKLF までを比べた（TITL の下の行は比べから外す）。

- 19 件は一字一句同じ。HKLF までの空行は 47 行あったが、規則と矛盾しなかった。
- 2243923 だけ、U の値 3 か所（例: 0.00879 → 0.00880、0.00706 → 0.00705）が 5 桁目で違う。空行や AFIX 0 とは関係なく、この規則を入れる前から同じ。特殊位置の constraint が、入力の 5 桁の値に完全には乗っていないことによる build の射影（1e-5 程度）と見られる。値の丸めの問題として別に扱う（I-20 の「書式の細部」）。

## 6. 残っていること

- 空行の規則は、確かめた命令（TITL、SFAC、DISP、UNIT、L.S.、WGHT、FVAR、PART、AFIX、REM、HKLF）の範囲のもの。FRAG、EQIV、SAME などの後の空行は確かめていない（それらは段階 2 以降）。
- 2243923 の U の丸め（§5）は、原因を特定していない。
- 入力で閉じていない AFIX の群（HKLF の前に開いたまま）: shelxl は HKLF の前に `AFIX   0` を書き足して閉じる。takanawa は書かない（.res の行が 1 つ違う。精密化の結果には効かない）。比べ合わせは、群を閉じた入力にして確かめる（`test_res_layout.py` の「afix-and-part-before-first-atom」）。
- shelxl は、入力の `AFIX 0` を `AFIX   0`（空白 3 つ）と書く。takanawa は入力の行をそのまま写すので、空白の数が違う（first word の比べ合わせでは見えない）。
