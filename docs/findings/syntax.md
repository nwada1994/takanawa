# shelxl が行をどう読むか: 命令名と数値の間の空白、括弧の su、数値の個数（spec §4.1、§4.2、D-23）

SHELXL 2025/1（`-t1`）で、COD 1573263 の H を取り除いて HFIX に替えた入力（`tests/shelxl/hinputs.py`、L.S. 0）の 1 行を替えて確かめた（2026-10-18）。比べ合わせは `tests/shelxl/test_syntax.py`（39 件）。実装は `shelx/lexer.py`（`split_words`、命令名）と `shelx/insfile.py`（`_NUMBER_COUNTS`）。

## 1. 命令名は先頭の 4 文字で決まる

4 文字で命令名になり、その後ろは数値（などの語）として読む: `TEMP-100`、`L.S.0`、`HKLF4`、`LATT1`、`CELL0.56086 …`、`UNIT20 8 12 4 4`、`FVAR0.60537`、`SFAC C H …` は、どれも空白を入れた形と同じ結果になった（`.res` には入力の行がそのまま残る）。命令名の直後が数値でない語（`TEMPERATURE`）は、数値でない語として `** ATOM NAMES NOT ALLOWED **`。

## 2. 括弧の su は「もう 1 つの数値」

`(` が空白と `)` 以外の文字の直後にあると新しい数値の始まり、`)` は区切り。つまり `-173.15(10)` は `-173.15` と `10` の 2 つの数値で、`-100)` は `-100`。

- 数値の個数を数える命令では、su の分が 1 つ増える。`FVAR 0.60537(3)` の .res は `FVAR 0.60537 3.00000`（su が 2 番目の自由変数になる）。`SHEL 10(1) 0.8`、`SIZE 0.2(1) 0.2 0.2`、`DAMP 0(1) 0`、`MERG 2(1)`、`UNIT 20(1) 8 …`、`ZERR 4(1) …`、`DISP $C 0.0033(2) 0.0016 0` は、数が合わず `** WRONG NUMBER OF NUMERICAL PARAMETERS **`。`CELL 0.56086(2) …` は `** BAD CELL **`。
- 数の上限だけを見る命令では、su が通る: `TEMP -173.15(10)`、`LATT 1(2)`、`HKLF 4(1)`、`L.S. 0(1)`（= `L.S. 0 1`、nrf = 1）、`OMIT -2(1) 180`（= `OMIT -2 1 180`、h k l の形）。
- `(` が空白の直後にある語（`TEMP -100 (2)`）は、名前とみなされて `** ATOM NAMES NOT ALLOWED **`。`-100.0(2)(3)` の 2 つ目の `(3` も同じ。中身が空の `()` も同じ。
- 原子の行の `0.1234(5)` も、数値がもう 1 つ増え、数が合わず `** BAD ATOM OR UNKNOWN INSTRUCTION **`（takanawa も同じ）。

## 3. 数値だけを取る命令の個数

最少と最多（これ以外は `** WRONG NUMBER OF NUMERICAL PARAMETERS **`）:

| 命令 | 個数 | 備考 |
|---|---|---|
| TEMP | 0 以上（無制限） | 先頭だけ使う。`TEMP -100 5` は通る |
| LATT | 1 以上 | 0 個は `** PARAMETER OUT OF RANGE **`（マニュアルの LATT N[1] の既定は効かない）。`LATT 1 2` は通る |
| SHEL | ちょうど 2 | 1 つでも 0 個でもエラー |
| SIZE | ちょうど 3 | |
| DAMP | 0〜2 | |
| MERG | 0〜1 | |
| WGHT | 0〜6 | 7 つはエラー |
| PART | 0〜2 | |
| L.S.、CGLS | 0〜3 | |
| OMIT | 1〜3 | 0 個はエラー |

数値でない語がこれらの命令にあると `** ATOM NAMES NOT ALLOWED **`。takanawa は個数を `insfile._NUMBER_COUNTS` に表にして、同じ文言で止める。

## 3a. 原子の行（2026-10-19）

- 原子の行の語は、名前のほかはすべて数。数でない語が 1 つでもあれば（位置や数に関わらず）`** ATOM NAMES NOT ALLOWED **`。これが他の検査より先。
- 最初の数（SFAC の番号）は実数として読み、整数であれば使う: `1.0`、`1.`、`1D0`、`+1`、`01` は 1。`1.5` は `** BAD ATOM OR UNKNOWN INSTRUCTION **`。
- 検査の順番（満杯の riding の群のあとの行は `MISSING AFIX 0` を先に出す）は `hfix.md` §8。同じ名前（残基と PART も同じ）は `** DUPLICATE ATOM C1 IN RESIDUE 0 WITH PART NUMBER 0 **`。

## 4. 確かめていないこと

- 上の表にない命令（SYMM、EQIV、DFIX の数値など）の su の扱い。DFIX などは段階 2 で restraint を作り直すときに確かめる。
- 値の側の検証（TEMP の範囲など）。

## 5. Uiso の後ろの数（2026-12-13）

SHELXT が書く .res の原子の行は、Uiso の後ろにピークの高さが付く（持ち主が使っていて、takanawa が `BAD ATOM` で止まった）。shelxl は、どの元素の行でも Uiso の後ろの数が 1 つだけなら黙って無視する（COD 2243923 の等方の原子に 42.50・8.31・0.77・−1.5 を付けて L.S. 3、.res は付けないときと同じ）。2 つ、3 つ付けると `BAD ATOM OR UNKNOWN INSTRUCTION`。takanawa も同じにした（前は HKLF の前に移した Q の行だけ）。
