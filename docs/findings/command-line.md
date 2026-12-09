# shelxl のコマンドラインとエラーのときの挙動（spec I-15）

SHELXL 2025/1（`/usr/local/bin/shelxl`）で、合成した小さな構造（P2₁/c、原子 4 個）を使って確かめた（2026-10-11）。

| 呼び方・状況 | 標準出力の `**` 行 | 書くファイル | 終了コード |
|---|---|---|---|
| `shelxl probe`（正常） | — | probe.res、probe.lst、probe.fcf | 0 |
| `shelxl probe.ins` | `** CANNOT OPEN FILE probe.ins.ins **` | probe.ins.lst | 0 |
| `shelxl nosuch`（.ins が無い） | `** CANNOT OPEN FILE nosuch.ins **` | nosuch.lst | 0 |
| .hkl が無い | `** CANNOT OPEN FILE probe.hkl **` | probe.lst（この行は無い）、**空の probe.res** | 0 |
| 知らない命令（`FOOB 1`） | `** BAD ATOM OR UNKNOWN INSTRUCTION **` | probe.lst、**空の probe.res** | 0 |
| DISP の数値が 2 つ（`DISP C 0.0033 0.0016`） | `** WRONG NUMBER OF NUMERICAL PARAMETERS **` | probe.lst、**空の probe.res** | 0 |
| `shelxl -t2 probe`、`shelxl probe -t2` | — | 正常と同じ | 0 |
| `shelxl probe other`（名前が 2 つ） | `** CANNOT OPEN FILE other.ins **` | other.lst | 0 |
| `shelxl probe -z5`（知らない引数） | `** Bad command line **` | なし | 1 |
| `shelxl`（引数なし） | —（引数の説明を出す） | なし | 0 |

- 名前はそのまま使い、`.ins`、`.hkl`、`.res`、`.lst`、`.fcf` を後ろに付ける（拡張子を取り除かない）。名前が 2 つあれば後のものを使う。
- .ins を読めたあとのエラーでは、probe.res を空（0 バイト）にして終わる。古い .res は残らない。古い probe.fcf は、読み込みの段階で止まれば残り、設定の段階で止まれば空になる（下の「止まる段階と name.fcf」）。
- エラーでも終了コードは 0。0 以外になったのは、知らない引数のとき（1）だけ。
- エラーの行は .lst にも書かれ（.ins と .hkl が無いときの行だけは、標準出力だけ）、その前に読んだところまでの命令が写される。
- LIST が無くても probe.fcf（LIST 6 の形、`_shelx_refln_list_code 6`）を書く（spec 段階 1 の .fcf に関わる）。
- 起動スクリプト（`/usr/local/bin/shelxl`）は、shelxl の終了コードをそのまま返す。
- 完全なデータ（R1 0.0001）だと、同じ入力でも wR2 が 0.0000〜0.0015 の範囲で揺れた（多スレッドの足し算の順番と見られる）。shelxl との比べ合わせには、雑音を入れた現実的なデータを使う。

DISP の数値はちょうど 3 つ（f'、f''、μ）。2 つでも 4 つでも `** WRONG NUMBER OF NUMERICAL PARAMETERS **`。`DISP C …` と `DISP $C …` のどちらでも、同じ f'/f'' が使われた（ACTA の CIF で確かめた）。

## 止まる段階と name.fcf（2026-10-12、2 回目）

shelxl 2025/1、`-t1`。古い name.fcf と name.res を置いて、同じ入力を止まるように作った。比べ合わせは `tests/shelxl/test_stop_read.py`（読み込みと設定の段階）、`test_unit_compare.py`（UNIT）。UNIT の判定の時点は `unit.md` §1.6。

### 1. 順番（観察から）

1. .ins を上から読む。UNIT の判定（`unit.md` §1.6）、DISP、原子の行、AFIX の群（HKLF で開いたまま原子が無い riding の群、`MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM`）、DFIX などの名前。
2. .hkl を開く（無ければ CANNOT OPEN FILE）。
3. 反射を読む（0 件なら NO REFLECTION DATA）。
3a. Ueq の依存（`BAD Ueq DEPENDENCE FOR H1`）、次に riding の群に H 以外の原子（`Riding model unsuitable for C2 - use DFIX, SADI or rigid group instead`）。2026-10-18 に確かめた順番: 反射が 0 件なら NO REFLECTION DATA が先、.hkl が無ければ CANNOT OPEN FILE が先、原子の行の誤り（BAD ATOM）が後ろにあればそれが先、Ueq の依存があればそれが先（`test_stop_read.py::test_the_riding_model_error_comes_after_the_reflections`）。DFIX の `No match` はこれより先。name.fcf は古いまま。
4. name.fcf を空にする。
5. 原子の連結を作る（AFIX の連結の確かめ）。
6. 精密化のサイクル。

1 から 3a で止まったときは、古い name.fcf が残る。5 と 6 で止まったときは空になる。3 の反射の判定は 5 より先（0 件の反射が AFIX の連結の誤りより先に出た）。

| 止まる場所 | shelxl の文言（例） | name.fcf |
|---|---|---|
| 1〜3a（読み込み） | UNIT MISSING、REPEATED UNIT   INSTRUCTION、WRONG NUMBER OF NUMERICAL PARAMETERS、BAD ATOM OR UNKNOWN INSTRUCTION、INCOMPLETE AFIX   GROUP、MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM、No match for C9 in DFIX、BAD Ueq DEPENDENCE、Riding model unsuitable for C2 - use DFIX, SADI or rigid group instead | 残る |
| 2（.hkl） | CANNOT OPEN FILE x.hkl（標準出力だけ） | 残る |
| 3（.hkl） | NO REFLECTION DATA | 残る |
| 5（連結） | UNSUITABLE AFIX HYDROGENS FOLLOW C1、BAD AFIX  43  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO NO ATOMS（どちらも TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS が続く） | 空 |
| 6（サイクル） | BAD AFIX 33 CONNECTIVITY OR PART NUMBERS（レビュー役が、CCDC 2333601 の restraint を外し L.S. 20 で確かめた） | 空 |

.res は、どの止まり方でも空になる（.ins を開けたあと）。

### 2. AFIX の群が空のとき

- HKLF で開いたまま原子が無い群のうち、連結の m（AFIX の十の位）が 1 以上のもの（AFIX 11、12、13、23、33、43、137 で確かめた）は、INCOMPLETE AFIX   GROUP で読み込みの段階で止まる。
- m = 0 の群（AFIX 1、2、3、4、6、7、8、9）は、原子が無くても止まらない。
- AFIX 0 などで閉じた、原子の無い群は止まらない（AFIX 13 / AFIX 0、AFIX 23 / AFIX 0、AFIX 2 / AFIX 0 で確かめた）。takanawa は、このような群を読み飛ばす（`insfile`）。
- 原子が riding の群に H 以外の原子で入る（AFIX 13 に C2 を置く）と、結合の有無によらず「Riding model unsuitable for C2 - use DFIX, SADI or rigid group instead」で、読み込みの段階で止まる（.fcf は残る）。

### 3. takanawa との差（既知）

- 設定の段階の AFIX の誤りの文言は shelxl と同じ（`UNSUITABLE AFIX HYDROGENS FOLLOW`、`BAD AFIX  23  CONNECTIVITY OR PART NUMBERS: …`、`TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS`。`hydrogens.check_riding_groups`、`test_the_text_of_an_afix_set_up_error_is_shelxls`）。
- riding の群に H 以外の原子は、shelxl と同じ段階（反射を読んだあと、Ueq の依存のあと、.fcf を空にする前）で止める（上の 3a）。満杯の riding の群のあとの原子の行が何であっても（SFAC の番号が無い、値が足りない、名前が重なる）shelxl は `MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM C9` を出すが、takanawa は以前 `BAD ATOM OR UNKNOWN INSTRUCTION` だった（2026-10-19 に直した。原子の行の検査の順番は `hfix.md` §8）。連結の誤りの文言の原子の名前は、残基の番号（`C3_2`）と PART（`^a`）が付く（`hfix.md` §2）。
- DFIX の名前の文言（takanawa は「line N: DFIX refers to C9, not found in residue 0」）。.fcf は残るので同じ。
- DFIX を原子より前に書いたとき（残基 0 の DFIX は、原子より前でも通る。`RESI 1` の後に原子があり、その前に `DFIX C1 C2` を書いた入力（残基 1 の名前）は、shelxl が No match で止まり、takanawa は全部読み終えてから名前を確かめるので通す）。既知の差で、止まらないのは takanawa の側。
- SYMM の誤り（shelxl は BAD SYMMETRY OPERATOR）、反射の書式の誤り（shelxl は REFLECTION N HAS WRONG FORMAT）、U = -T で前の原子が無い（shelxl は BAD Ueq DEPENDENCE FOR C1）は、文言が違う。.fcf は残るので同じ。
- 字句解析（lexer）が拒む行は、UNIT の判定より先に止まる（`unit.md` §1.6 の未確認）。
