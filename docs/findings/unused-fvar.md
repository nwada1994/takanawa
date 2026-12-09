# 使われない FVAR のパラメータ数（step 18-1d、D64）

2026-11-01。SHELXL 2025/1、`-t1`、`SHELXL_MEM=2g`。micro は SUMP の調整用の構造（C1〜C6、restraint なし、`probe_dfix_weights.micro()`）。データは `probe_dfix_weights.data(seed=144)`。

## 1. shelxl の振る舞い（実装の前）

| 形 | shelxl の .lst（パラメータ数、REM） | shelxl の FVAR の su | 実装の前の takanawa | 実装の後 |
|---|---|---|---|---|
| 使われない FVAR 1 つ（最後、`FVAR .8 .6`） | 56 | 9.99999、shift 0.000 | 55 | 56 |
| 2 つ（`FVAR .8 .5 .5`） | 57 | 9.99999 | 55 | 57 |
| 途中（`FVAR .8 .5 .3 .5`、fv2・fv4 は占有率で使用、fv3 は未使用） | 58 | fv3 のみ 9.99999 | 57 | 58 |
| 値 0（`FVAR .8 0`） | 56 | 9.99999 | 55 | 56 |
| 値 −.5（`FVAR .8 -.5`） | 56 | 9.99999 | 55 | 56 |
| 値 10.5（`FVAR .8 10.5`） | 56 | 9.99999 | 55 | 56 |
| 10 個の未使用（`FVAR .8 .5 ×10`） | 65 | 9.99999 ×10 | 55 | 65 |
| L.S. 0（`FVAR .8 .6`） | 56（wR2 の行も 56） | — | 55 | 56 |
| 占有率 `21.0`（fv2 を使う） | 56 | fv2 は精密化される | 56 | 56（変化なし） |
| 占有率 `-21.0`（fv2 を使う） | 56 | 同上 | 56 | 56（変化なし） |
| H（AFIX 1、占有率 `21`、座標は動かない） | 56 | fv2 は 9.99999 | 55 | 56 |
| H（AFIX 13・43、占有率 21 または 1） | shelxl が「BAD AFIX CONNECTIVITY」で止まる（micro の幾何では結合が見つからない） | — | — | 形を変えていない |

- 数えるのは値によらない。値は .res に入力のまま書かれる（shelxl も takanawa も `0.50000` などの同じ文字列）。エラーも警告も出ない。
- 占有率の参照（`21`、`21.0`、`-21.0`）は、精密化される原子を通すときは従来どおり 1 つとして数え、結果は shelxl と一致していた。
- AFIX 1 の H のように、fv2 を参照するが座標も占有率も動かない原子では、shelxl は fv2 を数える。takanawa は、その FVAR を独立パラメータに持たないので数えていなかった（55 対 56）。

## 2. shelxl の Mean shift/esd の分母

- 基準（fv2 なし、L.S. 1 の第 1 サイクル）: Mean 1.103。
- 1 個の未使用: 1.083。2 個: 1.064。10 個: 0.932。
- 比は 55/56、55/57、55/65 に近い。未使用の FVAR が u 個入ると、esd に √((n−p0)/(n−p0−u)) が掛かり（n は観測の数。非中心対称なら n でなく n_F、p0 は未使用の無いときの p）、shift/esd がその逆数倍に縮む。すべての shift/esd が同じ倍率で縮む。OSF の shift/esd は 27.831 / 27.829 / 27.826 / 27.805（u = 0 / 1 / 2 / 10、L.S. 1 の第 1 サイクル）で、この倍率の予測 27.828 / 27.826 / 27.804 と 0.003 以内に合う。Mean 1.103 / 1.083 / 1.064 / 0.932 は N/(N+u) にこの √ を掛けた 1.0832 / 1.0641 / 0.93242 と合う（掛けないと 10 個で外れる）。
- 結論: 未使用の FVAR は shift 0 として平均の分母に入る。`Maximum` の候補になるかは、全部の shift が 0 のときの最後の行だけ見た（`Maximum = 0.000 for OSF` か `for x C6`、FVAR は選ばれなかった）。

## 3. 実装

- `src/takanawa/refine.py`
  - `Refinement.n_unused_free_variables`: FVAR 2 以降のうち、DFIX・DANG・CHIV・SUMP の目標（`target_scalars`）でも、占有率が独立パラメータ（`pm[link.scatterer].occupancy >= 0`）でもないもの。FVAR 1 は縮尺で、自由変数ではない。目標の FVAR が、占有率を精密化しない原子の占有率でもある形は、下の検査でエラーになるので、ここでは数えない。
  - `n_parameters` = `n_independents + 1 + n_unused_free_variables`。GooF、Restrained GooF、`weighting.suggest`、`listing.cycle_wr2`、REM の数はすべてこの値を使うので、一度に変わる。
  - `_shift_summary` の平均の分母に `n_unused_free_variables` を足す。
  - `su_scale` は `((n − n_independents)/(n_F − p))^½`、p は `n_parameters`（未使用の FVAR を含む）。smtbx の割る数 n − n_independents に合わせた。前は `n − p + 1` で、未使用の FVAR が u 個あると shelxl と打ち消し合わず、micro（u = 40）の su の比が 1.000000 だった（shelxl は 1.00987）。u = 0 では前と同じ式。平均 shift の分母（`_shift_summary`）は N + u。
  - `Refinement.carried_free_variables`: 上の「使われない」の判定に使う集合。`compare` の必須の集合（両側に値と su が要る FVAR）も同じ集合に揃えた。
  - 占有率の検査（`Refinement.__init__`）:
    - 同じ FVAR が、占有率を精密化する原子と精密化しない原子（AFIX 1・2 など）の両方の占有率を与える形は、エラーにする（SUMP の検査と同じ調子で、FVAR の番号と原子名を入れる）。mixA（C1 を AFIX 1・sof 21、C2 は自由・sof 21）、mixB（C1 は自由、C2 を AFIX 1・sof 21）、mixC（C1 は自由・sof 21、C2 を AFIX 1・sof −21。1 − FVAR の形）。
    - DFIX・DANG・CHIV の目標が名指す FVAR を占有率に使う原子のうち、1 つでも占有率を精密化しない形（fixdfix: C1 を AFIX 1・sof 21、`FVAR .8 .56`、`DFIX 22.5 .01 C2 C3`）もエラーにする。この FVAR は FreeScalar を持たず（自由変数のリンクになる）、占有率も精密化されないので、どの独立パラメータも持たない。shelxl は精密化し（fv2 0.58189、su .00426）、前は使われないものとして数え、40 件の失敗を出していた（エラーなし）。
    - fixonly（精密化しない原子だけが使い、目標にもならない FVAR）は受け付け、未使用として数える。AFIX 43 などの riding H で占有率を精密化する形は、grad_occupancy が真のままなので、エラーにしない。
- `src/takanawa/dev/compare.py`
  - `_free_variable_rows`: 使われない FVAR（`refine.Refinement.carried_free_variables` の外。精密化される占有率も DFIX・DANG・CHIV・SUMP の目標も持たない）で、shelxl の su が 9.99999 のとき、値を印字の半単位（5 桁）で比べる。takanawa の値・takanawa の .res に書いた値（`written_fvar`）・shelxl の .res の値のどれかが無ければ失敗（前は値が無いと判定されず、失敗にならなかった）。takanawa の su が無い（または 0）ことも確かめる。前は su を比べず、su が 9.99999 対 0.0 の fixonly（占有率の FVAR を精密化しない原子だけが使う形）で「FVAR 2 su」の偽の失敗になっていた。使われる FVAR の失敗や su の欠けは、前と同じく失敗のまま（shelxl の su が 9.99999 のときだけの例外）。

## 4. 比べの結果

- `out/sump/final/{two,negative}`（main の出力、shelxl と takanawa の .lst・.res）: パラメータ数 58 対 58。GooF 0.890647 対 0.891、Restrained GooF 0.890875 対 0.891（negative は 0.890517 対 0.89）。失敗 0（実装の前は、パラメータ数の行と FVAR 4 の su の行で失敗）。
- `tests/shelxl/test_unused_fvar.py`（micro、L.S. 40）: 「last」「two」「middle」「values」の 4 形で、収束、パラメータ数、GooF、Restrained GooF が shelxl と一致し、失敗 0。
- main と比べて、使われない FVAR の無い入力の結果が変わらないこと: `scripts/dev/probe_sump_parity.py` と同じやり方（`git archive main src` を基準にする）で、none、dfix、dang、sadi、chiv、flat、delu、free_variables、free_target_dfix、free_target_chiv、COD 2333601、COD 2506278 の .res と .fcf と restraint の表が、バイト単位で一致した（この比べは D64 の実装の時点のもの。後の直し（su の倍率、compare、mixA・mixB）の後にやり直していない。u = 0 では su の式が前と同じ）。
- 直しの後（`/private/tmp/.../rv/cod_riding.py`、`cod_unused.py` と同じ比べ、L.S. 10）:
  - COD 1573263（riding H3、AFIX 43、占有率 21、未使用の fv3 を足す）: パラメータ 96 対 96、GooF 1.326 対 1.325、失敗 0。FVAR 2 の su 0.0366 対 0.036611、FVAR 3 は 9.99999 対 takanawa の su 無し（OK）。AFIX 43 の占有率は、mixA・mixB・mixC のエラーにならない。AFIX 43 の H3 はここで shelxl と一致を確かめた。
  - COD 2244206（未使用の FVAR を 1 つ足す）: パラメータ 222 対 222、GooF 1.036 対 1.036、失敗 0。
  - COD 2023249（未使用の FVAR を 1 つ足す）: パラメータ 516 対 516、GooF 1.052 対 1.052。失敗 19 は全部 `test_cod.KNOWN` の行（O1B'、O1B"、FVAR 2 の su、上限 40）の中で、未知の失敗は無し。
- 2 回目のレビューの確かめ（`rv2/`。d54ade2、直す前の上で。mixed の検査はこの時点であったが、DFIX・DANG・CHIV の目標の検査（§3）は無かった）:
  - 実効の su の分母（Q × 正規化なしの共分散 ÷（共分散 × su_scale²））が n_F − p に等しい。中心対称・restraint なし、中心対称・restraint あり、非中心対称（Friedel 対を分ける、n_F < n）・restraint なし、非中心対称・restraint あり、の 4 通りで、u = 0 と u = 5 の両方（`nparams.py`）。`tests/unit/test_unused_fvar_count.py` の `test_effective_su_denominator_is_n_F_minus_p` が同じ確かめを取る。
  - su の比（u = 40 と u = 0 の比、shelxl 対 takanawa）: 非中心対称・restraint なしで shelxl 1.03653 対 1.036496、中心対称・restraint ありで 1.00994 対 1.009979、非中心対称・restraint ありで 1.03649 対 1.036510。最後の形は u = 0 でも shelxl と takanawa の両方とも収束しない（この形の比は参考）。
  - 占有率の検査（上の §3 の mixA・mixB の形を含む）: エラーにならない形は、特殊位置の 20.5・−20.5、`PART 1 21` / `PART 2 -21` の展開と AFIX 43 の H、AFIX 6。エラーになる形は、AFIX m1・m2（HFIX 41 など）の H を `PART 1 21` の中に置き、親を精密化する形（設計どおり）。fixonly は AFIX 2（sof 21）と AFIX 1（sof −21）で shelxl と一致。
  - WGHT の提案（`weighting.suggest`）は、u = 40 の非中心対称で shelxl 0.0220 対 takanawa 0.0218（数え方を直す前は 0.0000）。

## 5. 試験

- 単体: `tests/unit/test_unused_fvar_count.py`（20 件。数え方、値によらない、未使用の個数、L.S. 0 の入力、実効の su の分母が n_F − p（中心・非中心対称、restraint の有無、u = 0・2。非中心対称の 2 形は Friedel 対を分ける）、平均 shift の分母が N + u（u = 1 と 2 の比）、mixA・mixB・mixC のエラー、DFIX 目標の占有率が精密化されない形のエラーと、精密化される形の受け付け、fixonly を受け付ける）。`tests/unit/test_compare_free_variables.py`（16 件。使われない FVAR の値を半単位で比べ、値や .res の欠けは失敗、su が 0 または無し、使われる FVAR の 9.99999 は失敗のまま、carried の 9.99999 は takanawa の su が要る）。
- 直しの確かめ（1 か所ずつ変えて、新しい試験が落ちること）: mixed の検査を `sof.kind == "fv"` だけにする（mixC が落ちる）、compare の例外を carried の FVAR にも当てる（carried の 9.99999 の 2 件が落ちる）、compare の値・.res の欠けを見ない形（3 件が落ちる）、su_scale を前の式に戻す（4 件が落ちる）、su_scale の n_F を n にする（3 件が落ちる）（3 回目のレビューの `rv3/mutate.py`）。
- shelxl: `tests/shelxl/test_unused_fvar.py`（5 件。micro の 4 形に、u = 40 の su の比（shelxl 1.00987 に対し takanawa が 1.00999 付近、直す前は 1.000000）を足した。直す前の式では落ちる）。
- 全体（2 回目の直しの後、15e45a8）: 3162 passed、18 skipped、2 xfailed、516 deselected（1 回で回した。`tests/shelxl/test_cod.py` の COD 35 構造と CCDC 2 構造を含む）。

## 確かめていないこと

- AFIX 13 の H（fv2 を使う riding の形）は、micro の幾何で shelxl が結合を見つけられず止まった。結合の取れる幾何で、未使用の数え方がどうなるかは見ていない。AFIX 43 は COD 1573263 の H3 で一致を確かめた（§4）。
- mixA・mixB・mixC（占有率を精密化する原子と精密化しない原子が同じ FVAR を使う形）は、エラーにした。shelxl の値（fv2 は .5932、.59241）と takanawa の値の差の理由は調べていない。精密化する形で正しく合わせる規則は、まだ無い。
- DFIX・DANG・CHIV の目標の占有率が精密化されない形（§3 の fixdfix）は、エラーにした。どの COD 構造にもこの形は無く、`tests/shelxl/test_cod.py` の COD 35 構造と CCDC 2 構造は、新しい規則の検査にかからない（未使用の FVAR も、精密化されない原子が使う目標の FVAR も無い）。新しい規則は、micro の形でしか試されていない。
- 平均と最大の shift の値は、全体の shift の規則（D53）が shelxl と違うので、初めのサイクルでは比べられない（takanawa の初めのサイクルの平均は 0.807、shelxl は 1.103）。分母の規則だけ確かめた。
- COD の構造は、未使用の FVAR を足したもの 3 本（1573263、2244206、2023249）でしか試していない。もとから未使用の FVAR を持つ深い構造は見ていない。
- su の倍率の変化（u = 40 で約 1 %）は、micro で shelxl の su の比と合うことを確かめた（上の §4、`tests/shelxl/test_unused_fvar.py` の su の試験）。
- 記録だけ（直していない）: limse は restraint の無いとき、smtbx の su（su_scale 無し）で効く。main からある差で、u が大きいときと n_F ≠ n でずれる（D-10 の範囲）。takanawa の .lst は fixonly の FVAR を su 0.00000 と書き、使われない FVAR は一覧に出ない（shelxl はどちらも 9.99999）。
