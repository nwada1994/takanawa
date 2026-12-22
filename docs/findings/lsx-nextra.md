# `L.S. n 0 m` と `CGLS n 0 m`（nextra、issue takanawa_private#16）

`L.S.` と `CGLS` の 3 つめの数 nextra は、GooF などの p に足すパラメータの数で、SQUEEZE と一緒に使われる（COD の ABIN の 5 件のうち 3 件: 2023248 は `L.S. n 0 26`、2023273 は `0 111`、2023029 は `0 13`）。今まではエラーだった（D-91）。この step で shelxl と同じ効き方で受け付けた。

実装は `b345c4aa`、試験は `3a36ceac` と `fefc1ac7`、レビュー（Opus 5.5）の後の直しは `8f6c7b9a`。

## 1. shelxl で見たこと

合成の `micro` の初めの版（6 つの C、P-1、L.S. 6、WGHT 0.03 0.5、n = 862、p = 55、n − p = 807。出力は `out/lsx/shelxl/micro/`、git の外）で、nextra だけを変えて shelxl を回した。今の試験の `micro`（dmin 1.6、ノイズ 6 %、L.S. 30、n = 1710）とは別の入力。

| nextra | GooF | Restrained GooF | wR2 | .res の REM | 次の WGHT |
|---|---|---|---|---|---|
| 0 | 1.206 | 1.206 | 0.2259 | 55 parameters | 0.1375 0.0000 |
| 2.5 | 1.208 | 1.208 | 0.2259 | 55 parameters | 0.1377 0.0000 |
| −5 | 1.202 | 1.202 | 0.2259 | 55 parameters | 0.1364 0.0000 |
| 100 | 1.289 | 1.289 | 0.2259 | 55 parameters | 0.1545 0.1324 |
| −800 | 0.855 | 0.855 | 0.2259 | 55 parameters | 0.0000 0.0000 |
| 805（n − p − m = 2） | 24.228 | 24.228 | 0.2259 | 55 parameters | 0.2000 0.0000 |
| 806（n − p − m = 1） | 99.999 | 100.000 | 0.2259 | 55 parameters | 0.030000 0.500000（入力のまま） |
| CGLS、0 | 1.206 | 1.206 | 0.2247 | 55 parameters | 0.1297 0.0000 |
| CGLS、100 | 1.289 | 1.289 | 0.2247 | 55 parameters | 0.1542 0.0000 |

- **nextra が効く所**: GooF と Restrained GooF の分母（n − p − m）、su（√((n − p)/(n_F − p − m)) の後ろの p。古典の Flack x の su も同じ）、次の WGHT の提案、Analysis of variance の GooF、途中のサイクルの `Mean shift/esd` と `Maximum`（su を通して）。GooF の比は √(807/707) = 1.0684 で、1.206 → 1.289 に合う。
- **効かない所**: R1、wR2、.fcf、パラメータの数の行（サイクルの行、.res の REM）。これらは nextra 0 と同じ。
- **値**: 負の値も整数でない値も、そのまま p に足す（−5、2.5、−800）。n − p − m が 1 以下になると、shelxl は GooF 99.999、Restrained GooF 100.000 を書いて続け、WGHT の提案も入力のままにする。su も独自の上限で書く。
- **CGLS**: 同じ効き方（0 と 100 で GooF の比が同じ）。
- **L.S. 0**: 同じ効き方。
- **2 つめの数 nrf**: `L.S. 6 3 100` の nrf = 3 は正で、ANIS の無い入力では何も変わらない（データは 862 のまま、R_free の行も無い）ので、ここでは効き方が見えなかった。nrf は `rfree.md` で調べた（負は R_free、正は ANIS の遅れ）。takanawa は受け付ける（2026-12-22）。
- **4 つめの数**: shelxl は `L.S. 6 0 100 50` を ` ** WRONG NUMBER OF NUMERICAL PARAMETERS **` で止める。takanawa の読みも前から同じ文言で止める（`insfile` の L.S.・CGLS の数は 0〜3 個）。変えていない。

途中のサイクルの `Mean shift/esd`（今の試験の `micro` を L.S. 2 にしたもの、nextra 0 と 100）では、途中の値そのものは D-10（OSF の扱い）のとおり shelxl と違う。ただし nextra での変わり方は同じだった。サイクル 1 の Mean は shelxl 0.949 → 0.920、takanawa 1.152 → 1.117 で、どちらも 0.969 倍。Maximum は 19.268 → 18.677、19.624 → 19.022 で、どちらも 0.969 倍。

## 2. takanawa の実装

- `insfile`: `L.S.`・`CGLS` の 2 つめと 3 つめの数を `nrf`・`nextra` として読む（`ls_extra`）。
- `policy`: nrf と nextra を受け付ける（nrf の止める形は `rfree.md` の 5 節、`policy._check_nrf`）。
- p に nextra を足す所: GooF（`stats.compute`、`refine.py` の最終の GooF）、Restrained GooF（`refine.py`）、su（`refine.py` の `su_scale` の n_F − p）、WGHT の提案（`weighting.py`）、Analysis of variance（`job.py`）、古典の Flack x の su（`absolute_structure.py`）。`refine.py` の `n_parameters_counted = n_parameters + nextra` か、`stats` の `n_extra` を使う。負の nextra でデータがパラメータより少ないとき、su の倍率は根号の中が負になるので nan にする。
- **n − p − m ≤ 1**、または **n_F − p − m ≤ 1** は、takanawa の文言でエラーにする。shelxl の 99.999 と su の上限の作り方を確かめていないため（`… nextra = m … is not more than 1 (shelxl prints GooF 99.999 there)`）。n − p − m の境目は shelxl と同じ（1.1 で GooF 32.670、1 以下で 99.999。レビューが `out/lsx/` で確かめた）。n_F の境目は shelxl では確かめていない（安全な側のエラー）。
- **HKLF 5 と、反転でない双晶**との組はエラーにする。shelxl と比べていないため（レビューの M2）。反転双晶、EXTI、SWAT との組は比べて受け付ける（3 節）。
- `.res` の `L.S.` の行は、入力に書いたまま写す。

## 3. 試験

- 単体（`tests/unit/test_nextra.py` ほか）: GooF・Restrained GooF・su・WGHT の p、R1・wR2・パラメータの数・REM が nextra 0 と同じこと、`.res` の行、CGLS、L.S. 0、n − p − m ≤ 1 のエラー、Friedel 対のあるデータの n_F、古典の Flack x の su。
- shelxl との比べ合わせ（`tests/shelxl/test_lsx_nextra.py`、12 本、`test_abin.agree` の全部の比べ合わせ）:
  - `micro` の nextra 100、−5、2.5。
  - restraint のある `micro_dfix`。
  - Friedel 対のある `micro_nonpolar`。
  - `probe.py` の P2₁/c（riding H）の DFIX あり・なしで nextra 13。
  - L.S. 0（`micro_ls0`）。Most Disagreeable の表は外した。nextra 0 でも合わない、spec I-25 の場所のため。
  - CGLS 300 の nextra 0 と 100。U が 8 つ最後の 1 桁違う。nextra 0 でも同じで、30 サイクルでは shelxl の CGLS が最小点に着かず 50 パラメータが違う。名指して許した。
  - 古典の Flack x。`test_absolute_structure_observations` の合成の seed 79・73、L.S. 1、nextra 0 と 100。su の 1 桁の中で合い、su は nextra で大きくなる。
- WGHT の提案と Analysis of variance（レビューの M1。`test_abin.agree` はこの値を比べない）: COD 2244206 に `test_listing_diagnostics_compare` の restraint を足し、L.S. 2、nextra 100 にした入力。GooF の行が同じ、次の WGHT が shelxl と 4 桁まで同じ（0.0581 0.1921、b ≠ 0）、Analysis of variance の 30 の値がすべて合う。nextra 0 では、提案の a が最後の 1 桁違う（0.0571 と 0.0570。nextra と関係の無い前からの差で、test_suggestion の「最後の格子の 1 目盛り」の中）。
- 反転双晶・EXTI・SWAT との組（レビューの M2）: nextra 100 で `test_abin.agree` を回した。反転双晶（`probe_twin_synth` の P2₁2₁2₁、L.S. 6）は全部合う。EXTI（同じ構造に EXTI 0.02）は、takanawa が Parsons の行を書かないことと、途中のサイクルの wR2 の行が 1 本違うことの 2 つを除いて合う。SWAT（`probe_swat` の t-p-1-14b）は、name.lst の空行が 1 か所違うことを除いて合う。除いた違いは、どれも nextra 0 でも同じ。
- 作業者が初めに作った Flack x 用の合成 `flack`・`flack_polar` は、nextra 0 でも shelxl と合わない（Parsons の行の有無、極性の軸の座標）ので、試験から外した。
- COD の ABIN の 5 件は、実物の `L.S. n 0 m` の行のまま回る（`test_abin.py`、`-m slow`）。T-3 では `L.S. n` に書き直していた。2023029 と 2023343 は、どの規則を決めるのにも使っていない。

（試験の全体の件数と Actions の run の番号は、下の 5 節に書く。）

## 4. 分からないこと・記録だけ

- LIMSE の判定（restraint の σ の下限）で、nextra が入るかどうかが restraint の有無で分かれる（`refine.py` の LIMSE。レビューの L）。効くのは収束の前のサイクルだけで、試験の比べ合わせ（収束した値）には出ない。
- 開発用の比べの道具（`compare.py`、`listing_check`）の印字の揺れの幅は p だけで作り、nextra を入れていない。幅が数 % ずれるが、nextra の取り違えを隠すほどではない（レビューの L）。

## 5. 試験の全体と Actions

`8f6c7b9a` で、既定の全体が 1 failed、6184 passed、27 skipped、2 xfailed（1 時間 10 分）、slow の全体が 946 passed、8 skipped、16 xfailed（50 分）。落ちた 1 本は `tests/unit/test_r1_ties.py` の L.S. 0 と osf の試験で、`statistics_at_osf` に渡す試験の中の仮の Refinement に、新しい `n_parameters_counted` と `n_extra` が無かったため。試験の側に足して（nextra 0）、`tests/unit` の全体が 3991 passed。takanawa の計算は変えていないので、全体は回し直していない。

linux-server（Ubuntu 26.04、Python 3.12）でも、この branch と `feat/linux-build` を合わせた形で、単体の 3962 本と残りの 100 本が通った（shelxl と CCDC のデータは置いていないので、それを使う試験は飛ぶ）。
