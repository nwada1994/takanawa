# f'/f''（異常分散）

## 使う順番（`takanawa.shelx.model.apply_dispersion`、`disp_fallback`）

1. .ins/.res の DISP（長い形の SFAC の f'、f''。DISP が勝つ）
2. 呼び出し側が渡した値（回帰テストでは CIF の `_atom_type_scat_dispersion_*`、つまり SHELXL が実際に使った値）
3. CELL の波長が Cu 1.54184、Mo 0.71073、Ag 0.56086 Å から 0.01 Å 以内（波長の警告が出ないのと同じ境目）なら、International Tables Vol. C の表 4.2.6.8（`shelx/dispersion_table.py`。spec D-173、2026-12-27）
4. それ以外の波長（Ga、In、放射光など）と、表に無い元素は、cctbx の Sasaki の表を CELL の波長で使う

D は H と同じ（表の値はどちらも 0）。短い SFAC のイオン（`O2-`）は、その元素の値を使う（Sasaki の表も同じ扱い）。

Kissel–Pratt の表（kissel.bin）は 2026-10-11 に外した（`decisions.md` D12）。

## IUCr の表（2026-12-27）

- 出典: COMCIFS/Enumeration_Templates の `templ_enum.cif`（commit e5d42888209340c52ebce74f1533d0cf0dc5d93d、CC BY 4.0）の `save_dispersion_{real,imag}_{cu,mo,ag}`。値は IT Vol. C の表 4.2.6.8。H から Cf と D の 99 件。同じファイルには Ti、Cr、Fe、Co、Ta、W、Au の線源の表もあるが、取っていない（D-173 は Cu、Mo、Ag だけ）。Ga と In は無い。
- 生成: `scripts/dev/make_dispersion_table.py templ_enum.cif`（SHA256 で同じファイルかを確かめる）。SHELXL からは何も取っていない。
- 表示: `packaging/licenses/data/`（出典と変更の説明、CC BY 4.0 の本文）。`scripts/build_binary.sh` が全部の OS の `licenses/` に写す。
- upstream の README は、このファイルを「最新の草案」とし、承認された版は IUCr のサイトにあるとしている。値は印刷された IT の表で、下の比べのとおり SHELXL の値と同じ。
- 確かめ: 公開されている COD の CIF（DISP 無し）が `International Tables Vol C Tables 4.2.6.8 and 6.1.1.4` として持つ値と、元素と線源の 55 組（Cu 16、Mo 32、Ag 7）が全部同じ。

### 前後の比べ（2026-12-27、linux-server、SHELXL 2025/1）

COD の DISP の無い 102 構造（Mo 72、Cu 28、Ag 2）を、埋め込まれた .res に `L.S. 10` と `ACTA` を入れて、SHELXL、変更前（main bae68bb、Sasaki）、変更後で回し、CIF を比べた。`-t1`。

| SHELXL の CIF との比べ | 変更前 | 変更後 |
|---|---:|---:|
| f'、f'' が同じ（元素 474 件） | 97 | 474 |
| f' の差の最大 | 0.69 | 0 |
| `_atom_type_scat_source` が同じ | 0 | 474 |
| R1 が同じ（102 構造、小数 4 桁） | 59 | 101 |
| R1 の差の最大 | 0.0003 | 0.0001 |
| wR2 が同じ（102 構造、小数 4 桁） | 28 | 83 |
| wR2 の差の最大 | 0.0007 | 0.0004（2023253。次の行以外は 0.0001 以下） |
| 原子の位置の差（構造ごとの最大）: 中央値 | 0.0012 Å | 0.00001 Å |
| 同: 90 % 点 | 0.011 Å | 0.00004 Å |
| 同: 最大 | 0.060 Å | 0.0096 Å（1543864。前後で同じ値） |
| 位置の差 / su の最大（構造ごとの最大の中の最大） | 1.3 | 0.33 |
| Ueq の差の最大 | 0.004 | 0.0004 |
| Ueq の差 / su: 中央値 / 最大 | 0.54 / 9.3 | 0 / 0.31 |

- 変更後のほうが遠いもの: 2023253 の wR2（0.0607 → 0.0610、SHELXL 0.0606）と、2020921 の位置（0.0018 → 0.0025 Å、L.S. 10 で shift/su が 0.07〜0.09 の収束していない入力）。2023253 は、前からある HKLF 5 の差（`hklf5-abin-twst.md` の 6 節の 1、D-131 の (4)）で、main に SHELXL の DISP を書いても 0.0610 になる。Sasaki の値がたまたま差を小さく見せていた。
- PLATON（`~/claude/platon/check.sh`）の警告の数（102 構造の合計）:

| 水準 | SHELXL | 変更前 | 変更後 |
|---|---:|---:|---:|
| A | 450 | 465 | 446 |
| B | 61 | 68 | 53 |
| C | 654 | 665 | 644 |
| G | 1355 | 1786 | 1335 |

  SHELXL の CIF に無い A は、変更前の 19 件（924 `Rho(min) Differ`、972、974 の残差密度）が、変更後は 0。924、926、927、928（報告値と PLATON の再計算の違い）の A、B、C も、SHELXL より多かった分は無くなった。f' が IT の値と違うという G の 982、983 は 446 件が 0。
- 比べられなかった 29 件: 入力の CIF が読めない 8、SHELXL が CIF を書かない 7、takanawa が前から止まる 11、波長が Ga の 1、DISP がある 2。

### 期待が変わった試験

- `tests/unit/test_listing_warnings_l6r.py`（注記の文。Mo の Co は、外した DISP と同じ値 0.3494、0.9721 になる）と `tests/unit/test_gpu_run.py`（Cu の COD 2243923 の自由変数の su の文字列）。後者は `L.S. 8` で収束させて比べた。FVAR 2 は SHELXL 1.03592、変更前 1.03291、変更後 1.03593。scale は 0.11558、0.11601、0.11558。wR2 と GooF も変更後は SHELXL と同じ。
- `tests/shelxl/test_sponge_combinations.py::test_exti_with_a_real_inversion_twin_agrees_with_shelxl`: 合成データを takanawa の f'、f'' で作るので、データが少し変わる。wR2 が 0.2929（SHELXL）対 0.2931 で基準の外になり、対照（双晶なし）は桁の丸めで内に入った。同じデータを main で回しても値は同じで、変更前のデータでは main も変更後も双晶と対照の両方が 0.0001 ずれる。`OMIT -50`（弱いデータを切らない）でも 0.0002 のずれは残る。f'、f'' とは別の、前からの差。原因は調べていない。wR2 だけを 2.5e-4 まで許すようにした。

### CIF の f'、f''

- SHELXL は、SFAC に名前があって原子の無い元素にも、表の値を書く（合成の入力で確かめた）。takanawa は `?` にしていたので、原子があるときと同じ値を書くようにした。
- 表の値を使った元素の `_atom_type_scat_source` は SHELXL と同じ `International Tables Vol C Tables 4.2.6.8 and 6.1.1.4`。Sasaki を使った元素は前と同じ文。

## DISP が無いときに SHELXL が使う値（SHELXL 2025/1 で確かめた）

- CIF の出典は「International Tables Vol C Tables 4.2.6.8 and 6.1.1.4」。
- CELL の波長を 0.75 Å にしても、0.71073 Å（Mo Kα）と同じ値になる（C 0.0033/0.0016、I −0.4742/1.8119、N 0.0061/0.0033）。SHELXL は波長で補間せず、近い標準の線源の表を使うらしい。どの波長の表があるかは、下の警告の調べから推せる。

### 警告 `** Warning: DISP instructions may be required for this wavelength **`（spec I-2）

合成した構造（C、N、O）で波長を変えて確かめた。

- 警告が出ないのは、波長が Cu Kα 1.54184、Mo Kα 0.71073、Ag Kα 0.56086、Ga Kα 1.3414、In Kα 0.5136 Å のどれかから約 0.01 Å 以内のとき。境目は、Mo で 0.7010（出ない）と 0.7005（出る）、0.7205（出ない）と 0.7210（出る）、Cu で 1.5320 と 1.5315、1.5515 と 1.5520、Ag で 0.5510 と 0.5505、In で 0.5235 と 0.5240、Ga で 1.3320 と 1.3310。
- Cr Kα 2.2909、Fe Kα 1.9373、Co Kα 1.7902 では出る（表が無い）。
- DISP が 1 つでもあれば、ほかの元素に DISP が無くても出ない（0.75 Å で、O だけ、または C と N だけに DISP を書いて確かめた）。
- 標準出力と .lst の両方に、HKLF を読んだ直後に出る。

## Sasaki と SHELXL の値の差（D-173 より前の調べ。今は Cu、Mo、Ag では表を使うので、この差は出ない）

Cu Kα 1.54184 Å（CCDC 2333601。.res に DISP が無い）:

| 元素 | Sasaki f' | f'' | Kissel f' | f'' | SHELXL f' | f'' |
|---|---:|---:|---:|---:|---:|---:|
| C | 0.0169 | 0.0090 | 0.0192 | 0.0096 | 0.0181 | 0.0091 |
| N | 0.0292 | 0.0181 | 0.0330 | 0.0189 | 0.0311 | 0.0180 |
| I | −0.5824 | 6.8433 | −0.2930 | 6.8966 | −0.3257 | 6.8362 |
| Zn | −1.6092 | 0.6789 | −1.5518 | 0.6957 | −1.5491 | 0.6778 |

2333601 の精密化前の統計量は、SHELXL の f'/f'' から Sasaki に替えると、R1・wR2・GooF とも 4〜5 桁目が変わる（値は CCDC の構造のため除いた）。ヨウ素の f' の差（0.26）が効いて、R1 は 4 桁目が変わる。Kissel のときは 5 桁目までの差だった。
