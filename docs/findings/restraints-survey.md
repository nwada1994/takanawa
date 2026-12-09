# 段階 2 の前の restraint の調査（13-0、I-14）

2026-10-26、`stage2/restraints-survey`、main `5c0d993` から。
製品、spec、plan、decisions は変更していない。これは仕様の決定ではなく、観測と実装案。

## 結論と調査の限界

| 項目 | 状態 | 結論 |
|---|---|---|
| 1 実データ | 分かった | CIF 37 件（COD 35、CCDC 2）の HKLF 前を集計。restraint 命令のあるものは COD 4、CCDC 2 |
| 2 重み | 一部 | 中心対称の DFIX では倍率 `λ = ΣwΔF²/n`。合成と調整外 COD 2 件、σ 0.002/0.02/0.04 で検証。極性・他の restraint・サイクル間の更新は次の担当で確認 |
| 3 数と GooF | 一部 | SADI の全組合せ、FLAT の n−3、ADP の成分数、原点固定の L.S.0 例外を確認。Restrained GooF も λ を用いる式と整合。混在 σ の一般則と su は未完 |
| 4 出力 | 一部 | .lst に各サイクルと最終計算前の表。標準出力には表なし。GUI が読む開始・終了印と列を確認。全 restraint の閾値・並びの一般則は未完 |
| 5 名前 | 一部 | 残基番号・class・*・EQIV・正順の残基横断範囲・PART 0 対複数 PART・明示 PART を確認。相対残基・負の PART・両端が重複する場合は未解決 |
| 6 各定義 | 一部 | DFIX/DANG/CHIV/DELU/SIMU/ISOR のスカラーは部品を使える見込み。SADI/FLAT/RIGU はそのままでは不可。SAME/BUMP は生成規則が主な仕事。XNPD は残差でなく境界処理 |
| 7 入れ方 | 分かった（設計案） | BLAS-3 に restraint は入っている。ただし現行 FLAT は行が 0 で効かない。残差行、表示数、出力を分離し、結合表を先行させる |

「部品を使える」は今回の小入力で**値**を照合した範囲。微分、単斜・三斜、特殊位置、riding H への連鎖律まで検証した意味ではない。
観測上の不一致を既知の差として承認したり、spec §2 の基準を緩めたりはしていない。

## 再現、出どころ、仮説の区切り

すべて worktree の中から次の Python で実行する。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_survey.py inventory
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_survey.py cases --output out/restraints/framework --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_survey.py deposited --output out/restraints/deposited --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_weights.py --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_weights.py --audit-only
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraints_report.py
```

- SHELXL 2025/1。既存 `takanawa.dev.shelxl.run` の鍵、`-t1`、`mem="2g"`。逐次実行で、自分の同時起動は 1 本。
- 入力、.lst、標準出力、.res、JSON は `out/restraints/`（git 外）。CCDC の入力や出力を文書へ転載していない。下の命令数・数値は調査結果の要約。
- `--reuse` は `complete.json` の完了状態、終了コード 0、意図した観測の種類、.ins/.hkl/**出力 3 本**（stdout、.lst、.res）の SHA-256 と、要求した入力の一致をすべて検査する。再実行は入力の書換えより**先に**完了記録を消し、正常終了と出力検査の後だけ一時ファイルから原子的に公開する。非ゼロ終了・起動失敗・中断は再利用しない。未一致名・逆順 FLAT・相対残基の拒否は、ケースごとの期待診断と空の .res を照合し、`input_error` として記録する（`refinement` と別）。既存ディレクトリの解析結果を追加実行すると `cases.json` はその実行分に替わるが、各ケースの `summary.json` は残る。
- 完了記録のない旧出力は、入力一致や終了印だけでは過去の終了コードと入力との対応を保証できないので自動移行しない。レビュー修正では重み 12 入力と framework の代表 8 入力（正常 1、意図した入力エラー 7）だけ SHELXL を逐次再実行して記録を作った。残る旧出力は保持し、必要時の `--reuse` で再実行する。分母候補を識別するための新しい入力や仮説は足していない。
- `micro()` は P−1、直交セル、C 6 個、異方性、6989 反射、55 パラメータの合成入力。末端、分岐、非結合原子、非平面を含む。seed 14。これを定義・重みの調べに使った。
- `micro_large_goof` は同じ Fo² の σ を 1/5、WGHT 0 0 にした対照。最初から大きい GooF の対照として作ったもので、実データに係数を合わせていない。
- 調整外確認は COD 2023085、1573263（重み）、1569852 と CCDC 2333601/2506278（原入力の L.S.0 の数と表）。COD/CCDC に合わせた定数や規則の再調整はしていない。
- riding H のケースだけは既存 `tests/shelxl/probe.py` の構造とそれ自身の HKL を使う。
- 初回の試作入力で指数形式の DAMP と 80 文字超の原子行が拒否された。小数表記と継続行へ修正し、以下は修正後の `framework/` の結果だけを使う。`initial/` は採用しない。

仮説の枠は次のとおり。未解決でも、この枠を超えて追っていない。

| 対象 | 比べた仮説（最大 3 系統） | 区切り |
|---|---|---|
| 1 入力分布 | 直接集計（仮説探索なし） | 37 CIF |
| 2 重み | H1 倍率なし、H2 データ残差の平均で正規化、H3 データ重みの平均で正規化 | H2 の分母 n、n−p、n−p+1 を同じ 12 入力で明示的に解いて識別。強い DFIX が n を支持。再実行は完了記録の作成のため |
| 3 GooF/数 | H1 生の restraint 平方和、H2 目的関数と同じ正規化、H3 manager の行数が表示数 | H2 と表示数の分離。全種類の混在入力での一般化は次へ |
| 4 表 | H1 MORE で全行、H2 通常は偏差で選別、H3 偏差順に整列 | MORE 3 と既定を対照。種類順であり大きさ順ではなかった |
| 5 残基・範囲 | H1 明示/現在残基、H2 class/*/相対指定、H3 ファイル順の範囲 | 相対指定は解けず記録で止める |
| 5 I-5 | H1 重複なら拒否/一方だけ、H2 複数 PART へ展開、H3 `^a` で選択可能 | PART 0 と一方が重複する例では H2/H3。両端重複・負の PART へ一般化しない |
| 6 定義 | 各命令で公開クラス/素直な式を一度比較。不一致のとき、FLAT は共通基底対連続四面体の 2 案、RIGU は縦成分と横成分・重みの区別まで | それ以外の追加仮説を立てず次の実装担当へ |
| 7 経路 | H1 行列なし、H2 smtbx で追加、H3 データ/原点だけ二重追加 | コードと BLAS-2 数値比較で H2 |

公開資料は [SHELXL 命令マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php)（2026-10-26 閲覧）の DEFS、FLAT、CHIV、SADI、SAME、SIMU、RIGU、BUMP、XNPD、RESI、CONN の各項。
以下の細かい表・数式はマニュアルの転載ではなく、実行による観測と独立な計算。

cctbx はインストール済み 2026.9 の `smtbx/refinement/least_squares.py`、`restraints/__init__.py`、`cctbx/geometry_restraints/{bond,bond_similarity,planarity,chirality}.h`、`cctbx/adp_restraints/{rigid_bond,adp_similarity,rigu,isotropic_adp,adp_restraints}.h` を読んだ。
読んだ箇所に SHELXL のコードを由来とする記述はなかった。rigid_bond は文献と SHELX **manual**、RIGU は Thorn et al. と Parois et al. を挙げている。バイナリの解析、SHELXL コードの流用、内部数表の採取はしていない。新しい依存もない。

## 1. 実データの使われ方

命令の「本数」は継続行を結合した HKLF 前のレコード数で、生成される restraint 数とは違う。EQIV は定義だけのものも数える。

| 入力 | DFIX | DANG | SADI | FLAT | SIMU | RIGU | ISOR | SAME | 特徴 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| COD 1569231 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | `_A` class 2 本 |
| COD 1569852 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 全 7 本で σ 省略、うち 1 本に EQIV 原子 |
| COD 2022795 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | σ 明示 |
| COD 2023082 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | σ 省略 |
| CCDC 2333601 | 13 | 11 | 1 | 3 | 8 | 4 | 3 | 1 | 44 本、σ 省略 39、範囲 1（SAME）、PART 原子を名指す 6 |
| CCDC 2506278 | 1 | 1 | 0 | 0 | 3 | 1 | 2 | 0 | 8 本、σ 省略 8、範囲 2、命令 class 4、番号 1、原子の残基番号 2、PART 原子を名指す 1 |
| 残る COD 31 件 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | restraint 命令なし（原点固定は別） |
| 合計 | 24 | 14 | 1 | 3 | 11 | 5 | 5 | 1 | EQIV 定義は別に 66 本 |

2506278 の class は DODE 3 本、JRCS 1 本、番号指定は `_11` 1 本。`_*`、`_+/_-`、後退 `<`、DEFS、DELU、CHIV、SUMP、BUMP、XNPD、CONN/BIND/FREE はこの 37 CIF では出なかった。これらは合成試験が必要。
`names_part_atom` は名指すラベルと PART 原子の照合であり、restraint 生成数ではない。命令自体が PART の内側にあるレコードは 0。

原入力の L.S.0 の Summary から得た数（`deposited/`）:

| 入力 | DFIX | DANG | SAME/SADI | FLAT | RIGU | SIMU | ISOR | 合計 | GooF / Restrained GooF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2333601 | 21 | 17 | 35 | 4 | 60 | 240 | 78 | 455 | （除いた） |
| 2506278 | 22 | 20 | 0 | 0 | 126 | 294 | 48 | 510 | （除いた） |
| COD 1569852 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 7 | 1.073 / 1.073 |

これは L.S.0 の数。極性構造の原点固定は、この条件では数えない（§3）。大きい 2 件の全サイクルの製品比較を行った意味ではない。

## 2. 目的関数の倍率

`weights.py` は製品の行列とは独立に構造因子の微分から OSF 列を持つ正規方程式を作り、DFIX の距離の微分を足した。I-28 の第 1 サイクルの規則を診断だけに利用。DAMP .7、limse は十分大きくし、0.75 倍を掛けて .lst の value と照合した。製品へ shift の規則を入れる提案ではない。

反射数 n、スケールを含むパラメータ数 p、データ残差平方和を Q、restraint の無次元平方和を R とすると、今回支持された式は:

```text
Q = sum(w_i * (Fo_i² - k Fc_i²)²)
R = sum((target_j - value_j)² / sigma_j²)
lambda = Q / n = GooF² * (n-p)/n
N = N_data + lambda * J_r.T @ W_r @ J_r
b = b_data + lambda * J_r.T @ W_r @ delta_r
```

`weights/results.json` に各ケースの `n`、`p`、`Q` と、5 候補すべての倍率・最大 value 差・そのパラメータ名・予測値・印字値・rms 差・照合数を保存する。`mean_square_residual` が Q/n、`goof_squared` が Q/(n−p)、`smtbx_mean_square_residual` が Q/(n−p+1)。n と p は SHELXL の第 1 サイクルの印字とも一致を検査する。OSF は最大差から除き、cycle 表に出ない riding の従属座標/U は `not_printed_parameters` に残す。Q/n の倍率は順に micro 0.9037422、large_goof 22.3052681、2023085 1.3928375、1573263 1.7160147。

下表の後ろ 4 列は最大 value 差。ケース名の `s` の後は DFIX の σ（Å）。micro の 2 条件が調べに使用した入力、COD 2 件は調整外。

| ケース（weights/） | n | p | Q | 倍率なし | Q/n | Q/(n−p) | Q/(n−p+1) |
|---|---:|---:|---:|---:|---:|---:|---:|
| micro_normal_s0.002 | 6989 | 55 | 6316.254299 | 1.69e−4 | 4.93e−6 | 1.27e−5 | 1.25e−5 |
| micro_normal_s0.02 | 6989 | 55 | 6316.254299 | 8.00e−6 | 4.85e−6 | 4.86e−6 | 4.86e−6 |
| micro_normal_s0.04 | 6989 | 55 | 6316.254299 | 4.97e−6 | 5.09e−6 | 5.08e−6 | 5.08e−6 |
| micro_large_goof_s0.002 | 6989 | 55 | 155891.518409 | 2.11e−3 | 4.84e−6 | 1.71e−5 | 1.68e−5 |
| micro_large_goof_s0.02 | 6989 | 55 | 155891.518409 | 2.51e−5 | 4.84e−6 | 4.82e−6 | 4.82e−6 |
| micro_large_goof_s0.04 | 6989 | 55 | 155891.518409 | 7.55e−6 | 4.76e−6 | 4.75e−6 | 4.75e−6 |
| 2023085_normal_s0.002 | 2887 | 105 | 4021.121961 | 6.04e−4 | 5.04e−6 | 7.12e−5 | 7.05e−5 |
| 2023085_normal_s0.02 | 2887 | 105 | 4021.121961 | 1.23e−5 | 4.99e−6 | 5.52e−6 | 5.51e−6 |
| 2023085_normal_s0.04 | 2887 | 105 | 4021.121961 | 6.16e−6 | 5.00e−6 | 5.21e−6 | 5.21e−6 |
| 1573263_normal_s0.002 | 4816 | 94 | 8264.327023 | 2.98e−4 | 4.97e−6 | 1.59e−5 | 1.58e−5 |
| 1573263_normal_s0.02 | 4816 | 94 | 8264.327023 | 5.39e−6 | 5.03e−6 | 5.20e−6 | 5.20e−6 |
| 1573263_normal_s0.04 | 4816 | 94 | 8264.327023 | 5.74e−6 | 4.81e−6 | 4.81e−6 | 4.81e−6 |

最大 **7.11730e−5** は `2023085_normal_s0.002`（Au1−Cl1、目標は入力距離＋0.15 Å を小数 6 桁、σ .002、DAMP .7 1000000、L.S.1）の **y H01**。Q/(n−p)=1.445406887 で予測 0.459411173、SHELXL の印字 0.45934。同じ入力の Q/n は最大 5.03628e−6（x C15）、Q/(n−p+1) は最大 7.04504e−5（y H01）。**n−p で割らない**ことが識別点で、強い DFIX の 4 条件すべてが Q/n を支持する。弱い DFIX（σ .02/.04）は印字幅に埋もれる場合が多い。n−p と n−p+1 の相互の識別を主張するものではない。強い既存入力で識別できるため、高 p/n の合成入力は追加していない。

印字の半幅は 5e−6。Q/n の最大 5.09e−6 は微小にその外であり、厳密な印字一致を主張しない。これは途中の値を使う仮説識別の診断で、spec §2 の最終値の試験に替えるものではない。H3（平均のデータ重み）は強い DFIX で 3.4e−4〜2.7e−3 の差だった。完了記録を作る再実行の前後で、12 入力の Q/n の最大差の変化は 3.6e−17 以下（計算順の丸め）で、観測と結論は変わらなかった。

一方 smtbx は `2*objective_data_only/(n_equations-n_parameters)`。データの `A=ΣwFo⁴` で正規化した行列を扱うので、物理単位に戻すと `Q/(n-(p-1))`。SHELXL の Q/n より強い。これをそのまま使わず、製品の正規行列の単位なら `lambda/A` を restraint の重みに掛ける。

未確認: 非中心対称の n と Friedel をまとめた n_F の区別が λ にも効くか、各サイクルでどの時点の Q を使うか、重み付き SADI 等の再正規化。今の `evaluate()` は重みを反復する一方、smtbx の normalisation_factor は同じ LS オブジェクト内では初回の値を保つ。段階 2 では評価とシフトを分けて確認する。

## 3. 数え方、Restrained GooF、DEFS

| ケース名（framework/） | SHELXL の数 | 計算・観測 |
|---|---:|---|
| dfix / dang | 各 1 | 原子対ごと |
| sadi2 / sadi3 / sadi4 | 1 / 3 / 6 | 距離 m 本の全組合せ m(m−1)/2 |
| sadi_overlap | 3 | 2 距離ずつの重なる 2 命令が、3 距離の群になる |
| flat4 / flat5 | 1 / 2 | この例では原子数−3 |
| chiv / chiv_target | 各 1 | 中心ごと。目標 0 と非 0 は Summary で別欄 |
| delu | 8 | 1,2 の 5 組＋追加の 1,3 の 3 組、各 1 成分 |
| simu | 24 | dmax 2 の 4 組×6 成分 |
| simu_short | 6 | dmax 1.4 の 1 組×6 成分 |
| rigu | 24 | DELU と同じ 8 組×3 成分 |
| isor | 12 | 原子 2 個×6 成分（独立なランクとは別） |
| same | 1 | 対応断片から実際に作れる距離の等価性 1 本 |
| sump | 1 | 一次式 1 本 |
| bump | 3 | サイクルで有効な非結合接触 3 組 |
| negative_dfix_active / inactive | 1 / 0 | 1.45 Å の対に下限 1.6 / 1.3 Å |
| xn1 / xn2 | 0 | XNPD 自体の残差はない |
| polar / polar_dfix | 3 / 4 | P1、原点の 3 方向＋DFIX |
| polar_ls0 | 0 | **L.S.0 では原点固定を数えない** |

Restrained GooF は次の式と整合した:

```text
S_restrained² = (Q + lambda * R) / (n + r - p)
lambda = Q/n
r = generated_restraints + origin_restraints_if_applied
```

| ケース、最終計算（原子 shift を止めた） | R | SHELXL | restraint に倍率なしの予測 | Q/n を掛けた予測（表示 GooF から） |
|---|---:|---:|---:|---:|
| dfix | 56.25 | .774 | .776187 | .774041 |
| sadi3 | 170.9068 | .780 | .786652 | .780201 |
| bump | 10062.41 | 1.204 | 1.429939 | 1.204018 |

`i1-final-noise.md` の「restraint の寄与を生の Σ(Δ/σ)² で足す」という説明は、今回の幅の広い GooF の入力では成立しない。Q/n の倍率を入れた再評価が必要。ただし D-52 の印字の雑音の許容を、この調査で変更する根拠にはしない。
Summary の rms sigma と rms deviation の比だけから一般の R は出せない。σ が混在する場合は各行の二乗和を持つ必要がある。SADI/FLAT は表が代表行しか出さないので、表からの逆算を正解にしない。

DEFS の観測（defs/）: `.03 .2 .005 .06` を先行させると、DFIX .03、DANG .06、CHIV/FLAT .2、DELU .005、SIMU 非末端 .06 / 末端 .12。通常入力の既定は DFIX .02、DANG .04、CHIV/FLAT .1、DELU .01、SIMU .04/.08。これらはマニュアルの既定とも一致。
SADI/SAME への DEFS と maxsof は今回は実験していない。DEFS は行の順に効く状態として読み、ISOR/RIGU/XNPD の設定と混同しない。

## 4. 表と ShelXle

確認した SHELXL の表はすべて .lst にあり、標準出力にはなかった。L.S.1 ではサイクル 1 の前と Final Structure Factor Calculation の後の仮想サイクル 2 の前。L.S.0 でも最終計算の前段として 1 回出る。表を全サイクルから連結して GUI に渡さない。

GUI 側は `~/claude/shelxle-nw-custom/shelx-io/src/lst.rs`（HEAD `74d16edd`）の `DisagreeableCollector::feed` を読んだ。次を使う:

- `Final Structure Factor` で最終計算に入ったことを認識。
- `Disagreeable restraints` で収集を開始。
- `Summary of restraints applied` で収集を終了。
- 数字が先、種類と原子が後。4 数値（observed、target、error、sigma）又は 2 数値（error、sigma）を読む。
- RIGU の行を飛ばし、最大 500 行を読む。これは GUI の制限であり、takanawa の表を 500 行に切る理由ではない。

これらの GUI 用の印と列だけを同じ形にする。.lst の説明文、入力時の長い Summary の文章は写さない。Summary の終了印を省くと GUI が後続の数値行を誤読するおそれがある。

通常の DFIX は `threshold4/` で |error|/σ=2.95、3.00 が出ず、3.05、3.95、4.00、4.05、5.00 が出た。従ってこの例の閾値は **3σ より大きい**。MORE 3 は 1σ の行も出した。
`table_order_default/` は大きさ順でなく、DFIX（入力順）→DANG。`sadi3/` は全 3 行でなく最も離れる距離の対を代表行として `etc.` 付きで表示。`flat5/` も代表四面体 1 行だけだった。
SIMU は組ごとに U11,U22,U33,U23,U13,U12、RIGU は zz,xz,yz。ISOR の原子順は入力順とも異なった。一般の種類内の並び・別の MORE の値は未確定。

spec §9.2 は標準出力の節にもこの表を挙げるが、実測と GUI の読んでいる経路は .lst。この整理はオーケストレーターに報告し、製品実装前に記載を確認する。

## 5. 原子名の解決

| ケース | 観測 | 実装への含意 |
|---|---|---|
| res_num / res_class / res_all | 1 / 2 / 2 本 | 番号、class、* を解決し、実際の残基ごとに展開 |
| res_next_attached | `C1_1 C1_2` で 1 本 | 原子ごとの明示残基が優先 |
| res_crossrange | 残基 1 の先頭から残基 2 の 2 番目まで 5 原子、FLAT 2 本 | 正順範囲はファイル順で残基をまたげる |
| reverse | `FLAT C5 < C1` が拒否 | `<` を全命令に共通で許す現仕様とは差。SAME 用の逆順と分けて調べる |
| eqiv | 1 本。対称操作を施した距離になる | atom reference に操作を持たせる |
| part0 / part_pair | 名が重複する C2 の PART 1 と 2 へ各 1 本（合計 2） | 単一の name→index 辞書では表せない |
| part_tag | `C2^a` は PART 1 だけで 1 本 | PART の明示的な選択をパースする必要 |
| missing / missing_range | 未一致原子と命令を告げて停止、.res 空 | 黙って落とさない |
| riding_h | C3−H3A を 0.9600、目標 1.2、偏差 −.2400、σ .02 として 1 本 | riding H も参照自体は有効。微分は親/ねじれへの連鎖が必要 |

missing の診断は `No match for XX in DFIX` と `No match for 1 atoms in  DFIX`、後退範囲は `< NOT ALLOWED HERE`（いずれも既存の `**` の囲み）。GUI 用エラー以外の説明文を製品へ写す提案ではない。

`DFIX_1 ... C1 C1_+` は odd entries、現在残基で `_+/_-` を使ったものは incorrect use、`DFIX_* ... C1 C1_+` は止まらず **0 本**。マニュアルの相対残基の説明を、この DFIX で再現できていない。名前解決の次の担当へ渡す。明示番号への勝手な読み替えはしない。

I-5 は上記 3 仮説で止めた。PART 0 対 PART n の展開は確認したが、両端とも同名重複のときの積の取り方、負の PART（I-12）、EQIV と PART の同時指定、I-4 の H の隣の選択は未確認。範囲の途中の H を省く規則は既存仕様と既存調査を使い、今回独立に試していない。

## 6. 定義の当たりと結合表

`report.py` が `definitions.json` に再計算値を出す。差は特記以外 .lst の error と独立計算の差。

| 命令 | 入力 | 値の照合 | 部品の判断 |
|---|---|---|---|
| DFIX | dfix | 距離 1.45、偏差 −.15、σ .02、差 8e−9 | bond/素直な距離式を使える見込み。FVAR 目標と負の d は別処理 |
| DANG | dang | 距離 2.5563、偏差 −.0437、σ .04、差 4.51e−5 | 距離の bond。角度の angle を使わない |
| SADI | sadi3/sadi4 | 全対の rms .1510/.1275 を再現。3 本/6 本 | 現行 bond_similarity のままは不可。平均からの距離偏差と全対差は数・倍率・ヤコビ行列が違う |
| FLAT | flat4/flat5 | 四面体体積 .2871、5 原子の rms .2440。共通の先頭 3 原子を基底にした 2 体積の rms .243988 | planarity は平面からの距離で単位も違う。chirality 型の体積式が必要 |
| CHIV | chiv/chiv_target | C3 と名前順 C2,C4,C5 の三重積 −.0110、差 9.42e−9 | chirality の volume_model は合う。符号は名前で選ぶ |
| DELU | delu | 結合方向への U 差。8 組、最大差 4.67e−5 | rigid_bond のスカラーは合う。選択、σ、対称操作は別途 |
| SIMU | simu/simu_short | 6 成分の差が一致（最大 9e−18） | adp_similarity の値は合う。dmax と末端判定を自前に |
| RIGU | rigu/rigu12 | zz は合う。C1−C2 で smtbx の実効σ .006572、SHELXL zz .0070、xz .0121、yz .0211 | **そのまま不可**。局所軸と成分別の重みが違う。ここで深追いしない |
| ISOR | isor | Ueq−Uii、非対角 −Uij、6 成分、符号反転した isotropic_adp と一致 | 値は使える見込み。符号を残差/J 両方で一貫させる |
| SAME | same | 対応距離差 .5656、差 3.56e−5、1 本 | 自前の結合表＋等価距離群を作り SADI のカーネルへ |
| SUMP | sump | fv2+fv3−1 = −.1000、σ .01、1 本 | 独立な自由変数への一次式。原子参照ではない |
| BUMP | bump | 3 接触の距離と下限。偏差の最大差 5.74e−5 | 有効なときだけ通常の bond 型。ただし接触・下限生成の実装と出典が必要 |
| XNPD | xn1/xn2 | 残差 0。空の XNPD / .002 で最小固有値 .001001 / .0019955（.res 丸め後） | ADP 境界処理を設定する。restraints manager に入れない |

FLAT について比較したもう一方の案（連続する 4 原子）は rms .203159 で不一致。最小二乗平面への rms 距離は .039729 Å で別量。`flat_shuffled` では代表体積が .3300 に変わり、単に同じ原子集合から平面を求める方式ではないことも確認した。多数原子・退化した基底での四面体の選び方は次の担当が調べる。

RIGU は公開クラスの一定重みを変更すれば済むと断定できない。xy 軸の選択、原子の ADP と距離に依存する実効σ、行の微分を一緒に確かめる。PRIG は spec §5 で範囲外のまま。

結合表の実験:

| 変更 | DELU の数 | SIMU の数/σ | 意味 |
|---|---:|---|---|
| 基準 | 8 | 24、末端 C1 を含む組は .008、他 .004 | 1,2 が 5、重複を除いた追加 1,3 が 3 |
| FREE C1 C2 | 6 | 24 のまま。C2−C3 が .004→.008 | SIMU の組は距離、末端は結合表 |
| BIND C1 C6 | 10 | 今回未試 | 強制結合が 1,3 も作る |
| CONN 0 C3 | 2 | 今回未試 | 原子の結合を消すと派生する 1,3 も消える |
| SIMU dmax 1.4 | — | 6 | 単なる結合表の枝の選択ではない |

`DELU .01 0` と `DELU 0 .02`、同様の RIGU でも数は 8/24 のままで、一部の実効σが小さい値になった。少なくともこの 2025/1 の入力ではマニュアルの「0 でその種類を切る」という単純な解釈になっていない。2 入力ずつで区切り、0 を省略値に直す等の推測はしない。

BUMP は FREE 後に生じた非結合と元から非結合の 3 組を生成した。観測された炭素対の下限 3.3 Å は実験の 1 例として記録するだけで、内部の接触下限表を取り出したり製品の定数の出典にしたりしない。SAME の 1,3、BUMP の 3 結合までの除外、占有率/別 PART のフィルタはマニュアルからの次の調査項目。

## 7. 現行経路と製品への設計案

### 今効いているもの

`build._iotbx_restraints` → manager → `Refinement._setup` → `_stable_least_squares.build_up` の super 呼出し → `least_squares.py:123–143`。
**objective_only でも** `reduced_problem().add_equations` が実行される。その後 `normal_eqns.data_normal_equations` がデータ分を足し、原点固定、D-50 の正則化を行う。
従って「BLAS-3 にして全部の restraint が落ちた」は誤り。

`weights.py --audit-only` で、restraint を含む BLAS-2 と製品の行列の相対差は 4.63e−15 以下、右辺 3.64e−14 以下。restraint を外したときの差も測った:

| 入力 | 現行の restraint 行 | SHELXL | 行列差のノルム（restraint あり−なし、正規化単位） |
|---|---:|---:|---:|
| DFIX | 1 | 1 | 2.1750 |
| DANG | 1 | 1 | .5256 |
| SADI 4 距離 | 4 | 6 | 2.8166 |
| FLAT 5 原子 | **0** | **2** | **0** |
| DELU | 8 | 8 | 8079.13 |
| SIMU dmax 2 | 30 | 24 | 278037.46 |
| RIGU | 24 | 24 | 88617.64 |
| ISOR 2 原子 | 12 | 12 | 37958.53 |

FLAT は iotbx が planarity proxy を作るが、manager の `build_linearised_eqns` が planarity を列挙しない。これは現行製品で**効いていない**。SIMU は dmax が無視されるため 1 組多い。行列が存在する他の命令も、SHELXL の定義や強さに合うことまでは保証しない。

### 分ける責務とファイル

| 場所（新設名は案） | 責務 |
|---|---|
| `shelx/insfile.py`, `lexer.py` | 元行、命令順の DEFS、原子/残基/PART の状態を保持。SAME の位置を捨てない |
| 新 `shelx/restraints.py` | `RestraintInstruction`, `AtomRef(index, operation, part)`、残基展開、範囲、未一致診断。`name→list[index]` |
| `shelx/model.py`, 新 `shelx/connectivity.py` | 対称操作付きの 1,2 表、1,3/1,4、末端。CONN/BIND/FREE、PART。HFIX と restraint で共用するが I-4 を勝手に変えない |
| `shelx/build.py::_iotbx_restraints` の置換 | 自前の命令/参照をコンパイル。未対応を黙って捨てず policy と連結 |
| 新 `restraints.py` 又は種類別モジュール | 値、残差、独立パラメータへの Jacobian、物理重み、表示項目。smtbx の値/微分は確認できたものだけ再利用 |
| `normal_eqns.py`, `refine.py::_stable_least_squares.build_up` | データと同じ単位で restraint 行列を追加。二重加算を防ぐ |
| `refine.py::n_restraints/restrained_goof/listed_restrained_goof/su_scale` | 計算行数とは別の表示数、Q、R、λ、原点、su の尺度を一貫させる |
| `listing.py`, `job.py`, `shelx/write_res.py` | GUI 用の最終表と REM の数。Summary の中身は独自の短い形式でもよい |

カーネルの返り値は `delta`, `J`, `weight`, `reported_count`, `sum_z2`, `display_rows`。SADI の計算は全対差で始めるのが検証しやすい。将来縮約する場合も、全対差との N/b/R の同値性を単体試験で保つ。
FLAT/CHIV の体積、SUMP の係数行、XNPD の境界を、ひとつの「原子対 restraint」に無理に押し込まない。

```python
# Pseudocode only: no product implementation in this branch.
instructions = read_in_source_order(records, defs_state)
refs = resolve_atoms(instructions, residue_part_multimap, eqiv)
graph = build_connectivity(atoms, conn_bind_free, symmetry, parts)
compiled = compile_restraints(refs, graph, instruction_positions)

for cycle in cycles:
    update_riding_u_and_geometry()
    reparam.linearise_and_store()
    # Pass no iotbx manager here: the super path otherwise adds it a second time.
    data_state = evaluate_data_and_scale(manager=None)
    A, Q, n = data_state.sum_w_fo4, data_state.sum_w_delta2, data_state.n
    packed, rhs = data_normal_equations(data_state)  # normalized by A
    current = compiled.evaluate_and_linearise(structure, reparam)  # BUMP regenerated
    factor = (Q / n) / A
    packed += factor * current.J.T @ current.W @ current.J
    rhs += factor * current.J.T @ current.W @ current.delta
    add_origin_fixing_once()
    regularize_unidentifiable_columns()  # D-50 AFTER restraints
    add_damp_to_diagonal()               # D-55; 1+damp/1000
    solve_and_compute_covariance_with_explicit_statistics()
    limit_shift_by_su_and_apply()        # preserve D-10; no new 0.75/history rule
    apply_adp_bounds(xnpd_setting)

# Final evaluation uses final geometry/weights, not the last cycle's cached rows.
# reported r includes origin only when applied; LS0 has no artificial origin count.
R = current.sum_z2
restrained_goof = sqrt((Q + (Q/n)*R)/(n+reported_r-p))
```

原点固定は smtbx の現状を保つ。I-9 の極性方向の su の差を、restraint の新枠組みで解けた扱いにしない。
su は現在 smtbx が chi_sq と行数で尺度を変えているので、表示数だけ差し替えるのは危険。逆行列を物理単位へ戻す所と、SHELXL の n_F を使う所を明示し、非中心対称・原点・restraint ありで検証してから式を確定する。今回の中心対称の λ だけから su の式を外挿しない。

## 8. ステップの切り直し案

順番の要点は、結合表を先へ、SADI と SAME を同じ等価距離の枠へ、RIGU と FLAT を独立した大きい作業へ、XNPD を ADP 境界へ移すこと。
レビューの任意意見: 14-1 は重み・su の調べを先に区切って結果を確認し、それから縦通しの実装を割り当てるのがよい。
番号は既存 13〜19 に枝番を付ける案で、正式な plan の番号はオーケストレーターが決める。

すべての数値の実装の合否は spec §2（同じ入力/同じサイクル、収束した最終値、座標等 0.05 su、su 1%、R と GooF の印字＋D-52、数は完全一致）。下表はそれに追加する構造と診断。途中の shift の一致は仮説検証用で、受入基準へ加えない。

| # | 内容 | 依存 | 大きさ | モデル | 合否のための材料/確認 |
|---|---|---|---|---|---|
| 13-1 | 命令 IR、DEFS 状態、残基/範囲/EQIV/PART 解決 | 13-0 | 中 | gpt-6.1 sol | 本調査の名前ケース、未一致エラー、逆順と相対残基の追加観測。調整外 1569231/1569852/2506278 で展開一致 |
| 13-2 | 結合表、CONN/BIND/FREE、末端/1,3/1,4 | 13-1 | 大 | gpt-6.1 sol | delu_free/bind/conn、PART/対称操作、I-4/I-7/I-12。調整外 COD の HFIX と隣を回帰確認。D-22 の例外を超えない |
| 14-1 | DFIX/DANG の縦通し、BLAS-3 接続、λ・数・GooF・su | 13-1 | 大 | gpt-6.1 sol | micro の σ/GooF 幅、FVAR 目標、負の d、固定/riding/特殊位置。調整外 COD 4 件＋2023085/1573263。中心対称/非中心対称の su と原点数も確認 |
| 14-2 | SADI の等価距離群、重複/推移、全対の残差 | 14-1 | 大 | gpt-6.1 sol | sadi2/3/4/overlap、異なる σ、重複指定。調整外 2333601 の SADI 部分で数と最終値 |
| 15-1 | CHIV の結合選択/符号/体積 | 13-2,14-1 | 中 | gpt-6.1 sol | chiv/chiv_target、名前順交換、平面/立体、EQIV。調整に使わない COD の三配位中心にも付加して比較 |
| 15-2 | FLAT の四面体生成/縮退/重み | 15-1 | 大 | gpt-6.1 sol | flat4/5/shuffled、6 原子以上・基底がほぼ一直線。調整外 2333601 と COD の芳香環で比較 |
| 16-1 | DELU、ADP の座標系と行の微分 | 13-2,14-1 | 中 | gpt-6.1 sol | delu、0 の扱い、1,3、単斜/三斜、EQIV、iso の除外。調整外 COD に付加し §2 |
| 16-2 | SIMU/ISOR、dmax、末端、iso/aniso 混在 | 13-2,16-1 | 大 | gpt-6.1 sol | simu_short/free/isor、境界内外、異 PART の重なり。調整外 2333601/2506278 の部分比較 |
| 16-3 | RIGU の局所軸/成分別σ/微分 | 16-1 | 大 | gpt-6.1 sol | zz/xz/yz、ADP/距離を変えた少数入力、0、1,3。調整外 2333601/2506278。実効σと N/b の診断も一致 |
| 17 | SAME の位置/残基 class/1,2 と 1,3→等価距離群 | 13-2,14-2 | 大 | gpt-6.1 sol | same、複数断片、並べ替え、class、SADI との重複。調整外 2333601 の原入力 |
| 18-1 | SUMP の自由変数式 | 14-1 | 中 | gpt-6.1 sol | 2/3 変数、正負係数と目標、複数式、FVAR の su。調整外 COD の disorder に式を付加 |
| 18-2 | XNPD を既存 ADP 境界へ設定 | 14-1 | 小〜中 | gpt-6.1 sol | xn1/xn2、既定/負/空、iso/aniso、既存 NPD の合成＋調整外 COD。restraint 数を増やさない |
| 19-1 | BUMP の接触生成と再生成 | 13-2,14-1,下限の出典確認 | 大 | gpt-6.1 sol | bump/negative_dfix、1〜3 結合除外、占有率、PART、正負 s、サイクルで有効集合が変わる入力。未使用 COD の短接触 |
| 19-2 | GUI 用の表、Summary、.res の数と REM | 14-1 から段階的、各型の display API | 中 | Haiku | 最終計算の前後印、2/4 列、3σ 境界、MORE、SADI/FLAT 代表行。既存 ShelXle reader に実出力を通す |
| 19-3 | 全 restraint を組み合わせた受入比較 | 15〜19-2 | 中 | gpt-6.1 sol | COD の原入力と 2333601/2506278 全体、同じサイクル・DISP。§2 を全部判定し None/空出力を合格にしない |

数値実装は部品ごとの residual/J を有限差分で照合する試験と、SHELXL との最終値の比較の両方を必要とする。定義が違うクラスを薄いラッパーだけで使わない。大きい変更はプロジェクトの規則に従って別モデルでレビューする（この調査の作業者からレビュー役を起こしてはいない）。

### 持ち主/オーケストレーターへ渡す判断

| 論点 | 選択肢とおすすめ | 今回の扱い |
|---|---|---|
| 手順の変更 | **上表のように分割し結合表を先行（推奨）**／元の粗い 13〜19 のまま内部で分割 | 範囲・正式な段階表の変更なので持ち主の了承前に plan を変えない |
| BUMP の接触下限 | **公開文献のデータと出典を調べて一致可能性を判定（推奨）**／出典が決まるまで 19-1 を保留 | 内部の表の採取や実験値の定数化はしない。D-22 の「共有結合半径の差」の許容を非結合下限へ拡張するなら持ち主の事前判断が必要 |
| spec §9.2 の表の場所 | **実測どおり .lst、標準出力は統計行のみを推奨**／両方に表を出す | SHELXL 同等化として決めるなら D26 によりオーケストレーターが記録し事後報告できる。持ち主への不要な再承認は求めない |
| PART 重複・後退範囲・LS0 原点数 | **確認した SHELXL の挙動を採る推奨**／現在のエラー方針を当面保つ | spec §5/§4.2 の整理はオーケストレーター。未確認の組合せを実装で推測しない |
| 残る相対残基、0 のσ、非中心対称の重み/su | **該当ステップの冒頭に上限付き調査を置く推奨**／13-0 に追加調査を発注 | 今回の範囲で未確認を記録した。差の受入や機能の削除は提案していない |

## 初回調査時の検証（b09f4a4 まで）

- `survey.py inventory`: 37 CIF を集計、終了 0。
- `survey.py cases --reuse`: 60 ケースを入力一致検査の上で再解析、終了 0。未一致名、逆順 FLAT、相対残基の拒否は意図した観測で、成功した精密化として数えていない。
- `survey.py deposited`: CCDC 2 件と COD 1569852 の L.S.0、終了 0。restraint 数 455/510/7、.res とサイクル行で一致。警告は上に記した。
- `weights.py --reuse`: 合成 2 条件×3σ、調整外 COD 2 件×3σ、計 12 入力の再評価、終了 0。
- `weights.py --audit-only`: 現行 8 種類について BLAS-2 と BLAS-3 の差を検査。相対 1e−10 を超えたらスクリプトが失敗する。今回すべて終了 0。
- `report.py`: 15 ケースのスカラー/集計と GooF の 4 ケース×2 評価を再計算、終了 0。不一致も観測として JSON に残す。
- 指定の `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider tests/unit`: **1068 passed in 26.64s**。
- このブランチで加えたものはスクリプト 3 本とこの findings だけ。SHELXL 出力・CCDC データ・製品コードはコミットしていない。

## レビュー指摘 2 件の修正と検証（2026-10-26）

- 再利用は §「再現」の完了記録方式へ変更。`weights.py` も共通の `survey.run_one()` を通るため同じ検査になる。旧記録の自動承認はしない。
- `survey.py cases dfix missing missing_range reverse res_next res_prev res_previous res_following --output out/restraints/framework --reuse`: 8 入力を逐次再実行し終了 0。正常 1 と意図した入力エラー 7 を別の状態で記録。鍵、`-t1`、2g、自分の同時起動 1 本を維持。
- `weights.py --reuse`: 12 入力を逐次再実行して完了記録を作り、5 候補で解き直して終了 0。n/p は全入力で SHELXL と一致。§2 の表と最大差のパラメータ名を `weights/results.json` に保存。中心の Q/n の結論は不変。
- 保存済みの重み 12 入力は `weights.main()` に `--reuse` を渡し、framework 8 入力は `run_one(..., reuse=True)` で再解析。`shelxl.run` を「呼ばれたら例外」に差し替え、**20 入力とも起動なしで受理**。実出力を一時ディレクトリへコピーして `complete.json` の終了コードを 1 にすると、**再利用せず起動を試み、完了印も失効**した（起動自体は差し替えた例外で止めた）。記録は `weights/reuse-verification.txt`。
- `tests/test_probe_restraints_cache.py`: 18 passed。更新した .ins と古い出力を残す位置での中断、非ゼロ終了、タイムアウト、正常終了印の欠落、想定外エラー、入力 2 本/出力 3 本の改変、完了印の欠落/破損/状態/終了コード/観測種別の変更を検査。正しい保存出力と、意図した入力エラーの再利用も検査。
- `report.py` と `weights.py --audit-only`: 終了 0。15 ケースのスカラー/集計と、8 種類の BLAS-2/BLAS-3 の相対 1e−10 以下を再確認。
- `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider tests/test_probe_restraints_cache.py tests/unit`: **1086 passed in 28.28s**（新規 18、既存単体 1068）。
- 変更は許可されたスクリプト、findings、再利用の回帰テストのみ。製品・spec・plan・decisions は不変。出力とデータは git 外。
