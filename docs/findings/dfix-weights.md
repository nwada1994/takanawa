# DFIX・DANG の重み・数え方・su（14-1 前半）

2026-10-27、`stage2/dfix`、main `89be88e` から。前半の観測と後半の実装・検証を記録する。spec・plan・decisions は変更していない。

## 結論と限界

| 項目 | 状態 | 結論 |
|---|---|---|
| 1 λ の分母・時点 | 分かった | 非中心対称 MERG2 も Q/n。各サイクルの現在のモデル、入力スケールの重みで、kを一度最適化したQ |
| 2 Restrained GooF・数 | 分かった | nは実際の反射数。混在σの各行のRを足す。P1の原点3方向を加え、LS0は加えない |
| 3 su | 分かった（下記範囲） | restraintを含む逆行列に、データだけのQ/(n_F−p)。Restrained GooF²は掛けない。I-9は未解決 |
| 4 負のd | 分かった | DFIXは有効な下限だけ数える。DANGはabs(d)の両側の目標。有効集合は毎サイクル変わる |
| 5 FVの目標 | 一部 | **先にabs(d)**、その後に符号化を解く。未使用FVも精密化・suが可能。独立スカラーの試作が動いた。不活性な下限だけのFVの特異性と収束後の比較は実装時に必要 |
| 6 微分の連鎖 | 一部 | smtbx Jacobianはriding・単純な特殊位置・EQIVでSHELXLの第1サイクルを説明。ridingの再理想化の有限差分とは違う。多数の特殊位置のNPD入力には途中の差 |
| 7 DANG | 分かった | 正のdのλ・su・微分はDFIXと同じ。σ=.04、DEFS **第1引数の2倍**。負のdは違う |

途中のshiftは仮説を見分ける診断であり、最終合否の基準ではない。後半は距離の比較のうち収束した 28 件が合格（調整用 24、調整外 4。レビュー後に 1573263 を外した。§18）。2023082 と 2333601 は L.S. 200 でも shelxl 側も収束せず、§2 の比べの外（D-41）。1573263 は L.S. 200 でも shelxl 側の最後の最大 shift/su が 0.002 で収束せず、比べの外のまま（§19）。未収束の原因は調べていない（§16）。restraint のない35構造は変更前と完全一致（§12）。多数の特殊位置を含む安定入力1件は合格したが、前半の不安定入力の途中の差は解明していない。未解明の差をKNOWNに入れたり、基準を緩めたりしていない。

## 再現・入力・出どころ

worktreeの中で、各コマンドを終了まで逐次実行する。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py weights --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py dang --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py statistics --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py semantics --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py fvar --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py fvar_derivatives --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py history --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py chain --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py heldout --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_weights.py scalar
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_dfix_checks.py
PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q tests/test_probe_dfix_weights.py
```

出力は`out/dfix/`。9種類のJSONが参照する57入力について、入力・stdout・lst・resのhash、終了コード、終了印、.lst/.resの数を確認した（`audit.json`）。57は現在の入力定義の数で、修正前の入力や再実行を含む起動回数ではない。再利用は13-0の`survey.run_one`の検査を使い、要求する入力が変われば再実行する。生の出力、CCDCの入力はgit外。
SHELXL 2025/1は`takanawa.dev.shelxl.run`の鍵、`-t1`、`mem="2g"`、逐次1本。

調整用:

- 13-0の`survey.micro()`（P−1、C6、異方性）からP212121（原点の自由度なし）とP1を作った。
- `data()`はFriedelの両方を明示生成。Fo²の最大期待値3000、σ=.10 I+5、seed141、d_min=1.7 Å。反射の丸め・MERGは製品の`reflections.prepare`とSHELXLそれぞれに任せる。
- `history`はd_min=1.0 Å、seed142で座標を.025 Åずらし、入力OSFを最適値の.7倍にする。強い目標のずれは.03 Å。
- `chain`は前段のriding入力（AFIX137、占有率の乱れを外す）、物理的なUの特殊位置入力と、micro由来の単純なP2/mの特殊位置。d_min=1.1、seed143。

調整外:

- COD2023085、1573263。DFIXを入力距離+.15 Å、σ=.002、DANGを距離+.05 Å、σ=.07で追加。13-0の独立確認と同じ構造で、係数を再調整していない。
- COD1569852。原DFIX5、DANG2、EQIV1組を保持。
- CCDC2333601。DFIX/DANGだけを残し、原子・占有率・AFIXを保持。21+17組。
- 実データの比較用DISPは両プログラムへ明示値0。元の最終精密化の再現ではなく、数え方と重みの独立確認。

公開資料は[SHELXL命令マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php)のDFIX、DANG、DEFS、原子の符号化（2026-10-27閲覧）。以下の数値は実行観測と独立計算。
cctbx 2026.9の`smtbx/refinement/least_squares.py`、`constraints/{__init__.py,reparametrisation.h,geometrical_hydrogens.h}`、`constraints/tests/tst_reparametrisation.py`、`scitbx/lstbx/normal_equations.h`の該当APIを確認した。参照箇所にSHELXLコード由来の記載はなかった。バイナリ解析、SHELXLコードの流用、内部数表の採取、新規依存はない。

## 仮説の上限と結果（各項目最大3系統）

| 項目 | H1 | H2 | H3 | 結果 |
|---|---|---|---|---|
| 1 分母 | Q/n | Q/n_F | 倍率なし | H1。非中心対称MERG2で識別 |
| 1 時点 | 現在モデル、入力スケール重み、一度最適化したk | 前サイクルQ | 最適kで重みを更新したQ | H1、3入力4サイクル |
| 2 GooF | (Q+Q R/n)/(n+r−p) | nをn_Fへ置換 | 生のR | H1。H2は大差。H3は13-0の広いGooFと今回のλ識別で不支持 |
| 3 su尺度 | Q/(n_F−p) | (Q+λR)/(n_F+r−p) | (Q+λR)/(n+r−p) | H1。強いrestraintで明確 |
| 4 負のd | 両命令とも下限 | DFIXだけ下限、DANGはabs(d)両側 | 負数の距離のまま | H2 |
| 5 FV | 符号化目標と微分 | 符号化目標を固定 | 数字をそのまま距離 | H1。ただし負号は原子の符号化と異なる |
| 6 微分 | smtbxの連鎖 | 従属Hを無視 | 対称操作を落とす | H1がshiftを支持。再理想化の真の有限差分は不一致。複雑な特殊位置は未解決 |
| 7 DANG | 正のdは共通、σ=2sd | DEFS第2引数 | 別の倍率 | H1。負のdは項目4 |

項目6の未解明の差は仮説を追い足さず、区切って残した。

## 1. λのnとQ

```text
w_i = w(Fo_i², Fc_i²(x_current), k_input)
k_star = sum(w Fo² Fc²) / sum(w Fc⁴)
Q_current = sum(w (Fo² - k_star Fc²)²)
lambda = Q_current / n
R = sum_active((target - distance)² / sigma²)
```

`weights.json`と`dang.json`。DFIX/DANGは同じ数値結果。p=55、OSF込み。
表はOSFを除いた第1サイクルの最大value差。印字半幅は5e−6。監査の6e−6は診断用でspec §2の変更ではない。

| 入力 | n | n_F | Q | σ | Q/nの差 | Q/n_Fの差 | 倍率なしの差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| P−1 | 1429 | 1429 | 1206.068031 | .002 | 4.98e−6 | 同じ | 9.62e−4 |
| P−1 | 1429 | 1429 | 同上 | .2 | 5.12e−6 | 同じ | 4.50e−5 |
| P212121 MERG2 | 714 | 442 | 636.558857 | .002 | 5.08e−6 | 1.61e−3 | 3.77e−4 |
| P212121 MERG2 | 714 | 442 | 同上 | .2 | 5.07e−6 | 3.15e−4 | 6.03e−5 |
| P212121 MERG3 | 442 | 442 | 354.343103 | .002 | 4.93e−6 | 同じ | 6.96e−4 |
| P212121 MERG3 | 442 | 442 | 同上 | .2 | 4.66e−6 | 同じ | 1.33e−4 |

時点は`history.json`の`history_dense_*`。DAMP .7、limse十分大。I-28の履歴の規則を診断にだけ使用。OSFの列は強度スケールkで履歴を持つ。

| 入力 | 現在Qのcycle1/2/3/4の差（×10⁻⁶） | 前Qのcycle2の差 | 重み更新後Qのcycle1の差 |
|---|---|---:|---:|
| P−1 | 4.94 / 4.98 / 4.74 / 4.96 | 1.76e−4 | 3.28e−5 |
| P212121 MERG2 | 5.04 / 5.00 / 5.04 / 4.79 | 9.95e−5 | 1.51e−5 |
| P212121 MERG3 | 4.88 / 5.11 / 5.03 / 4.99 | 1.39e−4 | 2.68e−5 |

P−1のQは7883.072461→6047.394547→5949.320800→5945.162307。サイクルごとの再評価が必要。
最初の疎なデータの試行はNPDが生じ、境界処理を入れない連続シミュレーションは一致しなかった。`history-sparse-npd.json`と`history_centric_*`等の生出力を残した。時点の識別には使わず、NPDのない密な3入力で比較した。
最終統計量のQは最終モデル・最終重みから評価する。最後のshiftの前のQを流用しない。製品の重み反復やD-10を変える提案ではない。

## 2. Restrained GooFと数

```text
r = active_DFIX_pairs + DANG_pairs + origin_count_if_applied
S_r² = (Q + (Q/n) R) / (n + r - p)
```

`statistics.json`はDFIX 1.6 .02 C1 C2とDANG 2.6 .07 C1 C3の混在σ。P−1/P212121はLS0/1ともr=2。P1はLS0が2、LS1が5。全8入力で.lst/.res REMの数が一致。

| 入力 | r | SHELXL G / G_r | 印字Gからn式のG_r | n_Fへ置換したG_r |
|---|---:|---|---:|---:|
| P−1、LS0/1 | 2 | .937 / .955 | .95469 | 同じ |
| P212121 MERG2、LS0/1 | 2 | .983 / 1.019 | 1.01970 | 1.35895 |
| P212121 MERG3、LS0/1 | 2 | .957 / 1.014 | 1.01385 | 同じ |
| P1、LS0 | 2 | .817 / .824 | .82476 | 1.18895 |
| P1、LS1 | 5 | .817 / .824 | .82432 | 1.18766 |

GとG_rがともに3桁なので、両方の丸め区間の重なりで監査し、全8入力で重なる。原点restraintの残差は0で数だけ分母へ入る。I-9を解決した意味ではない。

調整外の`heldout.json`（LS0、原点0）:

| 入力 | n | p | DFIX+DANG | R | SHELXL G / G_r | 印字GからのG_r予測 |
|---|---:|---:|---:|---:|---|---:|
| COD2023085 | 2887 | 105 | 1+1 | 5625.5260 | 1.246 / 2.138 | 2.13879 |
| COD1573263 | 4816 | 94 | 1+1 | 5625.4856 | 1.307 / 1.924 | 1.92407 |
| COD1569852 | 4169 | 339 | 5+2 | 7.46436 | 1.048 / 1.048 | 1.04798 |
| CCDC2333601、距離だけ | 30485 | 1529 | 21+17 | （除いた） | （除いた。丸め区間は重なる） | （除いた） |

全4入力で数が一致し、両GooFの丸め区間も重なる。1569852のEQIV、2333601の既定σ・複数PART・組の展開を通した。製品の最終値比較ではない。13-0の調整外Q/nのshift確認（2023085、1573263、σ .002/.02/.04）も根拠になる。

## 3. su

物理単位の、データとrestraintの両方を含むNに対し:

```text
C = inverse(N_with_restraints_and_damping) * Q_data / (n_F - p)
su(displayed_parameter)² = v.T C v
```

Qの時点は項目1と同じ。pはOSFと目標だけのFVも含む。r/Rは尺度へ入れないが、restraintは**Nの中へ入る**。同一状態で制約のJacobian、U*→Uij変換、DAMP .7の対角倍率を含めて比較した。

`weights`/`dang`各6入力でsu≥.0005の行は45〜54。DFIXで307行、DANGでも307行。H1の最大相対差は順に .806/.785/.754/.778/.375/.487 %。小さいsuは合格数に入れていない。
強いDFIXでH2の予測su/印字suの中央値はP−1で2.221、MERG2で2.976、MERG3で3.700。H3はMERG2の強い例で2.282、弱い例で.766。データだけの尺度と明確に違う。

現製品`su_scale()`のn_Fの考え方は正しい。ただしsmtbxの`covariance_matrix(normalised_by_goof=True)`はrestraint込みの`restrained_goof()²`を使う。そのまま今の倍率を掛けても正しくならない。
後半は`normalised_by_goof=False`の共分散（既に`/A`済み）へ`Q/(n_F−p)`を一度だけ掛けるか、互換のデータ尺度のwrapperを設ける。`ls.n_restraints`や表示数だけの差し替えでは不可。solverのlimse、shift/su、最終suが同じ逆行列・尺度を参照する箇所も点検する。
極性のI-9、実データの占有率のI-22、収束後の合否は本調査で閉じない。

## 4. 負のd

`semantics.json`、距離1.4500 Å:

| 命令 | r | G / G_r | 結論 |
|---|---:|---|---|
| DFIX −1.6 .02 | 1 | .937 / .955 | 下限に達せず有効、R=56.25 |
| DFIX −1.3 .02 | 0 | .937 / .937 | r=0、R=0 |
| DANG −1.6 .02 | 1 | .937 / .955 | 目標+1.6 |
| DANG −1.3 .02 | 1 | .937 / .955 | 目標+1.3、正のDANG1.3と同じ |

DFIXの無効な対は行列、R、数から外す。下限の表の種類はSHELXLではBUMP（書式は19-2）。ちょうど等しい境界の丸めは未実験。マニュアルの「短いときだけ」と整合するが、境界での数まで実測済みとはしない。
強い正のDFIXを同じ対へ重ねた3サイクル（最終再評価を含む）:

- `neg_cross`: 下限1.48、正の目標1.7。数は **2→1→1→1**。
- `neg_enter`: 下限1.43、正の目標1.2。数は **1→2→2→2**。

両例はNPDも生じるので最終座標の合否には使わない。有効集合が入り抜けし、最終REMの数が最後の集合になることだけを確認した。

## 5. FVの目標とsu

`fvar.json`、`fvar-derivatives.json`。一般の原子用`Coded`を符号付きのまま使うのは誤り。

```text
u = abs(d)
u < 15: target = u
u >= 15: m = nearest_integer(u/10)  # half ties away from zero
         coefficient = u - 10*m
         target = coefficient * fv(m)
negative DFIX: this target is a lower bound
negative DANG: ordinary two-sided target
```

観測範囲はd=±21.5、DANG18.5/15、FV2=.7/1.2。
±21.5はいずれも係数1.5×FV2。目標はFV2=.7で1.0500、1.2で1.8000。DANG18.5は−1.0500、15は−3.5000になり、最近接整数への丸めを区別できた。
**負のdをm<0として`p*(fv−1)`にする仮説は不支持**。DFIX−21.5は目標1.05で距離1.45なので無効、FV2=1.2では目標1.8で有効。負号はFVの補数でなく下限指定。DANGでは負号が外れる。

残差`target-distance`、Jを`distance-target`の微分とすればFV列は`−coefficient`。占有率と共有する場合は独立変数からFVへの微分（今のlinkの`occupancy/a`）を掛け、距離の列から引く。

| 第1サイクル、DFIX21.5 | p | FV2予測 / 印字 | su予測 / 印字 |
|---|---:|---|---|
| 目標だけ | 56 | .89627805 / .89628 | .01472220 / .01472 |
| C1占有率と共用 | 56 | .87180401 / .87180 | .01361160 / .01361 |

FVの微分を入れた独立な行列と一致。suもデータQ/(n_F−p)と一致。原子のvalue最大差は5.55e−6/6.15e−6で、途中の厳密な印字一致は主張しない。
5サイクルの`fvar`ではDFIX/DANG21.5とDANG−21.5が同じFV精密化になり、目標だけのFV2=.96168、su .01467。DFIX−21.5の不活性な例はFV2=.7のまま、su=9.99999、p=56。情報のないスカラーで、通常の逆行列のsuとして扱えない。

`scalar.json`は製品を変えないAPI試作。空の`constrained_parameters`の補助constraintの`add_to`で`independent_scalar_parameter(.7)`を追加。p=55→56、Jacobianは1行増え、データの行列列と右辺は完全に0。`apply_shifts`で.7→.8になった。C++拡張やダミー散乱原子は不要だった。
毎回作り直す`_setup()`での値の持越し、FVの名前・表示・FVAR書戻し、占有率共有の重複防止が別途必要。DFIX行を足す**前**にD-50でゼロ列を正則化してはいけない。

## 6. 微分の連鎖

`chain.json`。直交座標の距離微分をセルで分率へ戻し、EQIVの回転を掛け、smtbxの`jacobian_transpose_matching_grad_fc()`へ通した。指定された像を用い、近接像へ探索し直さない。有限差分は独立変数±1e−7、`linearise/store`で距離を再計算したもの。

| 入力 | 微分の最大絶対差 | SHELXL第1value差、連鎖あり | restraint無視の差 |
|---|---:|---:|---:|
| O1−H3A（AFIX137、外部原子） | **4.8941** | 4.95e−6 | 1.29e−3 |
| C3−H3A（riding親子） | 4.44e−9、行norm2.31e−16 | 4.94e−6 | 同じ |
| 多数の特殊位置、C1−SP5 | 2.54e−9 | **2.69e−5** | 2.30e−2 |
| 単純な特殊位置、C1−C2 | 1.21e−9 | 4.95e−6 | 9.86e−3 |
| EQIV −x,−y,−z | 3.76e−9 | 4.92e−6 | 4.73e−3 |

ridingの大差は丸めではない。親にrideするJacobianは、結合軸の再理想化に伴う隣のC2への微分を持たない。y C2はJacobian0対差分4.89412、y C3は2.55743対−2.33669。
cctbx自身の上記テストもanalyticalはriding approximation、finite differenceは別と説明する。一方で近似Jacobianを使う距離restraintのshiftはSHELXLと一致。後半はこのJacobianを使う案を推奨し、「再理想化の真の微分まで検証済み」と書かない。
親子の固定距離DFIXは残差と数を持つが位置微分はほぼ0。無効な下限と混同し、行normだけで数を落とさない。
多数の特殊位置の例はサイクル後にNPDも生じる。有限差分は一致するが途中shiftは印字幅を超える。差を追い足さず残した。単純な特殊位置は両方一致した。全特殊位置の最終合否をこの診断で決めない（D-10、I-8、I-16）。後半の収束後試験で外れたらオーケストレーターへ戻す。

調査スクリプトの5試験は、斜交セル、並進/反転EQIV、同じ原子の対称像、固定した端の距離微分、および未使用スカラーのゼロのデータ列を検査。5 passed。
最終確認では既存の`tests/unit/test_restraint_probe_checks.py`も合わせて12 passed、`git diff --check`も通った。製品を変更していないため製品全体の回帰は回していない。

## 7. DANG

`dang.json`の正の目標は`weights.json`の同一対・目標・σの6条件とshift・su・統計量がすべて同じ。
`semantics`の`defs_dang`と`explicit_dang`はDEFS .03 .2 .005 .06に対しσ=.06で一致。第2引数.2ではない。`default_dang`と`explicit_default_dang`はσ=.04で一致。表示の種類、既定σ、負のdの有効集合はDFIXと分ける必要がある。

## 後半の設計案

### 残差と行列

13-1の`shelx/restraints.py`の参照を使い、`build.py`でDFIX/DANGをiotbx adapterから外す。新しい計算用モジュール（例`takanawa/restraints.py`）で、種類・元行・ラベル・σ・EQIV付き両端・目標式をcompile。毎回現在のgeometryとFVから評価する。
戻り値は`delta, J, weights, reported_count, sum_z2, display_rows`。有効な行、数える行、表へ出す行を同じnorm条件で選別しない。Jは独立変数の空間でriding・特殊位置・FVを連鎖する。

`_stable_least_squares.build_up()`のsuperはobjective_onlyでも旧managerの行を足す。渡したままnative行を足すと二重になる。推奨順:

1. 旧managerを抑止し、smtbxにデータのFc・重み・k・Qを評価させる。
2. `normal_eqns.data_normal_equations`でデータのN/A、b/Aを作る。
3. 新DFIX/DANG行と残る旧managerのlinearised行を取り、同じ物理倍率で足す。
4. 原点を一度だけ足し、全restraintの後にD-50、DAMP、solve。

```text
A = ls.sum_w_yo_sq()  # actual sum(w Fo^4) of this build
f = (Q/n)/A
N_normalized += f * J.T W J
b_normalized += f * J.T W delta
```

smtbxのobjectiveの1/2をそのままQにしない。直接データ残差から取るか、2と正規化を明示する。`evaluate()`の複数buildでもfを再計算し、`restraints_normalisation_factor`の初回cacheを使わない。

残るSADI/DELU/SIMU/RIGU/ISORもmanagerの`build_linearised_eqns`から行を取り、同じfへ揃えられる。物理倍率は旧Q/(n−p+1)からQ/nへ下がり、比は(n−p+1)/n。n714,p55なら.9244、2023085なら.9640。既存入力の値・suが変わり得る。SADIの数、RIGU等の定義の差は直らないので、後続stepの未対応を解消した扱いにしない。
倍率の共通化を推奨するが、全種類の既存比較を再実行して影響を記録する。範囲の扱いはオーケストレーターが確認する。

### 数・統計・出力

- `n_restraints`はengineと切り離し、新行の表示数、旧adapterの暫定数、実際に適用した原点の数。LS0は原点0。
- `restrained_goof/listed_restrained_goof`は同一状態のQ/R/λ/r/pから自前の式へ。最終集合を再生成。混在σをrms同士の比から逆算しない。
- suは純データ尺度。`_OnceInverted`を保ち、逆行列を増やさず、二重正規化を防ぐ。収束後に可分スケールとOSF込みの行列の違いが消えることを実データで確認する。
- 最終REM、cycle数、最終.lstへ同じ状態を渡す。負のDFIXの開始/最終集合は異なり得る。
- native行に表示の情報を残し、DFIX/DANGを出力へ渡す。旧managerに残る種類のproxyと表示情報も保持する。
- **現checkoutの補足**: `job.py`には`Disagreeable restraints`の出力呼出し自体がなく、比較テストも段階2で未出力としている。13-0の表はSHELXL側のもの。「既存の製品のDFIX表を移す」だけでは足りず、14-1で簡単な独自の行を出すか、少なくとも`display_rows`を出力へつなぐ作業が必要。19-2で閾値・順序・書式を合わせる。GUI用の開始/終了印はspecどおり使用する。

### FVの規模と選択肢

固定目標・負の固定目標・重み・統計・suの縦通しは、概ね製品250〜450行と試験200〜350行、実装・比較・修正で4〜8時間の目安。I-9等を解く時間は含まない。
FVはスカラー・占有率共有・値の持越し・出力・不活性な下限だけの特異性の扱いが必要で、追加150〜300行と試験、2〜4時間以上の目安。

1. **14-1後半でFVも実装する（推奨）**。データ列ゼロのscalarをAPIで作れるのでC++拡張待ちは不要。単独使用/占有率共有を両方試験。不活性な下限だけのFVのsu sentinelも含め、合わない形はエラーを外さない。正規化の通しとFV配線は別コミットにする。
2. FVを別の明示した小stepへ分ける。今の`|d|>=15`のエラーを残す。14-1の範囲変更なので持ち主への確認が必要。占有率FVだけを無言で受ける中間実装は避ける。

合否用の調整入力はmicro、斜交セル、σ .002/.02/.2、P212121 MERG2/3、P1 LS0/1、下限の出入り、FV単独/共有、riding親子/外部、特殊位置、EQIV。
調整外はCOD1569852の原DFIX/DANG、追加DFIX/DANGの2023085/1573263、CCDC2333601の距離部分。今回の調べに使ったので、実装時は別COD（1569231、2022795、2023082）も最終合否の保留集合に追加する。
最終的にはspec §2の収束後の値とsuを比べ、LS0の数とGooFも別に検証する。

## オーケストレーターへ渡す判断点

specへの追記候補は、λ/G_rのnはn_Fでないこと、Qの時点、suはデータQだけの尺度、DANGの負のd、abs(d)を先に取るFV目標、DANGのσがDEFS第1引数の2倍であること。原子の符号化と距離目標の負号を混同せず別規則にする。D26によるSHELXL同等化として採るか、オーケストレーターに確認してもらう。
FVを延期する場合のstep変更だけは持ち主に先に決めてもらう。推奨は延期せずscalar経路で進める。
ridingの再理想化差分と多数の特殊位置の途中の差は、最終合否の免除や既知の差の承認を求めるものではない。実装後の最終合否を保ち、外れた場合は数値とともに戻す。

## 8. 後半の実装と再開時の点検（2026-10-27）

前半の調べと区別して、ここからは製品の変更と最終比較。後半の最初の作業者は `cb48184` まで実装し、使用量の上限で止まった。再開時に `git log -p beb6fca..HEAD`、この文書全体、`out/dfix/` を点検した。spec・plan・decisions は作業者からは変えていない。

実装済みのもの:

- `27969bc`: `takanawa/restraints.py` の `Rows`（残差、独立変数の微分、物理重み、表示数、表示情報）と native DFIX/DANG。iotbx には距離の行を渡さず、二重追加を防ぐ。残る iotbx の行も同じ `Rows` に変換する。
- `StableLeastSquares.build_up()` は smtbx のデータ目的関数の評価中だけ旧 manager を外し、BLAS-3 のデータ行列を作り、native/旧 manager の行をともに `(Q/n)/A` で追加する。次に原点、D-50、solver の DAMP の順。Q は build ごとに作り直す。
- DFIX の負の目標は下限で、各評価で有効集合を選び直す。DANG は絶対値の両側目標。DEFS の第1引数から DFIX/DANG の既定 sigma を読む。`DisplayRow` は種類、EQIV/PART を含む両端、目標、値、sigma、元のレコードを保つ。19-2 の表はまだ書かない。
- `ad38e17`: 目標だけの自由変数には `independent_scalar_parameter`、占有率と共有する自由変数には既存の独立変数の Jacobian を使う。毎回の `_setup()` で値を持ち越し、FVAR へ書き戻す。自由変数の su は .lst に出す。スカラーを二重に追加しない。
- 行列の逆行列の尺度はデータの Q だけ。`su_scale()` を通して Q/(n_F−p) にする。solver と最終報告の両方で扱い、`_OnceInverted` の一度だけの反転を保つ。restraint のある入力の最終共分散にはサイクルと同じ DAMP を一度掛ける（`ae157ed`）。restraint のない入力の共分散の旧経路は保つ（`1f50400`）。
- 数、Restrained GooF、.res REM、.lst、標準出力は同じ評価状態を使う。L.S. 0 の原点は数えず、実際にサイクルで使った原点だけ加える。L.S. 0 の入力 OSF の表示規則は既存のものを保つ。

### 保存済み結果の再利用

再開時に 22 件の製品比較が保存されていた。各比較の入力と SHELXL の `complete.json`、入力・stdout・lst・res の hash、終了印を読み直し、22 件すべて整合した（`out/dfix/resume-saved-audit.json`）。`results.json` はケースを選んで回した最後の呼出しだけになる場合があったので、各 `takanawa/<case>/comparison.json` を正として集計した。

- `calibration_dense/`: 11 件（3 対称/MERG 条件×3 sigma、FV 単独/占有率共有）が収束し、失敗行 0。
- `final/`: riding の親子・外部原子、単純な特殊位置、EQIV の 4 件が収束し、失敗行 0。
- `heldout_final/`: 2023085、1573263、1569852、1569231、2022795 の 5 件が収束し、失敗行 0（この時点の判定。1573263 は §18 で収束と認めないことにした）。2023082 と 2333601 は40サイクルでは未収束なので合格に数えない。
- 初期の疎な `calibration/` は未収束が残る。密な入力へ変更した比較と区別し、合格例だけを選んだ意味にしない。
- 多数の特殊位置の `final/shelxl/special/` は SHELXL 自体が `REFINEMENT UNSTABLE` で15サイクル目に停止し、最終 .res がない。restraint を外した `special-baseline/no_restraint/` も40サイクルで NPD が5原子、最終 GooF 1.079。これらは最終合否を満たしていない。再開時に既存の `run_one(..., reuse=True)` を呼ぶと、失敗した実行には完了マーカーが無いため同じ SHELXL 実行が1回繰り返された。以降は失敗の保存出力も存在検査で止める `probe_dfix_resume.py` を使い、繰り返さない。

再開後の追加実験は、未確認の斜交セル・負の目標・下限の出入りの8入力と、未収束だった2構造の L.S. 200 に区切った。係数・shift の規則の調整はしない。多数の特殊位置の入力の差を既知の差に加えず、収束後の基準も緩めない。

## 9. 保存済みの収束後の製品比較

すべて同じ .ins、同じ L.S. 40、同じ DISP。最大差/su は .res の印字値の差を SHELXL の印字 su で割ったもの（0 は印字で同じという意味）。r は原点を含む総数。su の列は su≥.0005 の行だけで、印字の半幅を控除した差の上限を示す（保存 JSON の takanawa の su も小数6桁なので、半幅は合計5.5e−6）。合否自体は元の `compare` の各行の判定を使う。小さい su は丸めを超える差だけ検査し、合格数には数えない。占有率・FVAR・R1・wR2・GooF・反射/パラメータ数も比較に含む。

| 入力 | 調整 | r | Restrained GooF (SHELXL / takanawa) | 最大座標差/su | 最大U差/su | su差%（丸め控除） | 合否 |
|---|---|---:|---|---:|---:|---:|---|
| centric_m2_s0.002 | 使用 | 1 | 1.029 / 1.028936 | 0.0000 | 0.0044 | 0.000 | 合格 |
| centric_m2_s0.02 | 使用 | 1 | 0.927 / 0.926883 | 0.0000 | 0.0000 | 0.000 | 合格 |
| centric_m2_s0.2 | 使用 | 1 | 0.922 / 0.922124 | 0.0000 | 0.0000 | 0.000 | 合格 |
| fv_linked | 使用 | 1 | 0.942 / 0.941639 | 0.0000 | 0.0000 | 0.000 | 合格 |
| fv_only | 使用 | 1 | 0.922 / 0.922162 | 0.0000 | 0.0000 | 0.000 | 合格 |
| nonpolar_m2_s0.002 | 使用 | 1 | 1.030 / 1.029826 | 0.0000 | 0.0019 | 0.000 | 合格 |
| nonpolar_m2_s0.02 | 使用 | 1 | 0.938 / 0.937794 | 0.0000 | 0.0020 | 0.000 | 合格 |
| nonpolar_m2_s0.2 | 使用 | 1 | 0.929 / 0.928918 | 0.0000 | 0.0021 | 0.011 | 合格 |
| nonpolar_m3_s0.002 | 使用 | 1 | 1.029 / 1.029305 | 0.0000 | 0.0000 | 0.000 | 合格 |
| nonpolar_m3_s0.02 | 使用 | 1 | 0.880 / 0.880210 | 0.0000 | 0.0000 | 0.000 | 合格 |
| nonpolar_m3_s0.2 | 使用 | 1 | 0.865 / 0.865361 | 0.0000 | 0.0000 | 0.000 | 合格 |
| eqiv | 使用 | 1 | 0.947 / 0.947278 | 0.0056 | 0.0000 | 0.102 | 合格 |
| riding_external | 使用 | 1 | 0.984 / 0.984014 | 0.0018 | 0.0000 | 0.793 | 合格 |
| riding_parent | 使用 | 1 | 1.808 / 1.807861 | 0.0020 | 0.0000 | 0.045 | 合格 |
| special_simple | 使用 | 1 | 1.021 / 1.021065 | 0.0030 | 0.0000 | 0.042 | 合格 |
| 1569231 | 外 | 2 | 1.218 / 1.218403 | 0.0003 | 0.0070 | 0.000 | 合格 |
| 1569852 | 外 | 7 | 1.040 / 1.040096 | 0.0036 | 0.0370 | 0.000 | 合格 |
| 1573263 | 外 | 2 | 1.931 / 1.931973 | 0.0012 | 0.0000 | 0.000 | 未収束（§18で外す。L.S. 200 でも未収束、§19） |
| 2022795 | 外 | 2 | 2.689 / 2.689385 | 0.0077 | 0.0005 | 0.000 | 合格 |
| 2023082 | 外 | 3 | 1.401 / 1.401417 | 0.5000 | 0.0033 | 0.199 | 未収束（比べの外） |
| 2023085 | 外 | 2 | 2.078 / 2.077698 | 0.0100 | 0.0000 | 0.000 | 合格 |
| 2333601 | 外 | 39 | （値は公開のため除いた） | | | | 未収束（比べの外） |

2023082 の40サイクルの最大 shift/su は SHELXL .890、takanawa .890500。統計量と r=3 は合うが、極性方向を含む座標と su に81行の失敗がある。2333601 は最大 shift/su が SHELXL、takanawa とも 1 を大きく超えたまま、2945行の失敗。これらの数値差を収束後の差と扱わず、後述の追加サイクルの結果と分ける。

riding 外部原子の su 差の生の最大比は1.463%だが、SHELXL の印字丸めを含む許容内。上表の丸め控除後は1%未満で、基準を変えたものではない。多数の特殊位置の停止例は §8 のとおり、この表の合格例には含めない。

## 10. 通常の全体試験と残したエラー

符号修正 `7edb860` 後、指定の `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider`（`SHELXL_MEM=2g`）を終了まで実行した。`2653 passed, 18 skipped, 512 deselected, 1 xfailed, 6 warnings in 2030.05s`。出力は `out/dfix/full-suite-after-sign-fix.txt`。512件の slow は既定で除かれる。6 warnings は `test_stop_read` の無効な入力の6表記で、反射の表の正規化が0のときの divide によるもの。修正前の2644 passedは `out/dfix/full-suite.txt` に保存し、修正後の結果とは扱わない。

この全体試験には `tests/shelxl/test_dfix.py` の26件（密な合成11、負の目標/DEFS 3、L.S.0/1 と原点の数・GooF 8、riding/特殊位置/EQIV 4）を含む。単体の有限差分は斜交セル、指定した対称像、同じ原子の像、特殊位置、FV単独/占有率共有、riding の接空間での微分を検査する。riding の軸を再理想化した真の有限差分まで一致した意味ではない（§6）。数・GooF・su の式、native/legacy の行列への倍率、最終共分散の DAMP の重複防止も検査する。

残したエラー:

| 形 | 理由 |
|---|---|
| 存在しない FVAR を参照する距離目標 | モデルを定義できない |
| 目標だけに使う FVAR が、不活性な下限か係数0の行だけに残る | 情報がなく su が定義できない。SHELXL の9.99999という sentinel と同等化していない。D-13のまま。占有率と共有しデータで識別できるものは通す |
| 距離 sigma=0 | 物理重みを定義できない |
| 選んだ2つの像が同一点 | 距離微分を定義できない |
| DEFS の maxsof が1以外 | native の距離への既定 sigma だけを実装し、maxsof の効き目は未実装 |
| DEFS の後の SADI/DELU/SIMU/RIGU/ISOR など | 旧 engine に source-order の既定値を反映していない。明示的な暫定の見張りを残す |

13-1 の名前・残基・PART・EQIV の未対応の形と、残る iotbx adapter の見張りも保つ。残る restraint の倍率を合わせたことは、SADI の数、RIGU の定義、SIMU の dmax などを解決した意味ではない。

## 11. オーケストレーターへ渡す仕様の追記候補

§4.2/§5/§6.6/§6.7/§8.3/§8.4 の追記候補は、前半で採ると決まった以下の内容。spec 自体は作業者から変えていない。

- lambda の n は反射の数で、n_F ではない。現在のモデル・入力スケールの重みで k を一度最適化した Q を各 build で使う。正規化された行列へは `(Q/n)/A` を掛ける。旧 manager の残る行にも同じ倍率を使う。
- `G_r²=(Q+(Q/n)R)/(n+r−p)`。r は有効な距離の組と実際に使った原点の数。L.S.0 の原点は0。最終の集合と最終モデルの統計量を使い、出力先で式を分けない。
- su は restraint を含む行列の逆行列にデータだけの Q/(n_F−p)。restraint のある入力の最終 su も、サイクルと同じ DAMP を含む行列から出す。
- 負の DFIX は下限、負の DANG は絶対値の通常目標。距離目標の自由変数は、先に abs(d) を取り、最近接整数の符号化を解く。占有率と共有しない FV も独立のパラメータとし、p・FVAR・su へ反映する。識別不能な場合は上表のエラーを保つ。
- DANG の既定 sigma は DEFS 第1引数の2倍。DEFS は距離へのこの効き目だけを通し、ほかの効き目は見張りを保つ。
- `Disagreeable restraints` の表は19-2。14-1では native の各行の表示情報を保持するところまで。

2023082 と 2333601 は L.S. 200 でも未収束である（§16）。多数の特殊位置では新しい安定入力が合格したが、元の停止入力の差を説明したものではない。基準を緩めず、既知の差にも追加しない。

## 12. restraint のない入力の変更前との一致

`beb6fca` の `src/` をこの worktree の `out/dfix/prechange/src/` に `git archive` で取り出し、同じ `probe_dfix_baseline.py` を別の interpreter で動かした。両方とも COD 35構造のすべての restraint を外し、DISP を0で明示し、10サイクル。入力と反射の SHA-256 とサイクル数を照合した。

`baseline-unrestrained-before.json` と `baseline-unrestrained-after.json` の比較は、35件すべてで座標、CIF単位のU、占有率、FVAR、su、全統計量、数、Restrained GooF が**数値として完全一致**（差0）。原点のある構造も含む。差の集計は `out/dfix/baseline-unrestrained-differences.json`。許容を使って通した比較ではない。`tests/regression/test_builder_parity.py` も通常の全体試験で通っている。

## 13. 残る iotbx の行の符号の修正

6件の変更前後の保存を実行したところ、修正前の2333601は10サイクルで最大shift/suと Restrained GooF が大きく悪化した。2506278もRestrained GooF が動いた（値は公開のため除いた）。この時点の出力は `baseline-restraints-before-sign-fix.json` に保持し、正しい最終結果と混ぜない。

調べは最大5系統（行追加の符号/向き、独立変数への写像、配列の寿命、分母とcache、suによるshift制限）に区切った。最初の行追加の独立照合で原因が分かったので、ほかの仮説を追い足していない。

- `evaluate_legacy()` の元の deltas は cctbx の **value−target**。cctbx の nonlinear `reduced_problem().add_equations()` は右辺の勾配に負号を掛ける。
- 新しい `Rows` の契約は **target−value** と `d(value−target)/dx`。元の deltas をそのまま渡すと、行列は合うが右辺が逆になる。
- SADI/DELU/SIMU/RIGU/ISOR を各1入力で、同じ物理倍率を使った元の C++ の `add_equations` と直接比べた。行列の相対最大差は9.9e−17〜1.8e−16、右辺は逆符号（SADIで両者の和の最大1.1e−19、片方の最大.00130034）。`legacy-row-audit.json`。
- 旧経路を `Rows` に変換するときだけ deltas を反転して直した。物理的な R は二乗なので式を変えない。native DFIX/DANG の行には変更なし。既存の距離だけの22件の保存結果と、restraintのない35件の完全一致はこの修正で変わらない。
- C++ の元の追加方法と、共通の入口の行列・右辺を直接比べる5試験を足した。従来の `test_legacy_uses_same_factor` は同じ式同士の検査で、符号の誤りを検出できていなかった。新しい試験の誤差判定は各行列/右辺の最大要素に対する相対1e−12で、RIGUの相殺して0になる要素の積和の丸めも扱う。製品のshelxlとの合否基準は変えていない。

最初の全体試験はこの誤りを見落とした版の結果なので、修正後の通常の全体試験を別に実行した（§10）。変更後の6件も修正前の保存を保持して別に測った（§14）。旧製品の6件と距離だけの既存比較は再実行していない。

## 14. 残る iotbx の倍率を揃えた前後

旧製品は `beb6fca` の src、変更後は符号修正 `7edb860` の src。同じ deposited 入力から、未対応の FLAT/SAME/DEFS などと EXTI/TWIN/BASF を外し、DISP を両方0で明示、10サイクルを比較した。古いソースは別 interpreter で実行した。SHELXL も同じモデルで L.S.10。固定サイクルの影響の記録であり、未収束を含むため、この表を収束後の合格判定にしない。

倍率比は新lambda/旧lambdaの分母だけの比 `(n−p+1)/n`。実際には各buildでQを作り直す変更、距離のnative化、suと表示統計の変更も含むので、旧製品全体との比較と、分母だけの対照を下で分ける。COD4件には残る旧managerの行はなく、距離行の変更の影響を示す。

| 入力 | 分母の倍率比 | r（旧→新 / SHELXL） | wR2（旧→新 / SHELXL） | Restrained GooF（旧→新 / SHELXL） |
|---|---:|---|---|---|
| 1569231 | 0.932610 | 10→10 / 10 | 0.0990748→0.0990726 / 0.0991 | 1.014923→1.015261 / 1.015 |
| 1569852 | 0.918925 | 7→7 / 7 | 0.1115118→0.1115089 / 0.1115 | 1.039012→1.040096 / 1.040 |
| 2022795 | 0.907096 | 7→7 / 7 | 0.0671714→0.0671660 / 0.0671 | 1.072568→1.073491 / 1.073 |
| 2023082 | 0.926660 | 2→2 / 2 | 0.1173321→0.1173302 / 0.1173 | 1.296855→1.296985 / 1.297 |
| 2333601 | （除いた） | 437→437 / 418 | （除いた） | （除いた） |
| 2506278 | （除いた） | 643→643 / 511 | （除いた） | （除いた） |

| 入力 | 最大座標の変化（分率） | 最大Uの変化（Å²、CIF単位） | 最大占有率/FVARの変化 | 最大suの絶対変化 |
|---|---:|---:|---:|---:|
| 1569231 | 5.89e-05 | 6.14e-05 | 0 | 3.31e-05 |
| 1569852 | 0.000245 | 1.64e-05 | 0 | 6.25e-05 |
| 2022795 | 6.74e-05 | 5.63e-05 | 0 | 2.41e-05 |
| 2023082 | 0.000221 | 2.98e-05 | 0 | 8.44e-05 |
| 2333601 | （除いた） | （除いた） | （除いた） | （除いた） |
| 2506278 | （除いた） | （除いた） | （除いた） | （除いた） |

倍率だけの対照は、現在の実装の native 距離・su・数・符号をそのままとし、旧managerの物理重みだけに `n/(n−p+1)` を掛けた。Qは両群ともbuildごとに更新するので、旧製品の初回cacheまで再現した対照ではない。入力hashと10サイクルは本群と同じ。

| 入力 | 旧経路をQ/(n−p+1)にした対照 wR2 / G_r | 共通Q/n wR2 / G_r |
|---|---|---|
| 2333601 | （除いた） | （除いた） |
| 2506278 | （除いた） | （除いた） |

SADI/RIGU/SIMU等の定義と数の差は残る。2333601は437対418、2506278は643対511で、全種類のSHELXL同等化に合格した意味ではない。新旧の数は変わらず、同じ残る行へlambdaだけを共通化できた。SHELXLの最終shift/suは、2333601 では大きく残り、2506278 ではほぼ 0。変更後はどちらも小さくなる（値は公開のため除いた）。途中の経路と su の差をここで新しい既知の差として承認していない。

保存は `baseline-restraints-{before,after}.json`、`baseline-restraints-differences.json`、`baseline-legacy-divisor-control.json` と `resume_legacy/`。符号修正前の数値は `baseline-restraints-before-sign-fix.json` として残す。nativeだけのCOD4件は修正による影響がないので修正前保存から再利用し、旧経路を含む2件だけを修正版で実行し直した。

## 15. 追加8入力と出力の縦通し

`probe_dfix_resume.py extra` を逐次実行した。8件とも同じ入力・L.S.40・同じDISPでSHELXLと比較し、反射数・p・r、座標・U・占有率・FV・su、R1/wR2/GooF/Restrained GooF が基準内。いずれも調整用で、係数の再調整はしていない。密な合成反射はd_min=1.1。下限の出入りは前半のNPDになる疎な入力と区別する。

| 入力 | r | Restrained GooF（SHELXL / takanawa） | 最大座標差/su | 最大U差/su | su差%（印字半幅控除） | 最大shift/su |
|---|---:|---|---:|---:|---:|---:|
| lower_exit | 1 | 1.199 / 1.199346 | 0.0040 | 0.0000 | 0.000 | 3e-13 |
| lower_enter | 2 | 1.208 / 1.207702 | 0.0000 | 0.0038 | 0.000 | 3.3e-13 |
| lower_inactive | 0 | 0.922 / 0.922162 | 0.0000 | 0.0060 | 0.000 | 3.9e-13 |
| lower_active | 1 | 0.927 / 0.926883 | 0.0000 | 0.0000 | 0.000 | 2.1e-13 |
| negative_dang | 1 | 0.927 / 0.926883 | 0.0000 | 0.0000 | 0.000 | 2.1e-13 |
| defs_dang | 1 | 0.923 / 0.922626 | 0.0000 | 0.0000 | 0.000 | 2.2e-13 |
| negative_fv_dang | 1 | 0.922 / 0.922162 | 0.0000 | 0.0000 | 0.000 | 2.5e-13 |
| oblique | 2 | 1.010 / 1.010085 | 0.0040 | 0.0000 | 0.000 | 1.9e-13 |

`lower_exit` は最初2本→最終1本、`lower_enter` は最初1本→最終2本。負のDANG、DEFSの既定sigma、負の符号化FVのDANG、斜交セルのDFIX/DANG混在も合格。保存済みSHELXLのhashと完了記録も8件すべて照合した。

CLIの出力を通す試験も4件追加した。L.S.0の不活性な下限、1サイクルで外れる下限、P1のL.S.0、目標だけのFVについて、.res REMと.lst/標準出力の最終の数と統計行が同じこと、最初2本→最後1本が表示されること、FVARの値とsuが.lstに出て.resへ書き戻されることを検査する。SHELXLを再実行しない単体試験で、修正後の距離関連の単体試験は35 passed（3.12s）。

## 16. L.S. 200 と多数の特殊位置の追加確認

2023082 は保存済みの `resume_long` の完全な比較を再利用した。SHELXL / takanawa の最終最大 shift/su は 0.890 / 0.890500、r は 3 / 3、Restrained GooF は 1.401 / 1.401417。比較1041行中81行が基準外で、最大座標差 0.500 su、最大U差 0.00329 su、su差は印字半幅控除後 0.199%（su ≥ 0.0005）。CU1 y は 0.508844 / 0.508824。40サイクルの結果と同じ表示値で、極性方向のずれと su に差が残る。shift/su が大きく、収束後の比較とは扱わない。

2333601 は既存の `resume_long/shelxl/2333601` に最終 .lst と .res および終了印が残るが、実行中断により stdout と launcher の終了コード・完了マーカーが残っていない。入力を元の L.S. 40 の保存から200に変更したものとバイト照合し、SHELXL を再実行せず、これらの出力を用い takanawa だけ200サイクル回した。SHELXL / takanawa の最終最大 shift/su はどちらも大きく残り（値は公開のため除いた）、r は 39 / 39。比較3146行中3037行が基準外で、座標差と U 差は最大で数 su から数十 su、su 差は大きい（値は公開のため除いた）。双方未収束であり、収束後の差とは扱わない。SHELXL の完了記録は偽造していない。

両例の未収束や途中差を、§6の riding 再理想化の微分または特殊位置の途中shiftに起因すると示す実験はない。前者は極性方向の原点固定も関係しうるが原因は未特定。200サイクルを上限とし、基準を緩めたり既知の差へ入れたりせず報告する。

新しい多数の特殊位置の試行は `probe_dfix_resume.py special` の1回。P2/m の鏡映面に4原子（C1〜C4）を置き、DFIX 2組と DANG 2組を掛けた。生成反射2795、43パラメータ、L.S. 40、両者の最終最大 shift/su は 0.000 / 1.32e−13。SHELXL / takanawa の r=4 / 4、Restrained GooF 0.925 / 0.924774、最大座標差/su 0、最大U差/su 0、su差は印字半幅控除後 0%、比較94行中基準外0（su11行は印字精度で1%を判定できない）。SHELXL は UNIT と原子数の不一致を警告したが完走した。これは前半の多数の特殊位置の不安定入力とは別の入力であり、その途中差の説明ではない。出力は `out/dfix/resume_special/`。

## 17. 2023082 の対照: 足した DFIX・DANG を除いた入力

§16 の入力（L.S. 200）から、足した `DFIX 5.685564 .002 CU1 C28` と `DANG 5.585564 .07 CU1 C28` の 2 行だけを除いた入力を、SHELXL と takanawa で 1 回ずつ回した（ほかは同じ: 元の restraint、DISP、反射）。比べは §16 と同じ方法（`probe_dfix_final.run_case`）。

| 項目 | 足した入力（§16） | 除いた入力（§17） |
|---|---|---|
| 最終の最大 shift/su（SHELXL / takanawa） | 0.890 / 0.8905 | 0.669 / 0.6688 |
| restraint の数 | 3 | 1 |
| 比べの行数（基準外） | 1158 (81) | 1158 (2) |
| 最大の座標の差 / su | 0.500（CU1 y、CU2 y） | 0.275（CU1 y、CU2 y） |
| CU1 y（SHELXL / takanawa） | 0.508844 / 0.508824 | 0.508867 / 0.508856 |
| Restrained GooF（SHELXL / takanawa） | 1.401 / 1.401417 | 1.296 / 1.296 |

- 除いた入力でも、L.S. 200 で最大 shift/su は 0.669 まで残り、収束していない（200 サイクル）。基準外は CU1 y と CU2 y の 2 行だけで、足した入力の 81 行より少ない。
- 足した入力の基準外 81 行のうち、この除いた入力でも基準外になるのは CU1 y と CU2 y の 2 行（0.275 su）だけ。残りの 79 行は、除いた入力では基準内。
- 事実だけを書く。差の原因は、この 1 組からは決まらない。

## 18. レビューの指摘の修正

- 印字の欠け（`probe_dfix_weights.py`）: `value_errors()`・`su_errors()` は、予測する精密化パラメータが .lst の表に無ければ RuntimeError にする。比べる集合は微分の行（`_parameter_names()`、独立なパラメータの列）から決める。shift の大きさでは除かない。独立なパラメータでないもの（特殊位置の従属の座標や U、固定された座標）は集合に入らず、restraint の目標だけが参照する FVAR は `displayed_step()` に出ないので従来どおりこの比べに入らない（`compare` 側で扱う）。OSF と SHELXL が精密化しない riding の H（AFIX の riding_h と riding）は従来どおり除く。前の直しは |shift| < 1e-7 で除いていたため、収束の近くや右辺の打ち消しで shift が 0 になった一般の位置の座標の欠けを見逃していた（`X C1` を .lst から除く再現で、例外にならず通った）。`su_errors()` の出力に `n_printed` を足した。
- 使われる FVAR（`compare._free_variable_rows`）: 占有率が参照する FVAR（`model.free_variable_links`）と restraint の目標が参照する FVAR（`distance_restraints` の target）を使われるとする。使われる FVAR は、両側の値と、両側の su が無ければ失敗。使われない FVAR は従来どおり（.lst に無ければ行を作らない）。
- 収束（`probe_dfix_final.converged`）: takanawa の最後の shift/su が 1e-4 未満、shelxl の .lst の最大 shift/su の印字が 0.001 以下（印字は小数 3 桁のため 1e-4 は読めない。0.001 は真の値がおよそ 0.0015 未満）。どちらかが欠けた、または超えたら未収束。`tests/shelxl/test_dfix.py` は `converged` を要求する。この shelxl 側の条件は、真の値が約 0.0015 未満までを通す、印字の精度で決めた条件であり、両側とも 1e-4 未満を保証するものではない（spec §2 には数の閾値が無い）。
- 単体試験: `tests/test_probe_dfix_weights.py`（印字の欠け 5: cycle 2（うち 1 件は shift が 0 の再現、直す前は落ちる）、su 1、除外 2（特殊位置の固定、riding の H と OSF）。収束の判定 6）、`tests/unit/test_compare_free_variables.py`（5）。
- 保存済みの出力での再判定（shelxl は回さない）: 新しい判定で、調整用 24 件はすべて失敗行 0、調整外は 4 件（1573263 を除く）も失敗行 0 で、収束した 28 件が合格のまま。1573263 は takanawa の最後の shift/su 3.8e−12、shelxl の .lst の最大 shift/su の印字 0.002（L.S. 40 の最後のサイクル）のため、収束と認めず比べの外へ。失敗行は 0 のまま。2023082 と 2333601 は従来どおり比べの外。
- `weights`、`dang`、`history`、`chain`、`fvar-derivatives` の保存済み出力の再計算は、数値が従来と一致（`probe_dfix_checks.py` の 57 件の検査も通過）。今回の直し（比べる集合を微分の行から決める）の後も、この 5 つの JSON は従来と差 0 で完全一致し、`audit.json` も従来と同じ（57 件、未解決の 2 件も同じ）。shelxl は回していない。
- 試験の記録（この直しの後）: `tests/unit`、`tests/test_probe_dfix_weights.py`、`tests/shelxl/test_dfix.py`（shelxl を回す試験を含む）を通常の試験（`not slow`、既定）で回し、1668 passed。slow は回していない。

## 19. 1573263 の L.S. 200

§9 の 1573263 を L.S. 200 で回し直した（`probe_dfix_resume.py` と同じ仕組み: `run_saved_or_new`、`extended_shelxl_timeout`、入力は保存済みの `heldout_final/shelxl/1573263/t.ins` の L.S. だけを 200 に変更）。出力は `out/dfix/resume_long/` の下。

| 項目 | 値 |
|---|---|
| 最後の最大 shift/su（SHELXL の .lst の印字 / takanawa） | 0.002（Cl1 y、−0.002） / 3.8e−12 |
| 収束の判定 | 未収束（SHELXL 側が 0.001 を超える。takanawa 側は収束） |
| r（SHELXL / takanawa） | 2 / 2 |
| Restrained GooF（SHELXL / takanawa） | 1.931 / 1.931973 |
| restraint の数 | 2 |
| 最大の座標の差 / su | 0.0012 |
| 最大の U の差 / su | 0 |
| su の差 | 印字の桁の 1 段の差（例: CL1 y su 2e-05 と 1e-05）。`compare` の判定（su 90 件は印字精度で 1% の判定不能） |
| 比べの行数 | 197（`comparison.json`）。`comparison.md` の要約は 106 件を比べ、基準外 0 |
| 失敗行 | 0 |

合否: 収束しないため比べの外のまま残す。基準（takanawa 1e−4、SHELXL 印字 0.001 以下）は緩めていない。SHELXL の 200 サイクル目の印字は 0.002 のまま、takanawa は収束しているので、片側の収束のずれとして報告する（原因は調べていない）。

合格の数は変わらず 28 件（調整用 24、調整外 4: 1569231、1569852、2022795、2023085）。1573263 は含まない。
