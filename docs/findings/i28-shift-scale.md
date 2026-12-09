# I-28: SHELXL の shift の倍率

2026-10-25、step 12b、`stage5/i28`、main `29cf792` からの調査。
製品コード・spec・plan・decisions は変更していない。
SHELXL 2025/1 の出力だけを観察し、バイナリの解析・コード流用は行っていない。

## 1. 結論と範囲

**新しい L.S. ジョブの第1サイクルの主則は分かった。**
重みを固定してスケールを一度最適化し、その点で OSF を含む完全な GN を解く。
OSF を除く最大 shift/esd で limse の制限を掛け、**その後で0.75倍**する。
制限が効いたサイクルの表の最大は **11.25 = 15×0.75**。
表の最大が15より小さくても、limse が効かなかったとは言えない。

調整に使っていない COD 3構造・6入力・limse 2通りでも、座標・U の予測誤差は
最大 **5.21e-6**、OSF は **4.81e-6** 以下だった。表の value の丸め幅は ±5e-6。
少数の値が最大約0.21e-6だけ丸め幅を超すため、**全行の厳密な丸め区間内一致は未達**。
許容幅の変更は提案していない。

**連続するサイクル全体を一律0.75倍するのは誤り。**
第2サイクルには前回のshiftを使うパラメータ別の0.5〜1の倍率がある（§6）。
0.75は履歴をゼロから始める第1サイクルの値だった。
履歴の式は第2サイクルのCOD 2構造で確認したが、3サイクル以降、OSFの履歴、
ねじれ角の表の値、極性空間群・非中心対称suは未検証。I-28を閉じる判断は委ねる。

## 2. スクリプトと比べ方

- `scripts/dev/probe_i28_scale.py`: smtbxの公開 `linearise(h)` と constraint のヤコビ行列で
  設計行列Dを作り、OSFの列を足した完全なGNと、可分スケールの式を別々に解く。
  製品のBLAS-3 `ls.build_up()` の正規行列・右辺とも照合し、相対差1e-10超なら止める。
  今回は原点の自由度のない中心対称構造に限定し、非中心対称は明示的に拒否する。
- `scripts/dev/probe_i28_checks.py`: `line` は目的関数の直線上の対照、`history` は
  L.S.2と第1の.resから再開したL.S.1の対照、`summary` は保存済み入力と.lstを再評価する。
- 出力は `out/i28/`（git対象外）。SHELXLは既存の鍵を取り、逐次 `-t1`・2gで実行。

`final/` の5入力で、独立に作った可分スケールの式と製品BLAS-3との差は、
正規行列の相対3.21e-15、右辺の相対4.92e-13以下だった。

表の第4列はshiftでなくshift/esd。比較にはvalueから入力値を引いたshiftを使う。
Uは床に留める前のvalue。PARTの添字も対応させ、probeのFVAR 2も比較する。
OSFは§3の非線形変換で別に比較する。ねじれ角はvalueに直接対応させていない。
`compared` は対応が付いた座標・U・自由変数の数で、パラメータ総数ではない。

公開マニュアルの [DAMP・CGLSの説明の写し](https://automate-it.com/lee/SHELX-2013/SHELX-2013_command_list_links.html)
には、相対対角dampingと振動するshiftの0.5〜1倍が記載されている。
下の履歴の具体式と初期値0.75は実験からの推定。公式ページは今回タイムアウトだった。
SHELXL由来の実装コードを参照したものではない。

## 3. 第1サイクルの式

o=Fo²、y=Fc²（未スケール）、k0=入力FVAR 1の2乗、D=∂y/∂x。
入力スケールで重みを作り、**その重みを保って**スケールを一度最適化する。

```text
P = (max(o, 0) + 2 k0 y) / 3
w = 1 / (sigma² + (a P)² + b k0 P)
k = sum(w o y) / sum(w y²)
J = [ y, k D ]
N = Jᵀ W J
g = Jᵀ W (o - k y)
Nii <- (1 + damp/1000) Nii
[delta_k, delta_x] = solve(N, g)
S² = sum(w (o - k y)²) / (n_data - n_parameters)
su_i² = S² (N⁻¹)ii
M = max_i(abs(delta_x_i) / su_i)  # OSF excluded
q = min(1, limse / M)
applied_delta_x = 0.75 q delta_x
FVAR1_new = sqrt(k + 0.75 q delta_k)
```

上は強度スケールkを未知数にした表記。スクリプトは同値なOSFの接線列2√k yで解き、
delta_k=2√k delta_osfへ戻す。**FVARの更新を √k+0.75q delta_osf にしてはいけない。**
入力k0のまま作った完全なGNと比べると、原子の一定倍率は `0.75 q k0/k`
（damp=0、同じW）。最適スケールのつもりでも重みの反復が足りないと0.75からずれる。

`probe-simple` のFVARを最適値の0.8倍にすると、観測倍率0.590773516に対し、式は
**0.590773607**。OSF予測0.601741037、出力 **0.60174**。
同入力のlimse=0では原子のshiftはゼロだが、OSFは **0.68560**へ動き、
√kの予測 **0.685603176**と合う（`out/i28/osf08/`、`osf08-limit/`）。

## 4. 元の表の再現

コマンドはすべて次の起動形を使う。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_i28_scale.py \
  probe 2023085:swap:Au:C 2023085:0.002 2023085:0.008 2023085:0.03 \
  --variants 0.0005:15,0.0005:1000 --output out/i28/final
```

FVARは `evaluate(max_builds=500, tolerance=1e-13)` で重みも落ち着かせて6桁で入力。
従来helperの最大10回ではprobeの重みがまだ約0.1%動き、倍率が0.74898に見えた。
このずれも§3のk0/kで説明できる。

| 入力 | limse=15の予測倍率0.75q | limse=1000 | smtbx / 完全なGN（damp前） |
|---|---:|---:|---:|
| probe C9、第1 | .750000 | .75 | .46703 |
| probe C9、第1の.resから新しいジョブで再開 | .750000 | .75 | .68986 |
| 2023085 Au→C | .750000 | .75 | .59461 |
| 2023085、座標0.002Å | .750000 | .75 | .99957 |
| 同、0.008Å | .290999 | .75 | .99618 |
| 同、0.03Å | .238418 | .75 | .94669 |

元のnpd.md §6には座標のずらし方のseed・分布・対象原子の記録がない。
今回は **seed=28、各Cartesian成分の正規乱数の標準偏差が指定値**、AFIX外の非H原子を動かす。
元の0.43/.30/.29そのものの再現ではなく、limse=1000ですべて.75に戻る現象の再現。
数値を合わせるためのseedの調整はしていない。

再開の行は、上記を `--variants 0:15,0:1000 --output out/i28/settled` でも実行した後に、
`@out/i28/settled/probe/d0.0_l1000.0/t.res --variants 0:15,0:1000 --output out/i28/cycle2`
を同じスクリプトへ渡したもの。連続するL.S.2の第2とは別である。
`probe_i28_checks.py summary out/i28/final --output out/i28/final-summary.json` で式の誤差を再集計できる。
probe第1のOSF以外61値はすべて±5e-6内。再開も最大4.97e-6。
Au→Cは最大5.21e-6、座標3行のlimse=15は最大4.99e-6。

## 5. 最大5個に区切った仮説の結果

| # | 仮説・対照 | 入力・実行 | 結果 |
|---|---|---|---|
| 1 | limseとesd | probe、2023085座標のずれ、15/1000。`final/` | 完全なGNの逆行列とGooFで足りる。limse後の0.75倍で表の最大11.25になる。probeではlimseは効かず初期0.75だけ効く |
| 2 | GN方向の直線探索 | `line`、probe-simple、2023085:0.008。`line-simple.json`、`line-cod.json` | 不支持。後者の固定重みの目的関数はalpha=.75で4127.96、1で3649.56。wR2も.048691→.045788へ改善するがSHELXLは.75。probe-simpleの負のUを留めない直線も.75は最適でないが、ADPの床を含む探索の反証には使わない |
| 3 | OSFの上限・変数 | probe-simple FVAR×.8、limse=0/1/1000。`osf08*` | OSF変化の上限でなく、強度スケール更新後の平方根で一致。原子のshiftゼロでもスケール再推定分は動く |
| 4 | 重み・尺度の違い | 10回/500回の反復、FVAR×.8、元素交換 | 入力k0でWを作り、そのWの最適kで式を組むと倍率の小さいずれも説明。元素交換の系統差は重複SFACを避けた対照で消えた |
| 5 | 固定係数と過去のshiftの関数 | L.S.2対新しいL.S.1。probe-simple、COD1566848・1573263。`history*.json` | 第1は.75、第2はパラメータ別.5〜1。§6の履歴の式が合う。残差だけから決まる一律係数ではない |

対角dampingの対照は `probe-noh` のDAMP=0/.7/100（limse=1000）。
`damp-summary.json` で `1+damp/1000` を入れた61値の誤差は最大5.01e-6、OSFは4.16e-6。
DAMP=0〜1の効果が小さいのは/1000のため。対角dampingと最後の0.75倍は別である。

### 元素交換の比較入力の差

既存 `npd_scenarios.swap_element()` は `SFAC C H N Au Cl` を `SFAC C H N C Cl` にする。
この重複Cに `DISP $C 0 0 0` を置く形では、全原子の異常分散が両実装で揃うとは限らず、
Au→Cの予測誤差が最大約5e-4あった。新probeの `swap_existing()` はSFACを重複させず、
原子のSFAC番号を既存Cへ変える（unused Au定義を残し、UNITは振り替える）。
これで倍率.7499967、誤差は丸め付近。旧方式は `:swap-old:Au:C` で再実行できる。
DISPが重複SFACのどちらへ掛かるか自体は未調査。内部数表を取り出したものではない。
既存試験helperの変更は今回の範囲外。

## 6. 連続サイクルの履歴（第2までの検証）

δ_nを完全なGN、q_nをlimse係数とし、`d_n=q_n δ_n` をlimse後・振動抑制前のshiftとする。
次の式が第1・第2を説明する。

```text
d_0 = 0
f_n,i = clip(0.75 + 0.25 d_(n-1),i / d_n,i, 0.5, 1.0)
applied_shift_n,i = f_n,i d_n,i
```

ゼロ成分はshiftゼロ。3/4と1/4の加重平均を、今回のshiftの.5〜1倍に留める。
前回の**適用後**shiftを使う式ではない。probe-simpleの第2のU33 C2は、適用後を使うと
倍率約.905、倍率前なら約.957、観測も約.957。逆向きのU11 C1などは.5、同じ向きのU11 C9は1。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_i28_checks.py history \
  out/i28/holdout/1566848_0.02/d0.0_l1000.0 --output out/i28/history-1566848.json
```

| 入力 | 第2を一律倍率で近似した最大誤差 | 履歴の式の最大誤差 | 比較数 |
|---|---:|---:|---:|
| COD1566848、座標.02Å、limse=1000 | 4.68e-4 | 6.45e-6 | 180 |
| 同、limse=15（第1・第2とも制限） | 3.04e-4 | 7.43e-6 | 180 |
| COD1573263、座標.02Å、limse=1000 | 4.16e-4 | 7.41e-6 | 93 |

第2のGNは第1の.resの丸められたモデルから作っており、表の丸めに加えて途中モデルの
丸めも入る。丸め前モデルでの精度と扱ってはいけない。同じ.resの新しいL.S.1では
.75へ戻り、最大5.06e-6だった。同一ジョブ第2で一律.75という観測は支持されない。
3サイクル以降、OSFの履歴、ねじれ角の直接比較は未検証。

旧マニュアルではBLOCで振動抑制を外すとあるが、今回の `BLOC 1 -1`
（probe、2023085:0.008、第1）では.75が残った。切替スイッチとして使えるとは扱わない。

## 7. 調整に使っていない3構造

式・係数はprobeと2023085から決め、以下を見て変えていない。
座標はseed=28、各成分の標準偏差.02Å。DAMP=0、limse=15/1000。

| COD / 変更 | limse=15の0.75q | value最大誤差（2通りの最大） | 比較数/実行 |
|---|---:|---:|---:|
| 1566848 / 座標 | .509323 | 5.09e-6 | 180 |
| 同 / S→C | .75 | 5.02e-6 | 180 |
| 1567881 / 座標 | .517231 | 5.05e-6 | 168 |
| 同 / Cl→C | .75 | 5.21e-6 | 168 |
| 1573263 / 座標 | .394031 | 5.03e-6 | 93 |
| 同 / Cl→C | .75 | 4.98e-6 | 93 |

limse=1000ではすべて.75。OSF誤差は全実行4.81e-6以下。
12実行・延べ1764値。少数の境目超過があるため全値の厳密一致の試験としては未合格部分を残す。
`holdout-summary.json` の座標行と `distinct-summary.json` の元素交換行が対応する。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_i28_scale.py \
  1566848:0.02 1567881:0.02 1573263:0.02 --variants 0:15,0:1000 --output out/i28/holdout
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_i28_scale.py \
  1566848:swap:S:C 1567881:swap:Cl:C 1573263:swap:Cl:C \
  --variants 0:15,0:1000 --output out/i28/distinct
```

## 8. 製品へ入れるなら・未検証の点

第1はBLAS-3の十分統計量から完全なGN（OSF列またはSchur補数）を作り、qと.75を掛ける。
重みのk0と解く点のkを分け、OSFは強度尺度で更新する。第2以降まで合わせるなら
一律倍率では足りず、limse後・振動抑制前のshiftの履歴とパラメータ別倍率が要る。
当初の「一定倍率だけ」より範囲が広いため、製品採用は持ち主・オーケストレーターへ委ねる。
今回は実装していない。

収束する構造でも途中のshiftとサイクル数は変わる。同じ安定した局所解まで十分収束すれば
非ゼロの倍率は停止点を変えないと予想するが、局所解・ADPの床・打切り回数の影響があり、
最終値の維持を今回確かめたわけではない。採用前には極性の原点固定、非中心対称su、
ねじれ角・自由変数の履歴、3サイクル以降、NPDの床・大きな負のU、収束するCODの
全経路と最終値を別途確認する。残る丸め幅超過を許す決定はしていない。
仮説は5個で区切り、調査を終えた。

レビュー（2026-10-25）で足した注意:

- **製品の DAMP の扱いはこの推定式と違う。** 製品は `insfile` が DAMP の値をそのまま
  `Refinement` に渡し（DAMP の行が無ければ 0.0005）、scitbx の damping で対角を
  `(1 + damp)` 倍する（spec §8.3 も今はそう書いている）。§3 の式は `(1 + damp/1000)`。
  たとえば `DAMP 0.7 15` は、製品では対角が 1.7 倍、この式では 1.0007 倍。DAMP 100 は
  101 倍と 1.1 倍。途中の shift は大きく違い、同じ L.S. の回数で打ち切ったときの最終の値への影響は確かめていない。製品に入れるときに合わせる。
- `history` は、DAMP 0 で回した第 1 サイクルの出力だけを受け付ける（連続実行を DAMP 0 で
  回し直し、第 1 の予測も damping を入れないため）。§6 の COD の検証は DAMP 0 なので変わらない。
- 比べ方（`probe_i28_scale.py`、`probe_i28_checks.py`）は、名前が対応しない項目を
  黙って外す。意図して外すもの（ねじれ角など）と、思わぬ欠け（PART の名前の対応の崩れなど）を
  分けて記録してはいない。`compared` の数は対応が付いたものだけ。
- 第 2 サイクル以降の履歴は、独立変数の shift を原子の表示の成分に直してから成分ごとに
  clip している。複数の独立変数を混ぜる特殊位置・riding・剛体では、独立変数の側で clip
  してから直すのと一般に一致しない。constraint のあるモデルで履歴をどの変数の空間で持つかは未確認。

## 9. 通常試験

次の通常全体試験は **1864 passed、18 skipped、511 deselected、2 xfailed**、
6 warnings、1455.38秒（24分15秒）、終了コード0。mainの件数と同じで、試験の追加はない。

```sh
PYTHONPATH=src PYTEST_PLUGINS=out.i28.pytest_i28_runtime \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SHELXL_MEM=2g \
  ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider
```

既存の `test_compare.py` には `mem="4g"` が2箇所あるため、git対象外の一時プラグイン
`out/i28/pytest_i28_runtime.py` で `shelxl.run` の `mem` 引数だけを2gに上書きした。
試験の判定や製品の計算は変えていない。`pytest-shelxl-runs.json` に記録した822呼出しは、
すべて2g・`-t1`。試験は逐次実行し、開始後に別worktree `npd-cut` の通常試験も並行した。
通常試験の時間は専有環境での性能測定ではない。

警告6件は既存の `test_stop_read.py` の入力チェック順の試験で、`most_disagreeable`
のゼロ除算（`refine.py:594`）。新しい失敗、KNOWNの上限超過・解除警告はない。
ログは `out/i28/pytest.log`。

## 10. step 12c-1 の続き

第3〜10サイクル、DAMP、極性、非中心対称su、constrained 変数、表、最終値の追加検証と
製品設計は [shift-rule.md](shift-rule.md)。非極性の主則は支持されたが、原点と途中FVARなどに
残る差があり、全対象への製品化を承認できる結果には達していない。製品コードは未変更。
