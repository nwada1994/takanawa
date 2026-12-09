# 極性の群の原点の固定の行を shelxl に近い形に（step R-4、spec I-9・I-22・I-37、D-127、issue takanawa_private#2）

2026-11-25。基点は main の cec17cfb（P-2 のあと）。SHELXL 2025/1、`-t1`、`SHELXL_MEM=2g`。CCDC の座標・反射・.res の行は書かない（原子名、su、比、Å だけ）。持ち主の決定（D-127）: 原点の行を「重みが正規行列の対角 N_kk に比例し、強さが Σ N_kk の 1 行」（R-2 の案 1、f = 1、p = 1）にし、restraint の無い入力の最終の共分散の DAMP（I-22）も一緒に入れる。案 2（f・p の調整、重い原子の式を探す）はしない。重い原子の極性の su に残る 0.0001〜0.0002 Å の差と Cc + Ir の +0.0009 Å は既知の差として受け付ける。

## 1. 試作で 3 試験を先に回した結果（作業 1）

R-2 が回していなかった `tests/shelxl/test_floating_origin.py`、`test_inversion_twin.py`、`test_hfix_cod.py`（合わせて 100 件）を、R-2 の試作（`probe_r2_prototype.py`、`R2_VARIANT=diag+damp`）と、そのときの製品の行（smtbx の行、`R2_VARIANT=none`）で回した（`scripts/dev/r2_plugin.py` 経由。SHELXL は cache 経由で、新しく回った分は `out/r2/shelxl-runs.log` に残る）。

| 行 | passed | failed | 備考 |
|---|---|---|---|
| 試作（diag+damp） | 100 | 0 | 196 秒。SHELXL は 117 回回った（試験の中で回るもの。作業者の上限 20 回の外。各 1 秒ほど） |
| そのときの製品の行（smtbx、none） | 100 | 0 | 58 秒。SHELXL は cache から（0 回） |
| 製品（この step の行。§2）| 100 | 0 | 下の §6 の全部の試験の中で（既定の全体）通った |

- 落ちた試験は無いので、行の形そのものの差も、試作の漏れ（R-2 の表 a〜f）も、この 3 試験では出なかった。
- 3 試験は小さい合成の入力（軽い原子。`probe.py`、`probe_twin_synth.py` の `case(79, .3)` は P2₁2₁2₁ で極性でなく、S と O）で、重い原子の極性の su や、BASF の大きい反転双晶の異常分散の効きは見ていない。後者は §4.5 で足した。

## 2. 実装の形（`src/takanawa/origin.py`）

smtbx の `origin_fixing`（原子番号² の重み、足すのは重み 1 の行）を、`origin.OriginRows`（同じ呼び出しの形: 空間群を渡して作り、`add_to(normal_eqns, jacobian_transpose, params)`）に置き換えた。`refine._setup` が ls を作るとき `origin_fixing_restraints_type=origin.rows_for(構造)` を渡す（全部固定の原子があるときは今までどおり `oop.null()`）。

- **方向**: `structure_seminvariants(空間群)` の連続の方向 v（P1 は 3、Pc・Pm は 2、P2₁・Pna2₁ などは 1、菱面体の軸の R3 は斜めの (1, 1, 1) が 1）ごとに 1 行。C 格子の Cm・Cc も軸の 2 つ。全空間群を調べて、斜めの方向は菱面体の軸の R3、R3m、R3c（`R 3 :R` など）だけ。
- **零ベクトル t**: 原子全部を v だけ動かす、独立パラメータの空間のベクトル。smtbx の Jacobian（`jacobian_transpose_matching_grad_fc`。riding の H、特殊位置の係数、AFIX 6/9 の剛体の群、EXYZ の共有の座標が入っている）から、`J t = V`（V は座標を精密化する原子の 3 座標が v、ほかは 0）の最小二乗解として作る。疎な行列と numpy だけの共役勾配法（CGLS。0 から始めるので最小ノルムの解。`scipy` は使わない。実行ファイルに入る部品を増やさないため）。係数 1 の座標だけなら t_k = v の成分で、R-2 の試作と同じ。特殊位置 (x, x, x) の独立パラメータは 1 だけ動く（3 ではない）、(u/2, u, z) のようなミラー上の原子は、極性の z の独立パラメータだけが 1 動く、AFIX 66 の群は群の原点の並進（`x/y/z C11`）が v で回転は 0、EXYZ の共有の座標は 1、riding の H は親について行く。いずれも N0 t が、r = t∘N_kk の最大（max|r|）の 1e-9 倍以下であることを確かめた（相対。単体の試験）。
- **行**: r_k = t_k N_kk（N_kk はその時点の正規行列の対角。データと restraint が入っていて DAMP の前）、T = r·t = Σ t_k² N_kk、足すのは `r rᵀ / T`（`normal_eqns.add_equation(0, r, 1/T)`）。サイクルの中の行と最終の共分散の行は同じ形（`build_up` の中で同じ `add_to`）。
- **構造は ls のもの**: `OriginRows` は ls の reparametrisation の構造を持つ（グローバルの状態は無い。R-2 の表 d）。SWAT の `covariance_ls`（ls を 2 つ作る経路）も、`_setup` で作った ls ごとの構造を見る。`has_floating_directions` は呼び出し（メソッド。表 c）。
- **行が作れないとき**: ある方向で、精密化する座標の原子が 1 つも無い（t = 0）ときは行を足さない（どの原子も v に動かないので、その方向でデータの行列は特異にならない）。t ≠ 0 で T = 0（動く座標のどれにもデータも restraint も効かない）ときは `ValueError`（`no strength ... not verified`）。実際に作れるのは座標を全部固定した原子が全部の方向の原点を決める入力（`origin_rows_in_matrix` が偽で、行は呼ばれない）か、占有率 0 の原子だけの入力（今までどおりエラー）で、どちらも現実には出ない。silent に特異な行列にはならない。
- **反復の上限**（2026-11-26、review の直し 2）: CGLS が `_MAX_ITERATIONS`（1000）を使い切って（break せずに抜けて）、正規方程式の残差 |Jᵀ(V − J t)| が |JᵀV| の 1e-13 以下にならないときは、`ValueError`（`... did not converge in 1000 iterations ...; not verified`）で止める。J t = V が厳密には解けず最小二乗に収束する入力は、収束していれば止めない（単体の試験 `test_a_system_without_an_exact_solution_...`: 2 変数の食い違う系で、最小二乗の t = (1, 1) を返し、反復を 1 回に絞ると止まる）。実際の入力では 2506278 の t が 27 反復で収束した（上限を二分探索で求めた。1000 に対して余裕が大きい）。
- **一次変換のある入力と、座標を FVAR につないだ入力**（直し 3）: 行は独立パラメータの空間で作り、`_has_linear_site`（座標の 1 つを `10+p` で固定した P2₁）では一次変換のあとの行列で確かめる。座標を FVAR につないだ入力（`21.0`、変換なし）も同じ。変換のあとの N0 の零ベクトル z について、zᵀN0z は最大固有値の 1e-12 以下（データだけでは原点が決まらない）、zᵀ(N − N0)z は最大固有値の 1e-7 より大きい（行が効く）、|(N − N0) z| > 0.5 |N − N0|。単体の試験 `test_the_rows_act_on_the_polar_null_vector_...`（2 件）。shelxl と CCDC のデータは使わない。
- **今の条件は残した**: 全部固定の原子（占有率 0 を除く）があれば行を入れない。CGLS は行を入れるが restraint に数えない（`origin_restraints_counted`）。L.S. 0 は数えない。` Floating origin restraints generated` の行の条件と restraint の数は変えていない（D-123、§8.4）。
- **restraint の無い入力の最終の共分散の DAMP**: `_build_covariance_of` の `self._restrained` の条件を外した。restraint の有無にかかわらず、最終の su の行列の対角を (1 + damp/1000) 倍にする。`_linear_transform` のある入力（自由変数を使った U など）は、`ls.covariance_damped = True` の印で `_linear_normal(True)` が変換のあとの対角に同じ倍率を掛けるので、同じ式で入る（単体の試験: `tests/unit/test_origin_rows.py`。変換のあとの共分散が damp 付きの行列の逆から作ったものに一致し、damp なしのものとは一致しない）。サイクルの中の行列は元から全部の入力で DAMP が入る。
- **コスト**: 1 回の `build_up` で、方向ごとに CGLS（疎な行列と数ベクトルの積を数十回）。2506278（2441 パラメータ）の `-t8` の壁時計は §6 で測った。

## 3. shelxl と比べていない一般化の確かめ（作業 2 の最後、作業 4）

R-2 の試作も R-2 の比べも、斜めの方向、係数が 1 でない特殊位置の座標、剛体の群を shelxl と比べていない。それぞれ made-up の入力（`tests/shelxl/origin_synth.py`。セルは小さめにして su を大きく、Br の重い原子が 1〜2 個、軽い原子、データは真のモデルに 4% の雑音）で、shelxl の収束した構造（`.res`）から始めて比べた（shelxl が見る原点は、どちらも同じ収束した構造から始めるので、共通の並進が出ない。真のモデルから始めると、原点の動きが重い原子の su（1e-5）の桁の許容を超える。§4.5）。`tests/shelxl/test_origin_polar_shelxl.py` に試験として足した。

| 入力 | 群 | 形 | 比べた数 | 基準外（main → 製品） | 製品の基準外の su（shelxl → 製品、Å の差） |
|---|---|---|---|---|---|
| r3 | R3（菱面体の軸） | 斜め (1, 1, 1)、3 回軸上の Br（x, x, x）、Br 2 個 | 65 | 10（座標 3 つも）→ 1 | Br1 z su 0.00027 → 0.00026（−0.00007 Å） |
| r3m | R3m（菱面体の軸） | ミラー上の Br（x, y, y）と 3 回軸 | 40 | 9 → 9 | Br1 xyz su 0.00021 → 0.00017〜0.00019（−0.0003 Å）、S2 xyz su −3%、Br4 x, y su 0.00017 → 0.00019（+0.00013 Å）、Br4 z su 0.00019 → 0.00025（+0.00048 Å） |
| p3m1 | P3m1 | ミラー上の Br（係数 1/2 の x）、極性は z | 34 | 3 → 2 | Br1 z su 0.00015 → 0.00022（+0.00075 Å、一般位置の Br）、Br4 z su 0.00022 → 0.00023（+0.00012 Å） |
| ring | P2₁ | AFIX 66 の群（フェニル）と Br 2 個 | 99 | 24（座標も、収束も遅い）→ 6 | C11〜C16 y su 0.00032・0.00029・0.00040・0.00050 → 0.00041・0.00038・0.00044・0.00052（+0.00074・+0.00073・+0.00035・+0.00019 Å） |

main の基準外の内訳（r3 の 10 と ring の 24 は座標・U の su・収束まで含む）は上の表の「main → 製品」の数。新しい方が良い。残るのは su だけで、**差は 0.001 Å 以下**（最大 +0.00075 Å）。

仮説（4〜6 個まで）:

| 仮説 | 調べ方 | 結果 |
|---|---|---|
| g1: 強さの倍率 f が違う | 数値（`probe_r4_fit.py`。dump した正規行列の numpy。f = 0.5〜3） | r3、ring では f = 1 が最小。p3m1 は 2 のまま動かない。r3m は 1 つの (f, p) では良くならない |
| g2: 重みの指数 p が違う（r_k = t_k N_kk^p） | 同上、p = 0.8〜2 | 同上。どの入力も、f = p = 1 より少ない基準外の (f, p) は、入力ごとに違う（r3m は p = 0.8、f = 1.4 の 3 個、p3m1 は動かない） |
| g3: 剛体の群の重みを、群の原子を一般位置としたときの対角の和（575）にする | 同じ入力から AFIX を外した正規行列を dump して置き換え | 群の N_kk は 189（全部の対の和）、原子ごとの対角の和は 575 で、置き換えると C11 y su が 0.00026（shelxl 0.00032、製品 0.00041）で基準外が 1 → 3。shelxl はその間にあるが、きれいな規則は見つからない（群の重みを ×0.5〜×6 に動かした走査でも、×1 が最小） |
| g4: 特殊位置の係数が原因 | p3m1 は極性の z が係数 1 の座標で、行の作り方は一般位置と同じ。r3 は (x, x, x) の独立パラメータ 1 つで shelxl に合う | 原因ではない。p3m1 の Br1 z（+0.00075 Å）は一般位置の重い原子の su の差で、§4.5 の重い原子と同じ種類 |
| g5: 重い原子 1〜2 個が対角を支配すると、shelxl はその原子をより強く固定する（重みが N_kk より重い原子に偏る） | 実際の製品で p を変えた走査（`probe_r4_pscan.py`、shelxl は cache、BASF の入力も使える）: Cc の Br x su は shelxl 3e-5、p = 1 で 1.5e-4、p = 2 で 4.8e-5、p = 3 で 1.1e-5（p ≒ 2.4 で合う）。P2₁ の Br y su は shelxl 6e-5、p = 1 で 9e-5、p = 1.25 で 6.4e-5（p ≒ 1.3 で合う） | 重い原子 1 個の入力ほど大きい p が要る。R-2 の走査（2333601、COD の 5 構造は p ≒ 1〜1.2）と合わせると、N_kk の冪では 1 つの p で全部は合わない。持ち主の決定（案 2 はしない）で調べを止めた |
| g6: 軽い原子（ring の C）の差は、剛体の群の独立パラメータの扱い | g3 の走査 | g3 と同じ。規則は見つからず、記録して先へ |

## 4. 比べの結果

### 4.1 CCDC 2333601（`probe_r4_ccdc.py`）

R-2 の `probe_r2_ccdc.py` と同じ比べを製品の src で（SHELXL は R-1 の cache）: **2970 項目で基準外 0**（試作と同じ。main は 3018 項目中 566）。パラメータ 1529 対 1529、restraint 456 対 456、R1、wR2、GooF、Restrained GooF は同じ（値は公開のため除いた）。製品と試作の `comparison.md` の差は、小数点以下 15 桁目だけ。

### 4.2 CCDC 2506278（P2₁、L.S. 10、restraint 3）

SHELXL を 1 回回した（`-t1`、193 秒）。製品: **4360 項目、基準外 4**（main は 4520 項目で 320）。残る 4 つは main と同じで、原点の行とは関係が無い: wR2（印字の最後の桁の差）、Restrained GooF（同じ）、riding H 2 原子の位置の差（許容 0.001 Å をわずかに超える）。R-2 の 316/2430 → 0/2430 は、dump した状態の su だけの比べで、同じ数（316）が main の実際の run で出た。

### 4.3 COD の 19 構造（`test_cod.py`、slow）

KNOWN を外した基準外の行（compare.compare そのもの）は **35 → 7**（R-2 の数。製品の run）。この step の製品で 7 行は R-2 の試作と同じ:

| COD | 行 | shelxl | 製品 | 差（Å） |
|---|---|---|---|---|
| 2022948（P4nc） | Fe1 z su | 6e-05 | 7.1e-05 | +0.00012 |
| 2022948 | C11 z su、C12 z su | 0.00023 | 0.000221 | −0.00010 |
| 2243787（Cc） | Br1 z su | 2e-05 | 3.7e-05 | +0.00015 |
| 2243994（Pna2₁） | Cu1 z su | 6e-05 | 7.4e-05 | +0.00014 |
| 2244034（P1） | Cl1 x su | 9e-05 | 1.08e-04 | +0.00013 |
| 2244034 | Cl1 y su | 8e-05 | 9.3e-05 | +0.00011 |

1571068（Pca2₁）と 2023249（P-1、乱れ、restraint なし。FVAR 2 の su 0.11523 対 shelxl 0.11517）は 0 行になった（KNOWN から外した）。

### 4.4 R-2 の survey（既存の 43 家族）

`probe_r4_survey.py`（製品の src で。SHELXL の収束した .res と .lst がある 43 家族。takanawa の正規行列を shelxl の最終の構造で作り、製品自身の su を shelxl の su と比べる。下限なし。EXTI・SWAT・BASF の列を dump が持たないため、U の su の比が 1% 以内の 34 家族だけが比べられる。R-2 と同じ）。`main` は main の src で同じ dump をした製品の su（`R4_SURVEY=-main`）。

| 集まり | 家族 | 判定した su | main（製品） | R-2 の試作（numpy） | 製品 |
|---|---|---|---|---|---|
| 比べられた全部 | 34 | 6712 | 562 | 82 | **51**（良くなった 31、同じ 2、悪くなった 1） |
| 当てはめに使っていない | 12 | 2219 | 120 | 20 | **20**（悪くなった 0） |
| COD の 4 家族（当てはめに使った） | 4 | 1014 | 16 | 6 | 6（悪くなった 1: 2022948、2 → 3） |
| 小さい軽原子の 17 家族 | 17 | 1049 | 110 | 44 | 25 |
| CCDC 2506278 | 1 | 2430 | 316 | 0 | 0 |

- 製品の su は、R-2 の numpy の「行 + DAMP」（`diag+damp`）と、1e-15（相対）で一致する（`probe_r4_survey.py` の `product_vs_diag+damp`）。例外は 2 家族（`diff29_runs_025`、`diff29_runs_018`）で、一次変換（自由変数の U）の入力のため、numpy の dump は変換を見ない。**実際の製品は、この 2 家族で試作より良い**（025: main 20 → 試作 29 → 製品 0、018: main 12 → 3 → 1）。R-2 の「試作で残る 82 のうち 29 は 025 の一次変換の経路」が、製品では消える。
- R-2 の「34 家族で 595 → 82」の 595 は numpy で再計算した「今の行」（025 の 51 を含む）。main の製品を実際に回すと 025 は 20 で、合計は 562 になる。
- 比べられなかった 9 家族（EXTI 5・SWAT 4 で dump に列が無い、BASF の 1）は R-2 と同じ。これらの入力の su は、試験（`test_exti`、`test_swat_compare`、`test_inversion_twin` など）の中で製品が shelxl と比べられる。
- 基準外が残る家族は 24（34 のうち）。その内訳は、重い原子（Z ≥ 17）の極性の su の差（ratio 製品/shelxl 0.91〜1.24。shelxl が「0.00002」と印字する Co（l6o の 3 家族）は 2〜5 倍（下限）と書いてある）と、軽い原子の座標の su の ±5〜30%（小さい 6 原子の構造）。いずれも 0.0001〜0.0002 Å の桁で、最大は `qpeaks-centric_h-p21-127` の C1 y（shelxl 5e-5 → 8.9e-5、0.0003 Å）。群ごと: P1 61 → 10、P2 8 → 3、P2₁ 381 → 13、Pc 12 → 7、Pm 9 → 3、Pn 6 → 1、P3 3 → 1、P4bm 5 → 1、P4nc 2 → 3、Pca2₁ 27 → 0、Pna2₁ 48 → 9。

### 4.4.1 COD 2020017（Cc + Ir、反転双晶、`test_convergence.py`、slow）

実際の deposit（Ir 1 個、BASF あり、RIGU、AFIX 137 × 3、L.S. 32。`probe_r4_compare.py cod-2020017`。SHELXL を 2 回: DISP を学ぶ run と本体）。**基準外 564 → 3**（判定 main 1684、製品 1649）。残る 3 つ: Ir1 x su（shelxl 3e-5、main 7e-6、製品 4.4e-5。Å の差: main −0.00051、製品 +0.00031）、Ir1 z su（3e-5、7e-6、5.5e-5。−0.00043、+0.00047 Å）、Ir1 z の座標（shelxl 0.229161、製品 0.2291636。差 2.6e-6 = 0.00005 Å。Ir の su の 5% の許容は 2e-6。原点の共通の並進）。最後の shift/su は main 0.0106 → 製品 0.000（前の step の「極性の原点のゆっくりした動き」が消えた）。これが持ち主が受け付けた「Cc + Ir」の実際の deposit での大きさ（+0.0005 Å 以内）。`test_convergence.py` の `2020017` の許容を、「全部の su 600 行まで」から「Ir1 の z（座標）、x su、z su の 3 行」に狭め、それぞれ上限を 1.5・3・5 倍にした（直し 4。test_cod の KNOWN と同じ形。記録の値は 1.3・2.6・4.7 倍）。

### 4.5 BASF の大きい反転双晶（重い原子あり）

made-up の入力（`origin_synth.twin_case`: Br 1 個の異常分散 f'' 2.46、軽い原子 6 個、BASF の真の値 0.35・0.45・0.40、TWIN と BASF を精密化、L.S. 40）。shelxl の収束した構造から始めて比べた（`conv-twin-*`）。

| 入力 | 群 | 比べた数 | 基準外（main → 製品） | 製品の基準外の su（shelxl → 製品、Å の差） |
|---|---|---|---|---|
| twin-p21-35 | P2₁ | 50 | 4 → 1 | Br1 y su 6e-5 → 9e-5（+0.00024 Å）。main 4.6e-5（−0.00011 Å） |
| twin-p21-45 | P2₁ | 54 | 2 → 1 | Br1 y su 6e-5 → 1.08e-4（+0.00049 Å）。main 3.9e-5（−0.00021 Å） |
| twin-cc-40 | Cc | 61 | 14 → 6 | Br1 x su 3e-5 → 1.53e-4（+0.00087 Å）、Br1 z su 3e-5 → 1.29e-4（+0.00085 Å）。main 7.4e-5・6.0e-5（+0.00031・+0.00026 Å）。S4 x・z、S5 z、O7 z su −3〜−9%（−0.0001〜−0.00017 Å） |

- BASF、座標、U、R1、wR2、GooF は shelxl と合う。差は重い原子（Br）の極性の su と、それに連れる軽い原子の su だけ。**重い原子 1 個が su を支配する入力（Cc + Ir、+0.0009 Å、持ち主が受け付けたもの）と同じ種類で、同じ大きさ（+0.00087 Å）**。P2₁ は +0.0002〜+0.0005 Å。いずれも 0.001 Å 以下。main は逆向きに小さい（−0.0001〜−0.0002 Å の桁。Cc の Br は +0.0003 Å で shelxl より大きい。Z² の重みで重い原子を強く固定するため、1 個の重い原子では shelxl に近い）。
- shelxl の Br の su は、BASF（0.35 と 0.45）によらず P2₁ で 6e-5（製品は 9e-5 → 1.08e-4 と BASF とともに大きくなる）、Cc で 3e-5（製品 1.5e-4）。shelxl は重い原子 1 個の位置をほぼ完全に固定している。p = 1.25〜1.5（P2₁）、2.4（Cc）の重み N_kk^p だと合う（§3 の g5）。持ち主の決定（案 2 はしない）のため、この step では扱わない。
- **真のモデルから始めると、座標が基準外になる**: shelxl もそれぞれの行で原点の位置が決まり、収束するまでの shift の重み付きの平均が 0 になる位置に落ちる。重い原子の su（1e-5〜3e-5）の 5% の許容は 1e-6 で、原点の行の重みの違いによる共通の並進（4e-5、Cc で 3e-4 Å）が超える。COD の比べのように、shelxl の収束した構造から始めれば出ない（`origin_synth.converged`）。製品の誤りではなく、比べ方の条件。

### 4.6 restraint の無い DAMP 1000 の入力（I-22、`linear-constraints.md` の `basic_damp1000conv`）

自由変数でつないだ U（線形な constraint の経路）、restraint なし、DAMP 1000、150 サイクルの合成（非極性の群）。SHELXL を 1 回回した（`probe_r4_damp.py`）。87 項目、基準外 19（U と FVAR 2 の su だけ。値・統計量は合う）。**FVAR 2 の su は shelxl 0.00040、製品 0.000415**（今までの製品は 0.000665。`linear-constraints.md` の「DAMP を入れる試行は 0.000415」と同じ値）。U の su は shelxl より 3.5% 大きい（C1 U22 su 0.00045 対 0.000466）。**DAMP の入る経路（`_linear_normal` の `covariance_damped`）は restraint が無くても正しく入る**（単体の試験）が、DAMP 1000 では shelxl の su に 3.8% 足りない。仮説（最終の共分散の対角の倍率を 2 から変える。製品の run、shelxl は cache）: 倍率 2.1（DAMP の 1.1 倍）で FVAR 2 の su 0.000403、U22 su 0.000454、基準外 17。2.25 で 0.000388・33、3.0 で 0.000332・55。shelxl の最終の su は、倍率 2.1〜2.15 付近の対角で作られているように見えるが、既定の DAMP 0.7（倍率 1.0007）では差が印字の桁に出ないので、規則は決められない。

## 5. KNOWN の変更（作業 5）

極性の群の su を期待値に持つ試験を全部見た（`grep -ln KNOWN tests/shelxl/*.py` と、I-9 に触れる試験）。既定の全体（§6）で「take it out of KNOWN」の警告が出たものは無かった（`differential`、`exti`、`inversion_twin`、`negative_part`、`hfix_cod` などの KNOWN と許容は今のまま使われている）。変えたのは次のとおり。

**外したもの**（`tests/shelxl/test_cod.py`、slow）:

| 構造 | 外した項 | 理由 |
|---|---|---|
| 1571068（Pca2₁） | `^(C12\|C13\|C15\|C17\|O3\|O7) z su$`（6 行） | 極性の z の su が shelxl と合った |
| 2023249（P-1、乱れ） | `^(O1B'\|O1B"\|FVAR 2) .*su$`（19 行） | 最終の共分散の DAMP（I-22）で合った（FVAR 2 の su 0.11523、shelxl 0.11517） |
| 2243787 | `C4 x` | 合った（`BR1 z` だけ残る） |
| 2243994 | `N2 z` | 合った（`CU1 z` だけ残る） |
| 2244034 | `^\S+ [xyz] su$`（5 行） | `CL1 x`・`CL1 y` の 2 行に狭めた |

**足したもの**（コメントに D-127 を書いた）:

| 試験 | 項 | 大きさ（Å）、shelxl → 製品 |
|---|---|---|
| test_cod 2022948 | `^(FE1\|C11\|C12) z su$`、限度 3 | Fe1 z +0.00012、C11・C12 z −0.00010（R-2 の 7 項目） |
| test_cod 2243787 | `^BR1 z su$`、限度 4 | +0.00015 |
| test_cod 2243994 | `^CU1 z su$`、限度 3 | +0.00014 |
| test_cod 2244034 | `^CL1 [xy] su$`、限度 4 | +0.00013、+0.00011 |

COD の 4 構造 7 項目は、持ち主が受け付けた 0.0001〜0.0002 Å の差そのもの。Cc + Ir の +0.0009 Å は、試験の中に入力が無い（前の step の出力で見たもの）ので、足していない。

**新しい試験とその KNOWN**（§3、§4.5。shelxl の収束した構造から始める）: `tests/shelxl/test_origin_polar_shelxl.py`（R3、R3m、P3m1、AFIX 66 の 4 入力）と `test_inversion_twin.py` の `test_a_large_basf_with_a_heavy_atom_in_a_polar_space_group_agrees_with_shelxl`（P2₁ の BASF 0.35・0.45、Cc の 0.40）。KNOWN の項は上の su だけ（§11 の表）。原子ごとの上限（直し 4）: R3m は BR1 xyz 6、S2 xyz 2、BR4 xy 3、BR4 z 9。P3m1 は BR1 z 12、BR4 z 2（R3 の BR1 z は 2 のまま）。

**試験の期待値を変えたもの**（理由: 古い行の su を期待値に書いてあった）:

- `tests/shelxl/test_differential_stage34.py::test_polar_origin_is_the_only_difference_of_a_negative_part_near_a_two_fold_axis`（F7、seed 47、P2）: y の su の比の範囲 0.7〜1.05 → 0.97〜1.06（今は 0.994〜1.052。su 3e-4〜5e-4 の印字の幅）。座標の差は今までどおり原点の共通の並進（5e-6 以内）だけ。
- `tests/shelxl/test_exti.py::test_polar_extinction_differs_from_shelxl_only_by_the_origin`（P2₁、EXTI）: y の su の比の範囲 0.85〜1.02 → C1 以外は 0.93〜1.04（今は 0.94〜1.03）。C1 は炭素の中の硫黄 1 個で、shelxl 3e-5、製品 5.5e-5（+0.0004 Å。重い原子 1 個が支配する入力の差）なので、1.0〜2.0。
- `tests/test_blas3_product.py`（tests/ の直下。17 件が落ちた）: BLAS-3 の正規行列を smtbx の BLAS-2 の Reference と 1e-12 で比べる試験。Reference は smtbx の原点の行（原子番号² の重み）を入れていたので、行を替えた製品と差が出た（差 4.6e5〜7.1e5）。Reference の smtbx の行を外し、製品と同じ `origin.OriginRows` の行を、distance restraint の行のあと（製品と同じ位置）に足す形にした。**許容 1e-12 は変えていない**。原点の行そのものは `tests/unit/test_origin_rows.py` で確かめる。
- `tests/unit/test_origin_restraints.py`: 行が正規方程式に入ることを見るスパイの対象を smtbx の `atomic_number_weighting.add_to` から `origin.OriginRows.add_to` に替えた（期待は同じ）。

**slow の全部で見つかったもの**（`-m slow` の 607 件のうち 3 件が落ち、2 件が「no longer differs」の警告。直した）:

- `tests/shelxl/test_convergence.py` の COD 2020017（Cc + Ir、反転双晶）: 基準外 564 行（全部 su。許容は「全部の su、600 行まで」）→ **3 行**（Ir1 の x・z の su と、Ir1 z の座標の 2.6e-6 = 0.00005 Å）。許容を `^IR1 (z|[xz] su)$` の 3 行に狭め（上限は 1.5・3・5 倍）、最後の shift/su の許容を 0.02 → 1e-3 にした（前の「極性の原点のゆっくりした動き」の 0.0106 が 0.000 になった）。§4.4.1。
- `tests/shelxl/test_fourier_synth.py` の `v115-P3`（P3、Fourier の合成）: 最も深い穴の位置の差が 0.047 → 0.048 Å で、記録した限度 0.047 Å を 0.001 Å 超えた（高さと座標の値は shelxl の収束した構造との差が元から 0.05 su あるもの。`REFINEMENT`）。限度を 0.050 Å にした（見えた値 0.048 Å。前の 0.051 Å は余裕が多かった。直し 4）。
- `tests/shelxl/test_npd_cod.py` の `2243787-BR1-0.5-0.5`（Br を自由変数 0.5 とその補数の 2 つに割った入力。「走り抜ける」試験）: takanawa の FVAR 2 が 1 サイクル目で 0.767（main。shelxl は 1.010）→ 1.067（製品）になり、占有率が負になる規則（spec 4.2、D-72）で止まる。**製品の 1 サイクル目の shift の方が shelxl に近い**（shelxl は 1.010 で占有率が負のまま走り抜ける）。試験は自由変数の割りで走り抜けるかが運で決まっていた（main の 0.767 は shelxl より shift が小さかったため）ので、走り抜ける試験の BR1 を固定の 0.5 ずつ（`free_variable=None`、CL1 の 2 つと同じ）に替え、自由変数の割りは「規則の止まり方の 1 本の message だけ、shelxl は走り抜ける」試験（`test_an_atom_split_with_a_free_variable_stops_at_the_negative_occupancy_where_shelxl_goes_on`）にした。
- `tests/shelxl/test_qpeaks_other_grid.py` の COD 2237875（Cc、shelxl の格子と同じ）の Q ピークの表: 1 つあった組の無い平らなピークが無くなり、表が shelxl と合った。記録（`qpeaks_other_grid_records.py`）の `limit` を None（差を許さない）にし、`offsets` を空にした。
- `tests/shelxl/test_qpeaks_compare.py` の `test_list_on_takanawas_grid[2244034]`: 同じく「no longer differs」の警告が出たが、同じ表の項（`KNOWN_SAME_GRID` の `2244034`）は `test_list_on_shelxls_grid[2244034]` が今も使うので外せず、そのまま（警告のまま。この入力は shelxl の印字した格子と takanawa の自動の格子の差で、片方の格子だけ表が合った）。

**seed 69（`differential_stage34.py` の既知の差）**: 極性の群に DAMP を書いたときの U の su の 1.3〜2.4% の差（I-9 の最後の文）は、今回の行で消えた。残るのは y の座標の共通の並進だけ（O6 y・O12 y が 1.4e-5）。dev スクリプト（`scripts/dev/differential_stage34.py`）の `('new', 'DAMP in a polar group ...')` の説明は、触らなかった（この step の触ってよいファイルの外）。

## 6. 試験の結果

| 試験 | 結果 |
|---|---|
| 単体（`tests/unit`） | **3543 passed**（新しい `test_origin_rows.py` の 38 を含む。main は 3505。直しの後の run、`out/r4/unit3.log`） |
| 既定の全体（`pytest -q`、shelxl の比べを含む。1 時間 2 分） | **5503 passed、18 skipped、2 xfailed、0 failed**（直しの後の run、`out/r4/full3.log`。直す前の run は 5500 passed、`out/r4/full2.log`）。最初の run は 19 failed（`tests/test_blas3_product.py` 17、`test_differential_stage34` の F7 と `test_exti` の P2₁ 各 1。§5 で直した。GitHub Actions も同じ 17 件で落ちた） |
| slow の全部（`-m slow`、19 分） | **592 passed、16 xfailed、0 failed**（直しの後の run、`out/r4/slow3.log`。直す前は `out/r4/slow2.log`）。警告 1（2244034 の Q ピークの表。§5）。2020017（`test_convergence.py`）は単独でも通る。最初の run は 3 failed（`test_convergence` の 2020017、`test_fourier_synth` の v115-P3、`test_npd_cod` の BR1 の自由変数）、警告 2。§5 で直した |
| GitHub Actions（ubuntu・windows、workflow_dispatch。直しの後の run 45642662449 はブランチの eb7ac4e3 のコード。その後の文書だけの e36911f3 は回していない） | **ubuntu 成功（2 分 36 秒）、windows 成功（6 分 26 秒）**。直す前の run 45635399582（7fe5f0b7）も両方成功。最初の run 45618012518（a9c00a70）は `tests/test_blas3_product.py` の 17 件で両方落ちた |

最初の全体の run で 19 件が落ちたのは、行を替えた製品を、smtbx の行の前提で比べていた試験。`tests/test_blas3_product.py` は `tests/unit` の外（`tests/` の直下）にあるので、単体の試験だけでは捕まらない（この step の途中の単体の試験は全部通っていたが、Actions が落ちた）。直し方は §5。許容 1e-12 は変えていない。

## 7. main との出力の比べ（作業 6）

P-2 と同じやり方（`probe_speed_run.py` を main と r4 のそれぞれの checkout から。`out/r4/cmp.sh` は P-2 の `cmp.sh` の写し）で、P-2 の 7 入力（`out/p0/in` の 2243923、2022948、2244034、1571068、2243787、2023249、2506278）を `-t1` と `-t8` で、main とブランチに回し、`.res`・`.lst`・`.fcf`・標準出力の違う行を、道具 `probe_r4_outputs.py`（`probe_speed_compare.py` の行の正規化のうえで、行を種類に分ける）で分けた。保存した 40 入力（`probe_listing_format.py`、main は `L6_SRC` で main の src）は `compare_runs.py` と同じ正規化で比べた。

**7 入力（`-t1`。`-t8` も行の数まで同じ。違う行の数が `-t1` と `-t8` で少し変わるのは、サイクルの `Maximum` の名前が 0.000 の同点で入れ替わる行だけ）**

| 入力 | 群 | restraint | .res の違う原子の行 | .fcf の Fc² | .lst の違う行（種類） |
|---|---|---|---|---|---|
| 2243923 | P3 | 無し | 0 | 0 | 12（原子の表の esd 10、geometry の esd 2） |
| 2022948 | P4nc | 無し | 11（z が 1e-6 = 1.1e-5 Å） | 0 | 42（esd 26、サイクルの shift/esd 6、geometry 6、parameter の表 4） |
| 2244034 | P1 | 無し | 20（x・y・z が 1e-6 = 1.0e-5 Å 以内） | 0 | 128（esd 78、サイクル 32、geometry 8、名前つきの行 6、parameter の表 4） |
| 1571068 | Pca2₁ | 無し | 0 | 11 行、相対 2.1e-4（弱い反射） | 110（esd 68、geometry 42） |
| 2243787 | Cc | 無し | 25（1.5e-5 Å 以内） | 965 行、相対 5.5e-4（Fc² は 2 桁表示。OSF の shift/su が 2.8 で、最後のサイクルの shift が違う） | 110（esd 68、サイクル 16、parameter の表 16、名前つきの行 6、相関の表の行 2、geometry 2） |
| 2023249 | P-1 | 無し | 0 | 0 | 140（esd 102、geometry 36、FVAR 2 の su の警告の行 2: 0.15460 → 0.11523） |
| 2506278 | P2₁ | 3 | 49（座標 44、3.0e-5 Å 以内。U が 10 行（1e-5）、極性でない x・z が 24 行（1e-6）） | 275 行、相対 6.5e-3（Fc² が 0.0x の反射） | 2936（esd 726、geometry 2100、parameter の表 36、サイクル 4、相関の表 40、restraint の値を含む警告の行 20、名前つきの行 10） |

- 違うのは su（原子の表、parameter の表、相関の表、geometry の esd、FVAR の su の警告）、su から出るサイクルの shift/esd、座標の 6 桁目の共通の並進（極性の群の 5 入力。大きさは Å で 3e-5 以内）、その結果の Fc²（収束していない最後のサイクルの shift の差の分）。**収束していない入力では、DAMP と shift の上限（LIMSE）を通して、極性でない座標・U の最後の桁と Fc² も変わる**。2506278（10 サイクル、収束前）: U の 1e-5 が 10 行（値 13）、極性でない x・z の 1e-6 が 24 行（値 27）、極性の y の 1e-6 が 31 行。.res の違う 49 行のうち、座標が違うのは 44 行、U だけは 5 行。**R・wR2・GooF・パラメータ数・restraint の数・占有率・.res の REM・Q ピーク・Fourier の行は 0 行の違い**（2506278 の R・wR2・GooF は main と同じ。サイクルの最大の shift の名前だけが違う）。「U・占有率は 0 行」は 2506278 では合わないので、2026-11-26 に .res の全部の値で数え直した（`probe_r4_outputs.py` は異方性の U の継続行を数えず、45 と出る）。
- **非極性の群で restraint のある入力は 0 行**（P-2 の 7 入力に無いので、保存した 40 入力で確かめた。サイクルのある restraint 入力 7: `dang_only`、`dfix_only`、`more0`〜`more3`、`symbond`、restraint のある L.S. 0 の `ccdc`・`ls0_more3`。すべて 0 行。`ccdc` は 2333601 で極性の群だが L.S. 0 で su の表を書かない）。
- **restraint の無い入力は最終の su の行だけ**: 2023249（P-1）は .res・.fcf が 0 行、.lst の 140 行は esd 系だけ（FVAR 2 の su 0.15460 → 0.11523。shelxl は 0.11517）。保存した 40 入力は、restraint の無い 23 入力が .lst の su の行（原子の表の esd と、FVAR の su の警告）だけ違い、`.res`・`.fcf`・サイクルの行は 0 行。変わらなかったのは 17 入力（L.S. 0 の 5 入力、restraint のあるサイクルのある 7 入力、DAMP の効きが印字の桁に出ない restraint の無い L.S. 2 の 5 入力）。保存した 40 入力の極性の群は `ccdc` の 1 入力だけ（L.S. 0）なので、極性の群の出力は 7 入力で見た。

**2506278 の `-t8` の壁時計（ほかの run と並べず、1 回ずつ。main → ブランチ）**: 118.00 秒 → 119.33 秒（+1.1%）、`maxrss` 1111.9 → 1099.5 MiB、物理フットプリント 447.0 → 439.2 MiB。`-t1` は 255.16 秒 → 254.21 秒（ほかの試験と並んだ run で、参考）。原点の行の零ベクトルの CGLS の分は測れない大きさ（1 回の `build_up` で数 ms）。小さい 6 入力の壁時計も同じ（0.8〜6.5 秒、差は 0.1 秒以内）。

## 8. 回した SHELXL

作業者の分（`out/r4/shelxl-runs.log`）: **18 回**（上限 20）。

| 用途 | 回数 |
|---|---|
| 一般化と BASF の made-up の入力（真のモデルから始めた r3、r3m、p3m1、ring、twin-p21-35、twin-p21-45、twin-cc-40）。座標の原点の差が出ることを見た | 7 |
| 同じ入力を shelxl の収束した構造から始めたもの（conv-r3、r3m、p3m1、ring、twin ×3）。試験の入力 | 7 |
| CCDC 2506278（`-t1`、193 秒） | 1 |
| COD 2020017（DISP を学ぶ run と本体） | 2 |
| `basic_damp1000conv`（restraint の無い DAMP 1000、FVAR 2 の su） | 1 |
| 計 | 18 |

収束した構造を作る最初の run（`origin_synth.converged`）は、真のモデルの run と同じ入力なので cache から（0 回）。試験の中で回るもの（作業者の上限の外）は、作業 1 の 3 試験で 117 回（`out/r2/shelxl-runs.log`）、既定の全体・slow の全部・新しい試験は各 1〜2 秒の run。

## 9. spec の文案（spec そのものは書かない）

**§8.1 の原点の固定（376 行あたり）**: 「原点の固定（極性空間群）は smtbx の原子番号の重みの restraint。SHELXL と同じ効き目か **[調べる]** I-9」を次に替える。

> 原点の固定（極性空間群）の行は、極性の方向 v（`structure_seminvariants` の連続の方向。菱面体の軸の R3 は斜めの (1, 1, 1)）ごとに 1 行。原子全部を v だけ動かす独立パラメータの零ベクトル t（smtbx の Jacobian から作る。riding、特殊位置、剛体の群、EXYZ を含む）と、その時点の正規行列（データと restraint、DAMP の前）の対角 N_kk から、r_k = t_k N_kk、強さ T = Σ t_k² N_kk で、足すのは r rᵀ / T（`origin.py`）。SHELXL の su に合わせた形で、SHELXL の式そのものは分からない（重い原子 1〜2 個が対角を支配する入力で、重い原子の極性の su が SHELXL より大きい。I-9）。最終の共分散の DAMP は、restraint の有無にかかわらず入れる（I-22）。**[済]**（step R-4、D-127）

作る条件と数（次の行）は変わらない。

**I-9**: 次に書き直す。

> 極性空間群の原点の固定。shelxl は原点の固定を極性の方向の数だけ restraint に数える（済、`findings/cod-comparison.md`）。値は、R-4 まで smtbx の原子番号² の重みの行（重み 1 のまま足すので、データの正規行列に比べて行の強さが桁違いに大きい）で、極性の方向の su が重い原子で最大 98% 小さかった（EXTI・反転双晶・DAMP の極性の群の su の差、Cc + Ir の 4 倍も同じ原因）。R-4（D-127、`findings/origin-rows.md`）で、重みが正規行列の対角 N_kk に比例し、強さが Σ N_kk の行に直した。2333601 は 2970 項目で基準外 0（main は 566/3018）、2506278 は su の基準外 0（316 → 0）、既存の 34 家族は 562 → 51（当てはめに使っていない 12 家族は 120 → 20）、COD の 19 構造は行 35 → 7。残る差（持ち主が受け付けた、2026-11-25）: 重い原子の極性の su が SHELXL より 0.0001〜0.0002 Å 大きい（COD の 4 構造の 7 項目）。重い原子 1 個が su を支配する入力では最大 +0.0009 Å（Cc + Ir、Cc + Br 0.00087 Å、P2₁ + Br 0.0002〜0.0005 Å、P3m1 + Br 0.00075 Å）。SHELXL はその原子を N_kk の重みよりも強く固定する（p = 1.3〜2.3 の N_kk^p なら合うが、1 つの p では全部合わない）。剛体の群（AFIX 66）の原点の方向の su は軽い原子でも SHELXL より 5〜30%（0.0002〜0.0007 Å）大きい。原点の共通の並進（座標。重い原子の su の桁で shelxl の収束した構造から始めれば出ない）。**[調べる]** 重い原子の式。

**I-22**: 次に書き直す（restraint の無い入力の最終の共分散の DAMP）。

> restraint の無い入力の最終の su の共分散にも DAMP を入れる（R-4、D-127）。乱れた原子（PART 1/2 を自由変数でつないだもの）と自由変数の su の差は、COD 2023249 の 19 件が 0 件になった（FVAR 2 の su 0.11523、shelxl 0.11517）。原点の行を替えたので、DAMP だけ入れたときの回帰（原点を連続的に動かせる向きの su が外れる）は出ない。自由変数を使った U（step 20-1）で restraint の無い DAMP 1000 の入力は、FVAR 2 の su が shelxl 0.00040、takanawa 0.000665 → 0.000415（まだ 3.8% 大きい。U の su も +3.6%）。対角の倍率を 2（= 1 + 1000/1000）から 2.1〜2.15 にすると FVAR 2 の su（0.000403〜0.000388）と U の su が近づく（倍率 2.1 で基準外 19 → 17、2.25 以上は悪くなる）が、きれいに合う倍率ではなく、DAMP 1000 は特別な値なので、原因は調べていない。**[調べる]**

**I-37**: 閉じる。（2333601 の su の差は、原点の固定の行の強さの違いで、R-4 で直した。2970 項目で基準外 0。残る差は I-9 の重い原子の差だけ）

**D-127 への追記**（R-4 の結果）: 「step R-4 は済（2026-11-25）。極性の群の原点の固定の行を、重みが正規行列の対角 N_kk に比例し、強さが Σ N_kk の 1 行にした（`origin.py`。零ベクトルは Jacobian から。斜めの方向、特殊位置、剛体の群、EXYZ を含む）。restraint の無い入力の最終の共分散にも DAMP を入れた。2333601 の基準外 566 → 0、2506278 の su の基準外 316 → 0、既存 34 家族の su の基準外 562 → 51、COD 19 構造の行 35 → 7（重い原子の極性の su の 0.0001〜0.0002 Å）。重い原子 1 個が支配する Cc の合成（Br）は +0.00087 Å（Cc + Ir と同じ種類）。出力は、極性の群の su と su から出る行、座標の 6 桁目の原点の共通の並進（1.5e-5〜3e-5 Å）、restraint の無い入力の最終の su の行が main と違う。収束していない入力（2506278、10 サイクル）では、DAMP と shift の上限を通して、極性でない座標・U の最後の桁と Fc² も違う（U 1e-5 が 10 行、x・z 1e-6 が 24 行、Fc² の相対 6.5e-3）。R・wR2・GooF は main と同じ。`tests/test_blas3_product.py` の Reference に製品と同じ原点の行を入れた（許容 1e-12 は同じ）。」

## 10. 再現のしかた

```
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python -m pytest -p r4_plugin -m slow tests/shelxl/test_cod.py            # 4.3（SHELXL は out/r4 と out/r2 の cache）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_ccdc.py                                       # 4.1（2333601 の全体。cache に R-1 の run がある）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_ccdc.py proto diag                            # 同じ比べを R-2 の試作で（製品の行との差は 1e-15）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_compare.py p0-2506278                          # 4.2（SHELXL を 1 回、-t1）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_compare.py conv-r3 conv-r3m conv-p3m1 conv-ring conv-twin-p21-35 conv-twin-p21-45 conv-twin-cc-40   # 3、4.5
R4_CMP_TAG=-main PYTHONPATH=<main の src>:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_compare.py ...    # 同じ入力を main の takanawa で（SHELXL は cache）
PYTHONPATH=src env/bin/python scripts/dev/probe_r4_table.py conv-r3 ...                                                   # main・製品・shelxl の su の表（Å）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_survey.py                                      # 4.4（takanawa を走らせる。43 家族。out/r4/survey）
R4_SURVEY=-main PYTHONPATH=<main の src>:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_survey.py           # 同じ dump を main の製品で
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_r4_tables.py                                                  # 4.4 の表（何も走らせない）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_fit.py r3 p3m1 ring r3m                       # 3 の g1〜g3（numpy。BASF の入力は dump が BASF の列を持たず使えない）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_pscan.py conv-twin-cc-40 conv-twin-p21-35     # 3 の g5（製品の run。p と f を変える。SHELXL は cache）
PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_damp.py                                        # 2 の DAMP 1000（SHELXL を 1 回）
out/r4/cmp.sh main|br THREADS; scripts/dev/probe_r4_outputs.py DIR_A DIR_B NAME                                           # 7（out/r4/cmp.sh は P-2 の cmp.sh の写し）
L6_SRC=<main の src> env/bin/python scripts/dev/probe_listing_format.py r4/b40_main; ... r4/b40_br; compare_runs.py        # 7（保存した 40 入力）
```

## 11. 決めてほしいこと（KNOWN に足した全部の項）

2026-11-26。R-4 で KNOWN（と試験の許容）に足した項を全部並べる。main の su は main（cec17cfb）の run（`out/r4/cmp-main*.log`、`out/r4/cmp-2020017-main.log`、COD の 4 構造は `out/r4/cod-main-3.log`＝この直しの際の main の run）、ブランチの su は製品の run。Å の差は分率の差に、その軸の長さ（COD は CELL の a・b・c。P1 の 2244034 も a・b・c で近似）を掛けた。限度は KNOWN（`test_cod.py` などの値）の許容の何倍まで（`excess`）。「許容内」は main がその行を基準外にしなかった（判定に出ない）。

**種類で 2 つに分ける**:
- **(A)** 重い原子 1〜2 個が対角を支配する入力の、重い原子とその周り（持ち主が受け付けた Cc + Ir と同じ種類）。Å で最大 +0.00087（Cc + Br）。
- **(B)** 軽い原子の剛体の群（AFIX 66 の C11〜C16、P2₁、+30% 付近）。Å で最大 +0.00074。(B) は(A)と原因が違う（群の重み、§3 の g3・g6）。

| 種類 | 項目 | 入力 | shelxl の su | main の su | ブランチの su | main の差（Å） | ブランチの差（Å） | KNOWN の限度 |
|---|---|---|---|---|---|---|---|---|
| A | IR1 x su | COD 2020017（Cc + Ir、反転双晶） | 3e-5 | 7e-6 | 4.4e-5 | −0.00051 | +0.00031 | 3（`IR1 x su`） |
| A | IR1 z su | 同 | 3e-5 | 7e-6 | 5.5e-5 | −0.00043 | +0.00047 | 5（`IR1 z su`） |
| 座標（別の行） | IR1 z（座標） | 同 | 0.229161 | 許容内 | 0.2291636 | 許容内 | +0.00005 | 1.5（2e-6 の 1.3 倍。原点の共通の並進） |
| A | BR1 x su | Cc + Br（BASF 0.40、made-up） | 3e-5 | 7.4e-5 | 1.53e-4 | +0.00031 | +0.00087 | 30（`BR1 [xz] su`） |
| A | BR1 z su | 同 | 3e-5 | 6e-5 | 1.29e-4 | +0.00026 | +0.00085 | 30 |
| A | S4 x su | 同（軽い原子、重い原子の周り） | 0.00029 | 0.00025 | 0.00027 | −0.00027 | −0.00017 | 4（`S4・S5・O7 [xz] su`） |
| A | S4 z su | 同 | 0.00023 | 0.0002 | 0.00021 | −0.00024 | −0.00017 | 4 |
| A | S5 z su | 同 | 0.00025 | 0.00023 | 0.00024 | −0.00016 | −0.00007 | 4 |
| A | O7 z su | 同 | 0.00058 | 0.00056 | 0.00057 | −0.00017 | −0.00010 | 4 |
| A | BR1 y su | P2₁ + Br（BASF 0.35） | 6e-5 | 4.6e-5 | 9e-5 | −0.00011 | +0.00024 | 7（`BR1 y su`） |
| A | BR1 y su | P2₁ + Br（BASF 0.45） | 6e-5 | 3.9e-5 | 1.08e-4 | −0.00021 | +0.00049 | 11 |
| A | BR1 z su | R3（斜めの軸、3 回軸上の Br） | 0.00027 | 0.00025 | 0.00026 | −0.00013 | −0.00007 | 2 |
| A | BR1 x・y・z su | R3m（ミラー上の Br と 3 回軸） | 0.00021・0.00021・0.00022 | 0.00017 | 0.00017・0.00018・0.00019 | −0.00035〜−0.00037 | −0.00028〜−0.00030 | 6（`BR1 [xyz] su`） |
| A | S2 x・y・z su | 同 | 0.00047・0.00047・0.00046 | 0.00045・0.00045・0.00044 | 0.00045（3 軸とも） | −0.00012〜−0.00019 | −0.00008〜−0.00015 | 2（`S2 [xyz] su`） |
| A | BR4 x・y su | 同 | 0.00017 | 0.00014 | 0.00019 | −0.00022 | +0.00013 | 3（`BR4 [xy] su`） |
| A | BR4 z su | 同 | 0.00019 | 0.00022 | 0.00025 | +0.00027 | +0.00048 | 9（`BR4 z su`） |
| A | BR1 z su | P3m1（一般位置の BR1） | 0.00015 | 0.00014 | 0.00022 | −0.00007 | +0.00075 | 12（`BR1 z su`） |
| A | BR4 z su | P3m1（ミラー上の BR4） | 0.00022 | 0.00015 | 0.00023 | −0.00072 | +0.00012 | 2（`BR4 z su`） |
| A | FE1 z su | COD 2022948（P4nc、Fe） | 6e-5 | 4.7e-5 | 7.1e-5 | −0.00015 | +0.00012 | 3（`FE1・C11・C12 z su`） |
| A | C11 z su・C12 z su | 同（Fe の周りの C） | 0.00023 | 許容内 | 0.000221 | 許容内 | −0.00010 | 3 |
| A | BR1 z su | COD 2243787（Cc、Br） | 2e-5 | 2.6e-5 | 3.7e-5 | +0.00005 | +0.00015 | 4（`BR1 z su`） |
| A | CU1 z su | COD 2243994（Pna2₁、Cu） | 6e-5 | 5.4e-5 | 7.4e-5 | −0.00006 | +0.00014 | 3（`CU1 z su`） |
| A | CL1 x su | COD 2244034（P1、Cl） | 9e-5 | 1.05e-4 | 1.08e-4 | +0.00011 | +0.00013 | 4（`CL1 [xy] su`） |
| A | CL1 y su | 同 | 8e-5 | 9.1e-5 | 9.3e-5 | +0.00010 | +0.00011 | 4 |
| B | C11 y su | P2₁ + AFIX 66（軽い C、made-up） | 0.00032 | 0.0003 | 0.00041 | −0.00020 | +0.00074 | 15（`C1[1-6] y su`） |
| B | C12 y su | 同 | 0.00029 | 0.00019 | 0.00038 | −0.00081 | +0.00073 | 15 |
| B | C13 y su | 同 | 0.0004 | 0.00019 | 0.00044 | −0.00171 | +0.00035 | 15 |
| B | C14 y su | 同 | 0.0005 | 0.00029 | 0.00052 | −0.00166 | +0.00019 | 15 |
| B | C15 y su | 同 | 0.0004 | 0.00019 | 0.00044 | −0.00171 | +0.00035 | 15 |
| B | C16 y su | 同 | 0.00029 | 0.00019 | 0.00038 | −0.00081 | +0.00073 | 15 |
| 別 | FVAR 2 su | restraint の無い DAMP 1000（`basic_damp1000conv`、probe の記録。KNOWN には入れていない） | 0.00040 | 0.000665 | 0.000415 | — | +3.8%（相対） | 試験に無い |
| 別 | C1（S）y su | P2₁ + EXTI（`test_exti`。KNOWN ではなく、比の範囲を 1.0〜2.0 に替えた） | 3e-5 | — | 5.5e-5 | — | +0.00038 | 比の範囲 |

**持ち主に決めてほしいこと**: (A) を受け付けるか（Cc + Ir と同じ種類で、Å で最大 +0.00087）。(B) は、軽い原子の群の重みの問題で、今回の KNOWN（限度 15）で受け付けるか、次の step にするか。おすすめ: (A) は受け付ける。(B) は今の KNOWN のまま記録し、群の重みを直す step は、持ち主の了承を得てから issue にする（§3 の g3・g6 で規則が見つからなかった）。
