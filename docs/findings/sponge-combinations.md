# 結晶スポンジの入力: TWIN・BASF、ABIN、EXTI と restraint・AFIX・自由変数の組

2026-12-12〜13。ブランチ `feat/sponge-combinations`。SHELXL 2025/1、`-t1`、`SHELXL_MEM=2g`。仕様の変更ではない（変える文の案は各節の末尾）。

持ち主の依頼（2026-12-12）: 結晶スポンジ法の構造（ZnI2 と tpt の骨格に乱れたゲスト、多くの restraint、キラルな空間群）に TWIN・BASF、EXTI、ABIN を足した入力も受け付ける。これまで takanawa は、計算せずに policy で止めていた。止める理由の多くは「比べていない」だけで、計算の経路（双晶の行、EXTI の行と重み、F への A + iB の足し込み）は前からある。そこで、shelxl と比べて合うことを確かめ、合えば policy の制限を外した。

段は 3 つ（A. 反転双晶、B. 対称心の無い構造の ABIN、C. EXTI）。各段は、今止まる入力を足すだけにして、今受け付ける入力の結果は変えない。

比べ方（3 つの段に共通）:

- **道具**: `tests/shelxl/sponge_inputs.py`（COD の構造に、その結合から restraint を作る。`restraint_lines`）と `tests/shelxl/test_sponge_combinations.py`。調べのための試し（`out/` に出る。git の外）は `scripts/dev/probe_sponge_abin.py`（B の shelxl の振る舞い）。
- **shelxl 自身の収束した構造から始める**（`sponge_inputs.compare_converged`）。同じ入力を shelxl で 40〜60 サイクル回して得た .res から、shelxl と takanawa が 10 サイクル回す。2 つのプログラムが同じ点から同じ歩幅で進むので、比べるのは最小値で、そこへ着く道ではない（収束していない道の差は §2 で比べない: D-41）。BASF は、双晶でないデータだと 0 の外に収束することがあり（policy は 0〜1 の外の初めの値を止める）、その .res の BASF を 0.02 に書き換える。
- **対照（その入力から TWIN などを除いたもの）を同じ形で比べる**。対照が合わない行（今ある経路の差。極性空間群の原点、ADP の restraint を重ねた入力の su など）は、足した命令のせいではない。足した入力が対照より多く外れないことを試験にした（`agrees_as_the_control`）。
- 調整に使っていない構造: COD の対称心の無い構造 2243994（Pna2₁）、1571068（Pca2₁）、2244034（P1）、2244206（P2₁2₁2₁）。反転双晶の調整は合成と 2020017・2023184・2023137 で行われ、ここで使った 4 つは使われていない。

## A. 反転双晶（`TWIN`、`TWIN -1 0 0 0 -1 0 0 0 -1 2`、BASF 1 つまたは無し）

### 変えたこと（`policy._check_twin`）

反転双晶で EXTI の無い入力（`plain_inversion`）に限って、次を受け付けるようにした。一般の双晶（行列が反転でないもの）と、EXTI のある双晶は、これまでどおり（C で扱う）。

- restraint: **SAME・CHIV**、**EXYZ**（これまで SAME・CHIV・EXYZ は双晶と一緒だと止まっていた）。DFIX・DANG・SADI・FLAT・DELU・SIMU・RIGU・ISOR・EADP・DAMP は前から受け付けている。BUMP は、双晶と関係なく stage 2 で未実装のまま（`takanawa does not support BUMP yet`）。
- **AFIX・HFIX の番号の制限を外した**（前は 13・23・33・43・93・137・147 のみ）。83・163・66・ほかは、双晶なしの入力が受け付けるものを通常の検査（`_check_afix`、model の組み立て）に任せる。**AFIX 13 と AFIX・HFIX の 33・147 の併用**（前はエラー）も受け付ける。
- **SUMP**: 双晶なしの入力が受け付ける SUMP（自由変数への SUMP、複数の FVAR）。BASF の番号（FVAR の数の次）を項に含むときは、係数 1 だけ受け付ける（前から比べてあった形。係数が 1 でないものは比べていない）。BASF なしで BASF の番号を指す SUMP は止める。
- 占有率の自由変数（PART と `21`・`-21`・`31` など）は、前から受け付けている（FVAR が複数でも）。

止めたままのもの（A では触っていない）: XNPD、CGLS、SWAT、座標と U の自由変数、一部だけ固定の異方性 U と座標、BASF の初めの値が 0〜1 の外、中心対称、`L.S. 0`、`MERG` が 2 以外、`FMAP` が 2 以外、一般の双晶（行列が反転でない）の組、EXTI と双晶の組（C）。

### 比べ合わせの結果

| 入力 | 結果 |
|---|---|
| **CCDC 2333601**（C2、SAME・SADI・DFIX・DANG・FLAT・SIMU・RIGU・ISOR、占有率の自由変数と PART、AFIX 13・23・43）+ `TWIN` + `BASF 0.05`、L.S. 10 | 最後まで動く。R1（2 つ）、wR2、GooF、restrained GooF、反射数、パラメータ数、restraint 数、BASF と占有率の自由変数とその su は shelxl と合う。2977 項目のうち 36 項目が基準の外: riding の H の位置が 0.001〜0.0056 Å、su が 1〜2 %。**収束していない道の差**: 10 サイクルでは収束しない。TWIN なしの対照（10 サイクルで収束する）は 2970 項目で基準外 0。 |
| 同 L.S. 30 | 基準外 54 項目（両方とも収束していない。BASF は 0.0005 の差の内で合う）。 |
| 同、shelxl の L.S. 30 の .res から、さらに 40 サイクル | **2975 項目で基準外 0**。 |
| **CCDC 2506278**（P2₁、RESI のクラス、AFIX 6・7 の水）+ `TWIN` + `BASF 0.05`、L.S. 10 | 最後まで動く。4363 項目のうち 5 項目が基準外: wR2・GooF・restrained GooF が表示の最後の桁 1 つ分（相対 3e-4 以内）、riding の H の位置 2 つが 0.0012 Å。**TWIN なしの対照も同じ項目が外れる**（4360 項目のうち 4。wR2、restrained GooF、同じ 2 つの H）。 |
| COD 2243994（Pna2₁）、1571068（Pca2₁）、2244034（P1）、2244206（P2₁2₁2₁）+ 結合から作った DFIX 3・DANG 3・SADI・SIMU・DELU・RIGU・ISOR・FLAT・CHIV・EADP + `TWIN` + `BASF 0.2`（0.02 から）、L.S. 10 | 2243994: 基準外 1（CU1 の z の su の印字の桁。対照も同じ）。1571068: 12（対照も同じ 12。ADP の restraint を 10 原子に重ねたときの su 1〜3 % と U の 1e-4 で、TWIN とは関係ない）。2244034: 2（CL1 の su。極性空間群の原点、D-127。対照も同じ）。2244206: 0。**どれも TWIN を足して増えた項目は無い**。BASF と su は合う。2243994 には AFIX 13 と 147（と 137・43・23）が一緒にある。 |
| COD 2243994 の H を HFIX に替えた入力（13・147・137・43・23）+ TWIN + BASF | 基準外 1（CU1 の su の印字の桁。対照も同じ）。 |
| 合成の riding 10 種（HFIX 13・23・33・43・93・163・83（O と S）・N33・N43、P1、S のデータは BASF 0.3 の反転双晶）+ TWIN + BASF | 基準外 6（wR2・GooF が最後の桁 1 つ、S の su の印字の桁）。**対照（TWIN なし）も同じ 6**。 |
| AFIX 66（六員環のあてはめ）+ `TWIN`（BASF 無し。0.5 に固定）、P2₁ | 基準外 14（極性の軸 y の共通の並進と su。D-127）。対照も同じ 14。 |
| 合成の P2₁2₁2₁（`eadp_synth`）: EXYZ と EADP（混合席）、同 + SADI・SIMU・ISOR、乱れ（PART 1・2、自由変数の占有率）+ SUMP、restraint と EADP の 8 本、HFIX 43・23 + TWIN + BASF | どれも基準外 0（148、148、162、146、120 項目）。 |
| COD 2244206 の原子 1 つを 2 つに割った（PART 1・2、占有率 FVAR 2・3）+ `SUMP 1 0.01 1 2 1 3`（と、BASF の番号 4 を項に含む `SUMP 1.1 0.02 1 2 1 3 1 4`）+ TWIN + BASF | どちらも基準外 0（406、405 項目）。 |

### 分かったこと

- 反転双晶の経路（`twin_component` と BLAS-3 の行）は、restraint の行、AFIX・HFIX の拘束（riding の線形変換）、自由変数の占有率の列、SUMP の行と、そのまま組み合わさる（行の組み立てはどれも別々で、BASF の列は 1 本足されるだけ）。policy の制限は、組み合わせを比べていなかっただけのものだった。
- 2333601 のように BASF が平らな方向（占有率の自由変数と相関）に収束する入力は、最小値に着くまでに時間がかかる。L.S. 10 では途中の状態で比べることになり、riding の H の位置（0.001〜0.006 Å）と su（1〜3 %）が基準に収まらない。**shelxl 自身の収束した構造から始めれば合う**。収束していない状態の値は §2 の基準の外（D-41）。
- 合成の入力で BASF の su が shelxl で 9.99999、takanawa で 4.77 になる差があった（`probe_sump_split.py` の `prepared_text` が DISP をゼロに置き換えるため、F(h) = F(−h) で BASF が決まらない）。比べ合わせの道具の差で、takanawa の差ではない。双晶の試験では DISP を残す（`sponge_inputs.split_atom_input`）。

### 対照で見つかった今ある経路の差（TWIN とは関係ない。直していない）

- COD 1571068 の 10 原子に SIMU・DELU・RIGU・ISOR を重ねた入力で、su が 1〜3 %、U が 1e-4 ずれる 12 項目（TWIN なしでも同じ）。
- RIGU を重原子（Cu）と軽原子の組に付けた入力（原子番号の差が 8 以上の規則の周り）の 9 項目。
- CCDC 2506278 の wR2・restrained GooF が表示の 1 桁ずれる（TWIN なしでも同じ）。
- 極性空間群の原点の共通の並進と su（D-127）。

### spec の変更案（A）

§5 の TWIN, BASF の行: 「Accepted combinations」に **SAME、CHIV、EXYZ、AFIX と HFIX の全部（13・23・33・43・66・83・93・137・147・163 など、通常の経路が受け付けるもの。AFIX 13 と 33・147 の併用も）、SUMP（自由変数、BASF の番号は係数 1）** を足す（EXTI の無い反転双晶）。「Errors」の「SAME, CHIV」「the combined use of AFIX 13 with AFIX and HFIX 33 and 147」「SUMP with a coefficient other than 1」を、それぞれ「BASF の番号への SUMP の係数が 1 でないもの」だけに直す。一般の双晶（行列が反転でないもの）の行は変えない。

## B. 対称心の無い構造の ABIN（`ABIN`、`ABIN 1`。n1・n2 が 2 以上の形は対象外）

これまで ABIN は、対称心が原点にある群（LATT > 0）だけだった。結晶スポンジの構造はキラルな群（対称心が無い）なので、`.fab` の扱いを shelxl で確かめた（`scripts/dev/probe_sponge_abin.py`。合成した P2₁2₁2₁ で、モデルの原子 5 つと、`.fab` に入れる原子 2 つ。省く原子に異常分散は無い: SQUEEZE が書くのは電子密度だから。**wR2 が 0 なら、その指数にその値を入れたのが正しかった**という見方で、shelxl の読み方を決める）。

### shelxl が `.fab` の線をどう使うか（対称心の無い群）

- **Friedel の対は 2 つの類**（対称心のある群では 1 つ）。`.fab` の線は、**その指数に A + iB、反対の指数（−h）にその共役 A − iB** を与える。対の片方（先でも後でも）の線だけ書いてあれば足りる（wR2 0）。
- 対の両方に線があるとき、**後ろの線が対に効く**: 後の線は自分の指数の値と、相手への共役を決める。先の線が間違っていても、後の線が合っていれば wR2 は 0。後の線が間違っていれば 0.51（−h の線に h と同じ値を書いた入力）。
- 類の別の指数（回転・螺旋・並進の等価な指数）に線がある場合は、対称心のある群と同じ規則で、操作の位相で運ばれる（`abin.PartialFactors._classes`）。線が 1 つの類の別の指数に何本あっても、最後の線が効く。
- **線が無い類**の数え方、止まり方（最初の 20 の名前、name.res、name.fcf、止める行）は、対称心のある群と同じで、類は Friedel の対 2 つ。
- **F0（.fcf の LIST 6 と差の Fourier の F0）は F0 + A + iB**（B も足す）。対称心のある群は、F0 の位相が 0 か 180° なので F0 + A だけだった（`hklf5-abin-twst.md`、T-3）。対称心の無い群の LIST 6 は位相が 0・180° でなく、B が入る。
- **古典的な Flack のあてはめ**（絶対構造）は、−h の構造因子に −h の A + iB を足した |F(−h) + A + iB|² を使う。（**2026-12-23 の注**: 正しくは、**h の A + iB の複素共役**を足す。ここの入力は `.fab` の部分に f″ が無く、−h の値と h の値の共役が同じだったので区別できなかった。部分に f″ があって B が Friedel の則に合わないときは違い、shelxl に合うのは共役のほう。反転双晶の成分 2 も同じ。`hklf5-abin-twst.md` の「ABIN と HKLF 5」の 3.1、3.2）

### 変えたこと

- `abin.PartialFactors`: 対称心の無い群を受け付ける（`centric` が偽）。対称心があって原点に無い群（I4₁/a の :1、P4/n の :1）は、比べていないので、これまでどおり止める。
- `policy._check_abin` と `job.refine_files` の「LATT が負」を止める検査を外した。
- `fourier_data.structure_factors`: 対称心の無い群の F0 に B も足す。`absolute_structure.ordinary_classical`: 上の古典的な Flack。

### 比べ合わせの結果

| 入力 | 結果 |
|---|---|
| 合成 9 群（P2₁2₁2₁、P2₁、C2、P1、Pna2₁、P4₁2₁2、R3:H、P6₁、P2₁3）、L.S. 0 と 6、`.fab` は群の類ごとに 1 本、LIST 6、FMAP 2 | 統計、パラメータ、.lst の節、.fcf、古典的な Flack の x、差の map と Q ピークが shelxl と合う。極性の群（P2₁、C2、P1、Pna2₁、R3:H、P6₁）は、極性の軸の原点の共通の並進（観察は座標 6e-6 まで、試験が許すのは 2e-5。su も同じ大きさ。D-127）。 |
| 5 群 × `.fab` の線の書き方 4 通り（類の等価な指数、Friedel の反対の指数、対の先だけ、対の後だけ） | 全部の Fc² が shelxl と合う |
| MERG 3、SHEL、OMIT、DAMP、WGHT、EXTI と一緒 | 合う |
| `.fab` が無い、3 つの類に線が無い、類の 2 割に線が無い（止まり方） | 数、最初の 20 の名前、name.res、name.fcf が shelxl と同じ |
| COD 2243994（Pna2₁）、1571068（Pca2₁）、2244034（P1）、2244206（P2₁2₁2₁）、H 原子を `.fab` に入れた入力 | L.S. 0 で .lst の全部、.fcf（LIST 6）、map（P1 以外）が合う。L.S. 10 は shelxl の収束した構造から。ABIN を足して増えた基準外の項目は無い（極性群の原点の CL1 の座標 4.5e-6、0.05 su を少し超える、だけ）。 |

### 試験の判定で足したもの

- 差の map の弱いピーク（0.05 e/Å³ の平らな map）: 最高のピークが 0.1 e/Å³ 以下の map は、順位と位置が最後の桁で入れ替わる。その map では、組にならなかったピークを takanawa のせいにしない（`test_abin.agree` の `flat`。最高のピークと最深の穴の行と REM の行は比べる）。

### B 続き: ABIN と反転双晶（スポンジに SQUEEZE を使うときの普通の形）

shelxl の振る舞い（`probe_sponge_abin.py` の `exp_twin`。P2₁2₁2₁ の合成。データは k² ((1 − x)|F + A + iB|²(h) + x|F + A + iB|²(−h))、x = 0.3、`.fab` は全部の指数）: `TWIN`、`BASF 0.2` で、BASF は 0.2 から進んで 8 サイクルで 0.30000（su 0.00015）に着き、wR2 は 0.0134 から 0.0007〜0.0015 まで下がる（データは雑音なしの式どおり）。BASF を 0.5 に固定した `TWIN` だけだと wR2 は 0.027 で動かない。つまり **第 2 の成分（指数 −h）の F には −h の A + iB が足される**（h の A + iB ではない）。それぞれの線が自分の指数の A + iB を持つ。

#### 変えたこと

- `native_rows.abin_lines`: 双晶の線（`Lines.hkl`。測定の指数と、双晶の行列がそれから作る指数）ごとの A + iB を、`ls.abin.at(lines.hkl)` から作って、カーネルの `add` に渡す。双晶でないデータは、これまでの `f_mask`（指数ごとの A + iB）のまま。`usable` は、双晶の線に ABIN を許す（HKLF 5 と、Debye-Waller の補正と双晶の組は、これまでどおり許さない）。
- `normal_eqns._refuse_unsupported_corrections`: カーネルが使える双晶と ABIN の組を通す。**旧経路（C++ のカーネルが無いとき）は、止めたまま**（`Refinement` が `ABIN with a TWIN needs takanawa's C++ kernel` で止める）。
- `refine.Refinement._setup` が `ls.abin` を渡す。policy は、反転双晶（`TWIN`、`TWIN -1 0 0 0 -1 0 0 0 -1 2`）と ABIN を受け付け、一般の双晶は止める。ABIN と BASF の組も通す（`ABIN_NOT_YET` から、TWIN があるときの BASF を外した）。
- **`fcf.py`: 反転双晶の .fcf の `_shelx_F_calc_maximum`**（LIST 4 と 6）は、混合した強度の最大の平方根（一般の双晶と同じ）にした。これまで反転双晶は |F| の最大（h と −h の両方）で、F(−h) が F(h) の共役でない構造（異常分散のある原子がある、ABIN がある）では shelxl と 0.05〜0.1 ずれた（P2₁、S を含む合成で 82.47 と 82.55、ABIN なしでも 81.28 と 81.33）。異常分散の無い反転双晶（これまでの試験）では同じ値。**ABIN と関係なく、これまでの反転双晶の .fcf の欠陥**で、ZnI₂ のような重い原子のあるスポンジに効く。
- 差の Fourier（双晶の map。takanawa は警告を出す。spec §8.6）の F0 は、反転双晶でも h の A + iB を足す。

#### 比べ合わせの結果

| 入力 | 結果 |
|---|---|
| 合成 5 群（P2₁2₁2₁、P2₁、Pna2₁、R3:H、P1）、反転双晶 x = 0.3、`TWIN` + `BASF 0.2` + `ABIN`、L.S. 6 と 10、LIST 6 | 統計、BASF、パラメータ、.lst の節、.fcf が shelxl と合う（極性の群の原点の並進は上と同じ） |
| 同、差の map（モデルに無く `.fab` にも無い原子が 1 つあり、4 e/Å³ のピークがある）、P2₁2₁2₁、P2₁、R3:H | 20 個の Q ピークの高さと位置、最高のピークと最深の穴が shelxl と合う（高さの差 0.00 e/Å³、位置 0.001 Å） |
| COD 4 つ（H を `.fab` に入れ、結合から作った restraint、`TWIN`、`BASF 0.2`（0.02 から））、shelxl の収束した構造から | 双晶なしの対照（ABIN のみ）が外れる項目に加えて外れる項目は無い。BASF とその su は合う |
| COD 2243994（HFIX 13・147・137・43・23 の riding の H がモデルに残る）、`.fab` に入れるのは riding の群が要らない O 2 つと C 2 つ（Cu の配位するカルボン酸）、`TWIN`、`BASF 0.2` | 双晶なしの対照が外れる項目に加えて外れる項目は無い |
| CCDC 2333601（H を `.fab` に入れた入力）、`TWIN`、`BASF 0.05`、shelxl の収束した構造から 10 サイクル | 合う（基準外 5 以下） |
| CCDC 2506278、同 | 基準外は wR2・GooF・Restrained GooF の 3 項目以内で、どれも表示の最後の桁 1〜2 つ分（試験の許容は wR2 2e-4、GooF 2e-3）。**ABIN なしの A の 2506278 と同じ項目**。C の段の最後に、もう一度通して確かめた |

L.S. 1 の BASF の最初の歩幅（shelxl 0.28、takanawa 0.31。0.2 から x = 0.3 のデータ）は、**ABIN なしの反転双晶でも同じに食い違う**（収束していない道。§2 は比べない: D-41）。L.S. 6 以上で一致するので、試験は L.S. 6 と 10 で行う。

## C. EXTI と、restraint・AFIX・自由変数の占有率、反転双晶の組

これまで EXTI の入力は、SAME・SUMP・EXYZ、AFIX と HFIX の一部（93、AFIX 13 と 33・83・147・163 の併用ほか）、占有率の自由変数（PART と `21` など）、`FMAP 2` に数字が付く形を、計算せずに止めていた（`policy._check_correction`）。EXTI と反転双晶（BASF を精密化）の組は、さらに DFIX・DANG・SADI・FLAT・DELU・SIMU・RIGU・ISOR・AFIX・HFIX・EADP・FMAP・PART・DAMP・SUMP も止めていた。

### 変えたこと（`policy`）

- HKLF 4 のデータでは、EXTI は通常の経路と同じ入力を受け付ける: **SAME・SUMP・EXYZ**、**AFIX と HFIX の全部**（93 と、AFIX 13 と 33・83・147・163 の併用を含む。通常の検査 `_check_afix` とモデルの組み立てに任せる）、**占有率の自由変数**（PART、FVAR の複数、SUMP の項）、`FMAP 2` に付く数字（axis と nl。格子は自動で、警告は EXTI なしと同じ）。HKLF 5 のデータは、これまで比べた形のまま（`_check_hklf5`）。
- 止めたまま: XNPD、CGLS、座標と U の自由変数（`10.xxx` の一部だけ固定の U と座標、`21` など U や座標に付く自由変数。線形変換の経路。EXTI の .lst の行と su は通常の正規行列から作られるため）、`FMAP 3` ほか。
- EXTI と反転双晶（BASF を精密化）は、双晶なしの EXTI が受け付ける入力を全部受け付ける。**BASF が固定（`TWIN` だけ）のときは、これまでどおり止める**（「TWIN with EXTI and fixed fractions」）。一般の双晶と EXTI の組は、BASF だけの形のまま。

### 比べ方

データに extinction を入れる（`sponge_inputs.extinguished_hkl`、`extinction_x_for`: 強い反射（99.5 パーセンタイル）で乗数の項 q − 1 が 0.5、Fo² が 0.8 倍ほど）。EXTI が 0 のままだと、重みも導関数も差の出ようが無い。対照は、同じデータで EXTI を除いた入力。shelxl の収束した構造から 10 サイクル。

### 比べ合わせの結果

| 入力 | 結果 |
|---|---|
| COD 4 つ（2243994、1571068、2244034、2244206。結合から作った DFIX・DANG・SADI・SIMU・DELU・RIGU・ISOR・FLAT・CHIV・EADP と、2243994 の HFIX 13・147・137・43・23 の併用、AFIX 163・33 のあるもの）+ EXTI | EXTI とその su、R1、wR2、GooF、パラメータ、restraint の数が shelxl と合う。EXTI を除いた対照より多く外れる項目は無い。 |
| 同 + `TWIN`、`BASF 0.2`（0.02 から。データは双晶でない） | BASF とその su、EXTI とその su が合う。双晶なしの対照より外れる項目は増えない。 |
| 合成 P2₁2₁2₁（EXYZ と EADP の混合席、同 + SADI・SIMU・ISOR、乱れ + SUMP、restraint の 8 本、HFIX 43・23）+ EXTI | どれも基準外 0 |
| COD 2244206 の原子 1 つを 2 つに割った（PART 1・2、占有率 FVAR 2・3）+ `SUMP` + EXTI | 基準外 0（FVAR 3 の su も合う） |
| 6 原子の SAME（`SAME C1 > C3`）+ DFIX + DANG + EXTI | 基準外 0 |
| 合成 P1 の riding 10 種（HFIX 13・23・33・43・93・163・83（O と S）・N33・N43）+ EXTI | EXTI を除いた対照より外れる項目は増えない（S の su の印字の桁 1 つの差 6e-6 は対照も同じ） |
| 同、実際の反転双晶（x = 0.3）と EXTI、BASF と EXTI を同時に精密化 | 合う |
| 反転双晶と EXTI と ABIN の組（合成。L.S. 8、LIST 4） | 合う |
| **CCDC 2333601**（SAME・SADI・DFIX・DANG・FLAT・SIMU・RIGU・ISOR、占有率の自由変数と PART、AFIX 13・23・43）+ EXTI（データに extinction を入れた。`exti_hkl`）、shelxl の収束した構造から 10 サイクル | 2968 項目のうち基準外 0。EXTI と占有率の自由変数とその su、R1、wR2、GooF も合う（EXTI の値は 0 でなく、su の 5 倍より大きい） |
| **CCDC 2506278**（RESI のクラス、AFIX 6・7 の水、SIMU・RIGU・ISOR）+ EXTI、同じ | 4354 項目のうち 3 項目が基準外: wR2 が表示の最後の桁 1 つ分、riding の H の位置 2 つが 0.0012 Å。**A で見つけた EXTI なしの差と同じ項目**。EXTI とその su は合う |
| CCDC 2333601 + EXTI + `TWIN` + `BASF 0.05`（60 サイクルの収束した構造から、比べは 30 サイクル） | 基準外 0。BASF とその su、EXTI とその su が合う。**収束した所から比べる**: 40 サイクルのあとの 10 サイクルでは、まだ収束していなくて、riding の H の位置が 0.001〜0.0035 Å、su が数 % 外れた（A と同じ、BASF が平らな方向に収束する入力の、途中の状態の差。§2 は比べない: D-41） |

### 分かったこと、残る差

- 通常の経路の restraint・拘束・自由変数の列と EXTI の鎖（行に (m + m³)/2 を掛け、EXTI の列を足す。`native_rows.Correction`）は、そのまま組み合わさる。policy が止めていたのは、比べていなかっただけだった。
- **異常に大きな extinction** では差が出た。COD 2243994 に x = 1.0 の extinction を入れたデータ（EXTI が 1.5 まで行き、shelxl が `unusual EXTI or SWAT parameter` と警告する）では、EXTI の su が 1.7 %（0.0286 と 0.0290）ずれた。合成 P1（15 万反射）に x = 0.2 の extinction と実際の反転双晶（x = 0.3）を入れ、EXTI と BASF を同時に精密化した入力では、wR2 が表示の 1 桁（0.2942 と 0.2943。相対 3e-4）ずれた。強い反射の Fo² が 0.8 倍ほどになる extinction（`extinction_x_for` の既定。実際の結晶にある程度）では、どちらも合う。大きさだけ記録して、調べていない。
- 2506278 は、wR2 と GooF が表示の 1〜2 桁ずれる（A で見つけた差。EXTI があっても、ABIN と双晶があっても同じ項目）。

### 止めたまま（C）

- XNPD、CGLS、`FMAP 3`、座標と U の自由変数（`10.xxx` の一部だけ固定の座標・U を含む）と EXTI の組。SWAT は変えていない（EXTI だけが広がった）。
- HKLF 5 のデータの EXTI は、これまで比べた形のまま（`_check_hklf5`）。
- 反転双晶で BASF が固定（`TWIN` だけ）のときの EXTI。一般の双晶と EXTI の組は BASF だけの形のまま。
- ABIN と一般の双晶、ABIN と HKLF 5、対称心が原点に無い群の ABIN、C++ のカーネルが無いときの ABIN と双晶（B）。

### spec の変更案（B、C）

- §5 の ABIN の行: 「Centrosymmetric (LATT > 0)」を外し、「Accepted: `ABIN`/`ABIN 1` for any space group whose centre of symmetry, if any, is at the origin; HKLF 4 with no TWIN or with the inversion twin (TWIN with BASF 1 or none). Errors: a centrosymmetric group with the centre away from the origin (I4(1)/a :1, P4/n :1), HKLF 5, TWIN other than the inversion twin」に。「Errors」の「LATT < 0」「TWIN, BASF」を外す。
- §8 と §9.4 の F0 の文: 「When there is ABIN, F0 of the difference Fourier is F0 + A (B is dropped)」に「for a space group with a centre of symmetry; F0 + A + iB for one without」を足す。LIST 6 の Fc と位相も同じ。ABIN と反転双晶のときの第 2 の成分（指数 −h）の F には −h の A + iB が足される（`.fab` の線 1 本は、その指数に A + iB、Friedel の反対の指数にその共役を与える。対の両方に線があれば後ろの線が効く）。（2026-12-23 の注: f″ が部分にあるときは −h の値でなく h の A + iB の共役。上の 72 行めの注）
- §9 の .fcf の `_shelx_F_calc_maximum`: 「the inversion twin's is the square root of the largest mixed intensity, as the general twin's」。
- §5 の EXTI の行: 「Free variables, SUMP, SAME, XNPD, EXYZ, CGLS, partly fixed aniso U, the combined use of AFIX and HFIX 13 with 33, 83, 147 and 163」を、HKLF 4 のデータでは 「XNPD, CGLS, free variables of coordinates and U, partly fixed aniso U and coordinates」に変える（SAME、SUMP、EXYZ、占有率の自由変数、通常の経路が受け付ける AFIX と HFIX の全部（93 を含む。AFIX 13 と 33・83・147・163 の併用も）、`FMAP 2 axis nl` を受け付ける）。HKLF 5 の文は変えない。
- §5 の EXTI の行の、双晶との組の文: 「the combination with an inversion twin ... is accepted only for the form that refines BASF」はそのまま。反転双晶と EXTI（BASF を精密化）は、双晶なしの EXTI が受け付ける入力を全部受け付ける。§5 の TWIN, BASF の行の「Errors」の「combinations with ... EXYZ, SAME, CHIV」は、一般の双晶だけにかかる文に直す（A の案と同じ）。
- 決めてほしいこと: 異常に大きな extinction（EXTI が 1 を超え、shelxl が `unusual EXTI or SWAT parameter` と警告する）では EXTI の su が 1〜2 % ずれる（上の「分かったこと」）。結晶にある程度の extinction では合う。このままでよいか。

## D. 乱れたゲストの AFIX 66 の環と TWIN・BASF・EXTI・ABIN（2 回目のレビュー、2026-12-13）

AFIX 66 の制限（issue #6）と TWIN などの制限（issue #5）を別々に外したので、両方を使う入力は比べていなかった。合成の P2₁2₁2₁（2 残基・PART 1 と 2・自由変数の占有率・異方性の AFIX 66 の環 2 つ・環の間の riding H と CH3、SAME・SIMU・RIGU・DELU・ISOR・EADP、Zn 2 原子、溶媒 4 原子、双晶 0.3 のデータ）で、次の 4 つを shelxl と比べた。

| 足した命令 | 結果 |
|---|---|
| TWIN + BASF | BASF・占有率の FVAR とその su が合う。環の座標の差は、足さないときの幅（2 Å 離れた 2 つの環、0.0008 Å）の内 |
| TWIN + BASF + EXTI（データに消衰を入れた） | 同じ。EXTI とその su も合う |
| TWIN + BASF + ABIN（溶媒 4 原子を `.fab` へ） | 同じ |
| TWIN + BASF + EXTI + ABIN | 同じ |

`TWIN` だけ（BASF なし）と ABIN の組も、P2₁2₁2₁ と P2₁ で比べて合った。`LATT -1` と `SYMM -X,-Y,-Z` で対称心を書いた構造の ABIN は比べていないので、止める。
