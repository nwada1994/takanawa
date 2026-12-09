# 段階 3 の前の constraint の調査（20-0）

2026-11-03、stage3/constraints-survey。観測と設計・分割の案であり、仕様の決定ではない。製品、spec、plan、decisions は変更しない。受け入れ基準は spec §2 のまま。

## 結論と調べの限界

| 対象 | 状態 | 結論・限界 |
|---|---|---|
| 実データ | 37 CIF と同じ CCDC の .res 2 本 | 対象の自由変数座標/U、部分固定、EADP、EXYZ、SPEC、FRAG、MOVE、形 fitting は 0。調整外の実例をこの集合だけでは用意できない |
| 一次 constraint | 合成の初期状態 | FVAR、共有、部分固定で独立変数数が変わり、su は従属変数にも出る。収束した値の比較は未実施 |
| 特殊位置 I-8/I-16 | 代表位置は一部一致 | 5 結晶系の独立成分数は smtbx と整合。ただし入力 U に別の constraint があると通常の site symmetry を一律に掛ける案は破綻する。境界と riding H の一般則は未解決 |
| AFIX/FRAG/MOVE | 合成例 | 66/69 と 176 は形を当てはめる。123/127、33、130–132/137、MOVE も観測。su・収束・他の形は未完 |
| 設計 | 案 | smtbx の既存 Jacobian と追加の一次変換を合成し、データ、restraint、更新、共分散を同じ独立変数にする。競合の解決は追加観測が必要 |
| 持ち主の決定 | 2026-11-03 | 座標、形 fitting、MOVE の対象と H の扱いを下記に反映 |

検証の多くは L.S. 1、極小の shift 上限で初期値に近い状態を観測したもの。最終収束の一致や一般の組合せの正しさを証明しない。UNIT 警告のある合成入力、行列が特異で止まった入力はその旨を記す。既存の結果は out/constraints-survey/ にあり git 外。SHELXL バイナリの解析・コード流用・内部数表の抽出はしていない。

## 再現と実行数

worktree のルートで実行する。個々のスクリプトは末尾にケース名を渡せる。省略すると全部再実行するので注意。再利用フラグや入力ハッシュの照合は無く、旧出力の内容とログを直接読んだ。

```sh
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_inventory.py
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_cases.py u_fv_p2
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_special.py spec_040_inner
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_symmetry.py trig
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_afix.py hex_66
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_interactions.py eadp_parent
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_constraints_special_fvar.py axis_u23_fv
```

SHELXL 2025/1、takanawa.dev.shelxl.run の二つの鍵のいずれかを使い、自作業では逐次、-t1、mem=2g。各ケースの t.ins、t.hkl、t.lst、t.res、stdout.txt、summary.json とカテゴリのログを参照。エラーを出す SHELXL も returncode 0 のことがあるので終了コードだけで正常と判定しない。special-fvar は中断されていたため 4 ケースを再実行した。

前作業者のログに残る実行と残存ケース、それに今回の再実行を合わせ少なくとも約 69 回。途中で上書きされた出力・中断の履歴が完全ではなく、正確な総数は確認できない。150 回を超えたという証拠はないが、正確な上限検証ではない。

## 実データの集計

_shelx_res_file を持つ COD 35 CIF と CCDC 2 CIF、別に同じ CCDC の .res 2 本を調査。HKLF 前を読み、命令は行数、AFIX は群数、座標/U の FVAR は欄数と原子数で数える。下の CIF 計は同一構造の .res を二重計上しない。CCDC の中身は転載しない。

| AFIX mn | CIF の群数 / 構造数 |
|---|---:|
| 43 | 301 / 24 |
| 23 | 115 / 23 |
| 33 | 24 / 5 |
| 137 | 49 / 19 |
| 13 | 32 / 13 |
| 3 | 6 / 4 |
| 163 | 4 / 1 |
| 147 | 7 / 4 |
| 93 | 4 / 3 |
| 7 | 5 / 1 |
| 6 | 1 / 1 |

33 と 137 は集計上すべて座標がある群。ただし通常の 33/137 と、30–32/130–132 の D-58 エラーを混同しない。FVAR 座標・iso U・aniso U の各欄と原子、部分固定座標/Uij、EADP/EXYZ の命令・指定原子・iso/aniso 混在、SPEC、FRAG/FEND、MOVE はいずれも CIF 37 本で 0。AFIX m=12、m=5/6/7/10/11 の n=6/9、m>16 も 0。対象の policy エラーは 37 CIF と 2 .res とも 0 件。全 39 入力には ACTA があり policy 全体では全件拒否される。ACTA を除去した後の全種類の実行可能性を調べた数ではない。

部分固定は、固定の欄が 1 つ以上あり全欄ではない原子を数える。集計条件を修正して再実行した結果も、39 入力で読取失敗 0、段階 3 対象の policy エラー 0、部分固定座標/Uij は 0 で、上記の結論は変わらない。

この集計は insfile と policy の解釈に依存する小さな便宜的集合で、一般の出現率を示さない。0 はこの集合に例が無い意味。EADP/EXYZ の名前集計は単純な名前照合で、範囲や残基展開の一般的な集計器ではない。

## 合成入力での観測

### EADP、EXYZ、自由変数、部分固定

P-1、C 6 個の aniso、追加 FVAR 2 = 0.04 の対照は 56 パラメータ（未使用 FVAR も含む）、restraint 0、GooF 0.771。各数は同じ対照に対するもの。

| ケース | 観測 |
|---|---|
| EADP C1 C2 | 6 Uij を共有し 50。iso 同士では独立 iso 2 個が 1 個になり、同じ iso 対照比で 1 減、45。C1/C2 の順を逆にしてもこの入力では原子順の C1 の初期 U が両方に入る。一般の選択規則は未検証 |
| EXYZ C1 C2、3 原子 | 共通座標にして 53、3 原子では 50。.res に命令を残し各原子に共通値を書く。順を逆にした 2 原子の例も C1 の座標から始まる |
| su | EADP の 2 原子に同じ Uij su、EXYZ の 2 原子に同じ座標 su を .lst に出す。部分固定の座標または Uij の su は 0。.res は数値・コードであり su 欄はない |
| restraint と EADP | DFIX 追加で 50 パラメータ、1 restraint、GooF 0.775 / Restrained GooF 0.802。constraint 自体は restraint に加算されない。一般の GooF 式の独立検証ではない |
| U11 の FVAR | 21.0 は 0.04、22.0 は 0.08、-21.0 は 0.96（この FVAR で）。それぞれ 55。spec §4.2 の定義では m = −2、p = −1 であり、負符号の式 p·(FVAR − 1) = (−1)(0.04 − 1) = 0.96。iso の 21.0 も 0.04。Uij 2 欄で同一 FVAR を使うと 54。座標と U の共用例も 54 |
| 部分固定 | 座標 x または U11 に 10 + 値を付けるとそれぞれ 55。固定コードは .res に残る |
| 入力エラー | EADP の iso/aniso 混在、存在しない原子、未定義 FVAR はエラー。EXYZ で親と riding H を同じ位置にする例も bad AFIX で停止。すべての組合せで同じ診断になるという意味ではない |

FVAR のコードと EADP/EXYZ の命令は .res へ保たれ、.lst の原子表は展開した数値を示す。u_iso_neg の U = 0.96000 と u_fv_neg の U11 = 0.96000 はどちらも su = 0.00000、両例の FVAR 2 の esd は 9.99999 と印字され、他のケースの単純な誤差伝播を一般化できない。原因は未解明で、両例を 20-1 で調べる。FVAR、NPD・U の上限と su の関係は未解決。入力順序、名前範囲、重複・矛盾、固定/FVAR と EADP/EXYZ の競合は追加検証する。

親 C3 と別の aniso 原子を EADP にした riding methyl の例は正常で 59 パラメータ。H 自身と aniso 親の EADP は iso/aniso 混在でエラー。共有親の U と H の riding U は依存関係を通して扱う必要がある。

### 特殊位置と SPEC（I-8、I-16）

| 代表位置 | SHELXL の座標 / Uij の独立数 | smtbx の数 | 例の式・sof |
|---|---:|---:|---|
| P2 の二回軸 | 1 / 4 | 1 / 4 | x=z=0、U23=U12=0、sof 1/2 |
| P222 原点 | 0 / 3 | 0 / 3 | U23=U13=U12=0、sof 1/4 |
| P3 軸 | 1 / 2 | 1 / 2 | U22=U11、U12=U11/2、U13=U23=0、sof 1/3 |
| P6 軸 | 1 / 2 | 1 / 2 | 同じ U の式、sof 1/6 |
| P23 原点 | 0 / 1 | 0 / 1 | 対角 3 個が等しく非対角 0、sof 1/12 |

SHELXL の .lst の式・数と cctbx の site/adp constraints の独立数を照合。smtbx による各成分の値・su・通常の収束結果の直接比較ではない。UNIT 警告はある。既存 special-sof.md にある固定 11 の特殊位置割合への補正は、任意の明示固定 sof の clamp ではない。

二回軸から 0.09 Å は SPEC .2 で軸へ移るが、0.10、0.11、0.15、0.21 Å は移らない。SPEC .4 で 0.15 Å は移り、0.21 Å は移らない。SPEC .05 で 0.10 Å は移らない。これはこの二回軸の例では「原子と対称等価な自分との距離 < del」と整合し、「軸までの距離 < del」とは異なる。境界の厳密な浮動小数規則、他の回転・鏡面と非直交セルは未確定。0.09 の実行は正規行列が特異で、初期投影の証拠に限る。従来 special-positions.md の 0.1–0.2 Å の疑問に対する限定的な答え。

重要な競合: P2 軸の C1 に U11 の FVAR、U23 の FVAR、または固定 U11 を与えると、.lst に入力 Uij constraint を少なくとも一部保持すると出る。通常の軸の U23=U12=0 の記述がある一方、原子表では非ゼロの U23/U12 が残った。axis_u23_fv では軸の式で 0 になる U23 が 0.04 のままで、NPD 警告も出る。どの成分まで入力が優先されるか、数値が実際にどの散乱計算に使われるかは未解決で、無条件に「site symmetry と入力 constraint の共通部分」と決めない。対して軸上 C1 と一般位置 C2 の EADP では、この例の両 U に軸のゼロ成分が伝わり 46 パラメータ。逆の原子順や別軸は未検証。

特殊位置近傍の riding H は既存 special-positions.md の CCDC の 1 例（二回軸の近く、固定の占有率が 1 未満）で、一般位置として記録されている。SPEC .2 の上記観測とは矛盾しない。ただし H 自身が軸上の例、特殊位置の親に結合する riding H と SPEC 値変更の系統比較は未実施。I-8/I-16 を全件解決したとはしない。

### AFIX、FRAG、MOVE

- 6 原子の AFIX 60 は 55、66 は 43、69 は 44。前者に対し座標 18 個を 6 個、7 個へ減らす形で、66/69 は入力から理想形へ動かす。m=5,7,10,11 の n=6/9 は policy 上同じ fitting 対象だが形や次数は未観測。
- FRAG 17 の 6 点と AFIX 170/176 はそれぞれ 55/43。176 は入力形を FRAG の形に当てはめる。1 点をゼロ座標にしてもこの例は 43 で終了するが、点対応不足・退化・鏡像・fit の重みは未確認。AFIX/FRAG 行は残る。su と収束後の比較は未確認。
- 結合環境を備えた AFIX 123 は 6 H、68 パラメータ、127 は 65。123 は隣接原子の配置が足りない場合 bad AFIX で止まる。異なる入力どうしの 68/65 の差を n の自由度差だけとは解釈しない。
- 座標を与えた H の 33 と 137 は初期の理想位置へ移った。30/31/32 は 77/68/77、130/131/132 は 73/64/73（それぞれ同一系列の例）。130 の .res は AFIX 行を除き、131/132 は残す。130–132 の H は 137 と同じ位置になった。最初の理想化と精密化の shift は極小の DAMP limse によりほぼ分けて見ているが、全幾何での同一性は未確認。riding H の su、名前順や特殊位置の例は別途必要。
- MOVE .1 .2 .3 は座標に平行移動を加え、MOVE .1 .2 .3 -1 はこの例で -x + (.1,.2,.3) となる。命令は .res から消え、56 パラメータのまま。対称操作、原点、異方性 U、固定/FVAR と組み合わせた変換、再読は未確認。

## 実装の設計案

normal_eqns.py は既に smtbx の jacobian_transpose_matching_grad_fc() を掛けた微分からブロックごとに設計行列・右辺と分離スケールの補正を作る。refine.py は各サイクルで reparametrisation を作り直し、native restraint と SUMP、原点固定、DAMP、shift 制限、最終共分散を扱う。shelx/build.py の構築と shelx/constraints.py の riding 部品が入力側。smtbx の reparametrisation は共有 site/U/occupancy を先に加える順序を要求し、重複 constraint には警告して後のものを加えない経路がある。警告を見落として黙って計算させない。

1. 原子の全座標・U・占有率と FVAR の符号、offset、係数を明示した中間表現を作る。入力コードと精密化値を分ける。既存の site symmetry、riding、占有率の自由変数、rigid group は対応する smtbx 部品を優先して使う。EADP/EXYZ も共有部品の適合性と衝突時の順序を検証し、無理に二重登録しない。
2. 部品のない独立変数上の一次条件を p = p0 + C q とし、既存 Jacobian の後ろに C を合成する。データの設計行だけでなく分離スケール補正の勾配、native restraint の行、SUMP/FVAR、原点固定にも同じ C を使う。別々に作られた行を見落とさない。Uij の表示座標系と cctbx の U* の基底変換も必要。
3. 正規方程式全体を Cᵀ N C、右辺 Cᵀ b に縮約して q で解く案もあるが、smtbx の solver、apply_shifts、行列サイズの前提を変更する必要がある。どちらにせよ Δp=CΔq を一度だけ適用し、FVAR と全従属値を同期して次サイクルを組み立てる。未使用 FVAR と OSF は現行の数え方を保つ。
4. 分散は独立変数の共分散 Vq を C Vq Cᵀ、さらに riding/site symmetry の Jacobian まで連鎖して戻す。固定は 0、同一共有成分は同じ su。Ueq の su に共分散項を含める。現行の restraint あり/なしで異なる DAMP 共分散経路、Friedel と自由度補正を保ち、su と GooF を spec §2 で試験する。
5. DAMP は縮約後の独立変数の対角へ適用する候補。変数の選び方で対角 damping と shift/su 上限が変わるため、変換前に damping してから縮約するのと同じとは限らない。SHELXL の FVAR 基底・順序を観測して決める。上限と U の床・上限、riding U の held 値更新を制約後にどう整合させるかも試験する。
6. 特殊位置＋入力 U の上記反例を先に扱う。単純な行列の積や共通部分に押し込まず、SHELXL の優先順位を再現できる場合だけ有効化し、未解決の競合は明示エラーを維持する案。共有 U が riding 親のとき、親の共有を先に作り、H の Ueq 微分まで繋ぐ。EXYZ と riding H は観測した拒否を維持し、一般の衝突表は追加調査する。

これは数値上の実装方針の候補であり、smtbx の共有・rigid 部品をそのまま使ったときの SHELXL との等価性は確認していない。製品への新規依存は想定しない。

## ステップの案

各ステップの受け入れは spec §2。合成入力を調整用と調整外に分け、実例がない対象は公開 COD の別候補を探す。現集合の 0 件を調整外の実例と称しない。各行で必要な出力・再読・エラー・su と restraint/riding 組合せを含める。

| 案 | 内容 | 依存 | 大きさ | 比較入力と調整外 |
|---|---|---|---|---|
| 20-0a | 調整に使わない実データを COD から収集。EADP、EXYZ、FVAR U・座標、部分固定、SPEC、AFIX 66/69、FRAG、MOVE、AFIX 12 を使う `_shelx_res_file` 付き CIF と hkl | 20-0、20-1 と並行可 | 小 | 対象ごとに調整外の検証用として確保。収集したデータの中身は findings に転載しない |
| 20-1 | 独立変数の一次変換、固定 Uij、FVAR U iso/aniso、共分散、DAMP、FVAR 数と SUMP。特殊位置の原子と FVAR・固定 U、EADP などの組はエラーに保つ | 20-0 | 大 | ±、係数 2、共有、固定、restraint を合成。負の U の iso/aniso の su と FVAR esd を調べる。調整外は 20-0a |
| 20-2 | 特殊位置 U と入力 constraint の優先順位の観測・競合エラーの解明 | 20-1 | 中 | P2 の FVAR U11/U23、固定、三方の別例。未調整の対称性を追加 |
| 21 | EADP/EXYZ、名前解決、共有 su と restraint・riding 親 | 20-1 | 大 | iso/aniso、2/3 原子、逆順、混在・競合、未調整の合成と別 COD |
| 22 | SPEC 判定、site symmetry、sof、特殊位置 H、I-8/I-16 | 20-2、21 | 大 | 5 結晶系と境界、特殊位置親/H。既存 COD/CCDC の通常特殊位置を調整外に使えるが対象 SPEC 実例なし |
| 23-1 | AFIX 12 の 6 H、配置・回転・su と競合 | 22 | 大 | 123/127 と幾何・対称性の別合成、公開実例を探索 |
| 23-2a | AFIX 66/69 の形 fitting | 22 | 大 | 66/69 と別形の合成、20-0a の調整外実例 |
| 23-2b | AFIX 5/7/10/11 の n=6/9、FRAG fit | 23-2a | 大 | 176 と別形・不足点・反転の合成、20-0a の調整外実例 |
| 23-3 | MOVE、座標/U・対称性の変換と .res 再読 | 22 | 中 | 正負符号、非直交セル、FVAR と ADP、未調整合成。公開実例を探索 |
| 24 | FVAR 座標、部分固定座標、共有や特殊位置との組合せ | 20-1、22 | 中〜大 | 一成分、符号、係数、FVAR U/sof 共用、未調整合成。公開実例を探索 |
| 25 | 黙って違う経路の点検、全 constraint・restraint・riding の組合せと差分試験 | 20–24 の採用範囲 | 大 | 生成器の seed を調整・検証で分離、数・su・統計・再読を含め §2 |

AFIX 30〜32・130〜132 はエラーのまま（持ち主の決定）。座標のある AFIX 33・137 の群は段階 1 の HFIX の現行の扱いを保ち、D-51 の既知の差とは分けて扱う。

出力作業と並走する場合、listing.py は constraint 後のパラメータ名、su、特殊位置の表示で、job.py は build/refine から書き戻し・エラー・統計の受け渡しで衝突しうる。write_res.py も FVAR コード・MOVE・AFIX と出力側双方が触る可能性がある。インターフェースを先に切り、変更ブランチを小さくし、マージ前に相互の再読と .lst を合わせる。

## 持ち主の決定

2026-11-03 の決定。仕様の更新はオーケストレーターが行う。

| 対象 | 決定 |
|---|---|
| FVAR 座標・部分固定座標 | 両方入れる |
| 形 fitting | AFIX m=5,6,7,10,11 の n=6/9 と FRAG をすべて目標に、66・69 から始める |
| MOVE | 段階 3 で入れる |
| 座標のある H の AFIX 30〜32・130〜132（D-58） | エラーのまま。段階 3 では入れない |
| 未確認の複合 constraint | 未確認の組み合わせはエラーを保ち、確かめたものから外す（D-13、decisions D58 の考え方。オーケストレーターの判断） |

## 未解決

主な残りは、特殊位置 U と入力 FVAR/固定の優先順位と散乱への影響、SPEC の一般の距離と H、EADP/EXYZ の競合・名前、FVAR の U 上限と su、rigid fitting の各形・欠損・su、MOVE の ADP/対称操作、収束後の spec §2 比較と調整外の実データ。各実装担当は対象ごとに仮説を 3 つ以内に区切って追加観測し、解けないものを記録する。
