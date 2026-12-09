# 一次 constraint と自由変数を使う U

2026-11-03。20-0a は探索を打ち切った。以下は観察と実装の記録で、仕様の変更を意味しない。

## 実データの集計

COD の 2023000 番台を順に取得し、`_shelx_res_file` と `_shelx_hkl_file` の両方を持ち、パーサーで読めた 23 CIF について、各対象を使う構造数を数えた。EADP 1、AFIX 66 1。自由変数の U iso、U aniso、座標、部分固定の Uij・座標、EXYZ、SPEC、FRAG、MOVE、AFIX m=12、AFIX 69 およびその他の対象の fitting 形はいずれも 0。この少数の途中集計は出現率を意味しない。取得エラー・未取得の番号がある。調整外として 2023004（EADP）と 2023025（AFIX 66）を保存した。自由変数 U と部分固定 Uij の実例はまだ無い。

追加の探索で 2020000（EADP、2015 年）も確保した。最初に読めた 2020000〜2020002 の 3 CIF では EADP 1、その他の対象は 0。これは前の 23 CIF とは別の途中集計であり、取得年の対象を 2019〜2024 年に限った集合ではない。

## SHELXL の追加観察

合成 P-1、C 6 原子、FVAR 2 を使用。`scripts/dev/probe_linear_negative.py`、`out/linear-constraints/negative/`。SHELXL 2025/1、-t1、2g、逐次。調整用の観察であり、収束後の比較ではない。DAMP limse を極小にし L.S. 0 と 1 を比べた。

`-21.0` と FVAR 2 = 0.04 の iso と aniso は、ともに U = 0.96、L.S. 1 の FVAR esd 9.99999、対応 U の su 0。大きい U により散乱感度が小さいためではないかという仮説を、FVAR 2 = 0.96、U = 0.04 にして検討したところ、iso と aniso とも同じ FVAR esd 9.99999、U の su 0 だった。この仮説だけでは説明できず、原因は未解明。対照 `21.0`、FVAR 2 = 0.04 の L.S. 1 では iso の FVAR esd 0.00034、aniso は 0.00078。ここでの値は特定の合成反射と極小 shift に限る。新しい実行は 12 回。

## 一次変換の追加検討

`scripts/dev/probe_linear_forms.py` は合成 P-1 で `20.5`、`-30.5`、固定 U11、iso を L.S. 0 と極小 shift の L.S. 1 で観察した（10 回、`out/linear-constraints/forms/`）。たとえば FVAR 2 = 0.04 の aniso `20.5` は U11 = 0.02000、L.S. 1 の FVAR 2 esd = 0.00126、U11 su = 0.00063。FVAR 3 = 0.08 の `-30.5` は U11 = 0.46000、FVAR 3 esd = 9.99999、U11 su = 0。ほかの入力へ一般化する前の観察である。

追加の収束比較では `-21.0` の FVAR 2 = 0.96（U11 = 0.04）と、`-30.5` の FVAR 3 = 0.92（U11 = 0.04）は、単独使用の場合、40 サイクル後も FVAR と U11 が初期値のまま、FVAR esd は 9.99999、U11 su は 0 だった。正の符号と同じ一次式で自由に精密化すると、値と統計量が合わない。単独の負符号については固定して扱う試作に変更した。負符号の FVAR を占有率、正符号の U、restraint と共用する場合は未確認であり、エラーを残す。原因そのものは未解明。

`scripts/dev/probe_linear_reparam.py` で、実際の smtbx reparametrisation の Jacobian を用いて縮約した正規方程式を解き、元の次元に戻した shift を `apply_shifts` に渡した。FVAR 2 の 0.04 → 0.04733759456 に対して U11 は 0.02 → 0.02366879728 となり、この実験では式の残差は 0。C++ の拡張を使わずに基本の接続は可能だった。

同じ `21.0` aniso の合成入力で L.S. 1 の DAMP を 0、1000、また limse を 0.01 として観察した（`out/linear-constraints/damping-probes.log`）。shelxl の FVAR 2 は初期 0.04 からそれぞれ 0.03118、0.03467、0.03999 となり、FVAR の shift/esd は -11.250、-11.250、-0.008 と表示された。OSF を含む Mean shift/esd の最大はこの例では OSF、Max. dU は C1 と表示された。FVAR 自体が shift 制限の対象となることを示すが、この 3 実験だけで一般の制限規則は確定しない。takanawa の途中サイクルの FVAR と su は同じではなく、収束前の差として記録する。

調整用の正符号 `21.0` aniso の収束比較は 103 項目比較、基準外 0（su の印字精度不足 18）。半係数 `20.5` も 103 項目比較、基準外 0。比較器は符号化された U の値と su も別に点検している。P-1 の合成構造で、単独の負符号、固定 U11、iso、同じ FVAR を使う Uij 2 欄、占有率との共用、SUMP、DELU も収束後に基準内だった。

AFIX 137 の既存合成入力で親 C3 の U11 を FVAR につなぐ比較では、FVAR 2（別の占有率）の su が shelxl 0.01577、takanawa 0.015937 で 1% の基準をわずかに外れた。同じ入力から C3 の U の FVAR だけを外した対照でも同じ差が出る。また両入力とも L.S. 0 の R1(all)、GooF、Restrained GooF が基準外だった。これは新しい変換の有無とは独立した既存入力の差であり、合格には数えない。親 U に依存する H は、AFIX 137 を使わない別の合成例で L.S. 0 と収束後に基準内だった。

入力は `out/linear-constraints/comparison-riding_control/takanawa/cmp.ins` と同じディレクトリの `cmp.hkl`（L.S. 0 は `comparison-riding_control_ls0/takanawa/`）。main の src で対照を再実行しても、収束後の FVAR 2 su と L.S. 0 の R1(all)、GooF、Restrained GooF は同じ差だった（`out/linear-constraints/main-afix.log`）。main の比較器は L.S. 0 の原子表を読めず原子数も不合格にするが、上記の統計量は比較できている。
この入力の差自体は `tests/shelxl/` の KNOWN に登録されていない。`test_ls0.py` の KNOWN は別の FVAR 0.5 の R1(all) のみで、`findings/ls0-and-sigma0.md` と spec I-25 には FVAR 1 の L.S. 0 の統計量の一般的な既知差があるが、この入力の原因と断定はできない。

調整外には、結晶系を P-1 から単斜晶 P2(1)/c に替え、反射の乱数 seed を 149、係数を 0.75 にした別の合成入力を使った。aniso、iso、固定 Uij について L.S. 0 と収束後の 6 比較が基準内。全 Uij を一つの FVAR に係数を変えて結ぶ合成例も L.S. 0 と収束後に基準内だった。`tests/shelxl/test_linear_u_shelxl.py` は出力の値・su・統計量・パラメータ数に加え、符号化された U の値、su と .res のコード、収束時の shift を確認する。L.S. 0 に su 表が無いことに対応して、比較器は値の表示桁を比較する。

共分散の DAMP は main と同じく restraint のある入力だけに入れる。restraint の無い `basic_damp1000conv` では、収束後も shelxl の FVAR 2 su 0.00040 に対し 0.000665 と基準外（表示精度を含めても外れる）。coded U の場合だけ DAMP を入れる試行では 0.000415 に縮んだが依然基準外であり、極性空間群の原点方向で差が増える I-22 と同じ種類の未解決差として残す。既定 DAMP で戻した後の `basic`・`half` は各 105 項目中基準外 0、調整外の `heldout` は収束後 105・L.S. 0 は 73 項目中基準外 0、`heldout_iso` と `heldout_fixed` の収束後も基準外 0。

coded U の無い入力で main とブランチの .res・.lst をバイト比較した。既存の `riding_control` とその L.S. 0、DFIX 追加、DAMP 0、AFIX 137 の H を除いた計 5 入力（`out/linear-constraints/bytes/`）で、作成・開始・終了の日時と経過時間の行を除けば 10 ファイルすべて一致した。restraint の有無、riding H、占有率の FVAR と DAMP の行を含む。

## 設計

`linear_constraints.LinearTransform` と U の欄から作る一次条件を使う。smtbx の独立変数から U* と CIF の Uij への Jacobian を作り、従属欄を消去した変換を構成する。データ、restraint、原点固定を含めた正規方程式と右辺を縮約し、独立変数に DAMP と shift の上限をかけて解き、smtbx の次元に戻して適用する。共分散も同じ変換で戻し、占有率と共有する FVAR は従来の reparametrisation につなぐ。U を通じてのみ使う FVAR は scalar を追加する。

符号化した欄は .res にコードを残す。shift の名前は維持した FVAR の名前を使う。特殊位置の coded U、未検証の負符号 FVAR の共用、精密化しない AFIX 原子の coded U はエラー。座標の FVAR・部分固定、EADP、EXYZ はこれまでどおりエラー。

## レビュー後の上限・下限と比較の修正

合成 P-1 の C1 U11 = `21.0` で SHELXL 2025/1 を 9 回実行した（`out/linear-constraints/review-probe.log`、`review-bounds.log`）。DAMP 0 0 の 1 サイクルで FVAR 2 を 0.04、−0.02、2.2、−0.45 とし、XNPD .06 または既定の境界を与えたとき、原子表の U11 はそれぞれ FVAR の値のままだった。通常 shift の XNPD .06 でも FVAR と U11 は 0.03118、負の初期値でも両方 −0.01300。固定 U11 = `9.99` は −0.01 のままだった。この限定した観察だけでは、非対角を含む NPD の持ち上げや、複数の coded 欄と上限・下限の組の一般則を確定できない。

takanawa は上限・下限または主値の持ち上げが FVAR の U 欄を変更するとき、原子・サイクル・欄を示してエラーで止める。固定 Uij は制限後も元の欄の値を保持する。計算のオーバーフロー防止用の安全な U と保存する U が異なる場合は、従来の補正を用いる。U と精密化しない占有率が FVAR を共有する形も未検証としてエラーにする。shift の上限に使う比は従来どおりとし、表示の比には restraint の有無によらず表示用 su の補正を使う。

通常の比較器で coded U の値・su・.res のコードも比較する。原子表の値を 0.1 変える単体試験を加えた。保存済み SHELXL 出力との basic、half、negative、fixed、shared_occ、sump、heldout、heldout_iso、heldout_fixed、heldout_ls0 の 10 比較は基準外 0。coded U の無い 5 入力で .res と .lst を main と比較し、日時と経過時間を除く 10 ファイルは一致した。

## spec の文案

オーケストレーター向けの案（まだ仕様ではない）:

- §5: 一般位置の iso/aniso U の自由変数と部分固定 Uij を受け付ける。特殊位置の coded U、負符号 U の FVAR を占有率・正符号 U・restraint と共用する形、coded U を持つ精密化しない AFIX 原子は未検証としてエラー。
- §5: U と精密化しない占有率の FVAR 共用、および上限・下限や主値の持ち上げが FVAR の U 欄を変更する場合は未検証としてエラー。固定 Uij の欄は境界処理で動かさない。
- §6.1: U のコードと FVAR を .res に保持し、独立変数への一次変換を正規方程式と共分散に適用する。観測した単独の負符号 U は FVAR と U の値を固定し、U の su は 0、未使用 FVAR の esd は 9.99999 とする。
- §13.2 I-22: restraint の無い coded U でも大きい DAMP の収束後の su に基準外の差がある。共分散への DAMP は従来どおり restraint のある入力に限り、原点方向の扱いを含めて今後の課題とする。
- §13.1: D-88 の段階 3 の一覧から、上記の一般位置の U と部分固定 Uij を実装済みにする。特殊位置および未確認の競合は後続の作業に残す。AFIX 137 対照で出る既存の L.S. 0 統計量と FVAR su の差は合格に数えない。
