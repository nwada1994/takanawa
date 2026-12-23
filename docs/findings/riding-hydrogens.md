# riding H

## 温度による X–H 距離

- smtbx の `hydrogens.ideal_bond_length` は、TEMP が −20 °C 未満で +0.01 Å、−70 °C 未満で +0.02 Å 伸ばす（芳香族 C–H は室温 0.93 → 低温 0.95）。
- ところが `smtbx.refinement.model.least_squares()` は `constraints.reparametrisation(...)` に温度を渡さないので、既定の 20 °C になる。
- takanawa は `reparametrisation(..., temperature=TEMP)` と明示的に渡す（`takanawa.refine.Refinement`）。

## AFIX 93（末端の =CH2）の面の決め方

- マニュアル（m=9）: H は「X の最も近い置換基」を含む面に置く。
- smtbx の `terminal_planar_xh2_sites` は、X の置換基のうち結合表で**最初に見つかったもの**を使う。さらに、X が対称操作で生成された原子のときに、その操作を置換基の操作に合成していない（`ops_k[0]` だけを使う）。
- CCDC 2333601 では 2 つの原子で SHELXL と別の置換基が選ばれ、2 個の H が入れ替わったうえに位置がずれた。
- takanawa は `terminal_planar_xh2_sites_nearest_substituent` で、最も近い置換基を対称操作を合成したうえで選ぶ。builder の `make_geometrical_constraint_type` を差し替えて使う。直したあとはずれが 0.0001 Å 以下になった。
- 一番近い置換基が P と X の一直線に近いとき（余弦 0.995 と 0.999）、X が特殊位置で親の写しが X の置換基になるとき、X が親の対称の写しのときは、shelxl は別の置換基を選ぶか止まる。takanawa は `orientation.orient` の 1 つの関数でそれに合わせる（`cif-inputs.md` 2.1.4）。座標の無い CH3 と OH の止まりは n = 0、1、2、7、8 でも n = 3 と同じ（shelxl が先に n = 3 の群として置く）。

## CH2・CH3 の H の順番

ブリーフの記録どおり、AFIX 23/137 などでは、smtbx が置く H の順番（どのラベルにどの位置か）が SHELXL と違うことがある（位置の集合は同じ）。精密化前の時点で、2333601 では AFIX 23 の 16 原子、2506278 では AFIX 23 の 30 原子と AFIX 137 の 4 原子が入れ替わっていた。

takanawa は、モデルを作るときに理想位置を一度計算し、各基の H を「入力の座標に最も近い理想位置」に割り当て直す（`takanawa.shelx.model.align_riding_hydrogen_order`）。SHELXL の .res から始める限り SHELXL と同じ割り当てになり、上の 2 件では原子の順番どおりに比べて 0.01 Å を超える H はなくなった。H の座標がすべて 0 の基（SHELXL では「生成せよ」の意味）は並べ替えない。

## U = −T（riding の U）は精密化しない

- マニュアル（原子の命令）: U を −T と書くと、「直前の原子の Ueq の T 倍に固定され、独立には精密化されず、最小二乗の各サイクルの後に更新される」。NEUT の説明には「NEUT のときは、（NEUT でないときと違い）両方の原子が微分の計算に寄与する」とある。つまり NEUT でなければ、H の U は親原子の Uij の微分に寄与しない。
- smtbx の `u_iso_proportional_to_pivot_u_eq` は本物の constraint で、H の散乱による微分が親原子の Uij に連鎖で入る。そのため、目的関数の停留点が SHELXL とわずかに違う。
- 確かめ方: restraint のかかった原子をすべて固定し、restraint を外して残りを精密化した（`takanawa regress --fix-restrained`）。SHELXL の最終モデルでは、restraint と関係のないパラメータについてデータの項の勾配が 0 なので、目的関数が同じなら 1 サイクル目の shift/su は 0 に近いはず。CCDC 2333601 では、smtbx の constraint のままだと最大 shift/su が大きく（riding の U の親原子の Uij と H の Uiso ばかり）、SHELXL のやり方にすると 0 に近い値に収まった。
- takanawa の `Refinement` は、riding の U を固定値にし、各サイクルの前に T × Ueq に更新する。smtbx の固定パラメータは作るときに原子の値を写し取り、あとから書き換えられないので、smtbx の reparametrisation と最小二乗のオブジェクトは毎サイクル作り直す（`riding_u="smtbx"` で以前の扱いに戻せる）。

## 特殊位置の近くの riding H

`docs/findings/special-positions.md` を参照。
