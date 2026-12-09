# 自由変数で結んだ占有率が入れ替わる（iotbx.shelx ＋ smtbx のバグ）

## 症状

同じ自由変数を `21.0`（fv）と `-21.0`（1−fv）で 3 原子以上に使うと、3 原子目以降の占有率が fv と 1−fv で入れ替わる。以前の試作（CCDC 2246426）では、そのまま使うと初期の R1 が大きく跳ねた。

## 原因

1. `iotbx.shelx.parsers.atom_parser.process_occupancies_depending_on_free_variable` は、同じ自由変数を使う原子を、出てきた順に隣どうしのペア (i0,i1), (i1,i2), … で `occupancy_pair_affine_constraint` にする。
2. `smtbx.refinement.constraints.occupancy.occupancy_pair_affine_constraint.add_to` は、従属側 i1 の占有率パラメータを作ったあと、`reparametrisation.shared_occupancies[i1] = occ0` と、**基準側 i0 の独立パラメータ**を登録する。
3. 次のペア (i1,i2) で `add_new_occupancy_parameter(i1)` を呼ぶと、`shared_occupancies` から i0 のパラメータ（値は fv）が返る。ところがペアの一次式は occ(i1)（値は 1−fv）を前提に作られているので、i2 の占有率は `1 − fv` になる（本来は fv）。

`tests/unit/test_build.py::test_iotbx_occupancy_chain_swaps_occupancies` で再現できる（O3=fv, O4=1−fv, O5=fv のはずが O5=1−fv）。

## 版

- cctbx-base 2026.9 で再現する。
- GitHub の master（2026-10-10 時点、f72df81cc5）でも、`occupancy.py`、`parsers.py`、`builders_depending_on_smtbx.py` は 2026.9 と同一。`occupancy.py` は 2019 年から変わっていない。
- GitHub の issue を「occupancy_pair_affine_constraint」「shared_occupancies」などで検索したが、報告は見つからなかった（2026-10-11）。

## 回避策（takanawa で実施）

`takanawa.shelx.build._free_variable_links`: 自由変数ごとに `+fv` の原子を 1 つ基準に選び（無ければ最初の原子）、他の原子はすべてその基準と直接 `occupancy_pair_affine_constraint` で結ぶ。基準原子は従属にならないので、`shared_occupancies` を経由しても正しい独立パラメータが返る。FVAR の値は基準原子の占有率から `occ/a − b` で求める。

## upstream への報告案

- 直し方の候補 A: `occupancy_pair_affine_constraint.add_to` で `shared_occupancies[i1] = param`（i1 自身の従属パラメータ）にする。
- 直し方の候補 B: iotbx の parser 側で、ペアを数珠つなぎにせず、基準原子と他の各原子のペアにする（takanawa の回避策と同じ）。
- 同じ書き方（`shared_occupancies[...] = 独立パラメータ`）が `dependent_occupancy.add_to` にもあるので、そちらも確認が要る。
- 報告に使う最小の再現例は `tests/unit/test_build.py` の RES。
