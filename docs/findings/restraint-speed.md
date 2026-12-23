# restraint の計算を速くする（2026-12-23、issue #10、D-157）

持ち主の目標（D-157）: 1 サイクルのうち restraint の部分（正規行列への足し込み、値と微分、はじめの組み立て）を、計算する物を変えずに速くする。ブランチ `perf/restraints`。

## 要約

- CCDC 2530724（6611 パラメータ、`-t6`、L.S. 10、CPU だけ、linux-server）で、restraint の部分の合計が **__BEFORE__ 秒 → __AFTER__ 秒**（合格の基準は 5 秒以下）。全体は __WALL_BEFORE__ → __WALL_AFTER__ 秒、メモリの最大は __RSS_BEFORE__ → __RSS_AFTER__ GB。ほかの 5 構造は遅くなっていない（下の表。2333601 と 2506278 は restraint の部分が 3.6〜4.9 倍速い）。
- 前は、restraint の行を「行の数 × 独立パラメータの数」の密行列で持ち、足し込みでは、どれかの行が触る列（この構造で数千）を全部集めた密行列の積 `W^T W` を 1 スレッドで作っていた（49 秒）。行を疎のまま持ち（CSR）、行ごとの外積だけを足すと、0.07 秒になった。
- 値と微分は、restraint 1 本ずつの Python（numpy の小さい配列を 20 万回）でなく、種類ごとに全部の行を配列でまとめて計算する（RIGU 12.6 → 0.04 秒、SIMU と ISOR 6.4 → 0.03 秒、SADI と SAME 3.0 → 0.015 秒）。組、列の番号、対称操作、sigma は、はじめに 1 度だけ作って覚える。
- 正規方程式が要らない build（目的関数だけの 7 回）は、微分を作らない。
- 計算する物は変えていない。もとの式で 1 行ずつ作った密な行と比べて、残差、重み、微分、一覧の行、正規行列への足し込み、右辺が、最大の値の 1e-12 以内で一致する（2530724 の最初の build の実物で、行列は 1e-15 以内。新しい試験でも）。精密化の結果は、.res・.lst・.fcf で最後の桁の違いだけ（大きさは「確かめた範囲」）。
- 足し込みの順は固定（行の順、1 スレッド）なので、restraint の行列と右辺は `-t` に依らず同じビット。

## 測り

linux-server（6 コア）、`-t6`、`flock -x` で他の作業を止めて測った。関数ごとの時間は `scripts/dev/time_restraints.py`（restraint の関数に時計を付ける）。入力は 2530724 の `.ins` と `.hkl`（CCDC のデータで git に入れない）。

CCDC 2530724（L.S. 10、18 回の build、そのうち 11 回が正規方程式まで）:

__TABLE_BIG__

小さい構造（restraint の部分と全体の wall の中央値、5 回、main と新しい版を交互に）:

__TABLE_SMALL__

どれも遅くなっていない。

## 作り

1. **疎な行**（`sparse_rows.py`）。`Rows` は、行ごとの（列の番号、値）を CSR（`indptr`、`cols`、`vals`）で持つ。残差 `delta`、正規方程式の重み、R と Restrained GooF の重み、一覧の行（`display_rows`）は前と同じ。密の `design`（行 × 列）は、試験のためだけの property で、精密化は呼ばない（試験がそれを確かめる）。`columns(列の並び)`、`touches(列)` は、`refine.py` の「FVAR を行が決めているか」の検査が使う。
2. **足し込み**。行ごとに、列の番号の組 (p, q)（`cols[p] <= cols[q]`）の積 `factor w x_p x_q` を、詰めた上三角の場所と一緒に作り、`add_selected` で足す。行の順、1 本のスレッドなので、`-t` に依らない。同じ列が 1 本の行に 2 度ある（原子とその対称の像の距離）ときは、2 つの値を別々に足して、足すと和の 2 乗になる。右辺は `np.bincount`（行の順）で行ごとの和を作り、1 度だけ足す（前の `factor * (design.T @ (w delta))` と同じ形）。
   - 積を作るのは C++（`rows.cpp` の終わりの `tk_restraint_pairs`。interface の版は 7 → 8）。C++ が無いとき（ビルドしていない、`TAKANAWA_NATIVE=0`）は numpy の道（同じ長さの行をまとめて外積を作る。密行列は作らない）。2 つの道の積の足す順は違う（C++ は行の順、numpy は行の長さごと）ので、ビットは同じにならないが、どちらも一覧の表と 1e-12 で一致し、どちらも `-t` に依らない。
   - 指示（C++ が詰めた上三角に直接足す）と違う所: flex の配列の中身のアドレスを C++ に渡す道が無い（`as_numpy_array()` は写しを作る。scitbx の内部の構造を読む手は取らなかった）。そこで、C++ は（場所、積）の列を作って返し、足すのは `flex.double.add_selected`（同じ場所は順に足す。1 回に 100 万の足しで 9 ms）。右辺の C++ の関数は作らなかった（`np.bincount` が C で、O(n) で足りる）。
3. **値と微分を種類ごとにまとめて**（`restraints.py`）。
   - `Context`: 1 回の build で全部の種類が共有する物。座標、U*、U iso、各原子のパラメータの番号（`parameter_map`）、対称の操作を掛けた位置を作る道具、smtbx の Jacobian（転置。全パラメータの列ごとの独立パラメータの係数）を CSC の配列にしたもの（2530724 で 9 ms）。`chain` は、全パラメータの上の微分の疎な行を、Jacobian の列を掛けて独立パラメータの上へ移す（riding、特殊位置、自由変数の占有率などがここを通る）。
   - 種類ごとの「組」（`_plan`）: 原子の番号、対称操作（`rt_mx` の回転と並進の配列）、sigma、PART の選び、SADI と SAME の組の添字を、`compile_*` が返した tuple ごとに 1 度だけ作る（tuple の `id` で覚え、tuple も持つ）。
   - DFIX/DANG/BUMP、CHIV、FLAT、DELU、RIGU、SIMU と ISOR、SADI と SAME は、配列の計算（外積、`einsum`、`np.repeat`）。式は 1 行の関数（`distance_and_gradient`、`volume_and_gradient`、`adp_projection`、`adp_pair_value_and_gradient`）と同じで、それらは残してある（試験が比べる）。SUMP は数本なので 1 本ずつのまま（疎な行にして渡す）。
   - 誤りの出方は前と同じ（距離 0、RIGU の軸、符号の悪い sigma の因子の ValueError は、最初に誤りのある restraint の分を同じ文で出す）。
   - 一覧の行（`DisplayRow`）は、表が要るときに作る（`display_rows` を呼んだとき）。前は build のたびに 1 万本以上を作っていた。
4. **正規方程式が要らない build は微分を作らない**（`refine.py`）。`objective_only` の 7 回は、残差・重み・一覧だけ。ただし、自由変数だけを目標にする FVAR（`target_scalars`）があるときの、距離、CHIV、SUMP の行は、検査（行が FVAR を決めているか）が微分を見るので、全部の build で作る。`variable_values()` と `variable_gradients()` は、1 回の build で 3 回ずつ呼んでいたのを 1 回にした。
5. **はじめの組み立て**（`compile_*`）。SIMU の組（距離が dmax 以内の原子の対）は、原子の数の 2 乗の Python の繰り返し（2530724 で約 28 万対、2.1 秒）だったのを、ブロックごとの numpy の距離の計算にした（0.12 秒。対の順は `combinations` と同じ）。SADI と SAME の組の併合（`merge_equivalent_distances`）は、併合した組の鍵を覚えて再計算しないようにした。
   - 残る: `compile_sadi`（0.76 秒 / 2 回。`job.py` のもう 1 回の呼び出しは触れない）、`compile_rigu`（0.22 秒）。どちらも `connectivity.build` と組の探しで、サイクルの回数に依らない。

## 前と後

__TABLE_BEFORE_AFTER__

メモリの最大（`/usr/bin/time -v`）: 2530724 で __RSS_BEFORE__ → __RSS_AFTER__ GB。前は、restraint の種類ごとの密な行（約 1 万行 × 6610 列 × 8 バイト = 約 0.6 GB）を 8 種類、build ごとに作っていた。

## 確かめた範囲

__VERIFIED__

## 残る疑問と、サイクルのほかの遅い所（直していない）

__REMAINING__
