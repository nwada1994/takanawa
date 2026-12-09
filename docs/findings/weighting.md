# 重み（WGHT）

## b の尺度

- smtbx の `mainstream_shelx_weighting` は `w = 1/(σ² + (aP)² + b·k·P)`（k: スケール、Fo² ≈ k·Fc²、P は Fo² の尺度）。マニュアルの式は `bP` なので、一見すると k が余分に見える。
- smtbx の `optimise_parameters` は Fo² と σ を k で割った絶対尺度で a, b を探しているので、smtbx の b は「Fc²（絶対尺度）での b」と定義されている。このとき `b·k·P_Fo = k²·b·P_Fc` で、絶対尺度の式に k² を掛けたものと同じになる。
- 実データで確認した（CCDC 2333601。WGHT の b が大きく、k = osf² が小さい構造。値は CCDC の構造のため除いた）:

| b の扱い | SHELXL（CIF）との比べ |
|---|---|
| smtbx のまま（b·k·P） | wR2・GooF とも印字の桁で一致 |
| Fo² の尺度（b·P） | wR2 が低く、GooF は半分ほどになり、合わない |

→ SHELXL の b も絶対尺度で、smtbx の式は SHELXL と同じ。バグではない。`Refinement(weighting_b="fo-scale")` は比較用に残してある。

## 重みに使うスケール

- smtbx の `build_up` は、重みの P と b·k·P に「前回の build で求めたスケール」を使う。最初の build では、σ だけで重みをつけた予備計算のスケールが使われる。
- そのため、精密化前のモデルを 1 回の `build_up` で評価すると、重みのスケールと最終のスケールがずれ、CCDC 2333601 では wR2 が低く、GooF が高くなった（SHELXL と合わない）。
- takanawa の `Refinement.evaluate()` は、スケールが変わらなくなるまで `build_up(objective_only=True)` を繰り返す。これで wR2 は 4 桁一致した。正規行列を組まないので速い（2506278 で数秒）。
- 精密化のサイクルでは、前のサイクルのスケールで重みを計算する（SHELXL もそのサイクルの OSF で重みを計算していると考えられる）。
