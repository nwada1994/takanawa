# サイクルの積と restraint のほかの CPU の時間（perf/after-cycles、2026-12-23〜24、issue #10 の 2 番目の項目）

issue #10 の 2530724（6611 パラメータ、`-t6`、L.S. 10、Linux、CPU だけで 245 秒）の内訳で、単精度の行と積（約 100 秒）と restraint（約 70 秒）のほかに、積の外の時間が 60 秒ほどあった。この文書は、そのうち別の作業者が持たない部分（サイクルの表、差フーリエ、読み込み、最後の su と表、`.fcf`、統計量、Fc だけの計算、起動のうち takanawa の分）を関数ごとに分けて測り、結果を変えずに縮めた記録。

@@SUMMARY@@

## 道具と測り方

- `scripts/dev/profile_after.py`:
  - `sections OUT.txt NAME [-t6]`: `SECTIONS` の関数（`モジュール:名前`）を時計で包み、**重ならない**壁時計の表を書く。包んだ関数が別の包んだ関数を呼ぶとき、呼ばれた側の時間は呼んだ側から引く（スタックで持つ）ので、1 秒は 1 つの区分にだけ入る。どれにも入らない時間は、一番外の `job:run` と `job:refine_files` の「残り」に出る。スレッドの中で呼ばれる関数は数えない（積と行の仕事は、それを待つ主スレッドの `normal_sums` と `intensities` の時間として出る）。
  - `cprofile OUT.prof NAME [-t6]` と `show OUT.prof [REGEX [N]]`: cProfile の保存と読み。cProfile は小さい関数を太らせる（2023249 で 1.2 秒が 1.4 秒）ので、上の表と合わせて見る。
- 入力は `scripts/dev/probe_speed_prepare.py` で作った（沈着の .res から ACTA を除く。2333601 は L.S. 10 にした）。2530724 は linux-server の `~/tmp/tk/gpucheck/2530724/cpu/` のもの。
- 機械は Ryzen 5 3500（6 コア）、Ubuntu、Python 3.12、OpenBLAS、`-t6`。前は main の 7d4b32d、後はこのブランチ。測る回は `flock -x ~/tmp/tk/machine.lock`。ほかの 2 本の作業者が同じ機械で全部の試験と測りを回すので、鍵を待つ時間が長かった。待つ間は、持ち主の Mac（Apple M1、8 コア、`-t8`、静か）と、Linux の `-t1` の CPU 時間（`flock -s`。ほかの仕事が走っていても大きくは動かない）でも測った。

@@TABLES@@
