# takanawa

SHELXL 互換の小分子の精密化プログラム（計算は cctbx/smtbx）。ShelXle から shelxl と同じ呼び方で呼べ、Olex2 には `--setup-olex2` で登録できる（spec D-152）。**設計原則: shelxl を置き換えない。** 最終の精密化と CIF は shelxl で行う。CIF は書かず、ACTA のある .ins は警告して精密化を続ける（持ち主、2026-12-21、D-152）。

このファイルは、Claude Code で作業するときの規則。作業は Claude だけで進める。

仕様は `docs/spec.md`。セッションの始めに必ず読み、コンテキストが圧縮されたあとも、これを正とする（Claude Code は下の 1 行から読み込む）。次にすることは GitHub の issue（`env/bin/gh issue list`）。

@docs/spec.md

## 文書の扱い

- 仕様は `docs/spec.md` だけ。仕様を変えるのは持ち主の了承を得てから。仕様の決まっていないことは、実装の前に持ち主に聞く。ただし「shelxl と同じ挙動に合わせる」決定は、オーケストレーターが決めて spec に書き、事後に持ち主に報告する。基準を緩めること、範囲や段階を変えることは、これまでどおり先に聞く。
- 持ち主が決めたことは spec（§13.1 の表、「方針」の節、各節）に書く。版の番号は上げない。
- 次にすることは GitHub の issue で管理する。ステップが済んだら、issue に結果を 2〜3 行書いて閉じる。新しいステップは、持ち主の了承を得てから issue にする（足す・分ける・順を替えるときは、選択肢とおすすめを添えて先に聞く）。
- 分かったこと（SHELXL・cctbx/smtbx の挙動、調べの結果）は `docs/findings/`。作業者が書く。
- `decisions.md`・`plan.md`・`spec-history.md`・`plan-history.md`・`sessions/` は 2026-11-25 に消した。spec・findings・コードの中の `decisions Dn` は、前身の非公開のリポジトリ `takanawa_private`（アーカイブ）の 14cc0c29 の `docs/decisions.md` を指す。2026-12 より前の issue は `takanawa_private#n` と書く。
- README、`docs/development.md`（ソースからの準備、実行ファイルの作り方、試験）、使い方（`packaging/readme/`）、spec、GitHub の issue は英語。findings は日本語で書き、英語の索引 `docs/findings/README.md` に 1 ファイル 1 行を足す。持ち主への返答は日本語（途中の短い報告も）。コード、コメント、コミットメッセージは英語。restraint と constraint は、文書でも英語のまま書く（「拘束」は constraint と読めるため）。

## 約束事

- shelxl を動かして挙動を調べてよい。`/usr/local/bin/shelxl` は SHELXL 2025/1 を apple/container の中で動かす起動スクリプト。入力を作業用のディレクトリに写して動かす。**バイナリの解析もコードの流用もしない。** SHELXL のコードに由来すると書かれた cctbx のコードを頼るときは、持ち主に聞く。
- shelxl の内部の数表（f'/f''、共有結合半径など）を、何度も回してまとめて取り出さない。表が要るときは元の文献から取る。takanawa が shelxl の文言をまねるのは、.lst と標準出力の見出し・値の行・表・警告の行（spec §9.2、§9.3、D-87）で、説明の文の段落（`Error/esd is calculated …` や重みの説明など）は写さない。観察したことは `docs/findings/` に書く。
- **shelxl は同時に 2 本まで**（作業者 1 本につき 1 本）。1 回ごとに VM を作る。起動スクリプトの既定の 12 GB は VM の上限で、Mac 側で実際に使うのは 0.2〜0.8 GB（`docs/findings/shelxl-memory.md`）。`takanawa.dev.shelxl.run` は鍵ファイル 2 つ（`~/.cache/takanawa/shelxl.lock` と `shelxl.lock.1`）のどちらかを取って通す。直接叩くときも、どちらかの鍵を取る。比べ合わせでは `-t1`（spec §2）と `SHELXL_MEM=2g` で足りる。
- **時間のかかる試験は Linux の機械で回す**（持ち主、2026-12-23）。x86_64 の SHELXL 2025/1 がそのまま動き、起動が 0.003 秒（Mac は VM のため 1.8 秒）。`scripts/dev/full_tests.sh <ログの頭>` が、既定の試験と `-m slow` を 6 プロセスで続けて回す（shelxl は同時に 6 本まで。`TAKANAWA_SHELXL_SLOTS`）。Mac（arm64）と Linux（x86_64）の SHELXL は、同じ入力でも最後の桁、2 sigma の tie の数、異常終了の番号が違うことがある。そのための許しは `shelxl.x86()` で分け、要る試験だけに置く（`docs/findings/shelxl-x86.md`）。
- 比べの道具は、SHELXL が最後まで行かないと `ShelxlStopped` で落ちる。SHELXL が止まることを確かめる試験だけが `shelxl_may_stop=True` を渡す。
- shelxl が `No such file or directory` などで起動しないとき（Mac の再起動のあと）は、`~/.local/container/bin/container system start --disable-kernel-install` で apple/container のサービスを起こす。
- git に入れないもの: shelxl の出力、CCDC のデータ（`tests/data` の CIF とそこから出したもの）、`bin/`、`out/`。
- 実行ファイルに、copyleft の部品と出どころの不確かなデータを入れない（spec §11）。依存を足すときは、実行ファイルに入るもののライセンスを確かめる。
- 環境はプロジェクトの中（`.tools/`、`.mamba/`、`env/`）。プロジェクトの外に何か入れるときは持ち主に聞く。
- 出どころを公開できないデータ・コード・内部情報は使わない。CCDC のデータから出した値（座標、U、su、統計量、Q ピーク、表の行など）は、文書・試験・コメントに書かない（番号で構造を指すのはよい。持ち主、2026-12-09。反射の数とパラメータの数、時間、メモリも書いてよい。持ち主、2026-12-24）。
- 小さな単位でコミットし、main にマージしたら push する。コミットの最後に、書いたエージェントの `Co-Authored-By` の行を付ける。
- マージ済みの作業者のブランチ（`<topic>` と、作業者の worktree のための一時のブランチ）と worktree は、持ち主に聞かずに消してよい。マージしていないもの、変更の残っているものは、消す前に聞く。
- 値を倍精度の許し（1e-7 より小さい）で固定する試験は `TAKANAWA_DOUBLE=1`（monkeypatch.setenv）で回し、理由を試験に書く。単精度の道は `tests/unit/test_single_product.py` と `test_native_paths.py`（と、2 通りの許しで回す `tests/test_blas3_product.py`）が見る。

## コマンド

```sh
env/bin/python -m pytest                 # 単体 + 回帰（tests/data があれば）+ shelxl との比べ合わせ（shelxl があれば）
env/bin/python -m pytest -m slow         # 遅い回帰
TAKANAWA_DOUBLE=1 env/bin/python -m pytest   # the double route everywhere (takanawa makes the normal equations in single precision by default)
env/bin/python scripts/compare_shelxl.py tests/data/cod/2243923.cif --cycles 10   # shelxl と比べる（tests/shelxl/test_cod.py と同じ形）
scripts/build_binary.sh                  # bin/one_file/<platform>/takanawa（配る 1 個のファイル。中に詰める bin/takanawa_<platform>/ も残る。その OS の上で）
env/bin/gh workflow run build.yml -f draft_release=true   # 4 つの OS の実行ファイルと LGPL のソースを、下書きの release v<版> に置く（D-141。持ち主が見て Publish する。macOS のランナーは高いので、起こす回数を絞る）
env/bin/gh workflow run build.yml        # 試しの実行ファイルを artifact に置く（Mac は頼んだときだけ。`docs/development.md` の手順で bin/ に取り、artifact を消す。人に渡すのは release のものだけ）
env/bin/gh run list --limit 3            # GitHub Actions（push のたびに Linux と Windows の単体テスト）
env/bin/gh issue list                    # 次にすること
```

`env/` はディレクトリのパスを埋め込んでいるので、リポジトリを移したら `rm -rf env && scripts/bootstrap.sh` で作り直す（パッケージは `.mamba/` にあるので速い）。

## 体制

役は 3 つで、どれも Claude Code の Claude のモデルが受け持つ。

- **オーケストレーター**: 持ち主と話すメインのセッション（Opus 5.6）。作業を割り振り、持ち主の判断が要る点をまとめて聞き、レビューとマージ、全体のテスト、spec と issue の更新をする。大きな差分を自分で読まず、作業者とレビュー役の報告で判断する。
- **作業者**: オーケストレーターが起こすサブエージェント。メインの作業ツリーとは別の git worktree（`.claude/worktrees/` の下）で、バックグラウンドで動かす。同時に 2 本まで。1 回で終わる大きさの作業を渡す。ブランチは `<種類>/<topic>`（例: `perf/p1-onedir`、`inv/r2-su-2333601`）。進み具合はブランチのコミットに残すので、作業者が使用量の上限などで止まっても、ブランチのコミットから新しい作業者で続ける。
- **レビュー役**: 比べ合わせで捕まらない誤り（テストの外の誤り、findings の解釈の誤り、比べ合わせの仕組みそのもののバグ）を拾う。そのコードを書いていないモデルにさせる。

### モデル

| 役 | モデル |
|---|---|
| オーケストレーター | Opus 5.6 |
| 作業者 | Haiku 5.5（xhigh）、Sonnet 5.5（xhigh）。行き詰まったら Opus 5.6 |
| レビュー役 | Opus 5.6。**読み取りだけ**（ファイルを書かない、git に書かない、shelxl も試験も回さない）と指示して起こす。ステップの最初のレビューは high、直しの見直しは medium。同時に 1 本まで |

- 作業者の分け方: 仕様がはっきりしていて合否が機械的に決まる作業（書式、コマンドライン、命令の表、CI、テストの追加、マージの準備、main の取り込み、記録の作り直し、文言の直し）は Haiku 5.5、shelxl の挙動を実験で突き止める作業や数値の細部がかかる作業、大きめの実装は Sonnet 5.5。合否は shelxl との比べ合わせで数値で決まるので、作業者の誤りは比べ合わせで捕まる。行き詰まったら（何度か試しても合否の基準に届かなければ）、その作業だけ Haiku 5.5 → Sonnet 5.5 → Opus 5.6 の順に替える。**Opus 5.6 のサブエージェント（作業者もレビュー役も）は同時に 1 本まで**（使用量の上限に早く当たるため）。
- 作業者もレビュー役も Claude の使用量の枠を使うので、同時に起こす数を絞る。

### 進め方

- **ファイル**: 作業ごとに、触ってよいファイルを指示に書く。`docs/spec.md` を書くのはオーケストレーターだけ。作業者は `docs/findings/` に新しいファイルを足し、決めてほしいことは報告に書く。
- **worktree での作業**: worktree には `env/` と `tests/data` が無い。メインの作業ツリーの env を、worktree のコードが読まれるよう `PYTHONPATH=src` を付けて使う（例: `PYTHONPATH=src <メインの作業ツリー>/env/bin/python -m pytest`）。worktree に env の symlink は作らない。CCDC のデータが要るときは、メインの `tests/data` のファイルへ symlink を張る（git には入れない）。
- **指示**: 指示はファイルに書き、Agent ツールにはそのファイルを読むように渡す。指示の頭に、仕事の全体と見込みの時間、止まる条件に当たるまでターンを終えないことを書く。
- **作業者への指示に入れること**: spec の該当節と「方針」の節、触ってよいファイル、合否の判定（テスト、shelxl との比べ合わせの基準）、使うモデル、報告は日本語で、持ち主の判断が要る点に当たったら止まって報告すること、shelxl の鍵のこと、こまめにコミットして push すること、止まる条件。規則や係数を実データに合わせる作業では、調整に使っていない構造（COD の候補など）でも確かめること。
- **調べる作業**: 仮説の数（4〜6 個など）を先に区切り、尽きたら記録をまとめて止まる。長い試験の前にコミットし、試験は裏に回したうえで、終わるまで待つ（裏の試験を待ったまま作業者が戻らないことがあった）。
- **レビュー**: 大きい変更（新しいモジュール、モデルの組み立てや精密化の数値に触る変更、統計量が変わる変更、おおむね 300 行を超える変更）は、マージの前に、レビュー役に、spec と shelxl との比べ合わせの結果に照らしてレビューさせる。指示には、ブランチの差分、spec の該当節、作業者の報告（比べ合わせの結果、findings）を入れる。shelxl で確かめるべき指摘は、作業者に回して確かめさせる。指摘を直し、テストを回してからマージする。小さい変更はオーケストレーターが確かめるだけでよい。
- **マージの手順**: ブランチで単体テスト・回帰テスト・shelxl との比べ合わせ（製品の `src/` を変えたブランチは `-m slow` の全部も。文書や試験だけの直しなら回さない）→ レビュー → main にマージ → push → GitHub Actions を確かめる（`env/bin/gh run list --limit 3`）→ issue に結果を 2〜3 行書いて閉じる。
- **記録**: 残すのは findings（作業者が書く）と、spec（持ち主が決めたこと）。ステップの結果は、findings と、issue を閉じるときの 2〜3 行。
