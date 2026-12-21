# takanawa を Olex2 から使う（2026-12-22、issue #9、D-148）

持ち主の調べ（Olex2 1.5、Windows、2026.11.06 svn.r241d34eb、同梱の Python は 3.8.10。2026-12-14）をもとに、takanawa に要る分をまとめ、作ったもの（`takanawa.exe --setup-olex2` と `--remove-olex2`）と、まだ確かめていないことを書く。`<Olex2>` は `C:\Program Files\Olex2-1.5` など。

## 1. Olex2 が精密化プログラムを探す仕組み（持ち主の調べ）

- Olex2 は、名前が決まった exe（`shelxl.exe`、`xl.exe`、`xh.exe`、`shelxh.exe`、`shelxl97.exe` ほか）しか精密化プログラムとして見つけない。一覧は Python のコードに書かれている（`util\pyUtil\PyToolLib\ExternalPrgParameters.py` の `defineExternalPrograms()`）。takanawa を `xh.exe` などの名前にすれば動くが、Olex2 の上では「XH」と出る。
- 選んだプログラムの名前を保存する `snum.refinement.program`（`<Olex2>\params.phil` の選択肢）にも、決まった名前しか入れられない。一覧に出ても選べない名前がある。
- 起動は、ファイル名だけで `olx.Exec(ファイル名, 名前の小文字, …)`。PATH に入っている必要がある。`-t` は shelxl、xl、shelxt、xt のときだけ付く（takanawa には付かず、全部のプロセッサを使う）。
- 一覧は Olex2 を起動してから最初に作ったものを使い回す。PATH や exe を変えたら Olex2 の再起動が要る。
- 起動処理（`initpy.py`）は `<Olex2>\etc\scripts\customScripts.py` を import する。このファイルは Olex2 が「更新しない」と書いている唯一のファイル。ここで起きた例外のうち受け止めるのは ImportError だけで、SyntaxError があると起動処理が止まる（NoSpherA2 などの初期化も飛ばされる）。なので読み込みの部分は必ず `try … except Exception` で包む。書き換えには管理者権限が要る。
- クライアントモード（`user.refinement.client_mode = True`）では、精密化は別プロセスの画面なしサーバー（`olex2c.dll server`）で行われ、起動後に約 1 秒しか待たない。サーバーが動いていないときに押した最初の精密化は失敗しやすい（`Failed to start the refinement`）。5 分以内にもう一度押せばつながる。takanawa に限った問題ではない。
- 追加スクリプトを外すと、takanawa を選んだまま保存した構造の設定（.phil）が読めなくなる。

## 2. 作ったもの

### 2.1 コマンド

`takanawa.exe --setup-olex2 [フォルダ]` と `takanawa.exe --remove-olex2 [フォルダ]`（`src/takanawa/olex2.py`、`cli.py`）。ほかの引数と一緒なら使い方を出して終了コード 1。Windows でないときは、そう書いて終了コード 1。計算の部品（cctbx など）を import しない（試験で確かめる）。

- Olex2 を探す: `C:\Program Files*` の `Olex2-*` と `Olex2`（`ProgramFiles`、`ProgramW6432`、`ProgramFiles(x86)` も）、レジストリのアンインストール情報（`HKLM`、`HKCU`、64 と 32 ビットの見え方。DisplayName が Olex2 で始まるもの）。`etc\scripts` のあるものを全部。見つからなければ、フォルダを渡す形（`--setup-olex2 "C:\path\Olex2-1.5"`）を知らせて終了コード 1。
- 追加スクリプト `takanawa_olex2.py` を `%LOCALAPPDATA%\takanawa\olex2\` に書く。takanawa.exe の場所を `EXE = r…`（ASCII の文字列。日本語のパスは `\uXXXX`）で書き込む。Python 3.8 の文法、ASCII だけ、どの例外でも Olex2 の起動を止めない（失敗は同じフォルダの `takanawa_olex2.log` に書く）。
- 各 Olex2 の `etc\scripts\customScripts.py` の末尾に、目印付きの部分（`# >>> takanawa (takanawa.exe --setup-olex2) >>>` … `# <<< … <<<`）を足す。中身は `try: … import takanawa_olex2 … except Exception: pass`。
  - 2 回実行しても 1 つだけ（あれば、その場で書き換える。`%LOCALAPPDATA%` が変わったときなど）。
  - バイト列のまま末尾に足す。前からの中身、改行の形（CRLF か LF。多いほう）、文字コード（UTF-8 も cp932 も）は変えない。末尾に改行が無いファイルには改行を足し、目印の行に `(eol added)` と書く。ファイルが無ければ作り、`(file created)` と書く。`--remove-olex2` は、これを見て元のバイト列に戻す（試験で、改行の形、日本語の中身、BOM、空のファイルまで、バイト単位で確かめた）。
  - 書く前に、元のファイルの写し `customScripts.py.takanawa-backup` を横に残す。前の写しがあれば `.takanawa-backup.1`、`.2` と番号を付け、上書きしない。何も変えない 2 回目には写しを作らない。
  - 書く前に、新しい全体が `ast.parse(…, feature_version=(3, 8))` で読めることを確かめ、書いたあとに読み戻してもう一度確かめる。読めなければ元に戻す。元のファイルがそもそも読めないとき（Python 3.8 の文法でないもの、文字コードが読めないもの）は触らずに知らせ、ほかの Olex2 を続ける。
- 書けない（`PermissionError`）ときは、`ShellExecuteExW` の `runas`（UAC）で自分を起動し直す。`--setup-olex2 --elevated <追加スクリプトのフォルダ> <報告のファイル> <Olex2 のフォルダ>…`。上がった先のユーザーが別の人でも `%LOCALAPPDATA%` が違うだけなので、元のユーザーのフォルダを引数で渡す。追加スクリプトを書くのは上がる前（元のユーザー）、上がった先は customScripts.py を書くだけ。上がった先の画面は閉じるので、報告のファイル（元のユーザーの temp）に結果を書き、元のプロセスが読んで出す。取り消されたら「いいえと答えたので何も変えなかった」と知らせて終了コード 1。`ShellExecuteW` ではなく `ShellExecuteExW` にしたのは、起動し直したものの終わりを待って終了コードを知るため。
- 終わりに、Olex2 を起動し直すこと、CIF は shelxl で作ること（ACTA は警告で続く）を知らせる。`--remove-olex2` は、目印の部分と追加スクリプト（とログ、`__pycache__` の copy と空になったフォルダ）だけを消す（ほかの Olex2 にまだ部分があれば追加スクリプトは残す）。takanawa を選んだまま保存した構造の設定が読めなくなることを知らせる。

### 2.2 追加スクリプトがすること（持ち主の調べの 5 つ）

1. `ExternalPrgParameters.get_program_dictionaries()` が返すものから、ShelXL を持つ精密化の辞書を取り、`Program(name='takanawa', program_type='refinement', execs=[…], phil_entry_name='XLMP')` を足す。`Program` の引数に author と reference が要るときは入れる。ShelXL の方法（L.S.、CGLS）は、コピーを `addMethod` で付ける（ShelXL のものは変えない）。
2. `olx.phil_handler.master_phil.get_without_substitution('snum.refinement.program')` の定義の `.words` に `libtbx.phil.tokenizer.word(value='takanawa')` を足す（無いときだけ）。
3. `olexex.which_program` を差し替える: `takanawa`、`takanawa.exe`、ユーザーの exe の名前のときは takanawa.exe のフルパス、ほかは元のもの。2 重に包まない。
4. `os.environ['PATH']` の末尾に takanawa.exe のフォルダ（無いときだけ）。
5. `olexex.available_refinement_programs = None`。

takanawa.exe が元の場所に無ければ、何も足さず、ログに知らせる。

### 2.3 渡す takanawa.exe の場所（1 個のファイルの実行ファイル、D-144）

1 個のファイルの takanawa.exe を起動したのは launcher で、中身は `%LOCALAPPDATA%\takanawa\<版>-<hash>` に広がり、その中の takanawa.exe が動く。Olex2 に渡すのは、ユーザーが置いた元の takanawa.exe（launcher）。広がったほうを渡すと、新しい版に置き換えたあとも古い版の中身を指したままになる。launcher は、子（広がった takanawa.exe）を起こす前に、自分のフルパスを環境変数 `TAKANAWA_LAUNCHER` に入れる（`packaging/onefile/launcher.c`。Windows は `GetModuleFileNameW`、Linux は `/proc/self/exe`、macOS は `_NSGetExecutablePath` と `realpath`）。`olex2.launcher_path()` はこれを読む。変数が無く、実行ファイルとして固めたものなら `sys.executable`（広がったフォルダの形の配布、手で広がったものを起こしたとき）、それ以外は「takanawa.exe が要る」と知らせて終了コード 1。

## 3. 試験

- `tests/unit/test_olex2.py`（Mac、Linux、Windows の単体試験）: 偽の Olex2 のフォルダで、足す、2 回足す、外す、外したあと元とバイト単位で同じ（LF、CRLF、末尾に改行なし、空、日本語の UTF-8 と cp932、BOM、改行が混ざったもの）、写しの番号、壊れた customScripts.py と新しい文法のもの（触らない）、ファイルが無いとき、書けないとき（UAC を偽物で）、取り消し、管理者でも書けないとき、Windows でないとき、使い方。追加スクリプトは `olx`、`olexex`、`ExternalPrgParameters`、`libtbx.phil` の偽物で読み込み、5 つのことをするか確かめる（本物の Olex2 のコードは repo に入れていない）。
- `tests/unit/test_one_file.py`: launcher が `TAKANAWA_LAUNCHER` に置いた場所（コピーした先でも、広がった先でもない）を渡すこと。

## 4. 確かめていないこと（持ち主が Windows で試す）

偽物の Olex2 でしか試していない。本物の Olex2 の画面、UAC、レジストリ、Windows の launcher は、Mac と CI では確かめられない。持ち主の調べにあった未確認（Olex2 の C++ 側が Python で足した PATH を見るか、`olx.Exec` が PATH をどう読むか、.ins を書くときにプログラム名で何かを変えるか、Olex2 1.5 以外の版）も残る。追加スクリプトが使う Olex2 の API（`get_program_dictionaries` の戻り値、`Program` の引数、`.programs`、`addProgram`、`addMethod`、`.words`）は、持ち主の調べの文に沿って書いたもので、本物とは試していない。

試す手順:

1. takanawa.exe（0.4.0 の 1 個のファイル）を、好きな場所（例 `C:\Tools\takanawa.exe`）に置く。Olex2 を閉じる。
2. `C:\Tools\takanawa.exe --setup-olex2`。管理者の確認（UAC）が出たら許す。`takanawa added` の行と、`Restart Olex2` の知らせが出て、終了コードが 0。
3. 見る: `<Olex2>\etc\scripts\customScripts.py` の末尾に `# >>> takanawa …` の部分があり、横に `customScripts.py.takanawa-backup`（元の中身）がある。`%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.py` がある。もう一度 `--setup-olex2` すると `was added already`、写しも部分も増えない。
4. Olex2 を起動。コンソールに `takanawa_olex2: added takanawa (C:\Tools\takanawa.exe)`。出なければ `%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.log` を見る（失敗は Traceback が書かれる。この文書の 2.2 のどの段階か分かる）。Olex2 自体は起動する。
5. 構造を開き、精密化プログラムの一覧に takanawa が出て選べること（ShelXL も、olex2.refine も今までどおり選べること）。方法に L.S. と CGLS が出ること。
6. ACTA の入った構造（Olex2 が書く .ins には ACTA がよく入る）を takanawa で精密化。Olex2 のコンソールに警告 `ACTA is read but takanawa writes no CIF` が出て、精密化が最後まで通り、R1 などが画面に出ること。最初の 1 回が `Failed to start the refinement` で失敗したら、5 分以内にもう一度（クライアントモードの待ち時間。持ち主の調べ）。
7. takanawa を選んだまま保存し、Olex2 を閉じて開き直しても、構造の設定が読めて takanawa が選ばれたままなこと。
8. takanawa.exe を新しい版で置き換える（同じ場所、同じ名前）。Olex2 を開き直し、精密化して、新しい版の中身が動くこと（`%LOCALAPPDATA%\takanawa\` に新しい版のフォルダができ、`.lst` の見出しの版が新しい）。`--setup-olex2` をやり直す必要が無いこと。
9. （UAC を「いいえ」で）`--setup-olex2` を実行し、`answered no` の知らせと終了コード 1、customScripts.py が変わっていないこと。Olex2 が 2 つ入っていれば、両方に部分が入ること。
10. `C:\Tools\takanawa.exe --remove-olex2`。customScripts.py が元と同じ（写しと比べる）、`%LOCALAPPDATA%\takanawa\olex2` が消え、Olex2 を開き直すと takanawa が一覧から消えること。手順 7 の構造は、設定が読めなくなる（警告が出る）こと。`--setup-olex2` をやり直せば戻ること。
11. うまくいかないときに見るファイル: `<Olex2>\etc\scripts\customScripts.py`（と `.takanawa-backup`）、`%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.log`、Olex2 のコンソール、`%APPDATA%\Olex2Data\<hash>\PythonError.log`、構造のフォルダの `olex2.refine_srv.log`（クライアントモード）。
