# takanawa を Olex2 から使う（2026-12-22、issue #9、D-148）

持ち主の調べ（Olex2 1.5、Windows、2026.11.06 svn.r241d34eb、同梱の Python は 3.8.10。2026-12-14）と、Olex2 のソースと 1.5 の配布物（Windows・macOS・Linux）の中身の読みをもとに、takanawa に要る分をまとめ、作ったもの（`takanawa --setup-olex2` と `--remove-olex2`。Windows では `takanawa.exe`）と、まだ確かめていないことを書く。`<Olex2>` は Olex2 の本体のフォルダ（下の 2）。

**Windows の本物の Olex2 1.5 では試した（2026-12-23。結果は 5 の「確かめたこと」）。macOS と Linux の本物の Olex2 では試していない。** 試験は偽の Olex2 のフォルダと、Olex2 の部品の偽物（`olx`、`olexex`、`ExternalPrgParameters`。`libtbx.phil` は本物）だけ。偽物の `Program`・`Method`・辞書は、Olex2 のソース（`svn.olex2.org/olex2-gui` の `branches/1.5-ac6`、`1.5-ac7`、trunk）で読んだ**引数の名前・順・必須**のとおりに書いた（コードは写していない。3.2）。Windows の画面と UAC は持ち主が試した。macOS の許可、Linux の `sudo`、zip の「許可する」と SmartScreen の画面は持ち主がこれから試す（5 の手順）。

## 1. Olex2 が精密化プログラムを探す仕組み

持ち主の調べ（Windows）と、Olex2 のソース（C++ は GitHub の pcxod/olex2、Python の画面部分は https://svn.olex2.org/olex2-gui/ の trunk と、配布された 1.5 の同じファイル）の読み。

- 一覧は Python のコードに書かれている（`util/pyUtil/PyToolLib/ExternalPrgParameters.py` の `defineExternalPrograms()`）。精密化プログラムと exe の名前: ShelXL（`shelxl.exe`, `shelxl`）、ShelXL-1997（`shelxl97`）、XL（`xl`）、XLMP（`xlmp`）、ShelXH-1997（`shelxh`）、XH（`xh`）、ShelXL_ifc（`shelxl_ifc`）。名前の並びは 3 つの OS で同じ。`Program` の引数は版で違う（ここで効く違い）: `branches/1.5-ac6`・`1.5-ac7`（配布されている版）は `(name, program_type, author, reference, brief_reference, execs=None, versions=None, phil_entry_name=None)`、trunk は `(name, program_type, author, references, execs=None, versions=None, phil_entry_name=None)`（`references` は `etc/CIF/references.bib` の鍵の並びで、`reference` と `brief_reference` はそこから作る読み出し専用の属性）。
- 探し方 `olexex.which_program(prg)` の引数は**名前ではなく `Program` の実体**（`prg.name`、`prg.execs`）。`prg.execs` を順に `olx.file.Which(item)` に渡し、返ったものが実在のファイルならそれを使う。`olx.file.Which` は C++ の `TEFile::Which`（`sdl/efile.cpp`）で、**絶対パスならそのまま返す**。名前だけなら、現在のフォルダ、Olex2 の本体のフォルダ、PATH の順に探す。
- 起動（`method_imp/shelx.py`）: `prgName = olx.file.GetName(フルパス)`（`GetName` は `TEFile::ExtractFileName`、拡張子つきのファイル名）と、`olx.Exec(prgName, 名前の小文字, [コマンドラインの設定], [-tN])`。**ファイル名だけで起動する**。`-t` を付けるのは shelxl、xl、shelxt、xt のときだけ。
  - Windows（`TWinProcess::Execute`、`repository/eprocess.cpp`）: `CreateProcess` にファイル名だけを渡す。Windows が PATH で探す。
  - macOS・Linux（出力を取り込む起動、`TWxProcess::Execute`）: `TEFile::Which(ExtractFileName(toks[0]))`。**絶対パスを渡しても名前だけにされ**、PATH（と現在のフォルダ、本体のフォルダ）で探す。
  - なので、絶対パスを `execs` に入れても、Olex2 の起動に使われるのは**ファイル名だけ**。絶対パスは「一覧に出す（`which_program` が通る）」ためだけに効く。起動するには、そのファイルの名前が Olex2 の持つ PATH で引けなければならない。
- 一覧は起動してから最初に作ったものを使い回す（`olexex.available_refinement_programs`）。
- 選んだ名前を保存する `snum.refinement.program` の選択肢は `params.phil` にあり、一覧にない名前は `Not a possible choice` で弾かれる。takanawa を選んで保存した構造の設定は、選択肢に takanawa が無い Olex2 では読めない。
- 起動処理（`util/pyUtil/initpy.py`）は `import_custom_and_user_sripts` で `customScripts` を import する。このファイルは Olex2 が「更新しない」と書いている唯一のもの。ここで起きた例外のうち受け止めるのは ImportError だけで、SyntaxError があると起動処理が止まる。なので読み込みの部分は必ず `try … except Exception` で包む。
- クライアントモード（`user.refinement.client_mode = True`）では、精密化は別プロセスの画面なしサーバーで行われ、起動後に約 1 秒しか待たない。最初の 1 回が `Failed to start the refinement` で失敗しやすい（5 分以内にもう一度）。takanawa に限らない。
- 追加スクリプトを外すと、takanawa を選んだまま保存した構造の設定（.phil）が読めなくなる。

## 2. 3 つの OS の作り（配布物の中身の読み。出典と、読んだもの）

出典: https://secure.olex2.org/olex2-distro/1.5/ の `olex2-win64.zip`、`olex2-mac64-intel.zip`、`olex2-linux64.zip`（2026-12-22 に取り、圧縮ファイルの一覧とファイルの権限、小さな文字のファイルだけを読んだ。広げていない、動かしていない。見終わって消した）。Linux の作りは https://gitea.psi.ch/mx/MX_Pmodule/raw/branch/main/olex2/README.md の説明（公式の Linux の zip の中身の説明）とも合う。公式の説明: https://www.olexsys.org/olex2/docs/getting-started/installing-olex2/（Linux は「zip を渡す、`start` で起動」）。

| | Windows | macOS | Linux |
|---|---|---|---|
| 配布 | `olex2-win64.zip`（インストーラ、`C:\Program Files\Olex2-1.5`） | `olex2-mac64-intel.zip` → `olex2.app` | `olex2-linux64.zip` → フォルダ `olex2/` |
| 本体のフォルダ（BaseDir） | 配布のルート（`olex2.exe`、`olex2.dll`、`olex2c.dll`、`pyl.exe`、`etc/`、`util/`） | `olex2.app/Contents/MacOS/`（`olex2`、`olex2_exe`、`olex2c_exe`、`etc/`、`util/`、`usettings.dat`） | 広げたフォルダ（`olex2`、`olex2c`、`unirun`、`start`、`etc/`、`util/`、`lib/`、`ilib/`） |
| `etc/scripts/customScripts.py` | ある（`import example`、CRLF） | ある（`import example`、LF） | ある（同、LF） |
| Python | 3.8 | 3.8（`lib/libpython3.8.dylib`） | 3.8（`lib/libpython3.8.so.1.0`） |
| 書く権限 | 普通は管理者（Program Files） | 持ち主のユーザー（広げたのが利用者なら）。`/Applications` に管理者が置いたものは不明 | 広げた利用者。`/opt` などなら root |
| 署名 | 調べていない | **`_CodeSignature` が無い**（`olex2.app` の中に署名の封印は無い） | — |
| 起動 | `olex2.exe` | `Contents/MacOS/olex2`（`unirun`）が `OLEX2_DIR` を入れて `olex2_exe` を起こす（`unirun/main.cpp`） | `start`（bash）が PATH の先頭に `<本体>/bin` を足して `unirun`、`olex2` を起こす |
| 起動のときの PATH | 継ぐ | **Finder や Dock から起動すると、シェルの PATH を継がない** | 端末から起動すれば継ぐ。デスクトップのランチャーは不明 |
| 利用者のデータ | `%APPDATA%\Olex2Data\<hash>` | `OLEX2_DATADIR` か `wxStandardPaths` の場所 | `~/.config/Olex2Data/<hash>`（`wxStandardPaths::GetUserConfigDir`） |

分かったこと:

- `customScripts.py` は 3 つの OS の配布に入っているが、更新の台帳（`index.ind`）に**載っていない**。更新で消えたり、上書きされたりしない（`userScripts.py` は載っていて、更新される）。
- macOS の `olex2.app` は、公式の zip では署名されていない（`Contents/_CodeSignature` が無い）。なので `etc/scripts/customScripts.py` を書き換えても、署名は壊れない。署名のある（`_CodeSignature` のある）アプリを書き換えると、署名が合わなくなり、macOS は「壊れている」と出す。takanawa は署名のあるアプリを書き換えない（`Contents/_CodeSignature` の有無で見る）。
- 利用者のデータのフォルダ（`DataDir()`）は版ごとの `<hash>`（本体のフォルダと版の印の MD5）の下で、更新のたびに変わる。`sys.path` に入るのはその `site-packages` で、そこに `customScripts.py` を置くと**利用者自身の `etc/scripts/customScripts.py` を隠す**。`customisation_dir/scripts` も `sys.path` に足されるが、後ろに足されるので、そこから自動で import されるものは無い（`userScripts.py` の名前を借りる道は、Olex2 の更新で変わる名前に頼るので採らない）。Olex2 の plug-in は本体の `util/pyUtil/PluginLib` に置く。**本体を書き換えずに読ませる道は見つからなかった**。なので、3 つの OS とも `customScripts.py` に足す方式にした。

## 3. 作ったもの

### 3.1 コマンド

`takanawa --setup-olex2 [フォルダ]` と `takanawa --remove-olex2 [フォルダ]`（Windows では `takanawa.exe`。`src/takanawa/olex2.py`、`cli.py`）。ほかの引数と一緒なら使い方を出して終了コード 1。計算の部品（cctbx など）を import しない（試験で確かめる）。OS による所は小さい関数（`system_of`、`exe_name`、`addon_directory`、`olex2_places`、`given_folder`、`signed_app`、`_again_as_administrator` と `_ask_for_the_rights`）に分け、残りは共通。

**前提（持ち主、2026-12-22）**: takanawa は shelxl と同じに、ユーザーがパスを通して使う。コマンドの役目は、Olex2 の固定の表に takanawa の行を足すことと、設定の選択肢（.phil の choice）に足すことだけ。

- **Olex2 を探す**（渡されたフォルダがあれば、それだけ）: Windows は `ProgramFiles`、`ProgramW6432`、`ProgramFiles(x86)` の下の `Olex2*`。macOS は `/Applications`、`~/Applications`、`~/Downloads`、`~/Desktop` の `[Oo]lex2*.app`（と、その下の 1 段）の `Contents/MacOS`。Linux は `~`、`~/Downloads`、`~/Applications`、`~/opt`、`~/.local/share`、`/opt`、`/usr/local`、`/usr/local/share`、`/usr/local/lib`、`/usr/share` の `[Oo]lex2*`。**ここにない所（レジストリの登録、`OLEX2_DIR`、PATH にあるリンクは見ない）は、フォルダを渡す**。**Olex2 であること**: `etc/scripts` があり、`util/pyUtil` か Olex2 の実行ファイル（`olex2.exe`、`olex2.dll`、`olex2c.dll`、`olex2`、`olex2c`、`olex2_exe`、`olex2c_exe`）のどれかがあること。見つからなければ、フォルダを渡す形を知らせて終了コード 1（macOS は `olex2.app` を渡してもよい。中の `Contents/MacOS` に直す）。
- **渡されたフォルダ**: 前後の空白と末尾の `"`（PowerShell の補完の `"C:\x\"` が末尾に `"` を残す）を取り、`os.path.abspath`（相対パス、末尾の区切りも）にしてから使う。
- 追加スクリプト `takanawa_olex2.py` を、利用者のデータのフォルダの `takanawa/olex2` に書く: Windows `%LOCALAPPDATA%\takanawa\olex2`、macOS `~/Library/Application Support/takanawa/olex2`、Linux `${XDG_DATA_HOME:-~/.local/share}/takanawa/olex2`（`XDG_DATA_HOME` が絶対パスでないときは使わない）。Python 3.8 の文法、ASCII だけ、どの例外でも Olex2 の起動を止めない（失敗は同じフォルダの `takanawa_olex2.log` に UTF-8 で書く）。**利用者の権限で、`sudo` の行を知らせる前に書く**。
- 各 Olex2 の `etc/scripts/customScripts.py` の末尾に、目印付きの部分（`# >>> takanawa (takanawa --setup-olex2) >>>` … `# <<< … <<<`）を足す。**3 つの OS で同じ文で、絶対パスを埋め込まない**: Olex2 が起動するとき `os.environ["LOCALAPPDATA"]`（Windows）、`~/Library/Application Support`（macOS）、`XDG_DATA_HOME` か `~/.local/share`（Linux）から追加スクリプトのフォルダを決め、`takanawa_olex2.py` があれば読む（無ければ何もしない）。`try: … except Exception: pass` の中。同じ Olex2 を何人かで使っても、各自の分だけが動く。
- **目印の扱い**（`find_block`）: 部分に触るのは、BEGIN と END が 1 つずつ、この順で並び、間が takanawa の書いた行そのものであるときだけ。「書いた行」は**書いたことのある形の並び（`BODIES`）のどれか**: 部分の文は、利用者の `customScripts.py` に書いた形のまま残るので、**文を変えるときは `BODIES` の終わりに新しい形を足し、古い形を残す**（残さないと、古い形の部分を持つ Olex2 は「takanawa の書いた形でない」と言われ、外せなくなる。`--setup-olex2` は、あれば古い形を一番新しい形に置き換える）。0.4.0 の形は `tests/unit/test_olex2.py` の `PART_OF_0_4_0` に今のまま固定してある（いま `BODIES` は 1 つ）。BEGIN か END の跡（行の一部でもよい。`x = 1  # >>> takanawa (takanawa …`）があって、その形でなければ、**何も書かずに**、どの行がおかしいかを知らせて終了コード 1（setup も remove も）。BEGIN に書き足されている、END が無い、BEGIN が無い、2 つある、順が逆、間に利用者の行がある（または部分の行が欠けている）、はどれもこれ。改行は CRLF、LF、CR のどれでも（混ざっていても。足す部分の改行は多いほう、同数なら LF、1 つも無いファイルは Windows が CRLF、ほかは LF）。
- **元のバイト列に戻す**: 末尾に足すだけで、前からの中身、改行の形、文字コード（UTF-8、BOM）は変えない。末尾に改行が無いファイルには改行を足し、目印の行に `(eol added)` と書く。ファイルが無ければ作り、`(file created)` と書く。`--remove-olex2` は、これを見て元に戻す。**`(eol added)` の改行は、部分の後ろに何も無いときだけ取る**（あれば残す。前後の行をつなげない）。`(file created)` のファイルは、takanawa の部分を取って何も残らないときだけ消す（利用者が書き足していれば残す）。部分がすでにあれば、その場で置き換える（部分の前後は触らない）。
- **書き方**（`edit_custom_scripts`）: ファイルがシンボリックリンクなら、リンク先を書き換える（リンクは残る）。書く前に、新しい全体が `ast.parse(バイト列, feature_version=(3, 8))` で読めることを確かめる（Olex2 が読めない文字コード、たとえば coding の行の無い cp932 のファイルは、Olex2 自身も import できないので、触らずに「Python 3.8 の文法でない」と知らせる）。元のファイルが読めないとき（Python 3.8 の文法でないもの）は触らずに知らせ、ほかの Olex2 を続ける。次の順で書く: 新しいファイル（`.takanawa-new`）と元の写し（`.takanawa-backup`、あれば `.1`、`.2`）を横に、**それぞれ `flush` と `os.fsync` をしてから**、`os.replace` で入れ替える。入れ替えのあとに読み戻してもう一度確かめる。**`os.replace` の前に何かが失敗すれば、元のファイルには触っていない**（新しいファイルと書きかけの写しは消す）。入れ替えのあとの確かめが失敗すれば、元に戻す（これも横のファイルと `os.replace`。戻せなければ、写しの場所を知らせて写しを残す）。元のファイルの権限は新しいファイルと写しと戻すファイルに移し、root で動いたときは持ち主も移す（名前でなく開いたファイルに。途中でリンクに替えられても、ほかのファイルには効かない）。前にファイルが無く root で作るときは、`etc/scripts` のフォルダの持ち主と 0644（root の umask で利用者に読めないファイルになると、`import customScripts` を `except ImportError` だけで囲む Olex2 が起動の途中で止まりうる）。root でも書けないときは、`sudo` の行を出さず、元のままと知らせる。何も変えない 2 回目には写しを作らない。写しは**残る**（`--remove-olex2` も消さない。取ったあとの写しは前の写しに番号を付ける）。**同じ中身の写しを増やさない（2026-12-23）**: `.takanawa-backup`、`.1`、`.2` …（番号は飛んでいてもよい。リンクやフォルダは写しとしない）のどれかが、書き換える前のファイルとバイト列まで同じなら、新しい写しを作らず、その写しを使う。知らせの「kept as …」はその写しの名前を言う。setup、remove、setup … と繰り返しても写しは 2 つ（部分の無い版と有る版）。管理者の権限の道（UAC で起こし直した側）と `sudo` の道も同じ関数（`edit_custom_scripts`）を通るので同じ。失敗のとき（`os.replace` の前、入れ替えのあとの読み戻し）と「コマンドが作ったファイル」を消すときに消すのは、**その回に作った写しだけ**で、前からあった同じ中身の写しは残す。
- **書けないとき**（`PermissionError`）:
  - **Windows**: `ShellExecuteExW` の `runas`（UAC）で自分を起動し直す: `--setup-olex2 --elevated <Olex2 のフォルダ>`。**問いはフォルダごとに 1 回**。上がった側は customScripts.py を書くだけ（追加スクリプトは上がる前の側が利用者のフォルダに書く。上がった先に利用者のフォルダを教えないので、渡されたのが絶対パスで Olex2 であることだけを確かめる）。報告のファイルは使わない（予想できる名前のファイルを管理者の権限で開く道を作らない）: 上がった側の終了コードは 0（できた）か 1。上がる前の側は、それと **customScripts.py を読み直した結果**で、フォルダごとに 1 行知らせる（「管理者の権限で足した」、または「管理者の権限でも変わらなかった（読み取り専用か、ほかのプログラムが持っているか）」）。プロセスのハンドルが取れないときは、読み直した結果だけで判断する。取り消されたら「いいえと答えたので何も変えなかった」と知らせて終了コード 1。`ctypes.WinDLL(…, use_last_error=True)` と `ctypes.get_last_error()`。
  - **macOS と Linux**: 自分を起動し直さない。書けなかった Olex2 ごとに、1 行で `sudo <この takanawa の絶対パス> --setup-olex2 <フォルダ>` を知らせて終了コード 1（macOS には、App Management の許可の知らせも 1 行）。**`sudo` の側は `customScripts.py` だけを書く**（Windows の上がった側と同じ）。`SUDO_USER` の家は見ない、`customScripts.py` と写しは元のファイルの持ち主と権限のまま（root の 600 のファイルになると Olex2 が読めない）、コマンドは root の家に何も書かない（1 個の実行ファイルの launcher は、動かした人のキャッシュに中身を広げる。HOME が root のものになる Linux の `sudo` では `/root/.cache/takanawa`）。HOME を引き継ぐ `sudo`（macOS の見込み）で**一度も起動していない** takanawa を `sudo` で動かすと、利用者のキャッシュのフォルダが root のものになり、次の版が広がれなくなる。先に `sudo` なしで動かす（出てきた `sudo` の行を使う順ならそうなる）。初めから `sudo takanawa --setup-olex2` で起動されたとき（root で、`SUDO_USER` が root でない）は、`customScripts.py` を書き、「追加スクリプトは `sudo` なしで書く。まだなら次の行を実行する」と、フォルダも付けた 1 行で知らせる（`--remove-olex2` も同じ。追加スクリプトが無くても、Olex2 は何もせず起動する）。PATH の知らせは出さない（`sudo` の PATH は利用者のものでない）。
- **macOS の署名**: `olex2.app` に `Contents/_CodeSignature` があれば、書き換えず（署名が壊れる）、知らせて終了コード 1（追加スクリプトは、その前に書かれている）。署名の無い `.app`（公式の zip）は書く。**`--remove-olex2` は、署名のあるアプリに takanawa の部分が無ければ「無かった」で終了コード 0**。部分があれば、書き換えずに、**手で消す行（何行目から何行目、どの印から印まで）**を知らせて終了コード 1。
- **takanawa が PATH にあるか**を、終わりに知らせる（登録はして、終了コードは 0）: 見つかれば「PATH にある（パス）」、見つからなければ「PATH に置くこと（shelxl と同じ）」と、控えとして渡したパス。**macOS と Linux で、見つかった（または控えの）takanawa のパスに空白があれば**、「Olex2 は見つけたフルパスを引用符なしでシステムに渡すので、空白のあるフォルダの takanawa は起動されない」と 1 行知らせる。**1 個の実行ファイルでない takanawa（pip、conda、フォルダ版、ソース。`TAKANAWA_LAUNCHER` が無い）で実行したときは、「Olex2 では 1 個の実行ファイルを使う（Olex2 が渡す PYTHONHOME とライブラリのパスに Python 版は耐えない）」と知らせる**。macOS では、見つかった takanawa か、実行した takanawa に `com.apple.quarantine`（ブラウザで取ったものの印。GUI から起動した Olex2 が takanawa を起こせなくなる）が付いていれば、外し方（`xattr -d com.apple.quarantine <パス>`）を知らせる（勝手に外さない）。
- 終わりに、Olex2 を起動し直すことを知らせる（0.5.0 までは、CIF は shelxl で作ることも知らせた。0.6.0 からは takanawa が ACTA で CIF を書く）。`--remove-olex2` は、目印の部分と追加スクリプト（とログ、`__pycache__`、空になったフォルダ）だけを消す。**追加スクリプトは 1 つで、どの Olex2 の部分も同じものを読む**ので、`--remove-olex2 <フォルダ>` でそれを消すと、決まった場所に無い別の Olex2（フォルダを渡して setup したもの）からも takanawa が消える（部分は残るが、読むものが無いので何もしない。もう 1 度 `--setup-olex2` で戻る）。決まった場所の別の Olex2 にまだ部分（壊れた形も）があれば、追加スクリプトは残す。takanawa を選んだまま保存した構造の設定が読めなくなることを知らせる。

**`user.phil` を読んで知らせる（2026-12-23。持ち主が Windows の Olex2 1.5 で見つけた。5）**: Olex2 は最後に選んだ精密化プログラムを、利用者全体の既定（`user.phil` の `user.refinement.default_program`。`olexex.onRefinementProgramChange` が `OV.SetParam('user.refinement.default_program', prg_name)` で入れる）にも保存する。takanawa を外してもそこに `'takanawa'` が残り、自分の .phil をまだ持たない構造を開くと、`variableFunctions.py` の `LoadStructureParams` → `olexex.onRefinementProgramChange` → `RPD.programs['takanawa']` で `OnStructureLoaded` が `KeyError: 'takanawa'` になる。Olex2 で ShelXL を選んで閉じると `default_program = 'ShelXL'` に戻る。そこで `--remove-olex2` は、**外せたとき**（終了コード 0、`sudo` の下でないとき）の終わりに、`user.phil` を読み、最後の代入が takanawa なら、そのファイルの場所と直し方（ShelXL か olex2.refine を Olex2 で一度選んで閉じる）を 2 行で知らせる。**ファイルは書き換えない**（利用者の設定）。無い、読めない、1 MB を超える、phil の形でない（UTF-16 など）、フォルダや pipe であるときは、何も言わず、終了コードも変えない（`default_program_notice` は例外を全部受け止める）。`REMOVED` の文にも、外す前に ShelXL を選んで閉じること、外したあとなら一度選び直すことを書いた（readme 3 つ、README も）。
  - データのフォルダ（Olex2 のソースの `PatchAPI::GetSharedDir`、`ComposeInstanceDir`、`TShellUtil::GetSpecialFolderLocation`）: **Windows** `%APPDATA%\Olex2Data\<hash>\user.phil`（持ち主の確認）。**Linux** `${XDG_CONFIG_HOME:-~/.config}/Olex2Data/<hash>/user.phil`（ソースは `wxStandardPaths::GetUserConfigDir()`。wxWidgets の古い配置では家のフォルダなので、`~/Olex2Data/<hash>` も見る）。**macOS** `~/Library/Application Support/olex2/data/<hash>/user.phil`（`wxStandardPaths::GetUserDataDir()` と `SetAppName("olex2")`。`unirun` が `OLEX2_DATADIR` にそれを入れて渡す）。`OLEX2_DATADIR` があればその下も見る（`OLEX2_DATADIR_STATIC=TRUE` ならその直下の `user.phil` も）。`<hash>` のフォルダ（本体のフォルダと版の印の MD5。Olex2 を別のフォルダから動かすたび、更新のたびに増える）は**全部**見て、takanawa が残っているファイルを全部知らせる（3 つまで書き、あとは「and N more」）。**Windows 以外の場所は、ソースの読みで、本物では確かめていない**。
  - 読み方（`phil_value`。cctbx は import しない）: `user.refinement.default_program = x`、`user { refinement { default_program = x } }` とその間の形は同じ。値は引用符つきでもよい。最後の代入が効く（Olex2 のソースの android の所の「the last phil assignment wins」と同じ）。`#` の注釈、閉じない引用符、余る `}` や `{`、BOM、壊れた文字（`errors="replace"`）は読み飛ばす。入れ子は再帰でなく表で数える（深い入れ子でも落ちない）。

### 3.2 追加スクリプトがすること、`Program` を作ったあとに Olex2 が使う所

追加スクリプトのすること（Olex2 の関数の差し替えはしない）:

1. `ExternalPrgParameters.get_program_dictionaries()[1]`（精密化の辞書）に、`Program(name='takanawa', program_type='refinement', execs=['takanawa.exe', 'takanawa', <控え>], phil_entry_name='XLMP')` を足す。最初の 2 つは shelxl と同じ PATH の探し方。**控え**は、`--setup-olex2` を実行した takanawa の絶対パスで、そのファイルの名前が `takanawa`（Windows は `takanawa.exe`）のときだけ（別の名前のファイル（`shelxl.exe` などに名前を変えて使うもの）の絶対パスは渡さない。Olex2 がその名前の別のプログラムを起こすため。その場合は PATH に置くよう知らせる）。**`Program` の必須の引数は版で違うので、`inspect.signature` で読んで埋める**: `author='takanawa'`、`reference='takanawa, SHELXL-compatible refinement'`、`brief_reference='takanawa'`（以上 1.5）、`references=()`（trunk）。**知らない必須の引数があれば、その名前をログと Olex2 のコンソールに書き**（`could not add takanawa: Program of this Olex2 asks for X, which takanawa does not know`）、プログラムは足さずに続ける（選択肢 2 は足す。Olex2 は起動する）。ShelXL の方法（L.S.、CGLS）は、`copy.copy` したものを `addMethod` で付ける（`addMethod` が `method.order` を書き換えるので、ShelXL と共有しない）。`phil_entry_name='XLMP'` は、設定（`snum.refinement.XLMP.command_line`）をほかの選べるプログラムが使わないため。
2. `olx.phil_handler.master_phil.get_without_substitution('snum.refinement.program')`（定義の**リスト**）の `.words` に `libtbx.phil.tokenizer.word(value='takanawa')` を足す（無いときだけ。本物の `libtbx.phil` で確かめた）。**プログラムの登録より先に、別に包んで**: ファイルが見つからなくても選択肢は足す（足さないと、takanawa を選んで保存した構造の設定が読めない）。
3. PATH に takanawa（`takanawa.exe`、`takanawa`）が見つからなければ、控えの takanawa のあるフォルダを `os.environ['PATH']` の**末尾**に足す（Olex2 はファイル名だけで起動するので、控えを渡すだけでは起動できない。macOS の GUI からの起動では、シェルの PATH が無い）。見つかれば足さない。
4. `olexex.available_refinement_programs = None`（一覧を作り直させる）。**`olexex` は追加スクリプトでは import しない**: trunk は `OLEX2_DEFER_OLEXEX_IMPORTS` のとき `olexex` をあとで import する（わざと）ので、`sys.modules` にあるときだけ触る（無ければ、あとで作られる一覧に最初から入る）。

`olexex.which_program` の差し替えはしない（持ち主の調べの 3）。Olex2 の `which_program` は `Program` の実体を受け取り `execs` を `olx.file.Which` に通す（絶対パスはそのまま）ので、`execs` の絶対パスで足りる。

**`Program` を作ったあとに Olex2 が使う所（2026-12-22、`branches/1.5-ac6`、`1.5-ac7`、trunk のソースを全部たどった。3 つの版で同じ所と違う所）**:

- `ExternalProgramDictionary.addProgram`（`order` を付け、`setdefault`）、`__contains__`（名前の文字列は `programs` の鍵で比べる）、`__iter__`（プログラムを順に）。3 つの版で同じ。`get_program_dictionaries()` は `(SPD, RPD)` を作って覚えるので、`olexex` と `programSettings` が持つ `RPD` は追加スクリプトが足した辞書と同じ実体。`ExternalPrgParameters.defineExternalPrograms()` を呼び直す所（`OV.get_refienment_program_refrerence`、`Analysis`）は新しい辞書を作るので takanawa は無く、`try` の中なので `'?'` が返るだけ。
- 一覧（GUI の選択肢）: `olexex.get_refinement_programs()` が `which_program(prg)`（`prg.execs` を `olx.file.Which` に通し、実在のファイルがあれば出す）を通ったものだけを並べ、`available_refinement_programs` に覚える（4 で作り直させる）。`which_program` は `prg.name in SPD or prg.name in RPD` で `execs` を使う（`execs` が `None` だと落ちるが、takanawa は入れている）。
- 選ぶ: `onRefinementProgramChange` が `RPD.programs[name]`、`sortDefaultMethod(prg)`（`for method in prg`、`method.order`。`(order, method)` を並べ替えるので `order` が重ならないこと。コピーした方法は `addMethod` で付くので重ならない）、`onRefinementMethodChange`（`method in RPD.programs[name].methods`、`programSettings.doProgramSettings`）。`get_refinement_methods` は `methods[name].display`。設定の画面（`programSettings.makeProgramSettingsGUI`）は `program.author` と `program.reference`（trunk は `.replace(";\n", "<br>")`。属性から作った文字列なので空でよい）を文字にする。コマンドラインの設定は `snum.<program_type>.<phil_entry_name>.command_line`（`snum.refinement.XLMP.command_line`、`params.phil` にある）。
- 走らせる: `RunPrg.getProgramMethod` が `RPD.programs[snum.refinement.program]` と `program.methods[method]`、`which_shelx(program)` が `which_program(program)`、`program.name` を文字として使う所（`"XL" in name`、`"xt" in name.lower()`、`"srv" in …`、`name.lower() in ['shelxl', 'xl', 'shelxt', 'xt']` で `-t` を付けるかどうか）は、`takanawa` がどれにも当たらないので `-t` は付かず、ほかの分岐にも入らない。`method_imp/shelx.py` は `olx.file.GetName(フルパス)` のファイル名で `olx.Exec` を呼ぶ。
- CIF（`CifInfo`）: 精密化のとき `prg = RPD.programs[active_node.program]` から `"%s %s (%s)" % (pname, version, prg.brief_reference)` を `_computing_structure_refinement` に、`prg.reference`（trunk は `prg.references` の鍵）を `_publ_section_references` に足す（`try` の中）。1.5 の `get_managed_reference_set()` は**全プログラムの `reference` を `x.replace(...)` する**ので、`reference` が `None` だと CIF を書くところで落ちる（`try` の外）→ takanawa は文字列を渡す（上の 1）。`GetProgramVersionByName('takanawa')` は `''`（`shelxl`、`xt`、`olex2`、`cctbx`、`smtbx` を含む名前だけ版を返す）なので、1.5 の `_computing_structure_refinement` は `takanawa  (takanawa)`、trunk は `brief_reference` が `''` で `takanawa  ()` になる（見た目だけ。Olex2 が作る CIF にだけ出る。0.6.0 からの takanawa の `name.cif` は `takanawa-<版>` と書く）。
- 外す: 追加スクリプトが無い次の起動では、辞書は `defineExternalPrograms()` から新しく作られ、選択肢は `params.phil` のまま（takanawa は無い）。試験は、2 つの版の偽の Olex2 で、登録・一覧・選択・外した後の次の起動まで通す。

### 3.3 渡す takanawa の場所（1 個のファイルの実行ファイル、D-144）

1 個のファイルの takanawa を起動したのは launcher で、中身は利用者のキャッシュに広がり、その中の takanawa が動く。Olex2 に渡すのは、利用者が置いた元のファイル（launcher）。広がったほうを渡すと、新しい版に置き換えたあとも古い版の中身を指したままになる。launcher は、子を起こす前に、自分のフルパスを環境変数 `TAKANAWA_LAUNCHER` に入れる（`packaging/onefile/launcher.c`。Windows は `GetModuleFileNameW`、Linux は `/proc/self/exe`、macOS は `_NSGetExecutablePath` と `realpath`）。**自分のパスが取れなかったときは、親から継いだ値を消す**（ほかの launcher のパスを渡さない）。`olex2.launcher_path()` は、この変数が**実在する絶対パスのファイル**のときだけ使う（偽の値は使わない）。**変数が無ければ「控え無し」**（pip、conda、フォルダ版、ソースの Python。Olex2 では 1 個の実行ファイルを使う、3.6）。控えは、さらに名前が `takanawa`（`takanawa.exe`）のときだけ渡す。

### 3.4 受け入れる危険

同じ利用者が Olex2 を管理者の権限で動かすと、その利用者が書ける追加スクリプト（`%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.py`）が管理者の権限で走る（customScripts.py の部分は、その利用者のフォルダのスクリプトを読むため）。その利用者の権限で動くほかのプログラムが、この追加スクリプトを書き換えれば、管理者の権限のコードが走りうる。普通は Olex2 を管理者で動かさないので、この危険は受け入れる（持ち主の方針）。共有の Olex2 を使う別の利用者のスクリプトは、その人の Olex2 の中でその人の権限で走るだけ。

### 3.5 手で足すとき（署名のある macOS のアプリ）

署名の封印が壊れることを承知で足すなら、`etc/scripts/customScripts.py` の末尾に、次の部分をそのまま足す。**手順**: ① `takanawa --setup-olex2 <olex2.app>` を 1 度実行する。署名のあるアプリには書かずに「署名がある」と知らせて終了コード 1 になるが、**その前に、追加スクリプト `takanawa_olex2.py` が利用者のデータのフォルダに書かれる**（部分が読むのはこれ）。② 下の部分を足す。**外すとき**: `takanawa --remove-olex2 <olex2.app>` は、署名のあるアプリには書かず、手で消す行（何行目から何行目）を知らせて終了コード 1（部分が無ければ「無かった」で 0）。その行を消して、もう 1 度 `--remove-olex2` を実行すると、追加スクリプトが消える（署名のあるアプリの部分は、`--remove-olex2` が取るのではなく、手で消す）。

```python
# >>> takanawa (takanawa --setup-olex2) >>>
# Added by `takanawa --setup-olex2`; `takanawa --remove-olex2` takes it out again.
try:
    import os as _tk_os, sys as _tk_sys
    if _tk_sys.platform.startswith("win"):
        _tk_dir = _tk_os.environ.get("LOCALAPPDATA", "")
    elif _tk_sys.platform == "darwin":
        _tk_dir = _tk_os.path.expanduser("~/Library/Application Support")
    else:
        _tk_dir = _tk_os.environ.get("XDG_DATA_HOME", "")
        if not _tk_os.path.isabs(_tk_dir):
            _tk_dir = _tk_os.path.expanduser("~/.local/share")
    if _tk_os.path.isabs(_tk_dir):
        _tk_dir = _tk_os.path.join(_tk_dir, "takanawa", "olex2")
        if _tk_os.path.isfile(_tk_os.path.join(_tk_dir, "takanawa_olex2.py")):
            _tk_sys.path.append(_tk_dir)
            import takanawa_olex2
except Exception:
    pass
# <<< takanawa (takanawa --setup-olex2) <<<
```

### 3.6 Olex2 が渡す環境変数と 1 個の実行ファイル

Olex2 の起動（`olex2/unirun/main.cpp` の `DoLaunch`）は、本体の `olex2_exe`（Windows は `olex2.dll`）を起こす前に、環境を変える: Windows は `PYTHONHOME=<本体>Python`。macOS と Linux は `PYTHONHOME=<本体>`、Linux は `LD_LIBRARY_PATH`、macOS は `DYLD_LIBRARY_PATH` を `<本体>lib:<本体>ilib:<本体>cctbx/cctbx_build/lib` に**置き換え**、`BOOST_ADAPTBX_FPE_DEFAULT=1`、`BOOST_ADAPTBX_SIGNALS_DEFAULT=1`、`OLEX2_DIR`（macOS）を入れる。3 つの OS とも `PATH` の先頭に本体のフォルダを足す（Windows はコロンでつなぐので、PATH の 1 番目のフォルダが壊れる。takanawa がそこにあると名前では見つからず、控えで動く見込み）。Olex2 が起こす takanawa はこれを継ぐ。

そのあと、Olex2 の Python も環境を変える（`util/pyUtil/PyToolLib/path_utils.py` の `setup_cctbx()` など。1.5-ac7 と trunk）:

| 変数 | takanawa への害 |
|---|---|
| `LIBTBX_BUILD`（`<本体>/cctbx/cctbx_build`） | **ある**。libtbx は自分のファイルより先にこれを見て（`env_config.unpickle`）、Olex2 の Python 3.8 の `libtbx_env` を開いて止まる。launcher が消す（2026-12-22 の 3 回目のレビューで見つかった。前の試験は C++ の側の変数しか入れていなかった） |
| `OPENBLAS_NUM_THREADS`（コア数の 2/3、上限 24） | 止まらない。BLAS のスレッドの数だけに効く（800 パラメータ以上の Cholesky と逆行列。最後の桁が変わりうるが spec §3 の範囲。反射の側の並列の数は `-t` とコアの数で決まる） |
| `OLEX2_CCTBX_DIR`、`FORT_BUFFERED`、trunk の `OMP_WAIT_POLICY` | 見当たらない |

- **1 個の実行ファイル**（PyInstaller のフォルダを launcher が包んだもの）: launcher が、中の takanawa を起こす前に `PYTHONHOME`、`PYTHONPATH`、`LIBTBX_BUILD`、`LD_LIBRARY_PATH`、`DYLD_LIBRARY_PATH` を消す（Windows は前の 3 つ）。**なぜ**: macOS で、Olex2 の `lib` に takanawa のフォルダにあるのと同じ名前のライブラリがあると、`DYLD_LIBRARY_PATH` の先に引かれて中身の違うものが読まれる。2026-12-22 に、macOS（arm64）の古い 1 個の実行ファイル（launcher が変数を消さない）で、takanawa のフォルダにある全部の共有ライブラリと同じ名前の空のライブラリを入れたフォルダを `DYLD_LIBRARY_PATH` に入れると、`Failed to import symbol Py_DecRef from Python shared library` で止まった（`PYTHONHOME` だけ、`PYTHONPATH`、`BOOST_ADAPTBX_*`、`DYLD_FALLBACK_LIBRARY_PATH` では止まらなかった）。今の launcher では同じ入力が最後まで通る。
- **試験**: `tests/unit/test_one_file.py`（launcher が 5 つを消し、ほかの変数は渡す）。`scripts/dev/compare_binary.py --olex2-environment <PyInstaller のフォルダ>` が、その環境（`PYTHONHOME`、読めない `libtbx_env` を置いたフォルダの `LIBTBX_BUILD`、Linux は `LD_LIBRARY_PATH`、macOS は `DYLD_LIBRARY_PATH` に、フォルダにある共有ライブラリと同じ名前の中身の無いライブラリを置いたフォルダ。macOS と Linux は `BOOST_ADAPTBX_*` も。Windows は `PYTHONHOME` と `LIBTBX_BUILD`）で 1 個の実行ファイルを走らせ、env 版と同じ結果か確かめる。`build.yml` の「The one file in the environment that Olex2 gives a program」が、Linux 2 つ（x86_64、arm64）と Windows で走らせる（macOS は `applesilicon=true` のとき）。
- **macOS: OS にもある名前の共有ライブラリは、中身の無い物にしない**（2026-12-22。Actions の run `51080676593`、macOS 15 のランナーで初めて Mac の job を回して見つかった）。確かめの道具が、フォルダの共有ライブラリ全部について中身の無い同名のライブラリを `DYLD_LIBRARY_PATH` に置いていたため、その中の `libc++.1.dylib`（OS にもある名前）が、**launcher 自身**（`libSystem` だけを読む。`otool -L`）の起動のとき、dyld によって OS の `libc++.1.dylib` の代わりに読まれた。これは launcher が環境変数を消す前で、消しても防げない。dyld は、OS の共有キャッシュにある部品を置き換える物（root）に、置き換えられた部品の記号が無いと、それを使う側（Security.framework、DesktopServicesPriv.framework など）の呼び先を `0xBAD4007` にして、1 回ごとに標準出力へ `dyld[…]: symbol '…' missing from root that overrides /usr/lib/libc++.1.dylib. …` を書く。本体は最後まで動き、`.res`・`.lst`・`.fcf` は env 版と同じ（5419 行の違いは標準出力にだけあり、ログに出た最初の 6 行は全部この dyld の行）。手元の macOS 27.3 では行は出ない（launcher が OS の `libc++` の代わりに置いた物を読むのは同じで、`DYLD_PRINT_LIBRARIES=1` で確かめた。中身の無い `libc++` を置いて Security を使う小さな C の試験は終了コード 139 になった）。ランナーの macOS 15 では出る。
  - **本物の Olex2 では起きない**（見込み。Olex2 の Mac 版の配布物は手元に無く、ソースだけを読んだ）: Olex2 の `lib` に同じ名前があれば中身のあるライブラリで、置き換えは Olex2 自身も受ける。中身の無い物が置かれることは無いので、これは確かめの道具の作りの問題。takanawa の `libc++.1.0.dylib`（conda）を `DYLD_LIBRARY_PATH` に置いて Security を使う試験は、終了コード 0 で通った。macOS 27.3 の `/System/Library/Frameworks` と `PrivateFrameworks` の 2849 個のイメージが libc++・libc++abi から使う記号（722 個）は、conda の libc++（libc++abi を再 export する）に全部あった（`dyld_info -imports` と `-exports`。macOS 15 のキャッシュでは見ていない）。同じ見方で、OS のイメージが使う libz・libexpat・liblzma・libffi の記号も、フォルダの物に全部あった（libbz2・libncurses・libssl・libcrypto・libblas などは OS のイメージが使っていない）。
  - **直し**: `compare_binary.py` の `--olex2-environment`（macOS）は、`/usr/lib` か `/usr/lib/system` に同じ名前が OS にある（ファイル、または dyld の共有キャッシュ。`_dyld_shared_cache_contains_path`）ものは、中身の無いライブラリでなく、フォルダの本物の写し（リンクは辿る）を置く。残りは今までどおり中身が無い（takanawa の部品が置き換わったら止まる、という力は変わらない）。launcher は変えていない: launcher は `libSystem` しか読まず、Security などは launcher の段階では読まれない（読まれるのは起こし直したあとの Python。そのときは環境変数が無い）。
  - **launcher が起こし直したあとの環境**: `ps eww` で見ると、Olex2 の `DYLD_LIBRARY_PATH`・`PYTHONHOME`・`LIBTBX_BUILD` は無く、ほかの変数（利用者の `DYLD_FALLBACK_LIBRARY_PATH` など）は残る。launcher が消す `DYLD_*` は `DYLD_LIBRARY_PATH` だけで、Olex2 が決めるのもそれだけ。
  - **試験**: `tests/unit/test_compare_olex2_environment.py`（名前の決め方、macOS の `os_has_library`、macOS で作る環境の中身）、`tests/unit/test_one_file.py`（`DYLD_FALLBACK_LIBRARY_PATH` は渡る）。
  - **直したあとの run**: `51088178452`（`f6ea962`、`--ref fix/mac-olex2-environment -f applesilicon=true`）で、Mac の job の全部の step が通った。「The one file in the environment that Olex2 gives a program」は 17 個（`libc++.1.dylib`、`libz.1.dylib`、`libexpat.1.dylib`、`libffi.dylib`、`liblzma.5.dylib`、`libblas.dylib` など）が写しで、2023082 が env 版と `same`（dyld の行は 0）。
- **pip や conda の `takanawa`** は、Olex2 が渡す `PYTHONHOME` と `LD_LIBRARY_PATH` では動かない見込み（Python のホームが Olex2 の Python 3.8 を指す）。試していない。**Olex2 では 1 個の実行ファイルを使う**（コマンドは、1 個の実行ファイルでない takanawa で実行されたとき、これを知らせる。readme にも書いた）。

## 4. 試験

- `tests/unit/test_olex2.py`（Mac、Linux、Windows の単体試験。どれも `tmp_path` の中だけで、計算機の home やプログラムの場所は読み書きしない。共通の部品は `tests/unit/olex2_support.py`）: 偽の Olex2 のフォルダ（`util/pyUtil` つき）と、OS を `platform` で替えて、足す、2 回足す、外す、外したあと元とバイト単位で同じ（LF、CRLF、CR だけ、末尾に改行なし、空、日本語の UTF-8 と、coding の行のある cp932、BOM、改行が混ざったもの）、目印が整っていない 17 通り（END だけ消えた、BEGIN だけ消えた、2 つある、順が逆、BEGIN・END に書き足し、BEGIN の前に利用者の文、部分の中に利用者の行、部分の行が欠けた）を 3 種の改行で（**どれも、ファイルが 1 バイトも変わらず、おかしい行が知らされる**）、部分の前後に利用者の行がある（元の末尾に改行が無い場合も）、150 通りの乱数のファイル（利用者の行が 1 行も失われず、つながらない）、**0.4.0 の部分の形を今のまま固定して、見つかる・外れる（`PART_OF_0_4_0`）、後の形を足したとき古い形が新しい形に置き換わり、どちらも外せる**、書く各段（新しいファイルを開く、書く、`fsync`、写しを開く、書く、`fsync`、`os.replace`、権限なし）で `OSError` を起こしたとき元のバイト列が変わらず横のファイルが残らないこと、入れ替えのあとの確かめの失敗で元に戻る（権限も戻る）こと、戻せないとき写しの場所が知らされること、シンボリックリンク、権限の移し、壊れた customScripts.py と新しい文法のもの、coding の行の無い cp932 のもの（触らない）、ファイルが無いとき、`customScripts.py` の部分を各 OS で実行して追加スクリプトのフォルダ（コマンドの `addon_directory` と同じ）を選ぶこと、書けないとき（Windows の UAC を偽物で: 引数、終了コード、読み直し、ハンドルが取れないとき、取り消し、管理者でも書けないとき。macOS と Linux の `sudo` の 1 行、追加スクリプトが `sudo` の行より前に利用者の権限で書かれること、`sudo` で動いたときは `customScripts.py` だけ書いて 1 行知らせること）、署名のある macOS のアプリ（setup は書かず追加スクリプトは書く、remove は部分が無ければ 0、あれば消す行を知らせて 1）、`com.apple.quarantine`、別名の takanawa、空白のあるパス、1 個の実行ファイルでない takanawa、Olex2 の探し方（3 つの OS）。
- `tests/unit/test_olex2_versions.py`: 追加スクリプトを、**2 つの形の `Program`**（1.5 と trunk。引数の名前・順・必須は本物のとおり。偽物の引数が本物と同じことも試験する）の偽の Olex2 で読み込む。登録・一覧・選ぶ・走らせるときに Olex2 が `Program` から読むもの・CIF の参照・外したあとの次の起動まで通し、選択肢がファイルの有無によらず足されること（本物の `libtbx.phil` で、保存した構造の設定が読めること）、一覧が起動前に作られていても作り直されること、trunk が `olexex` をあとで import するとき追加スクリプトが先に import しないこと、知らない必須の引数をログとコンソールに名前で知らせて Olex2 が起動すること、2 回読んでも二重にならないこと、PATH に足すのは takanawa が見つからないときだけ、片方が失敗してももう片方が動くこと、ログが UTF-8 で大きくならないこと（本物の Olex2 のコードは repo に入れていない）。
- `tests/unit/test_olex2_user_phil_and_copies.py`（2026-12-23）: `phil_value` の形（上の 2 つの書き方、引用符、注釈、最後の代入、ほかの scope は拾わない、壊れた入力、乱数の入力と深い入れ子で落ちない）、`--remove-olex2` が 3 つの OS の形のデータのフォルダの `user.phil` を見て 2 行知らせること（ファイルのバイト列と mtime が変わらない）、ShelXL なら何も言わず、`<hash>` が複数のとき全部見て、`user.phil` でないファイルは見ないこと、`OLEX2_DATADIR`（と STATIC）、壊れた文字・バイナリ・空・大きすぎる・UTF-16・フォルダ・pipe・読む権限なし・見つけるところが例外のときは何も言わず終了コード 0、外せなかったとき（部分の目印が合わない、UAC に「いいえ」）と `sudo` の下と setup では言わないこと、UAC の道（Windows）でも言うこと、`REMOVED` と `CLIENT` の文、写しを増やさないこと（4 回繰り返しても 2 つ、番号が飛んだ写し、見かけだけ同じ写し、リンク、失敗のときに前からの写しを消さない、コマンドが作ったファイルを消すときも、`sudo` の道、UAC の道）。
- `tests/unit/test_one_file.py`: launcher が `TAKANAWA_LAUNCHER` に置いた場所（コピーした先でも、広がった先でもない）を渡すこと、`PYTHONHOME` などの 5 つ（Windows は 3 つ）を消してほかは渡すこと。

## 5. 確かめたこと（Windows）と、まだ確かめていないこと

### 確かめたこと（Windows、Olex2 1.5 svn.r241d34eb、2026-12-23）

持ち主が Windows の本物の Olex2 1.5（2026.11.06、同梱の Python 3.8.10）で試した。takanawa は main 971aad5 の 1 個の実行ファイルで、空白の無いフォルダに置き、PATH には入れていない。構造は COD 2023249。

- **起動と計算**: R1、wR2、GooF が shelxl と同じ。初回の起動は 4.4 秒（展開こみ）、2 回目からは 1.7 秒。`MKL_VERBOSE` の見出しは oneMKL 2026 Update 3、Intel AVX2（DL Boost）、`lp64 intel_thread`（ci-build.md 13 節の「Intel の CPU で確かめていない」に当たる所。確かめた）。
- **登録**: `--setup-olex2` は Olex2 を自動で見つけ、UAC → `takanawa added` → `Restart Olex2`、終了コード 0。控え（`customScripts.py.takanawa-backup`）もできた。起動後のログ（`takanawa_olex2.log`）に `added takanawa`。2 回目は `was added already`、終了コード 0、UAC は出ない、`customScripts.py` は変わらない。
- **一覧と選び方**: 精密化プログラムの一覧に takanawa が出て、ShelXL と olex2.refine も残る。takanawa を選んで保存し、開き直しても takanawa が選ばれたまま。
- **画面からの精密化**: 3 回続けて最後まで通った（L.S. 20 回の ACTA あり 2 回、CGLS 20 回 1 回。ACTA の警告が出て止まらない。CGLS の回の .ins には ACTA が無かった。理由は未確認）。
- **PATH に足す道（上の 3.2 の 3、旧「確かめていないこと」の 1 つ目）**: 追加スクリプトが `os.environ['PATH']` に足したフォルダは `olx.Exec` に効く。PATH に takanawa が無いまま、画面の Olex2 からも olex2c からも起動した。
- **UAC**: 登録を UAC を通して行い、画面で精密化を最後まで通せた。
- **`--remove-olex2`**: UAC に「はい」: `taken out`、終了コード 0、`customScripts.py` は登録前とハッシュが一致、`%LOCALAPPDATA%\takanawa\olex2` は消え、写しは残る。「いいえ」: `not done (the question was answered no)`、終了コード 1、`customScripts.py` も追加スクリプトも変わらない。
- **launcher が `PYTHONHOME` を消す作り（3.6）は必要**: 別の Python で作った実行ファイルは、Olex2 と同じ `PYTHONHOME` を渡すと `SRE module mismatch` で落ちた。takanawa は落ちない。
- **見つかった問題と直し（`user.phil`）**: takanawa を最後に選んだまま `--remove-olex2` をして、自分の .phil をまだ持たない構造を開くと `OnStructureLoaded` で `KeyError: 'takanawa'`。原因と、コマンドの知らせ方は 3.1 の「`user.phil` を読んで知らせる」。Olex2 で ShelXL を選んで閉じると `default_program = 'ShelXL'` に戻って直る。外す前に ShelXL を選んで閉じておけばこうならない。
- **Refine の欄の「Client」（`user.refinement.client_mode`、既定は False）**: 入っていると、2 回押して 2 回とも `Failed to start the refinement` で止まり、takanawa は起動されない。Olex2 の `method_imp/client.py` の `do_run` が、olex2c のサーバーにつながらないと 1 秒の間を置いて 2 回試しただけであきらめるため（どのプログラムでも通る所）。「もう一度試す」では直らず、Client を外すと直った。別のポートで立てた olex2c に同じ命令を送ると takanawa は最後まで通ったので、つながりさえすればクライアントモードでも動く。→ `--setup-olex2` の終わりの知らせ（`CLIENT`）、readme、試す手順に書いた。
- **Olex2 は takanawa に `-t` を渡さない**（`method_imp/shelx.py`: `set_thread_n` は shelxl、xl、shelxt、xt だけ）ので、Olex2 の Threads の設定（画面の CPU 数）は効かず、takanawa は既定の全部のコアで走る。**数を決める道**: 方法の設定（L.S.、CGLS）の「Command line」の欄に書いたものは、takanawa にもそのまま渡る（持ち主が Threads を `def` にして試し、`-t` が渡ったことを確かめた）。ソース（1.5-ac7。`Method.py` 37〜47 行、`programSettings.py` 118〜126 行、`shelx.py` 54〜84 行、`params.phil` 352 行）: 欄の値は `snum.refinement.XLMP.command_line`（takanawa の `PHIL_ENTRY` が `XLMP` のため）に**構造ごとに**保存され、`Method.run` が読んで `do_run` に渡す。shelxl・xl・shelxt・xt 以外のプログラムでは、空白で区切ってそのまま `olx.Exec` の引数に足し、Threads の値は見ない。なので Threads が `def` 以外でも渡る見込み（確かめたのは `def` だけ）。readme 3 つに書いた（`-t8` のように）。0.5.0 で `--gpu` を足すときも、同じ欄で渡せる見込み（今の takanawa は `--gpu` を知らないので、書くと使い方を出して止まる）。
- **Olex2 が takanawa の警告を error の扱いにすること**: olex2c のログでは、精密化のあと Olex2 が takanawa の警告（`takanawa ignores WPDB`、`no DISP for C`）を拾い、error の扱いで出していた。Olex2 のソース（`gui/RunPrg.py` と `gui15/RunPrg.py` の `refinement_observer`。`procout` の callback）: プログラムの出力の 1 行に `** `（星 2 つと空白）があり、`**…**` の対が取れれば、その間の文を `refinement_has_failed` に足し、終わりに通知の欄に出す（`BAD AFIX CONNECTIVITY`・`ATOM FOR AFIX`、`REFINEMNET UNSTABLE`、`???????` は別の決まった文）。**行の形だけで決め、shelxl の出力か takanawa の出力かは見ない**ので、shelxl の警告（` ** … **` の行）でも同じ扱い。takanawa の警告 ` ** Warning: … **` は shelxl の形のまま。通知が全部 `Warning` を含めば文字がオレンジ、ほかは赤。takanawa の警告の形は変えない。

### まだ確かめていないこと（持ち主が試す）

Windows の Olex2 1.5 だけを試した。次は確かめていない:

- zip の「許可する」（Unblock）と SmartScreen の画面、Windows 以外の本物の Olex2（macOS の許可と署名、Linux の `sudo`、macOS と Linux の launcher）。CI では確かめられない。
- macOS と Linux の `user.phil` の場所（上の 3.1。ソースの読み）と、`OLEX2_DATADIR` の使われ方。
- 追加スクリプトが足す `reference`（1.5 のとき `takanawa, SHELXL-compatible refinement`）が、Olex2 が作る CIF の `_publ_section_references` に入ること。見た目が気になれば、文を替える（trunk は参照が空）。
- trunk が `olexex` を遅く import する設定（`OLEX2_DEFER_OLEXEX_IMPORTS`）で、追加スクリプトが実際に先に走ること。
- macOS の App Management（Ventura 以後の「アプリの変更」の許可）が、署名の無い `olex2.app` の中への書き込みでも出るか。出れば、書けない扱い（`PermissionError`）になり、`sudo` の 1 行と許可の知らせが出る。
- Linux のデスクトップのランチャーから起動した Olex2 が、PATH を継ぐか。
- `/Applications` に管理者が置いた `olex2.app` の持ち主と権限。
- macOS の Gatekeeper が、`com.apple.quarantine` の付いた takanawa を、Olex2 の起動（`wxExecute`）でも止めるか（知らせは出すが、止める条件は確かめていない）。
- Olex2 の macOS 版の配布は Intel 用の 1 つだけ（`olex2-mac64-intel.zip`）で、Apple Silicon では Rosetta 2 で動くはず。そこから arm64 の takanawa を起こせるか。
- Olex2 が入れるほかの環境変数の影響（3.6 の表は、読んだ範囲のもの。`BOOST_ADAPTBX_FPE_DEFAULT` と `BOOST_ADAPTBX_SIGNALS_DEFAULT` は、今の cctbx では読まれない）。`PYTHONHOME` は Windows で確かめた（上）。
- Olex2 1.5（svn.r241d34eb）以外の版の `Program` の引数。知らない必須の引数は名前を知らせて止まるだけ。
- CGLS の回の .ins に ACTA が無かった理由（Olex2 がプログラム名か方法で .ins の ACTA を変えるのか）。takanawa の側の問題ではない見込み。
- Command line の欄に `-t` を書いたとき、Threads が `def` 以外でも渡るか（ソースの読みでは渡る）。

追加スクリプトが使う Olex2 の API（`get_program_dictionaries` の戻り値、`Program` の引数、`.programs`、`addProgram`、`addMethod`、`.words`）と、`Program` を作ったあとの使われ方は、持ち主の調べと、配布された 1.5 の `ExternalPrgParameters.py`・`olexex.py`・`RunPrg.py` など（`branches/1.5-ac6`、`1.5-ac7`）と trunk の読みに沿って書いたもの。Windows の 1.5 では、そのとおりに動いた（上）。

### 試す手順（Olex2 は閉じておく。どれも、takanawa を 1 個のファイルで置く）

**Windows**（2026-12-23 に持ち主が試した。結果は上の「確かめたこと」。やり直すときの手順）

1. **前に試した追加スクリプト（試作）の跡を消す**: `<Olex2>\etc\scripts\customScripts.py` に、前に試した追加スクリプトを読み込む行が残っていれば消し（`# >>> takanawa …` の目印の外にある行。今のコマンドは目印の中だけを自分のものとして扱うので、外の行は消さない）、古い `takanawa_olex2.py` も消す。
2. `C:\Tools\takanawa.exe` に置く。PATH に `C:\Tools` を足してもよい（足さなくても、控えで動く見込み。空白のないフォルダに）。
3. `C:\Tools\takanawa.exe --setup-olex2`。UAC が出たら許す（Olex2 のフォルダごとに 1 回）。`takanawa added` と `Restart Olex2`、終了コード 0。PATH に無ければ、そう知らせる。
4. `<Olex2>\etc\scripts\customScripts.py` の末尾に `# >>> takanawa …` の部分（パスは入っていない）、横に `customScripts.py.takanawa-backup`、`%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.py`。もう一度実行すると `was added already`。
5. Olex2 を起動。コンソールに `takanawa_olex2: added takanawa (…)` が**出たことに加えて、`%LOCALAPPDATA%\takanawa\olex2\takanawa_olex2.log` に今の時刻の更新で `added takanawa` が書かれたこと**を見る（コンソールの行だけでは、前に試した跡の行かもしれない）。出なければ `takanawa_olex2.log` を見る。
6. 構造を開き、精密化プログラムの一覧に takanawa（ShelXL も olex2.refine も今までどおり）、方法に L.S. と CGLS。PATH に `C:\Tools` が無いまま takanawa で精密化できるか（控えと PATH の追加）。ACTA のある構造で `name.cif` ができ、最後まで通ること（0.5.0 までは警告 `ACTA is read but takanawa writes no CIF`）。`Failed to start the refinement` と出たら、Refine の欄の Client のチェックを外して、もう一度（Client が入っていると takanawa は起動されない。「もう一度試す」では直らない）。
7. takanawa を選んで保存し、開き直しても選ばれたまま。`C:\Tools\takanawa.exe` を新しい版に置き換えて、`--setup-olex2` のやり直し無しで新しい版が動く。
8. **外す前に、Olex2 で ShelXL（か olex2.refine）を選んで閉じる**（takanawa を選んだまま外すと、自分の .phil をまだ持たない構造を開いたとき `KeyError: 'takanawa'` が出る。外したあとなら、一度 ShelXL を選び直す）。`C:\Tools\takanawa.exe --remove-olex2` を実行し、UAC に「いいえ」: `answered no`、終了コード 1、customScripts.py は変わらない。もう一度実行して「はい」: customScripts.py が写しと同じ、`%LOCALAPPDATA%\takanawa\olex2` が消え、一覧から takanawa が消える（写しは残る。同じ中身の写しは増えない）。takanawa を選んだまま外したときは、終わりに `user.phil` の場所と直し方が出て、`user.phil` は変わらない。

**macOS**

1. `~/bin/takanawa`（または `/usr/local/bin`。空白のないフォルダに）に置き、ブラウザで取ったなら `xattr -d com.apple.quarantine <パス>`。`olex2.app` は公式の zip を `/Applications` か `~/Applications` に広げたもの（署名無し）。
2. `~/bin/takanawa --setup-olex2`。`takanawa added` と `Restart Olex2`。`~/bin` が PATH に無ければ、そう知らせる。終了コード 0。macOS が「アプリの変更」の許可を求めたら、ターミナルに許可するか、出た `sudo` の行を使う。
3. `olex2.app/Contents/MacOS/etc/scripts/customScripts.py` の末尾に部分、横に写し、`~/Library/Application Support/takanawa/olex2/takanawa_olex2.py`。
4. **Finder から** `olex2.app` を起動（端末からでなく。シェルの PATH を継がない）。コンソールに `takanawa_olex2: added takanawa (…)`、ログの時刻。一覧に takanawa。takanawa で精密化できる（PATH に無いとき控えと PATH の追加で動くか）。`Failed to start the refinement` なら Refine の欄の Client のチェックを外す。
5. **外す前に、Olex2 で ShelXL（か olex2.refine）を選んで閉じる**。`~/bin/takanawa --remove-olex2`: 元に戻り、`~/Library/Application Support/takanawa/olex2` が消える。署名のあるアプリ（持っていれば）には書かず、足すときは追加スクリプトだけが書かれ、外すときは消す行が知らされる。

**Linux**

1. `~/bin/takanawa` に置く（PATH にあること。空白のないフォルダに）。Olex2 は `olex2-linux64.zip` を `~/olex2` に広げたもの。
2. `~/bin/takanawa --setup-olex2`。`takanawa added`、終了コード 0。`/opt/olex2` など利用者の書けない所なら、`sudo <絶対パス> --setup-olex2 /opt/olex2` の行が出て終了コード 1（追加スクリプトは、その前に、自分の `~/.local/share/takanawa/olex2` に書かれている）。その行を実行する（`customScripts.py` だけが書かれる。追加スクリプトは `sudo` なしで書くものだと 1 行知らされるが、もう書いてあるので何もしなくてよい）。`customScripts.py` の持ち主が変わっていないことも見る（`ls -l`）。
3. `<olex2>/etc/scripts/customScripts.py` の末尾に部分、横に写し、`~/.local/share/takanawa/olex2/takanawa_olex2.py`。
4. `<olex2>/start` で起動（端末から、またはデスクトップのランチャーから）。コンソールに `takanawa_olex2: added takanawa (…)`、ログの時刻。takanawa で精密化（`Failed to start the refinement` なら Refine の欄の Client のチェックを外す）。ランチャーから起動して PATH が継がれないとき、控えで動くか。
5. **外す前に、Olex2 で ShelXL（か olex2.refine）を選んで閉じる**。`~/bin/takanawa --remove-olex2`: 元に戻り、`~/.local/share/takanawa/olex2` が消える（`/opt` の Olex2 は `sudo` の行を実行してから、もう 1 度 `--remove-olex2`）。

うまくいかないときに見るファイル: `customScripts.py`（と `.takanawa-backup`）、`takanawa_olex2.log`（追加スクリプトのフォルダ）、Olex2 のコンソール、`user.phil`（上の 3.1 の場所。`user.refinement.default_program`）、Windows は `%APPDATA%\Olex2Data\<hash>\PythonError.log`、構造のフォルダの `olex2.refine_srv.log`（クライアントモード）。精密化だけが失敗するときは、構造の作業用フォルダ（`<構造のフォルダ>/.olex/temp`）の `.lst` と、Olex2 で `spy.SetParam('snum.shelx_output', True)` にしたときに画面へ出る takanawa の出力。
