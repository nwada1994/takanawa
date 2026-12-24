/* takanawa as one file: this small program with the folder of PyInstaller packed inside it.
 *
 * At the first start it unpacks the folder into the user's cache folder; every later start finds it there and runs it in
 * place.  So the one file costs a start a few milliseconds, not the unpacking that PyInstaller's own one-file form does at
 * every start (docs/spec.md, D-144).
 *
 *   macOS    ~/Library/Caches/takanawa/<version>-<hash>/
 *   Linux    $XDG_CACHE_HOME/takanawa/<version>-<hash>/ (~/.cache without XDG_CACHE_HOME)
 *   Windows  %LOCALAPPDATA%\takanawa\<version>-<hash>\
 *   TAKANAWA_UNPACK_DIR, when it is set, stands for the folder `takanawa` of these.
 *
 * <hash> is that of the contents, so two builds never share a folder.  The folder is made under another name and renamed
 * when it is complete, so a start that is stopped, or two starts at once, leave no half folder under its name.  Each start
 * looks whether every file is there (a cache may be cleaned) and puts back those that are missing; a file that was
 * replaced by another (the user's own build of an LGPL library) is left alone.  When a version is unpacked, the folders
 * of versions that were not started for 30 days are removed: only folders with a name of the form above and the file .used
 * in them, and no link is followed.
 *
 * The program inside is told where this file is, in the environment variable TAKANAWA_LAUNCHER (the full path of the
 * file the user put somewhere, not of the folder it unpacked: `takanawa.exe --setup-olex2` registers that path in Olex2,
 * which then stays right when a new version is unpacked into another folder; docs/findings/olex2.md).
 *
 * The environment of the program that started this one is not the program's: Olex2 starts a program with PYTHONHOME, LIBTBX_BUILD
 * and, on Linux LD_LIBRARY_PATH and on macOS DYLD_LIBRARY_PATH, set to folders of its own (docs/findings/olex2.md, 3.6): libtbx
 * would read the files of Olex2's cctbx, and a library of the same name in one of them would be taken in place of the one in the
 * unpacked folder.  PYTHONHOME, PYTHONPATH, LIBTBX_BUILD, LD_LIBRARY_PATH and DYLD_LIBRARY_PATH are taken away before the program inside is started.
 *
 * packaging/onefile/pack.py makes the packed file (its layout is described there) and compiles this with it.
 *
 * Only system calls and the C library are used: no zlib (the inflate below is takanawa's own).  On Linux the program
 * brings its own _start, so that it asks for glibc 2.17 whatever glibc it was built on; on Windows it uses the Windows API
 * and memcpy/memset of msvcrt.dll, and nothing of MinGW goes in (as scripts/build_native.sh).
 */
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
typedef wchar_t pchar;
#define P(text) L##text
#define SEPARATOR L'\\'
#else
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/types.h>
#ifdef __linux__
#include <sys/syscall.h>
#endif
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <time.h>
#include <unistd.h>
typedef char pchar;
#define P(text) text
#define SEPARATOR '/'
#endif

#define LONGEST 4096            /* characters of a path */
#define DAY 86400

/* ---- the packed folder, in the program itself ---- */

#if defined(__APPLE__)
__asm__(".section __PACKED,__packed\n.globl _tk_packed\n.p2align 4\n_tk_packed:\n.incbin \"" TK_PACKED "\"\n"
        ".globl _tk_packed_end\n_tk_packed_end:\n.byte 0\n.text\n");
#elif defined(_WIN32)
__asm__(".section .packed,\"dr\"\n.globl tk_packed\n.p2align 4\ntk_packed:\n.incbin \"" TK_PACKED "\"\n"
        ".globl tk_packed_end\ntk_packed_end:\n.byte 0\n.text\n");
#else
__asm__(".section .packed,\"a\",%progbits\n.globl tk_packed\n.p2align 4\ntk_packed:\n.incbin \"" TK_PACKED "\"\n"
        ".globl tk_packed_end\ntk_packed_end:\n.byte 0\n.section .note.GNU-stack,\"\",%progbits\n.text\n");
#endif
extern const uint8_t tk_packed[] __attribute__((visibility("hidden")));
extern const uint8_t tk_packed_end[] __attribute__((visibility("hidden")));

typedef struct {
    int kind;                   /* 'd' folder, 'f' file, 'x' executable file, 'l' symbolic link */
    const char *path;           /* UTF-8, '/' between the parts, ends with 0 */
    uint64_t size, packed, offset;
    uint32_t crc;
} Entry;

static uint64_t number(const uint8_t *p, int bytes)
{
    uint64_t value = 0;
    int i;
    for (i = bytes - 1; i >= 0; i--) value = value << 8 | p[i];
    return value;
}

static const char *packed_name(void) { return (const char *)tk_packed + 12; }      /* <version>-<hash> */

static const uint8_t *first_entry(void) { return tk_packed + 12 + strlen(packed_name()) + 1; }

static uint32_t entries(void) { return (uint32_t)number(tk_packed + 8, 4); }

static const uint8_t *next_entry(const uint8_t *p, Entry *e)
{
    e->kind = p[0];
    e->size = number(p + 1, 8);
    e->packed = number(p + 9, 8);
    e->offset = number(p + 17, 8);
    e->crc = (uint32_t)number(p + 25, 4);
    e->path = (const char *)p + 29;
    return p + 29 + strlen(e->path) + 1;
}

/* ---- inflate (RFC 1951) from memory to memory ---- */

typedef struct {
    const uint8_t *in, *end;
    uint64_t bits;
    int have;
} Bits;

typedef struct {
    int bits;                   /* of the index */
    uint16_t entry[1 << 15];    /* symbol << 4 | length of its code; 0: no such code */
} Table;

static Table literals, distances;

static void refill(Bits *b)
{
    while (b->have <= 56 && b->in < b->end) {
        b->bits |= (uint64_t)*b->in++ << b->have;
        b->have += 8;
    }
}

static int take(Bits *b, int n)         /* n <= 16; -1: the data end */
{
    int value;
    if (b->have < n) refill(b);
    if (b->have < n) return -1;
    value = (int)(b->bits & ((1u << n) - 1));
    b->bits >>= n;
    b->have -= n;
    return value;
}

static int symbol(Bits *b, const Table *t)
{
    int entry, length;
    if (b->have < 15) refill(b);
    entry = t->entry[b->bits & ((1u << t->bits) - 1)];
    length = entry & 15;
    if (length == 0 || length > b->have) return -1;
    b->bits >>= length;
    b->have -= length;
    return entry >> 4;
}

static int make_table(Table *t, const uint8_t *lengths, int n)
{
    int count[16], next[16], i, length, code = 0, left = 1;
    memset(count, 0, sizeof count);
    for (i = 0; i < n; i++) count[lengths[i]]++;
    count[0] = 0;
    t->bits = 1;
    for (length = 1; length < 16; length++) {
        code = (code + count[length - 1]) << 1;
        next[length] = code;
        left = (left << 1) - count[length];
        if (left < 0) return -1;
        if (count[length]) t->bits = length;
    }
    memset(t->entry, 0, sizeof t->entry[0] << t->bits);
    for (i = 0; i < n; i++) {
        int reversed = 0, k;
        length = lengths[i];
        if (length == 0) continue;
        code = next[length]++;
        for (k = 0; k < length; k++) reversed |= (code >> k & 1) << (length - 1 - k);
        for (k = reversed; k < 1 << t->bits; k += 1 << length) t->entry[k] = (uint16_t)(i << 4 | length);
    }
    return 0;
}

static int read_tables(Bits *b, int type)
{
    static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    uint8_t lengths[320];
    int i, nlit, ndist, ncode;
    if (type == 1) {
        for (i = 0; i < 288; i++) lengths[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
        if (make_table(&literals, lengths, 288)) return -1;
        for (i = 0; i < 30; i++) lengths[i] = 5;
        return make_table(&distances, lengths, 30);
    }
    nlit = take(b, 5);
    ndist = take(b, 5);
    ncode = take(b, 4);
    if (ncode < 0 || nlit > 29 || ndist > 29) return -1;
    nlit += 257;
    ndist += 1;
    ncode += 4;
    memset(lengths, 0, 19);
    for (i = 0; i < ncode; i++) {
        int length = take(b, 3);
        if (length < 0) return -1;
        lengths[order[i]] = (uint8_t)length;
    }
    if (make_table(&literals, lengths, 19)) return -1;
    for (i = 0; i < nlit + ndist;) {
        int s = symbol(b, &literals), value = 0, repeat;
        if (s < 0) return -1;
        if (s < 16) {
            lengths[i++] = (uint8_t)s;
            continue;
        }
        if (s == 16) {
            if (i == 0) return -1;
            value = lengths[i - 1];
            repeat = take(b, 2);
        } else {
            repeat = take(b, s == 17 ? 3 : 7);
        }
        if (repeat < 0) return -1;
        repeat += s == 18 ? 11 : 3;
        if (i + repeat > nlit + ndist) return -1;
        while (repeat--) lengths[i++] = (uint8_t)value;
    }
    if (lengths[256] == 0 || make_table(&literals, lengths, nlit)) return -1;
    return make_table(&distances, lengths + nlit, ndist);
}

/* 0 when `packed` bytes at `in` are a deflate stream of exactly `size` bytes, which are then at `out` */
static int inflate(const uint8_t *in, uint64_t packed, uint8_t *out, uint64_t size)
{
    static const uint16_t length_base[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83,
                                             99, 115, 131, 163, 195, 227, 258};
    static const uint8_t length_bits[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
    static const uint16_t distance_base[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769,
                                               1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
    static const uint8_t distance_bits[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11,
                                              12, 12, 13, 13};
    Bits b;
    uint64_t at = 0;
    int last = 0;
    b.in = in;
    b.end = in + packed;
    b.bits = 0;
    b.have = 0;
    while (!last) {
        int type;
        last = take(&b, 1);
        type = take(&b, 2);
        if (last < 0 || type < 0 || type == 3) return -1;
        if (type == 0) {
            int length, complement;
            take(&b, b.have & 7);
            length = take(&b, 16);
            complement = take(&b, 16);
            if (length < 0 || complement < 0 || (length ^ complement) != 0xffff) return -1;
            b.in -= b.have / 8;                 /* the whole bytes that were read ahead */
            b.bits = 0;
            b.have = 0;
            if ((uint64_t)(b.end - b.in) < (uint64_t)length || size - at < (uint64_t)length) return -1;
            memcpy(out + at, b.in, (size_t)length);
            b.in += length;
            at += (uint64_t)length;
            continue;
        }
        if (read_tables(&b, type)) return -1;
        for (;;) {
            int s = symbol(&b, &literals), extra;
            uint64_t length, distance;
            if (s < 0) return -1;
            if (s < 256) {
                if (at == size) return -1;
                out[at++] = (uint8_t)s;
                continue;
            }
            if (s == 256) break;
            if (s > 285) return -1;
            extra = take(&b, length_bits[s - 257]);
            if (extra < 0) return -1;
            length = (uint64_t)length_base[s - 257] + (uint64_t)extra;
            s = symbol(&b, &distances);
            if (s < 0 || s > 29) return -1;
            extra = take(&b, distance_bits[s]);
            if (extra < 0) return -1;
            distance = (uint64_t)distance_base[s] + (uint64_t)extra;
            if (distance > at || length > size - at) return -1;
            while (length--) {
                out[at] = out[at - distance];
                at++;
            }
        }
    }
    return at == size ? 0 : -1;
}

static uint32_t crc32(const uint8_t *data, uint64_t size)
{
    static uint32_t table[256];
    uint32_t crc = 0xffffffffu;
    uint64_t i;
    if (table[1] == 0) {
        uint32_t n, value;
        int k;
        for (n = 0; n < 256; n++) {
            for (value = n, k = 0; k < 8; k++) value = value & 1 ? 0xedb88320u ^ value >> 1 : value >> 1;
            table[n] = value;
        }
    }
    for (i = 0; i < size; i++) crc = table[(crc ^ data[i]) & 255] ^ crc >> 8;
    return ~crc;
}

/* ---- paths ---- */

static int length_of(const pchar *p)
{
    int n = 0;
    while (p[n]) n++;
    return n;
}

/* `path` with `more` after it; 0, or -1 when it is too long */
static int add(pchar *path, const pchar *more)
{
    int n = length_of(path), m = length_of(more);
    if (n + m >= LONGEST) return -1;
    memcpy(path + n, more, (size_t)(m + 1) * sizeof(pchar));
    return 0;
}

static int copy(pchar *path, const pchar *from)
{
    path[0] = 0;
    return add(path, from);
}

/* the packed names are UTF-8 with '/' */
static int add_packed(pchar *path, const char *more)
{
#ifdef _WIN32
    int n = length_of(path), i;
    if (!MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, more, -1, path + n, LONGEST - n)) return -1;
    for (i = n; path[i]; i++)
        if (path[i] == L'/') path[i] = L'\\';
    return 0;
#else
    return add(path, more);
#endif
}

static int add_number(pchar *path, uint64_t value)
{
    pchar digits[24];
    int at = 23;
    digits[at] = 0;
    do digits[--at] = (pchar)('0' + value % 10); while (value /= 10);
    return add(path, digits + at);
}

static uint64_t read_digits(const char *text, int n)
{
    uint64_t value = 0;
    int i;
    for (i = 0; i < n && text[i] >= '0' && text[i] <= '9'; i++) value = value * 10 + (uint64_t)(text[i] - '0');
    return value;
}

/* ---- the operating system ---- */

#define TOO_LONG P("the path is too long")
#define NO_HOME P("there is no home folder to unpack into")
#define NOT_ABSOLUTE P("TAKANAWA_UNPACK_DIR is not an absolute path")

static int base_is_given;       /* by TAKANAWA_UNPACK_DIR: it may be a place that others write to */

static int remove_tree(pchar *path);

#ifdef _WIN32

static void say(const pchar *text)
{
    static char bytes[4 * LONGEST];
    HANDLE out = GetStdHandle(STD_OUTPUT_HANDLE);
    DWORD done, mode;
    int n;
    if (GetConsoleMode(out, &mode)) {
        WriteConsoleW(out, text, (DWORD)length_of(text), &done, NULL);
        return;
    }
    n = WideCharToMultiByte(CP_UTF8, 0, text, -1, bytes, (int)sizeof bytes, NULL, NULL);
    if (n > 1) WriteFile(out, bytes, (DWORD)(n - 1), &done, NULL);
}

static uint64_t now(void)
{
    FILETIME t;
    GetSystemTimeAsFileTime(&t);
    return (((uint64_t)t.dwHighDateTime << 32 | t.dwLowDateTime) - 116444736000000000ull) / 10000000u;
}

static uint64_t process_number(void) { return GetCurrentProcessId(); }
static uint64_t error_number(void) { return GetLastError(); }

/* a virus scanner holds a file that was just made for a moment, and a file that was removed while it was held stays as a "delete
   pending" name that keeps its folder from being removed: a removal that does nothing is tried again, for 1.5 seconds in all */
static int wait_for_the_scanner(int tries) { if (tries > 15) return 0; Sleep(100); return 1; }

static uint8_t *memory(uint64_t size) { return HeapAlloc(GetProcessHeap(), 0, (SIZE_T)size + 1); }
static void give_back(uint8_t *p) { HeapFree(GetProcessHeap(), 0, p); }

static int make_new_folder(const pchar *path) { return CreateDirectoryW(path, NULL) ? 0 : -1; }
static int exists_already(void) { return GetLastError() == ERROR_ALREADY_EXISTS; }
static int too_long(void) { return GetLastError() == ERROR_PATH_NOT_FOUND || GetLastError() == ERROR_FILENAME_EXCED_RANGE; }

static int is_folder(const pchar *path)
{
    DWORD kind = GetFileAttributesW(path);
    return kind != INVALID_FILE_ATTRIBUTES && kind & FILE_ATTRIBUTE_DIRECTORY;
}

static int somebody_elses(const pchar *path) { (void)path; return 0; }         /* (README.txt: a folder of your own) */

/* a file or folder of this name is there; an empty file counts only when it should be empty */
static int is_there(const pchar *path, const Entry *e)
{
    WIN32_FILE_ATTRIBUTE_DATA found;
    if (!GetFileAttributesExW(path, GetFileExInfoStandard, &found)) return 0;
    return e->kind == 'd' || e->size == 0 || found.nFileSizeLow || found.nFileSizeHigh;
}

static int write_file(const pchar *path, const uint8_t *data, uint64_t size, int executable, int durable)
{
    HANDLE out = CreateFileW(path, GENERIC_WRITE, 0, NULL, CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, NULL);
    int bad = 0;
    (void)executable;
    if (out == INVALID_HANDLE_VALUE) return -1;
    while (size && !bad) {
        DWORD piece = size > 1 << 26 ? 1 << 26 : (DWORD)size, done = 0;
        bad = !WriteFile(out, data, piece, &done, NULL) || done == 0;
        data += done;
        size -= done;
    }
    if (bad) {
        DWORD why = GetLastError();
        CloseHandle(out);
        SetLastError(why);
        return -1;
    }
    if (durable) FlushFileBuffers(out);         /* the folder gets its name only when its files are on the disk */
    return CloseHandle(out) ? 0 : -1;
}

static int make_link(const char *target, const pchar *path)
{
    (void)target;
    (void)path;
    return -1;                  /* pack.py puts no link in a Windows folder */
}

static int read_small(const pchar *path, char *text, int size)          /* the bytes read, -1 without the file */
{
    HANDLE in = CreateFileW(path, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, NULL, OPEN_EXISTING, 0, NULL);
    DWORD done = 0;
    BOOL good;
    if (in == INVALID_HANDLE_VALUE) return -1;
    good = ReadFile(in, text, (DWORD)size, &done, NULL);
    CloseHandle(in);
    return good ? (int)done : -1;
}

/* a virus scanner may hold the new files open for a moment */
static int rename_folder(const pchar *from, const pchar *to)
{
    int tries;
    for (tries = 0; tries < 100; tries++) {
        DWORD why;
        if (MoveFileExW(from, to, 0)) return 0;
        why = GetLastError();
        if (why != ERROR_ACCESS_DENIED && why != ERROR_SHARING_VIOLATION) return -1;
        if (GetFileAttributesW(to) != INVALID_FILE_ATTRIBUTES) return -1;
        Sleep(100);
    }
    return -1;
}

static int rename_file(const pchar *from, const pchar *to) { return MoveFileExW(from, to, MOVEFILE_REPLACE_EXISTING) ? 0 : -1; }

static int remove_one(const pchar *path)        /* a file, a link or an empty folder */
{
    DWORD found = GetFileAttributesW(path);
    if (found == INVALID_FILE_ATTRIBUTES) return -1;
    return (found & FILE_ATTRIBUTE_DIRECTORY ? RemoveDirectoryW(path) : DeleteFileW(path)) ? 0 : -1;
}

/* `call` for each name in the folder (none when `folder` is a link); how many of the calls gave 0 */
static int each_name(pchar *folder, int (*call)(const pchar *, const pchar *))
{
    WIN32_FIND_DATAW *found;
    int n = length_of(folder), done = 0;
    HANDLE list;
    DWORD kind = GetFileAttributesW(folder);
    if (kind == INVALID_FILE_ATTRIBUTES || !(kind & FILE_ATTRIBUTE_DIRECTORY) || kind & FILE_ATTRIBUTE_REPARSE_POINT) return 0;
    found = (WIN32_FIND_DATAW *)memory(sizeof *found);
    if (!found) return 0;
    if (add(folder, L"\\*")) { give_back((uint8_t *)found); return 0; }
    list = FindFirstFileW(folder, found);
    folder[n] = 0;
    if (list != INVALID_HANDLE_VALUE) {
        do {
            const pchar *name = found->cFileName;
            if (!(name[0] == L'.' && (name[1] == 0 || (name[1] == L'.' && name[2] == 0)))) done += call(folder, name) == 0;
        } while (FindNextFileW(list, found));
        FindClose(list);
    }
    give_back((uint8_t *)found);
    return done;
}

/* the folder to unpack into; NULL, or why there is none */
static const pchar *find_base(pchar *base)
{
    DWORD n = GetEnvironmentVariableW(L"TAKANAWA_UNPACK_DIR", base, LONGEST), i;
    if (n > 0 && n < LONGEST) {
        base_is_given = 1;
        for (i = 0; base[i]; i++)
            if (base[i] == L'/') base[i] = L'\\';
        return (base[0] == L'\\' && base[1] == L'\\') || (base[0] && base[1] == L':' && base[2] == L'\\') ? NULL : NOT_ABSOLUTE;
    }
    n = GetEnvironmentVariableW(L"LOCALAPPDATA", base, LONGEST);
    return n == 0 || n >= LONGEST || add(base, L"\\takanawa") ? NO_HOME : NULL;
}

static BOOL WINAPI leave_it_to_the_child(DWORD event)
{
    (void)event;
    return TRUE;                /* Ctrl-C goes to both; the child ends, and this program with it */
}

/* TAKANAWA_LAUNCHER: the full path of this file, which the child inherits; where it cannot be found the variable of the
 * parent is taken away (it is that of another launcher, not this one) */
static void tell_where_this_file_is(void)
{
    static wchar_t self[LONGEST];
    DWORD n = GetModuleFileNameW(NULL, self, LONGEST);
    SetEnvironmentVariableW(L"TAKANAWA_LAUNCHER", n > 0 && n < LONGEST ? self : NULL);
}

/* what a program that started this one (Olex2) has put into the environment for its own Python and cctbx: libtbx reads
 * LIBTBX_BUILD before it looks for the files that takanawa brings, and stops at those of another Python */
static void leave_the_environment_of_others(void)
{
    SetEnvironmentVariableW(L"PYTHONHOME", NULL);
    SetEnvironmentVariableW(L"PYTHONPATH", NULL);
    SetEnvironmentVariableW(L"LIBTBX_BUILD", NULL);
}

static int run(const pchar *program, char **arguments)
{
    static STARTUPINFOW start;
    static PROCESS_INFORMATION child;
    static JOBOBJECT_EXTENDED_LIMIT_INFORMATION limit;
    HANDLE job = CreateJobObjectW(NULL, NULL);
    DWORD code = 1;
    (void)arguments;
    /* when this program is ended from outside (ShelXle), the child ends too */
    limit.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
    if (job) SetInformationJobObject(job, JobObjectExtendedLimitInformation, &limit, sizeof limit);
    GetStartupInfoW(&start);
    start.lpReserved = NULL;
    tell_where_this_file_is();
    leave_the_environment_of_others();
    SetConsoleCtrlHandler(leave_it_to_the_child, TRUE);
    if (!CreateProcessW(program, GetCommandLineW(), NULL, NULL, TRUE, CREATE_SUSPENDED, NULL, NULL, &start, &child)) return -1;
    if (job) AssignProcessToJobObject(job, child.hProcess);
    ResumeThread(child.hThread);
    WaitForSingleObject(child.hProcess, INFINITE);
    GetExitCodeProcess(child.hProcess, &code);
    ExitProcess(code);
}

#else

static void say(const pchar *text)
{
    fputs(text, stdout);
    fflush(stdout);
}

static uint64_t now(void) { return (uint64_t)time(NULL); }
static uint64_t process_number(void) { return (uint64_t)getpid(); }
static uint64_t error_number(void) { return (uint64_t)errno; }

/* (a file that cannot be removed here is a permission, which time does not change) */
static int wait_for_the_scanner(int tries) { (void)tries; return 0; }
static uint8_t *memory(uint64_t size) { return malloc((size_t)size + 1); }
static void give_back(uint8_t *p) { free(p); }

static int make_new_folder(const pchar *path) { return mkdir(path, 0755); }
static int exists_already(void) { return errno == EEXIST; }
static int too_long(void) { return errno == ENAMETOOLONG; }

static int is_folder(const pchar *path)
{
    int in = open(path, O_RDONLY | O_DIRECTORY);
    if (in >= 0) close(in);
    return in >= 0;
}

/* a folder of another user (not root), who could have put any program into it */
static int somebody_elses(const pchar *path)
{
    struct stat found;
    int in = open(path, O_RDONLY | O_DIRECTORY), known;
    if (in < 0) return 0;
#ifdef __linux__
    known = syscall(SYS_fstat, in, &found) == 0;          /* (fstat() would ask for glibc 2.33) */
#else
    known = fstat(in, &found) == 0;
#endif
    close(in);
    return known && found.st_uid != geteuid() && found.st_uid != 0;
}

/* a file or folder of this name is there; an empty file counts only when it should be empty.  (Not stat(): a program
   linked on a new Linux would ask for the stat of glibc 2.33.) */
static int is_there(const pchar *path, const Entry *e)
{
    off_t size;
    int in;
    char target;
    if (e->kind == 'l' && readlink(path, &target, 1) >= 0) return 1;          /* (what it points to has an entry of its own) */
    if (e->kind == 'd' || e->kind == 'l') return access(path, F_OK) == 0;
    if (e->kind == 'x' && access(path, X_OK)) return 0;
    in = open(path, O_RDONLY);
    if (in < 0) return 0;
    size = lseek(in, 0, SEEK_END);
    close(in);
    return size > 0 || e->size == 0;
}

static int write_file(const pchar *path, const uint8_t *data, uint64_t size, int executable, int durable)
{
    int out = open(path, O_WRONLY | O_CREAT | O_TRUNC | O_NOFOLLOW, executable ? 0755 : 0644);
    if (out < 0) return -1;
    while (size) {
        ssize_t done = write(out, data, size > 1 << 26 ? 1 << 26 : (size_t)size);
        if (done < 0 && errno == EINTR) continue;
        if (done <= 0) {
            int why = errno;
            close(out);
            errno = why;
            return -1;
        }
        data += done;
        size -= (uint64_t)done;
    }
    if (durable) fsync(out);    /* the folder gets its name only when its files are on the disk */
    return close(out);
}

static int make_link(const char *target, const pchar *path) { return symlink(target, path); }

static int read_small(const pchar *path, char *text, int size)          /* the bytes read, -1 without the file */
{
    int in = open(path, O_RDONLY), done;
    if (in < 0) return -1;
    done = (int)read(in, text, (size_t)size);
    close(in);
    return done;
}

static int rename_folder(const pchar *from, const pchar *to) { return rename(from, to); }
static int rename_file(const pchar *from, const pchar *to) { return rename(from, to); }

static int remove_one(const pchar *path) { return unlink(path) == 0 || rmdir(path) == 0 ? 0 : -1; }

/* `call` for each name in the folder (none when `folder` is a link); how many of the calls gave 0 */
static int each_name(pchar *folder, int (*call)(const pchar *, const pchar *))
{
    int in = open(folder, O_RDONLY | O_DIRECTORY | O_NOFOLLOW), done = 0;
    DIR *list = in < 0 ? NULL : fdopendir(in);
    struct dirent *found;
    if (!list) {
        if (in >= 0) close(in);
        return 0;
    }
    while ((found = readdir(list)) != NULL)
        if (strcmp(found->d_name, ".") && strcmp(found->d_name, "..")) done += call(folder, found->d_name) == 0;
    closedir(list);
    return done;
}

/* the folder to unpack into; NULL, or why there is none */
static const pchar *find_base(pchar *base)
{
    const char *given = getenv("TAKANAWA_UNPACK_DIR"), *home = getenv("HOME");
    if (given && given[0]) {
        base_is_given = 1;
        return given[0] != '/' ? NOT_ABSOLUTE : copy(base, given) ? TOO_LONG : NULL;
    }
#ifndef __APPLE__
    given = getenv("XDG_CACHE_HOME");
    if (given && given[0] == '/') return copy(base, given) || add(base, "/takanawa") ? TOO_LONG : NULL;
#endif
    if (!home || home[0] != '/') return NO_HOME;
#ifdef __APPLE__
    return copy(base, home) || add(base, "/Library/Caches/takanawa") ? TOO_LONG : NULL;
#else
    return copy(base, home) || add(base, "/.cache/takanawa") ? TOO_LONG : NULL;
#endif
}

/* TAKANAWA_LAUNCHER: the full path of this file (links resolved), which the program inherits; where it cannot be found
 * the variable of the parent is taken away (it is that of another launcher, not this one) */
static void tell_where_this_file_is(void)
{
    static char self[LONGEST];
#ifdef __APPLE__
    uint32_t size = sizeof self;
    char *real;
    if (_NSGetExecutablePath(self, &size) == 0 && (real = realpath(self, NULL)) != NULL) {
        setenv("TAKANAWA_LAUNCHER", real, 1);
        free(real);
        return;
    }
#else
    ssize_t n = readlink("/proc/self/exe", self, sizeof self - 1);
    if (n > 0) {
        self[n] = 0;
        setenv("TAKANAWA_LAUNCHER", self, 1);
        return;
    }
#endif
    unsetenv("TAKANAWA_LAUNCHER");
}

/* what a program that started this one (Olex2) has put into the environment for its own Python, cctbx and libraries: libtbx
 * reads LIBTBX_BUILD before it looks for the files that takanawa brings, and stops at those of another Python */
static void leave_the_environment_of_others(void)
{
    unsetenv("PYTHONHOME");
    unsetenv("PYTHONPATH");
    unsetenv("LIBTBX_BUILD");
    unsetenv("LD_LIBRARY_PATH");
    unsetenv("DYLD_LIBRARY_PATH");
}

static int run(const pchar *program, char **arguments)
{
    arguments[0] = (char *)program;
    tell_where_this_file_is();
    leave_the_environment_of_others();
    execv(program, arguments);
    return -1;
}

#endif

/* ---- unpacking ---- */

static const pchar separator[2] = {SEPARATOR, 0};

static int make_folder(const pchar *path) { return make_new_folder(path) == 0 || exists_already() ? 0 : -1; }

static int remove_child(const pchar *folder, const pchar *name)
{
    pchar *path = (pchar *)memory(LONGEST * sizeof(pchar));
    int bad = -1;
    if (!path) return -1;
    if (copy(path, folder) == 0 && add(path, separator) == 0 && add(path, name) == 0) bad = remove_tree(path);
    give_back((uint8_t *)path);
    return bad;
}

/* removes a file or a folder with what is in it; a link is removed, not followed */
static int remove_tree(pchar *path)
{
    if (remove_one(path) == 0) return 0;
    /* a folder that is read while its files go may skip some of them: look again, as long as something goes */
    while (each_name(path, remove_child) > 0)
        if (remove_one(path) == 0) return 0;
    return -1;
}

static int is_used_file(const pchar *name) { return name[0] == '.' && name[1] == 'u' && name[2] == 's' && name[3] == 'e' && name[4] == 'd' && !name[5]; }

static int remove_child_but_used(const pchar *folder, const pchar *name) { return is_used_file(name) ? -1 : remove_child(folder, name); }

static int is_other(const pchar *folder, const pchar *name) { (void)folder; return is_used_file(name) ? -1 : 0; }

/* a folder of ours; .used goes last, so that what is left (a stopped removal, files that cannot be removed) is still known as ours.
   `patient`: the folder is the one that this start unpacked and does not need (another start was faster): what a virus scanner
   holds for a moment is waited for (wait_for_the_scanner, Windows), so that no `~new` folder is left; the removal of an old
   version does not wait (it may be in use by another start, and a start does not wait for that) */
static int remove_version(pchar *root, int patient)
{
    int tries = 0, bad;
    for (;;) {
        while (each_name(root, remove_child_but_used) > 0) {}
        bad = each_name(root, is_other) ? -1 : remove_tree(root);
        if (!bad || !patient || !wait_for_the_scanner(++tries)) return bad;
    }
}

/* the folder `root` gets the time of its last start, which clean_one reads */
static void mark_used(const pchar *root)
{
    static pchar path[LONGEST];
    char text[24];
    uint64_t t = now();
    int at = 24;
    do text[--at] = (char)('0' + t % 10); while (t /= 10);
    if (copy(path, root) == 0 && add_packed(path, "/.used") == 0) write_file(path, (const uint8_t *)text + at, (uint64_t)(24 - at), 0, 0);
}

/* 1: the name of an unpacked folder, <version>-<12 hex digits>; 2: of one that is being made, with ~new<digits> after it; 0: of neither */
static int kind_of_name(const pchar *name)
{
    static const pchar mark[] = P("~new");
    int n = length_of(name), i, end = n;
    for (i = n; i > 0 && name[i - 1] >= '0' && name[i - 1] <= '9'; i--) {}
    if (i < n && i >= 4 && !memcmp(name + i - 4, mark, 4 * sizeof(pchar))) end = i - 4;
    if (end < 14 || name[0] < '0' || name[0] > '9' || name[end - 13] != '-') return 0;
    for (i = end - 12; i < end; i++)
        if (!((name[i] >= '0' && name[i] <= '9') || (name[i] >= 'a' && name[i] <= 'f'))) return 0;
    return end < n ? 2 : 1;
}

/* a folder of ours that was not started for 30 days, or that an unpacking left an hour ago */
static int clean_one(const pchar *base, const pchar *name)
{
    static pchar path[LONGEST];
    char text[24];
    int n, kind = kind_of_name(name);
    uint64_t used;
    if (!kind || copy(path, base) || add(path, separator) || add(path, name) || add_packed(path, "/.used")) return -1;
    n = read_small(path, text, (int)sizeof text);
    if (n <= 0) return -1;
    used = read_digits(text, n);
    if (used == 0 || used + (uint64_t)(kind == 2 ? 3600 : 30 * DAY) > now()) return -1;
    path[length_of(path) - 6] = 0;
    return remove_version(path, 0);
}

static int complete(const pchar *root)
{
    static pchar path[LONGEST];
    const uint8_t *p = first_entry();
    uint32_t i, n = entries();
    int length;
    if (copy(path, root) || add_packed(path, "/")) return 0;
    length = length_of(path);
    for (i = 0; i < n; i++) {
        Entry e;
        p = next_entry(p, &e);
        path[length] = 0;
        if (add_packed(path, e.path) || !is_there(path, &e)) return 0;
    }
    return 1;
}

#define DAMAGED P("this program file is damaged: download it again")
#define CANNOT_MAKE P("cannot make the folder")
#define CANNOT_WRITE P("cannot write the file (is the disk full?)")

/* The files of the packed folder that are not under `root` yet; NULL, or what could not be done (with `at` the file).  In a folder that
   is in use (`number` is not 0) each file is written beside its place and renamed, so that no other start sees half of it. */
static const pchar *unpack(const pchar *root, pchar *at, uint64_t number)
{
    static pchar beside[LONGEST];
    const uint8_t *p = first_entry();
    uint32_t i, n = entries();
    int length;
    if (copy(at, root) || add_packed(at, "/")) return TOO_LONG;
    length = length_of(at);
    for (i = 0; i < n; i++) {
        Entry e;
        uint8_t *out;
        int bad;
        p = next_entry(p, &e);
        at[length] = 0;
        if (add_packed(at, e.path)) return TOO_LONG;
        if (number && is_there(at, &e)) continue;
        if (e.offset > (uint64_t)(tk_packed_end - tk_packed) || e.packed > (uint64_t)(tk_packed_end - tk_packed) - e.offset) return DAMAGED;
        if (e.kind == 'd') {
            if (make_folder(at)) return too_long() ? TOO_LONG : CANNOT_MAKE;
            continue;
        }
        out = memory(e.size);
        if (!out) return P("not enough memory");
        if (inflate(tk_packed + e.offset, e.packed, out, e.size) || crc32(out, e.size) != e.crc) {
            give_back(out);
            return DAMAGED;
        }
        out[e.size] = 0;
        if (e.kind == 'l') {
            bad = make_link((const char *)out, at);
        } else if (number) {
            bad = copy(beside, at) || add(beside, P("~new")) || add_number(beside, number);
            if (!bad) bad = write_file(beside, out, e.size, e.kind == 'x', 1) || rename_file(beside, at);
        } else {
            bad = write_file(at, out, e.size, e.kind == 'x', 1);
        }
        give_back(out);
        if (bad && !(number && is_there(at, &e))) return too_long() ? TOO_LONG : CANNOT_WRITE;
    }
    return NULL;
}

/* the folder and those above it */
static int make_folders(pchar *path)
{
    int i;
    for (i = 1; path[i]; i++) {
        if (path[i] == SEPARATOR) {
            path[i] = 0;
            make_folder(path);
            path[i] = SEPARATOR;
        }
    }
    return make_folder(path);
}

static int stop(const pchar *why, const pchar *path, uint64_t error)
{
    static pchar text[2 * LONGEST];
    text[0] = 0;
    add(text, P("\n ** takanawa cannot start: "));
    add(text, why);
    if (path) {
        add(text, P(": "));
        add(text, path);
    }
    if (error) {
        add(text, P(" (error "));
        add_number(text, error);
        add(text, P(")"));
    }
    add(text, P(" **\n ** takanawa unpacks itself once into that folder; TAKANAWA_UNPACK_DIR can name another one **\n\n"));
    say(text);
    return 1;
}

static int start(char **arguments)
{
    static pchar base[LONGEST], root[LONGEST], fresh[LONGEST], text[LONGEST], at[LONGEST];
    const pchar *why = find_base(base);
    if (why) return stop(why, NULL, 0);
    if (copy(root, base) || add(root, separator) || add_packed(root, packed_name())) return stop(TOO_LONG, base, 0);
    if (base_is_given && somebody_elses(root)) return stop(P("the unpacked folder belongs to another user"), root, 0);
    if (!complete(root)) {
        uint64_t number = now() * 100000 + process_number() % 100000, error = 0;
        int length, tries, there;
        if (make_folders(base)) return stop(CANNOT_MAKE, base, error_number());
        text[0] = 0;
        add(text, P(" takanawa "));
        add_packed(text, packed_name());
        add(text, P(": the first start unpacks the program, once, into\n "));
        add(text, base);
        add(text, P("\n (this start and the first refinement can take half a minute each; later ones do not)\n\n"));
        say(text);
        why = NULL;
        there = is_folder(root);
        if (!there) {
            /* a new folder: under a name that no other start has, also none of another computer that shares the cache */
            if (copy(fresh, root) || add(fresh, P("~new"))) return stop(TOO_LONG, base, 0);
            length = length_of(fresh);
            for (tries = 0; tries < 100; tries++) {
                fresh[length] = 0;
                if (add_number(fresh, number + (uint64_t)tries)) return stop(TOO_LONG, base, 0);
                if (make_new_folder(fresh) == 0) break;
                if (!exists_already()) return stop(too_long() ? TOO_LONG : CANNOT_MAKE, fresh, error_number());
            }
            if (tries == 100) return stop(CANNOT_MAKE, fresh, error_number());
            mark_used(fresh);
            why = unpack(fresh, at, 0);
            error = error_number();
            if (!why && rename_folder(fresh, root)) {
                error = error_number();
                if (!is_folder(root)) {
                    why = P("cannot rename the new folder to");
                    copy(at, root);
                }
                there = 1;      /* another start was faster */
            }
            if (why || there) remove_version(fresh, 1);
        }
        /* a folder that has lost files, which are put back (another start may be using it) */
        if (!why && there) {
            why = unpack(root, at, number);
            error = error_number();
        }
        if (why) return stop(why, at, why[0] == 'c' ? error : 0);          /* "cannot ...": the system said no */
        each_name(base, clean_one);
    }
    mark_used(root);
    copy(at, root);
#ifdef _WIN32
    add(at, L"\\takanawa.exe");
#else
    add(at, "/takanawa");
#endif
    run(at, arguments);
    return stop(P("cannot run"), at, error_number());
}

/* ---- the entry ---- */

#if defined(_WIN32)

void tk_start(void)
{
    ExitProcess((UINT)start(NULL));
}

#elif defined(__linux__)

static int tk_main(int argc, char **argv, char **environment)
{
    (void)argc;
    (void)environment;
    return start(argv);
}

/* the C library's start-up files of a new Linux ask for glibc 2.34 */
extern int __libc_start_main(int (*)(int, char **, char **), int, char **, void (*)(void), void (*)(void), void (*)(void), void *);
#if defined(__x86_64__)
__asm__(".symver __libc_start_main,__libc_start_main@GLIBC_2.2.5");
__asm__(".text\n.globl _start\n.type _start,@function\n_start:\nxorl %ebp,%ebp\nmovq %rsp,%rdi\nmovq %rdx,%rsi\nandq $-16,%rsp\n"
        "call tk_enter\nhlt\n");
#elif defined(__aarch64__)
__asm__(".symver __libc_start_main,__libc_start_main@GLIBC_2.17");
__asm__(".text\n.globl _start\n.type _start,%function\n_start:\nmov x29,#0\nmov x30,#0\nmov x1,x0\nmov x0,sp\nbl tk_enter\nbrk #1\n");
#endif

__attribute__((used, visibility("hidden"))) void tk_enter(uintptr_t *stack, void (*finish)(void))
{
    __libc_start_main(tk_main, (int)stack[0], (char **)(stack + 1), NULL, NULL, finish, stack);
}

#else

int main(int argc, char **argv)
{
    (void)argc;
    return start(argv);
}

#endif
