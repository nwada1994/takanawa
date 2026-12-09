"""Split SHELXL .ins/.res text into records, keeping the original lines.

A record is one instruction or one atom together with its continuation
lines.  Comments and blank lines are records too, so that joining the lines of
all records gives back the input exactly; a .res file can then be written by
replacing only the records whose values changed.

Syntax (SHELXL manual, "Instructions"):
- an instruction or atom starts in column 1; other lines that begin with a
  space are comments, as are REM lines
- '=' at the end of a line continues the instruction on the next line, which
  must begin with a space; everything after '!' or '=' is ignored
- TITL keeps '!' and '=' as part of the title
- the keyword may carry a residue suffix: DFIX_12, SIMU_CLS, HFIX_*
- an atom is a name of up to 4 characters, starting with a letter, that is not
  an instruction name
- nothing after END is read (a .res has Q peaks and WGHT suggestions there)

How SHELXL reads a line beyond that manual text (docs/findings/syntax.md):
- an instruction is known by its first four characters, and what follows them is
  read as parameters: TEMP-100, L.S.2, HKLF4 and AFIX43 are TEMP -100, L.S. 2,
  HKLF 4 and AFIX 43
- a "(" that follows a character other than a blank or ")" starts a new number,
  and ")" is a separator: -173.15(10) is the two numbers -173.15 and 10, so a
  su after a number is an extra number (TEMP and LATT use the first and ignore the
  rest; in FVAR it is another free variable); a "(" that starts a word is part
  of a name and gives an error
"""

from __future__ import annotations

from dataclasses import dataclass, field

INSTRUCTIONS = frozenset("""
    ABIN ACTA AFIX ANIS ANSC ANSR BASF BEDE BIND BLOC BOND BUMP CELL CGLS CHIV
    CONF CONN DAMP DANG DEFS DELU DFIX DISP EADP END EQIV EXTI EXYZ FEND FLAT
    FMAP FRAG FREE FVAR GRID HFIX HKLF HOPE HTAB ISOR LATT LAUE LIST L.S. LONE
    MERG MOLE MORE MOVE MPLA NCSY NEUT OMIT PART PLAN PRIG REM RESI RIGU RTAB
    SADI SAME SFAC SHEL SIMU SIZE SPEC STIR SUMP SWAT SYMM TEMP TIME TITL TWIN
    TWST UNIT WGHT WIGL WPDB XNPD ZERR
""".split())

# record kinds
INSTRUCTION = "instruction"
ATOM = "atom"
Q_PEAK = "q_peak"
COMMENT = "comment"        # REM, blank lines, lines starting with a space
INCLUDE = "include"        # +filename / ++filename
AFTER_END = "after_end"


class LexError(ValueError):
    def __init__(self, line_number, message):
        super().__init__("line %d: %s" % (line_number, message))
        self.line_number = line_number


@dataclass
class Record:
    kind: str
    first_line: int                 # 1-based number of the first physical line
    lines: list[str]                # physical lines, without line terminators
    keyword: str | None = None      # upper case; for atoms the atom name as written
    suffix: str | None = None       # residue suffix of the keyword, e.g. '12', 'CLS', '*'
    words: list[str] = field(default_factory=list)  # arguments, comments removed
    rest: str = ""                  # argument text, comments removed, lines joined

    @property
    def text(self):
        return "\n".join(self.lines)


def _content(line):
    """Text before '!' or '=', and whether the line continues."""
    cut = len(line)
    continued = False
    for i, ch in enumerate(line):
        if ch == "!":
            cut = i
            break
        if ch == "=":
            cut = i
            continued = True
            break
    return line[:cut], continued


SPACES = " \t"


def split_words(text):
    """The words of the parameters of an instruction or atom, as SHELXL reads them:
    ')' and a '(' that follows a character other than a blank or ')' separate words."""
    out = []
    previous = " "
    for i, ch in enumerate(text):
        if ch == "(" and text[i + 1:i + 2] == ")":
            out.append(" () ")      # an empty su is a word that is no number
        elif ch == ")" or (ch == "(" and previous not in SPACES + ")"):
            out.append(" ")
        else:
            out.append(ch)
        previous = ch
    return "".join(out).split()


_LETTERS = frozenset("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")


def _is_atom_name(word):
    return 1 <= len(word) <= 4 and word[0] in _LETTERS


def split_lines(text):
    """Lines of `text` split at LF only (a CR before it is dropped), and the
    line terminator to use when joining them back."""
    newline = "\r\n" if "\r\n" in text else "\n"
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return [line[:-1] if line.endswith("\r") else line for line in lines], newline


def lex(text):
    """List of Records covering every line of `text`."""
    lines, _ = split_lines(text)
    records = []
    i = 0
    after_end = False
    while i < len(lines):
        line = lines[i]
        number = i + 1
        if after_end:
            records.append(Record(AFTER_END, number, [line]))
            i += 1
            continue
        # blank, starting with a space, or only characters such as a form
        # feed or a no-break space that split() takes for white space
        if not line.strip(SPACES) or line[0] in SPACES or not line.split():
            records.append(Record(COMMENT, number, [line]))
            i += 1
            continue
        if line.startswith("+"):
            records.append(Record(INCLUDE, number, [line], rest=line.lstrip("+")))
            i += 1
            continue
        first = line.split()[0].upper()
        if first.startswith(("TITL", "REM")):
            keyword = "TITL" if first.startswith("TITL") else "REM"
            kind = INSTRUCTION if keyword == "TITL" else COMMENT
            rest = line[len(line.split()[0]):].strip(SPACES)
            records.append(Record(kind, number, [line], keyword=keyword,
                                  rest=rest, words=rest.split()))
            i += 1
            continue
        content, continued = _content(line)
        if not content.split():                # e.g. '!comment' in column 1
            records.append(Record(COMMENT, number, [line]))
            i += 1
            continue
        head = content.split()[0]
        keyword, _, suffix = head.partition("_")
        keyword = keyword.upper()
        glued = ""
        if keyword not in INSTRUCTIONS and len(head) > 4 and head[:4].upper() in INSTRUCTIONS:
            # SHELXL knows an instruction by its first four characters (TEMP-100, L.S.2)
            keyword, glued, suffix = head[:4].upper(), head[4:], ""
        physical = [line]
        parts = [glued + content[content.index(head) + len(head):]]
        while continued:
            i += 1
            if i >= len(lines) or (lines[i] and lines[i][0] not in SPACES):
                raise LexError(number, "'=' but no continuation line follows")
            physical.append(lines[i])
            content, continued = _content(lines[i])
            parts.append(content)
        i += 1
        rest = " ".join(p.strip() for p in parts).strip()
        if keyword in INSTRUCTIONS:
            records.append(Record(INSTRUCTION, number, physical, keyword=keyword,
                                  suffix=suffix or None, words=split_words(rest),
                                  rest=rest))
            if keyword == "END":
                after_end = True
        elif _is_atom_name(head):
            kind = Q_PEAK if (head[0] in "Qq" and head[1:].isdigit()) else ATOM
            records.append(Record(kind, number, physical, keyword=head,
                                  words=split_words(rest), rest=rest))
        else:
            raise LexError(number, "neither an instruction nor an atom: %r" % head)
    return records


def join(records, newline="\n", final_newline=True):
    """Text of the records; with the `newline` from split_lines and
    final_newline=True this gives back the text that was lexed."""
    text = newline.join(line for r in records for line in r.lines)
    return text + newline if final_newline and records else text
