import pytest

from takanawa.shelx import lexer

TEXT = """\
TITL test in P2(1) ! not a comment = not a continuation
CELL 0.71073 10 11 12 90 100 90
rem lower-case comment
 indented line is a comment

SFAC C H O
acta
DFIX_12 1.54 C1 C2 ! comment
SIMU 0.01 0.02 2 C1 =
   C2 C3 ! comment after continuation
C1    1    0.1  0.2  0.3  11.00000  0.02  0.03 =
         0.04  0.001  0.002  0.003
Q1    1   0.5  0.5  0.5  11.00000  0.05    1.20
HKLF 4
END
WGHT 0.1 0.2
Q2 1 0.1 0.1 0.1 11.0 0.05 0.9
"""


def test_round_trip():
    records = lexer.lex(TEXT)
    assert lexer.join(records) == TEXT


def test_records():
    records = lexer.lex(TEXT)
    kinds = [(r.kind, r.keyword) for r in records]
    assert kinds[:7] == [
        ("instruction", "TITL"), ("instruction", "CELL"), ("comment", "REM"),
        ("comment", None), ("comment", None), ("instruction", "SFAC"),
        ("instruction", "ACTA")]
    titl = records[0]
    assert titl.rest == "test in P2(1) ! not a comment = not a continuation"
    dfix = records[7]
    assert (dfix.keyword, dfix.suffix, dfix.words) == ("DFIX", "12", ["1.54", "C1", "C2"])
    simu = records[8]
    assert simu.words == ["0.01", "0.02", "2", "C1", "C2", "C3"]
    assert len(simu.lines) == 2
    atom = records[9]
    assert atom.kind == "atom" and atom.keyword == "C1"
    assert len(atom.words) == 11
    assert records[10].kind == "q_peak"
    assert [r.kind for r in records[-2:]] == ["after_end", "after_end"]


def test_continuation_without_next_line():
    with pytest.raises(lexer.LexError):
        lexer.lex("SFAC C =\nUNIT 1\n")


def test_unknown_word():
    with pytest.raises(lexer.LexError):
        lexer.lex("1ABC 1 2 3\n")


def test_crlf_round_trip():
    text = TEXT.replace("\n", "\r\n")
    lines, newline = lexer.split_lines(text)
    assert newline == "\r\n"
    assert lexer.join(lexer.lex(text), newline) == text


def test_comment_glued_to_keyword():
    records = lexer.lex("ACTA!comment\nSFAC C\n")
    assert (records[0].kind, records[0].keyword, records[0].words) == (
        "instruction", "ACTA", [])


def test_form_feed_is_not_a_line_break():
    records = lexer.lex("TITL a\fb\nSFAC C\n")
    assert len(records) == 2 and records[0].rest == "a\fb"


def test_empty_continuation_line():
    records = lexer.lex("SFAC C =\n\nUNIT 1\n")
    assert records[0].words == ["C"] and len(records[0].lines) == 2


@pytest.mark.parametrize("line", ["\f", "\x85", "\xa0", "\f\f  "])
def test_lines_that_split_takes_for_blank_are_comments(line):
    records = lexer.lex("TITL x\n%s\nEND\n" % line)
    assert records[1].kind == lexer.COMMENT


# how SHELXL reads a line (docs/findings/syntax.md)

@pytest.mark.parametrize("line, keyword, words", [
    ("TEMP-100", "TEMP", ["-100"]),
    ("temp-100", "TEMP", ["-100"]),
    ("L.S.2", "L.S.", ["2"]),
    ("HKLF4", "HKLF", ["4"]),
    ("AFIX43", "AFIX", ["43"]),
    ("FVAR0.5", "FVAR", ["0.5"]),
    ("TEMP -173.15(10)", "TEMP", ["-173.15", "10"]),
    ("TEMP -173.15(10) ", "TEMP", ["-173.15", "10"]),
    ("TEMP -100)", "TEMP", ["-100"]),
    ("FVAR 0.5(3) 0.7(2)", "FVAR", ["0.5", "3", "0.7", "2"]),
    ("TEMP -100 (2)", "TEMP", ["-100", "(2"]),
    ("TEMP -100.0(2)(3)", "TEMP", ["-100.0", "2", "(3"]),
    ("TEMP -100()", "TEMP", ["-100", "()"]),
])
def test_how_shelxl_splits_an_instruction(line, keyword, words):
    (record,) = lexer.lex(line + "\n")
    assert (record.keyword, record.words) == (keyword, words)


def test_a_five_letter_word_is_no_instruction_name():
    # only a name that starts with an instruction's four letters is split there
    with pytest.raises(lexer.LexError):
        lexer.lex("1ABC 1 2 3\n")


def test_an_atom_name_with_a_su_in_brackets():
    (record,) = lexer.lex("C1 1 0.1234(5) 0.2 0.3 11 0.05\n")
    assert record.words == ["1", "0.1234", "5", "0.2", "0.3", "11", "0.05"]
