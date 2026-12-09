"""Reading atoms back from a .res (for the comparisons with shelxl)."""

from takanawa.shelx import lexer


def atoms(res_text):
    """[(name, numbers)] of the atoms of a .res before END; the numbers are those after the
    scattering factor number (x y z sof then U, or U11 U22 ...)."""
    out = []
    for r in lexer.lex(res_text):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.ATOM:
            out.append((r.keyword, [float(w) for w in r.words[1:]]))
    return out
