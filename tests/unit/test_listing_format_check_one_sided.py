"""The lines only takanawa writes, and the blank lines round them, in the comparison of the format of the listings
(step L-6r, review 2-1: the check looked at the pairs of lines that both listings write next to each other only, so
it did not see the blank line that the free variables block of takanawa added)."""

from takanawa.dev import listing_check, listing_format_check as lfc

SHELXL = """\
 wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data
 R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data

 Occupancy sum of asymmetric unit =     7.00 for non-hydrogen and     3.00 for H and D atoms


 Principal mean square atomic displacements U
"""

# the review's example: the block of the free variables between two blank lines
TAKANAWA_BLOCK = """\
 wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data
 R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data

 Free variables: value and su
 FVAR 2  0.61129  0.01281

 Occupancy sum of asymmetric unit =     7.00 for non-hydrogen and     3.00 for H and D atoms


 Principal mean square atomic displacements U
"""

# the same content as a warning that stays with the line above it: the blank lines are shelxl's
TAKANAWA_WARNING = """\
 wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data
 R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data
 ** Warning: free variables after the last cycle (a line SHELXL does not write; value and su): FVAR 2 0.61129 0.01281 **

 Occupancy sum of asymmetric unit =     7.00 for non-hydrogen and     3.00 for H and D atoms


 Principal mean square atomic displacements U
"""


def test_a_block_that_is_no_warning_is_counted_as_a_line_only_takanawa_writes():
    only = lfc.takanawa_only_lines(SHELXL, TAKANAWA_BLOCK)
    assert [line.strip() for line, _ in only if "Free variables" in line] == ["Free variables: value and su"]
    assert only[0][1].startswith("R1 = ")      # the line before it that both write


def test_a_warning_is_not_counted():
    assert lfc.takanawa_only_lines(SHELXL, TAKANAWA_WARNING) == []


def test_a_line_that_is_not_in_shelxls_listing_is_one_kind_of_its_own_and_a_row_of_a_table_is_not():
    shelxl = ("     N      value        esd    shift/esd  parameter\n\n     1     0.38475     0.00104     0.007    OSF\n"
              "     2     0.60021     0.01273     0.848   FVAR  2\n")
    takanawa = shelxl + "     3     0.40021     0.01273     0.848   FVAR  3\n"
    assert lfc.takanawa_only_lines(shelxl, takanawa) == []
    assert [line for line, _ in lfc.takanawa_only_lines(shelxl, takanawa + " note: no DISP for O\n")] == [" note: no DISP for O"]


def test_the_blank_lines_round_a_one_sided_run_are_compared_with_those_of_shelxl():
    found, compared = lfc.one_sided_gaps(SHELXL, TAKANAWA_BLOCK)
    assert compared == 1 and len(found) == 1
    assert found[0][:2] == (1, 2)         # one blank line in shelxl between R1 and the occupancy sum, two in takanawa's
    assert lfc.one_sided_gaps(SHELXL, TAKANAWA_WARNING) == ([], 1)


def test_a_warning_set_off_by_a_blank_line_from_the_table_above_is_the_decision_of_step_l6c_4_1():
    shelxl = " H3C   0.6460  0.2983  0.6590  137\n\n\n\n probe in P2(1)/c\n"
    takanawa = (" H3C   0.6460  0.2983  0.6590  137\n\n ** Warning: the first column of the esds in the table of the atoms "
                "(SHELXL's mean positional esd) is takanawa's estimate **\n\n\n\n probe in P2(1)/c\n")
    assert lfc.one_sided_gaps(shelxl, takanawa) == ([], 1)
    # another warning with one blank line more is a difference
    other = takanawa.replace("the first column of the esds in the table of the atoms", "something else")
    assert lfc.one_sided_gaps(shelxl, other)[0][0][:2] == (3, 4)


def test_a_paragraph_that_only_shelxl_writes_is_not_compared():
    shelxl = " first\n\n a paragraph of explanations\n that takanawa leaves out\n\n last\n"
    takanawa = " first\n last\n"
    assert lfc.one_sided_gaps(shelxl, takanawa) == ([], 0)


def test_the_kinds_of_listing_check_name_the_lines_of_no_kind():
    shelxl = " R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data\n"
    takanawa = shelxl + " note: no DISP for O; using Sasaki f'=0.0079 f''=0.0061\n"
    report = listing_check.check("", shelxl, "", takanawa)
    assert any("note: no DISP for O" in text for text in report.extra)
    assert listing_check.check("", shelxl, "", shelxl + " ** Warning: x **\n").extra == []
