"""The table of the most disagreeable reflections is read the way shelxl writes it (spec §9.3, D-90):
after the exact header and the blank line under it, up to the next blank line.  A row that shelxl marks
with '*' (suppressed or used for Rfree) is a row; a line of the table that is not a row fails the
comparison and is not skipped (listing_check._table).  The rows are the lines of the COD deposit
1573263 (shelxl's listing); the starred row has shelxl's form, the '*' in the first two columns."""

from takanawa import listing
from takanawa.dev import listing_check

HEADER = listing.WORST_HEADER
ROWS = [
    "     1   5   2        180.58        247.72       4.98       0.098       1.96",
    "    -2   4   2       2900.63       2532.99       4.90       0.312       1.96",
    "   -10   1   3         10.86          0.00       4.74       0.000       0.60",
    "    -4   9   3         74.27         44.61       4.63       0.041       1.10",
]
# shelxl's form of a starred row: the h field (6 wide) has ' *' in its first two columns
STARRED = " * -10   1   3         10.86          0.00       4.74       0.000       0.60"
STARRED_GLUED = " *-100   1   3         10.86          0.00       4.74       0.000       0.60"
NOT_A_ROW = "     4  15   3          6.77          0.04       4.63"


def listing_with_table(*table_lines):
    return "\n".join(["Most Disagreeable Reflections (* if suppressed or used for Rfree).", "",
                      HEADER, "", *table_lines, "", " R1 =  0.0356 for    549 unique reflections"])


def test_reads_every_row_of_the_table():
    rows, unreadable = listing_check._table(listing_with_table(*ROWS))
    assert [r[0] for r in rows] == [(1, 5, 2), (-2, 4, 2), (-10, 1, 3), (-4, 9, 3)]
    assert rows[1][1:6] == (2900.63, 2532.99, 4.90, 0.312, 1.96)
    assert not any(r[6] for r in rows)
    assert unreadable == []


def test_a_blank_line_ends_the_table():
    rows, _ = listing_check._table(listing_with_table(ROWS[0], "", ROWS[1]))
    assert [r[0] for r in rows] == [(1, 5, 2)]


def test_a_starred_row_is_a_row_with_its_mark():
    rows, unreadable = listing_check._table(listing_with_table(ROWS[0], STARRED, ROWS[1]))
    assert [r[0] for r in rows] == [(1, 5, 2), (-10, 1, 3), (-2, 4, 2)]
    assert [r[6] for r in rows] == [False, True, False]
    assert rows[1][1:6] == (10.86, 0.00, 4.74, 0.000, 0.60)
    assert unreadable == []


def test_a_starred_row_whose_h_runs_into_the_star_is_read():
    rows, unreadable = listing_check._table(listing_with_table(STARRED_GLUED))
    assert rows == [((-100, 1, 3), 10.86, 0.0, 4.74, 0.0, 0.6, True)]
    assert unreadable == []


def test_a_line_that_is_not_a_row_is_reported_and_does_not_end_the_table():
    rows, unreadable = listing_check._table(listing_with_table(ROWS[0], NOT_A_ROW, ROWS[2]))
    assert [r[0] for r in rows] == [(1, 5, 2), (-10, 1, 3)]
    assert len(unreadable) == 1
    number, line = unreadable[0]
    assert line == NOT_A_ROW
    assert listing_with_table(ROWS[0], NOT_A_ROW, ROWS[2]).splitlines()[number - 1] == NOT_A_ROW


def test_numbers_run_together_are_not_a_row():
    glued = "     6  26   3    10000.0098359992.00       4.05       0.001       0.59"
    rows, unreadable = listing_check._table(listing_with_table(glued))
    assert rows == [] and len(unreadable) == 1


def test_an_unreadable_line_fails_the_comparison_visibly():
    report = listing_check.check("", listing_with_table(ROWS[0], NOT_A_ROW),
                                 "", listing_with_table(ROWS[0]))
    assert report.table_failures, listing_check.format_report(report)
    text = listing_check.format_report(report)
    assert "shelxl's table, line" in text and "is not a row of 8 numbers" in text


def test_the_star_mark_must_agree():
    report = listing_check.check("", listing_with_table(ROWS[0], STARRED),
                                 "", listing_with_table(ROWS[0], ROWS[2]))
    bad = [r for r in report.table if r.ok is not True]
    assert len(bad) == 1 and bad[0].key == (-10, 1, 3)
    assert "starred True/False" in bad[0].note
    assert report.table_failures


def test_identical_tables_agree():
    lst = listing_with_table(ROWS[0], STARRED, ROWS[1])
    report = listing_check.check("", lst, "", lst)
    assert len(report.table) == 3 and all(r.ok for r in report.table)
    assert report.table_failures == []
