"""The result reports: translation, classifying unmatched reads, and the wizard's table and file access."""
import os
from collections import Counter

import pytest

from ngsflow import reports
from studio import wizard as wz

LIB = {"lib.csv": {"ATGGCCAAA": "s1", "ATGTTTAAA": "s2"}}          # proteins MAK and MFK


def test_translation_uses_whole_codons_and_marks_unknown_bases():
    assert reports.translate_many(["ATGGCCTAA", "ATGNNNAAA", "ATGGC", ""]) == ["MA*", "MXK", "M", ""]


def test_each_unmatched_read_gets_exactly_one_category():
    cnt = Counter({"ATGGCCAAA": 10,      # in the library
                   "ATGGCTAAA": 4,       # different DNA, same protein MAK -> synonymous
                   "ATGGACAAA": 3,       # MDK -> amino acid change (same length as a library protein)
                   "ATGTAAAAA": 2,       # M*K -> premature stop
                   "ATGGCCAA": 5,        # length not a multiple of three
                   "ATGGCCAAAGGG": 1})   # MAKG -> other (no library protein has this length)
    d = reports.sample_detail(cnt, LIB)
    assert d["by_reads"] == {"synonymous": 4, "amino_acid_change": 3, "premature_stop": 2, "not_multiple_of_three": 5, "other": 1}
    assert d["by_unique"] == {"synonymous": 1, "amino_acid_change": 1, "premature_stop": 1, "not_multiple_of_three": 1, "other": 1}
    assert d["unmatched_reads"] == 15 == sum(d["by_reads"].values()) and d["unmatched_unique"] == 5
    assert d["len_matched"] == {"9": 10} and d["len_unmatched"] == {"8": 5, "9": 9, "12": 1}
    top = d["top"]
    assert [t["count"] for t in top] == [5, 4, 3, 2, 1]
    syn = next(t for t in top if t["category"] == "synonymous")
    assert syn["protein"] == "MAK" and syn["library_id"] == "s1"


def test_a_stop_codon_that_is_in_the_library_protein_is_not_called_premature():
    d = reports.sample_detail(Counter({"ATGTAG": 1}), {"l": {"ATGTAA": "stop"}})
    assert d["by_reads"]["synonymous"] == 1 and d["by_reads"]["premature_stop"] == 0


@pytest.fixture
def run(tmp_path):
    d = tmp_path / "run1" / "ngsflow_out" / "reports"
    d.mkdir(parents=True)
    (d / "t.csv").write_text("name,count\n" + "".join("seq%d,%d\n" % (i, (i * 7) % 100) for i in range(120)))
    (d / "run_report.html").write_text("<html></html>")
    (d / "methods.txt").write_text("Reads were merged.\n")
    (d / "percent_matching.png").write_bytes(b"png")
    (d / "combined_counts_lib.csv").write_text("id,seq,A\n")
    (tmp_path / "run1" / "run.json").write_text("{}")
    (tmp_path / "run1" / "project.yaml").write_text("secret: 1\n")
    return {"runs": [{"run_dir": str(tmp_path / "run1")}]}, str(tmp_path / "run1")


def test_table_is_searched_sorted_and_paged_on_the_server(run):
    st, rd = run
    t = wz.table(st, rd, "t.csv")
    assert t["header"] == ["name", "count"] and t["total"] == 120 and len(t["rows"]) == 50
    t = wz.table(st, rd, "t.csv", sort="count", desc=True)
    assert [int(r[1]) for r in t["rows"]] == sorted((int(r[1]) for r in t["rows"]), reverse=True) and t["rows"][0][1] == "99"   # numbers, not text
    assert wz.table(st, rd, "t.csv", page=2)["rows"][0][0] == "seq100" and len(wz.table(st, rd, "t.csv", page=2)["rows"]) == 20
    t = wz.table(st, rd, "t.csv", q="SEQ11")
    assert t["total"] == 11 and all("seq11" in r[0] for r in t["rows"])


def test_only_report_files_of_this_projects_runs_can_be_opened(run, tmp_path):
    st, rd = run
    assert wz.report_file(st, rd, "t.csv").endswith(os.path.join("reports", "t.csv"))
    assert wz.report_file(st, rd, "run.json") == os.path.join(rd, "run.json")
    for bad in ("../../project.yaml", "project.yaml", "/etc/passwd", "..", "a/b.csv", ""):
        with pytest.raises(wz.UserError):
            wz.report_file(st, rd, bad)
    with pytest.raises(wz.UserError):
        wz.report_file(st, str(tmp_path / "elsewhere"), "t.csv")
    with pytest.raises(wz.UserError):
        wz.table(st, rd, "methods.txt")


def test_results_lists_what_the_run_has(run):
    st, rd = run
    r = wz.results(st, rd)
    assert r["ready"] and r["has_run_json"] and r["methods"] == "Reads were merged."
    assert r["combined"] == ["combined_counts_lib.csv"] and r["other_tables"] == ["t.csv"]
    sec = {s["key"]: s for s in r["sections"]}
    assert sec["percent_matching"]["plot"] and not sec["read_funnel"]["plot"] and sec["percent_matching"]["table"] is None
