"""Tests for wic_versions: tool versions stated in a table, without a pipeline's versions file."""

from __future__ import annotations

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from wic_test_helpers import load

# The layout of the versions table the 1000 Genomes CEU trio run kept beside its QC files
# (/data/runs/trio-qc/versions/tool_versions.tsv, 2026-12-14): a header row with 'tool' and
# 'version' and three more columns. The rows below are synthetic: names as qc.json writes them in
# 'tool', versions made up.
TABLE = (
    "tool\tversion\tsource\timage_or_path\timage_digest\n"
    "bcftools\t9.1\tbcftools --version (host)\t/usr/bin/bcftools\t-\n"
    "VerifyBamID2\t7.0.1\t--help banner\texample/verifybamid2:7.0.1\texample@sha256:00\n"
    "ngs-bits SampleGender\t2099_01\tSampleGender --version\texample/ngs-bits:2099_01\texample@sha256:01\n"
    "mosdepth\t0.9.9\tmosdepth --version\texample/mosdepth:0.9.9\texample@sha256:02\n"
    "VerifyBamID2 resource\tsome.resource.dat (100 markers)\tshipped in the image\t/opt/x\t-\n"
    "reference\tsynthetic.fasta\t/refs\t/refs/synthetic.fasta\t-\n"
    "reference\tsynthetic.fasta\tsha256:00\n"
)


@pytest.fixture(scope="module")
def versions():
    return load("wic_versions")


def _write(tmp_path, text, name="tool_versions.tsv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_table_in_the_real_layout_is_read_by_column_name(versions, tmp_path):
    table = versions.read_versions_table(_write(tmp_path, TABLE))
    assert table["VerifyBamID2"] == ["7.0.1"]
    assert table["ngs-bits SampleGender"] == ["2099_01"]
    assert table["mosdepth"] == ["0.9.9"]
    assert table["reference"] == ["synthetic.fasta", "synthetic.fasta"]


def test_columns_are_found_by_name_not_position(versions, tmp_path):
    table = versions.read_versions_table(_write(tmp_path, "source\tversion\ttool\nx\t1.2.3\tmosdepth\n"))
    assert table == {"mosdepth": ["1.2.3"]}


def test_a_table_without_tool_and_version_columns_is_refused(versions, tmp_path):
    with pytest.raises(versions.VersionsError, match="tool.*version"):
        versions.read_versions_table(_write(tmp_path, "name\trelease\nmosdepth\t1\n"))
    with pytest.raises(versions.VersionsError):
        versions.read_versions_table(_write(tmp_path, ""))


def test_an_empty_version_cell_states_nothing(versions, tmp_path):
    table = versions.read_versions_table(_write(tmp_path, "tool\tversion\nmosdepth\t\nVerifyBamID2\t  \n"))
    assert table == {}


def test_stated_versions_fill_the_qc_tools_and_the_rest_is_listed_unused(versions, tmp_path):
    table = versions.read_versions_table(_write(tmp_path, TABLE))
    merged, items = versions.merge({}, table, source_name="tool_versions.tsv")
    assert merged["verifybamid2"] == "7.0.1"
    assert merged["ngs-bits"] == "2099_01"
    assert merged["mosdepth"] == "0.9.9"
    assert "peddy" not in merged and "gatk4" not in merged  # never guessed
    assert [i["status"] for i in items] == ["pass"]
    assert "bcftools" in items[0]["detail"] and "reference" in items[0]["detail"]  # not used, and said so


def test_a_stated_version_that_disagrees_with_the_pipeline_file_fails(versions):
    merged, items = versions.merge({"mosdepth": "0.3.11"}, {"mosdepth": ["0.3.10"]}, source_name="v.tsv")
    assert any(i["status"] == "fail" and "0.3.11" in i["detail"] and "0.3.10" in i["detail"] for i in items)
    assert merged["mosdepth"] == "0.3.11"  # the pipeline's value is kept; the fail blocks the files anyway


def test_the_same_version_from_both_sources_agrees(versions):
    merged, items = versions.merge({"mosdepth": "0.3.10"}, {"mosdepth": ["0.3.10"]}, source_name="v.tsv")
    assert merged["mosdepth"] == "0.3.10" and all(i["status"] == "pass" for i in items)


def test_two_rows_for_a_used_tool_with_different_versions_fail(versions):
    _, items = versions.merge({}, {"VerifyBamID2": ["2.0.1", "2.0.2"]}, source_name="v.tsv")
    assert any(i["status"] == "fail" and "VerifyBamID2" in i["detail"] for i in items)


def test_no_table_changes_nothing(versions):
    merged, items = versions.merge({"peddy": "0.4.8"}, None, source_name=None)
    assert merged == {"peddy": "0.4.8"} and items == []


tool_names = st.sampled_from(sorted(load("wic_versions").STATED_TOOLS) + ["bcftools", "reference", "Peddy", "verifybamid2"])
version_text = st.text(alphabet="0123456789._-abc", min_size=1, max_size=8)


@settings(deadline=None)
@given(st.dictionaries(tool_names, st.lists(version_text, min_size=1, max_size=2), max_size=8))
def test_property_a_version_comes_only_from_a_row_that_states_it(versions, table):
    """Never guess: every version in the merged dict is a value of a row naming that very tool,
    and a tool name the skill does not write in qc.json (or another spelling) is never used."""
    merged, items = versions.merge({}, table, source_name="v.tsv")
    for tool, key in versions.STATED_TOOLS.items():
        if key in merged:
            assert merged[key] in table.get(tool, [])
        else:
            assert tool not in table or len(set(table[tool])) > 1
    assert set(merged) <= set(versions.STATED_TOOLS.values())
    statuses = {i["status"] for i in items}
    assert ("fail" in statuses) == any(len(set(table.get(t, []))) > 1 for t in versions.STATED_TOOLS)


@settings(deadline=None)
@given(st.lists(st.tuples(tool_names, version_text), max_size=8))
def test_property_row_order_does_not_change_the_merge(versions, tmp_path_factory, rows):
    folder = tmp_path_factory.mktemp("v")
    forward = _write(folder, "tool\tversion\n" + "".join(f"{t}\t{v}\n" for t, v in rows), "a.tsv")
    backward = _write(folder, "tool\tversion\n" + "".join(f"{t}\t{v}\n" for t, v in reversed(rows)), "b.tsv")
    one = versions.merge({}, versions.read_versions_table(forward), source_name="x")
    two = versions.merge({}, versions.read_versions_table(backward), source_name="x")
    assert one[0] == two[0]
    assert [i["status"] for i in one[1]] == [i["status"] for i in two[1]]
