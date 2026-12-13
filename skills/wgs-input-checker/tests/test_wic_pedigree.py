"""Tests for wic_pedigree: reading and checking the PED file (pedigree/1.0)."""

from __future__ import annotations

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from wic_test_helpers import DEMO_PED

TRIO = "fam\tKID\tDAD\tMOM\t1\t2\nfam\tMOM\t0\t0\t2\t1\nfam\tDAD\t0\t0\t1\t1\n"


def _ped(tmp_path, text, name="f.ped"):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_reads_the_pipeline_ped_with_its_header_line(pedigree, demo_dir):
    """The pipeline's pedigree/<case>.ped starts with '#family_id' (contracts/README.md, 'What the
    real raredisease output showed'); pedigree/1.0 reads that as a comment."""
    ped = pedigree.read_ped(demo_dir / "pedigree" / "democase.ped")
    assert ped == DEMO_PED


def test_family_and_proband(pedigree, tmp_path):
    ped = pedigree.read_ped(_ped(tmp_path, TRIO))
    assert pedigree.family_id(ped) == "fam"
    assert pedigree.proband(ped) == "KID"
    assert pedigree.parent_pairs(ped) == {frozenset(("KID", "DAD")), frozenset(("KID", "MOM"))}
    assert pedigree.trios(ped) == [("KID", "DAD", "MOM")]


@pytest.mark.parametrize("text, message", [
    ("fam\tKID\tDAD\tMOM\t1\n", "six"),
    ("fam\tKID\tDAD\t0\t1\t2\n", "not an individual"),
    ("fam\tKID\t0\t0\t1\t2\nfam\tKID\t0\t0\t1\t2\n", "twice"),
    ("fam\tKID\t0\t0\t1\t2\nother\tX\t0\t0\t1\t1\n", "one family"),
    ("fam\tKID\tDAD\t0\t1\t2\nfam\tDAD\t0\t0\t2\t1\n", "father"),
    ("fam\tKID\t0\tMOM\t1\t2\nfam\tMOM\t0\t0\t1\t1\n", "mother"),
    ("fam\tKID\t0\t0\t3\t2\n", "sex"),
    ("fam\tKID\t0\t0\t1\t5\n", "phenotype"),
    ("fam\tK D\t0\t0\t1\t2\n", "six"),
    ("", "no individual"),
])
def test_bad_peds_are_refused(pedigree, tmp_path, text, message):
    with pytest.raises(pedigree.PedigreeError, match=message):
        pedigree.read_ped(_ped(tmp_path, text))


def test_proband_rules(pedigree, tmp_path):
    two = pedigree.read_ped(_ped(tmp_path, "fam\tA\t0\t0\t1\t2\nfam\tB\t0\t0\t2\t2\n"))
    with pytest.raises(pedigree.PedigreeError, match="--proband"):
        pedigree.proband(two)
    assert pedigree.proband(two, "B") == "B"
    none = pedigree.read_ped(_ped(tmp_path, "fam\tA\t0\t0\t1\t1\n", "n.ped"))
    with pytest.raises(pedigree.PedigreeError, match="affected"):
        pedigree.proband(none)
    trio = pedigree.read_ped(_ped(tmp_path, TRIO, "t.ped"))
    with pytest.raises(pedigree.PedigreeError, match="affected"):
        pedigree.proband(trio, "MOM")
    with pytest.raises(pedigree.PedigreeError, match="not an individual"):
        pedigree.proband(trio, "NOBODY")


def test_minus_nine_phenotype_is_unknown(pedigree, tmp_path):
    """pedigree/1.0 reads phenotype 0 or -9 as unknown (Exomiser's PedFiles codes)."""
    ped = pedigree.read_ped(_ped(tmp_path, "fam\tA\t0\t0\t1\t-9\nfam\tB\t0\t0\t2\t2\n"))
    assert [p["phenotype"] for p in ped] == ["-9", "2"]


ids = st.text(alphabet="ABCDEFGH0123456789_.-", min_size=1, max_size=8)


@settings(deadline=None)
@given(st.lists(ids, min_size=1, max_size=5, unique=True), st.lists(st.sampled_from(["0", "1", "2"]), min_size=5, max_size=5),
       st.lists(st.sampled_from(["0", "1", "2", "-9"]), min_size=5, max_size=5))
def test_write_then_read_round_trips(pedigree, tmp_path_factory, people, sexes, phenotypes):
    ped = [{"family_id": "F1", "individual_id": p, "paternal_id": "0", "maternal_id": "0", "sex": sexes[i], "phenotype": phenotypes[i]}
           for i, p in enumerate(people)]
    path = tmp_path_factory.mktemp("p") / "x.ped"
    pedigree.write_ped(ped, path)
    assert pedigree.read_ped(path) == sorted(ped, key=lambda r: r["individual_id"])
    assert not path.read_text().startswith("#")
