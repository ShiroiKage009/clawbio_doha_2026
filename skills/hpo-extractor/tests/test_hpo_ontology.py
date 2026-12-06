"""Tests of hpo_ontology: reading an HPO release in OBO format, resolving identifiers,
walking the is_a hierarchy, cutting test slices and caching the pinned release.

Known answers come from the pinned release itself, HPO v2025-05-06 ``hp.obo``
(https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/hp.obo,
sha256 ba2c34c7...4d84, read 2026-12-06). The bundled ``demo/hp_slice.obo`` holds stanzas
copied verbatim from that file, so the same answers hold on it. When the full release is
cached on this machine (``CLAWBIO_REFS_DIR``), the tests marked ``full release`` run on it too.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
SLICE = SKILL_DIR / "demo" / "hp_slice.obo"
DEFAULTS = json.loads((SKILL_DIR / "hpo_defaults.json").read_text(encoding="utf-8"))
RELEASE = DEFAULTS["hpo_release"]["value"]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ont = _load("hpo_ontology")


def _full_release() -> Path | None:
    root = os.environ.get(DEFAULTS["refs_dir_env"]["value"])
    if not root:
        return None
    path = Path(root) / "hpo" / f"v{RELEASE}" / "hp.obo"
    return path if path.is_file() else None


FULL = _full_release()
needs_full = pytest.mark.skipif(FULL is None, reason="full HPO release not cached under $CLAWBIO_REFS_DIR/hpo/v2025-05-06/hp.obo")


@pytest.fixture(scope="module")
def slice_ontology():
    return ont.load_obo(SLICE)


# ------------------------------------------------------------ known answers


def _known_answers(o):
    """Facts read from hp.obo of HPO v2025-05-06 (line numbers of that file):

    - HP:0000487 'obsolete Congenital strabismus', is_obsolete true, replaced_by HP:0000486 (5148-5151);
    - HP:0001275 is an alt_id of HP:0001250 'Seizure' and has no stanza of its own (12606);
    - HP:0007359 'Focal-onset seizure' is_a HP:0001250 'Seizure' and has EXACT synonym 'Focal seizure' (52680-52687);
    - HP:0001250 is_a HP:0012638 'Abnormal nervous system physiology' (12604 ff.);
    - HP:0000407 'Sensorineural hearing impairment' is_a HP:0000365 'Hearing impairment';
    - HP:0000118 'Phenotypic abnormality' is_a HP:0000001 'All';
    - HP:0000006 'Autosomal dominant inheritance' is_a HP:0034345 'Mendelian inheritance', outside HP:0000118.
    """
    assert o.release == "2025-05-06"
    assert o.resolve("HP:0000487") == (None, "obsolete")
    assert o.terms["HP:0000487"].replaced_by == ["HP:0000486"]
    assert o.terms["HP:0000486"].name == "Strabismus"
    assert o.resolve("HP:0001275") == ("HP:0001250", "alt_id")
    assert o.resolve("HP:0001250") == ("HP:0001250", "primary")
    assert o.resolve("HP:9999999") == (None, "unknown")
    assert "HP:0001250" in o.ancestors("HP:0007359")
    assert "HP:0012638" in o.ancestors("HP:0001250")
    assert "HP:0000365" in o.ancestors("HP:0000407")
    assert "HP:0007359" not in o.ancestors("HP:0001250")
    assert o.terms["HP:0000118"].name == "Phenotypic abnormality"
    assert o.is_descendant_of("HP:0007359", "HP:0000118")
    assert not o.is_descendant_of("HP:0000006", "HP:0000118")
    assert ("Focal seizure", "EXACT") in o.terms["HP:0007359"].synonyms


def test_known_answers_on_the_bundled_slice(slice_ontology):
    _known_answers(slice_ontology)
    assert slice_ontology.is_slice


def _term_blocks(text: str) -> dict[str, str]:
    """[Term] stanzas split on blank lines, without hpo_ontology: the same rule as the
    script that wrote tests/fixtures/slice_stanza_sha256.tsv from the full release."""
    import re

    out = {}
    for block in re.split(r"\n\s*\n", text):
        lines = block.strip("\n").split("\n")
        while lines and not lines[-1].strip():
            lines.pop()
        if lines and lines[0].strip() == "[Term]":
            ids = [line[4:].strip() for line in lines if line.startswith("id: ")]
            if ids:
                out[ids[0]] = "\n".join(lines)
    return out


def test_every_slice_stanza_matches_the_digest_recorded_from_the_release(slice_ontology):
    """tests/fixtures/slice_stanza_sha256.tsv holds the sha256 of each stanza as it stands in
    HPO v2025-05-06 hp.obo, computed from that file on 2026-12-06. Runs without the release;
    the full-release test below repeats the check against the file itself when it is cached."""
    rows = [line.split("\t") for line in (Path(__file__).parent / "fixtures" / "slice_stanza_sha256.tsv").read_text().splitlines() if line and not line.startswith(("#", "id\t"))]
    recorded = dict(rows)
    blocks = _term_blocks(SLICE.read_text(encoding="utf-8"))
    assert sorted(blocks) == sorted(recorded) == sorted(slice_ontology.terms)
    for term_id, text in blocks.items():
        assert hashlib.sha256(text.encode("utf-8")).hexdigest() == recorded[term_id], term_id


def test_the_slice_is_closed_over_is_a(slice_ontology):
    """HPO licence (https://human-phenotype-ontology.github.io/license.html, read 2026-12-06):
    the logical relationships must not be altered, so no stanza may name a parent the slice lacks."""
    for term in slice_ontology.terms.values():
        for parent in term.parents:
            assert parent in slice_ontology.terms, (term.id, parent)


def test_the_slice_header_acknowledges_hpo_with_its_version_citation_and_licence():
    header = [line for line in SLICE.read_text(encoding="utf-8").splitlines() if line.startswith("remark: hpo-extractor slice:")]
    assert len(header) == 1
    remark = header[0]
    assert "This product is using the Human Phenotype Ontology (version 2025-05-06)." in remark
    assert "doi:10.1093/nar/gkt1026" in remark
    assert "https://human-phenotype-ontology.github.io/license.html" in remark


# The two tests below need the whole release: its checksum, its term counts, and the stanzas
# of terms outside the slice. Everything they check about the slice's own terms runs above
# on the slice by default.


@needs_full
def test_known_answers_on_the_full_release():
    o = ont.load_obo(FULL)
    _known_answers(o)
    assert not o.is_slice
    assert hashlib.sha256(FULL.read_bytes()).hexdigest() == DEFAULTS["hpo_obo_sha256"]["value"]
    # 19650 [Term] stanzas, 473 obsolete, counted with grep on 2026-12-06.
    assert len(o.terms) == 19650
    assert sum(t.obsolete for t in o.terms.values()) == 473


@needs_full
def test_every_slice_stanza_is_a_verbatim_copy_of_the_release():
    full = ont.stanzas(FULL.read_text(encoding="utf-8"))
    for term_id, stanza in ont.stanzas(SLICE.read_text(encoding="utf-8")).items():
        assert full[term_id] == stanza, term_id


def test_ancestors_are_proper_and_transitive(slice_ontology):
    o = slice_ontology
    for term_id in o.terms:
        anc = o.ancestors(term_id)
        assert term_id not in anc
        for parent in o.terms[term_id].parents:
            assert parent in anc
            assert o.ancestors(parent) <= anc


def test_labels_match_name_and_synonyms_ignoring_case_and_spacing(slice_ontology):
    o = slice_ontology
    scopes = DEFAULTS["label_synonym_scopes"]["value"]
    assert o.label_matches("HP:0007359", "focal  SEIZURE", scopes)
    assert o.label_matches("HP:0007359", "Focal-onset seizure", scopes)
    assert not o.label_matches("HP:0007359", "Seizure", scopes)
    assert o.ids_with_label("Seizure", scopes) == ["HP:0001250"]


def test_release_is_read_from_the_data_version_header():
    assert ont.release_from_data_version("hp/releases/2025-05-06") == "2025-05-06"
    assert ont.release_from_data_version("releases/2018-10-09") == "2018-10-09"
    assert ont.release_from_data_version("unversioned") is None
    assert ont.release_from_data_version("releases/2025-13-40") is None


@given(st.text(max_size=40))
def test_release_parser_returns_a_real_date_or_nothing(text):
    release = ont.release_from_data_version(text)
    if release is not None:
        import datetime

        assert datetime.date.fromisoformat(release).isoformat() == release


# ------------------------------------------------------------ slices


@settings(deadline=None, max_examples=40)
@given(st.data())
def test_a_slice_of_the_slice_keeps_stanzas_verbatim_and_closes_over_ancestors(slice_ontology, data):
    text = SLICE.read_text(encoding="utf-8")
    ids = sorted(slice_ontology.terms)
    chosen = data.draw(st.lists(st.sampled_from(ids), min_size=1, max_size=6, unique=True))
    sub_text = ont.write_slice(text, chosen, remark="test")
    source = ont.stanzas(text)
    sub = ont.stanzas(sub_text)
    for term_id, stanza in sub.items():
        assert source[term_id] == stanza
    sub_ontology = ont.parse_obo(sub_text)
    assert sub_ontology.release == slice_ontology.release
    for term_id in chosen:
        assert term_id in sub_ontology.terms
        assert sub_ontology.ancestors(term_id) == slice_ontology.ancestors(term_id)


def test_slice_order_does_not_depend_on_the_order_of_the_ids():
    text = SLICE.read_text(encoding="utf-8")
    assert ont.write_slice(text, ["HP:0007359", "HP:0000486"], remark="x") == ont.write_slice(text, ["HP:0000486", "HP:0007359"], remark="x")


def test_a_slice_carries_the_replacement_of_an_obsolete_term():
    text = SLICE.read_text(encoding="utf-8")
    sub = ont.parse_obo(ont.write_slice(text, ["HP:0000487"], remark="x"))
    assert "HP:0000486" in sub.terms


# ------------------------------------------------------------ fetching and caching


def test_ensure_release_downloads_verifies_and_caches_once(tmp_path):
    content = SLICE.read_bytes()
    calls = []

    def fake(url, dest, timeout):
        calls.append(url)
        Path(dest).write_bytes(content)

    pin = {"release": "2025-05-06", "url": "https://example.invalid/hp.obo", "sha256": hashlib.sha256(content).hexdigest(), "size": len(content)}
    path = ont.ensure_release(tmp_path, **pin, timeout=5, downloader=fake)
    assert path == tmp_path / "hpo" / "v2025-05-06" / "hp.obo"
    assert path.read_bytes() == content
    assert not os.access(path, os.W_OK)
    again = ont.ensure_release(tmp_path, **pin, timeout=5, downloader=fake)
    assert again == path
    assert calls == ["https://example.invalid/hp.obo"]


def test_ensure_release_refuses_a_file_whose_checksum_differs(tmp_path):
    def fake(url, dest, timeout):
        Path(dest).write_bytes(b"format-version: 1.2\n")

    with pytest.raises(ont.OntologyError, match="sha256"):
        ont.ensure_release(tmp_path, release="2025-05-06", url="https://example.invalid/hp.obo", sha256="0" * 64, size=None, timeout=5, downloader=fake)
    assert not list((tmp_path / "hpo").rglob("hp.obo"))


def test_ensure_release_refuses_a_cached_file_that_was_changed(tmp_path):
    cached = tmp_path / "hpo" / "v2025-05-06" / "hp.obo"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(b"changed")
    with pytest.raises(ont.OntologyError, match="sha256"):
        ont.ensure_release(tmp_path, release="2025-05-06", url="https://example.invalid/hp.obo", sha256="0" * 64, size=None, timeout=5, downloader=lambda *a: None)
