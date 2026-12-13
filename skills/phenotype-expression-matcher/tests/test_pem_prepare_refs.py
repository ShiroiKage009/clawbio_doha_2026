"""pem_prepare_refs.py builds a bundle the skill accepts. No network: the 'downloads' are
the synthetic demo files, placed in the cache under pins made for the test, and the R data
reader is replaced by a copy (the real file needs the optional 'rdata' package)."""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parent.parent
DEMO = SKILL_DIR / "demo"
REFS = DEMO / "refs"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


prepare = _load("pem_prepare_refs")
refs = _load("pem_refs")
pem = _load("phenotype_expression_matcher")
cio = _load("pem_contract_io")


@pytest.fixture
def cache(tmp_path, monkeypatch):
    folder = tmp_path / "cache"
    folder.mkdir()
    made = {
        "phenotype_celltype": ("phenomix_results.tsv.gz", gzip.compress((REFS / "phenomix_results.csv").read_bytes(), mtime=0)),
        "celltype_map": ("celltype_maps.rda", (REFS / "celltype_maps.tsv").read_bytes()),
        "hpo": ("hp-base.obo", (REFS / "hp-base.obo").read_bytes()),
        "anatomy": ("uberon-basic.obo", (REFS / "uberon-basic.obo").read_bytes()),
        "tissue_expression": ("gene_median_tpm.gct.gz", gzip.compress((REFS / "gene_median_tpm.gct").read_bytes(), mtime=0)),
        "tissue_map": ("tissueSiteDetail.json", (REFS / "tissueSiteDetail.json").read_bytes()),
    }
    sources = {}
    for key, (name, content) in made.items():
        (folder / name).write_bytes(content)
        sources[key] = {**prepare.SOURCES[key], "file": name, "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest(), "database": f"synthetic {key}"}
    sources["tissue_expression"]["unpacked_sha256"] = hashlib.sha256((REFS / "gene_median_tpm.gct").read_bytes()).hexdigest()
    monkeypatch.setattr(prepare, "convert_celltype_map", lambda rda, out: (shutil.copyfile(rda, out), 6)[1])
    return folder, sources


def test_bundle_is_cut_to_significant_rows_and_keeps_every_tested_phenotype(tmp_path, cache):
    folder, sources = cache
    summary = prepare.build(tmp_path / "bundle", folder, offline=True, retrieved="2026-12-06", sources=sources)
    assert summary["counts"] == {"rows": 8, "kept": 5, "phenotypes": 4}
    bundle = refs.load_bundle(tmp_path / "bundle", "pem_refs.json")
    assert bundle["synthetic"] is False and "tested_phenotypes" in bundle["files"]
    original = (REFS / "phenomix_results.csv").read_text().split("\n")
    kept = bundle["files"]["phenotype_celltype"]["abs"].read_text().split("\n")
    assert kept[0] == original[0] and len(kept) == 7 and all(line in original for line in kept)
    assert refs.read_tested(bundle["files"]["tested_phenotypes"]["abs"]) == {"HP:0000252", "HP:0001159", "HP:0001250", "HP:0001363"}
    manifest = json.loads((tmp_path / "bundle" / "pem_refs.json").read_text())
    assert manifest["files"]["phenotype_celltype"]["kept_q_below"] == 0.05
    assert manifest["files"]["tissue_expression"]["path"] == "gene_median_tpm.gct"
    assert len({entry["database"] for entry in manifest["files"].values()}) == len(manifest["files"])


def test_the_skill_gives_the_demo_rows_on_a_prepared_bundle(tmp_path, cache):
    """A phenotype the cut table no longer lists (craniosynostosis: tested, no significant row)
    is still 'tested', through the list of tested phenotypes."""
    folder, sources = cache
    prepare.build(tmp_path / "bundle", folder, offline=True, retrieved="2026-12-06", sources=sources)
    argv = ["--candidates", str(DEMO / "candidates.tsv"), "--hpo-terms", str(DEMO / "hpo_terms.tsv"), "--atlas", str(DEMO / "atlas"), "--refs", str(tmp_path / "bundle"),
            "--retrieved", "2026-12-06", "--output", str(tmp_path / "out")]
    assert pem.main(argv) == 0
    rows = {row["gene_symbol"]: row for row in cio.read_jsonl(tmp_path / "out" / "evidence.jsonl")}
    assert {symbol: row["value"] for symbol, row in rows.items()} == {"FAKE-CLONE.4": 0, "FAKE1": 1.0, "FAKE2": 0.5, "FAKE3": 0.5, "FAKE5": 0, "FAKE6": 0.25}
    assert rows["FAKE1"]["sources"][0]["url"] == prepare.SOURCES["phenotype_celltype"]["url"]
    links = (tmp_path / "out" / "tables" / "phenotype_links.tsv").read_text()
    assert "HP:0001363\tCraniosynostosis\ttested_no_link" in links and "HP:0000486\tStrabismus\tnot_in_table" in links


def test_a_cut_table_cannot_serve_a_looser_threshold(tmp_path, cache, capsys):
    folder, sources = cache
    prepare.build(tmp_path / "bundle", folder, offline=True, retrieved="2026-12-06", sources=sources)
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"link_q_max": 0.1}))
    argv = ["--candidates", str(DEMO / "candidates.tsv"), "--hpo-terms", str(DEMO / "hpo_terms.tsv"), "--refs", str(tmp_path / "bundle"), "--config", str(config),
            "--output", str(tmp_path / "out")]
    assert pem.main(argv) == 2
    assert "link_q_max" in capsys.readouterr().err


def test_a_source_that_is_not_the_pinned_file_is_refused(tmp_path, cache):
    folder, sources = cache
    sources["hpo"]["sha256"] = "0" * 64
    with pytest.raises(prepare.PrepareError, match="sha256"):
        prepare.build(tmp_path / "bundle", folder, offline=True, sources=sources)
    assert not (tmp_path / "bundle").exists()


def test_offline_never_downloads_and_a_bundle_is_written_once(tmp_path, cache):
    folder, sources = cache
    (folder / "hp-base.obo").unlink()
    with pytest.raises(prepare.PrepareError, match="--offline"):
        prepare.build(tmp_path / "bundle", folder, offline=True, sources=sources)
    (tmp_path / "full").mkdir()
    (tmp_path / "full" / "something").write_text("x")
    with pytest.raises(prepare.PrepareError, match="not empty"):
        prepare.build(tmp_path / "full", folder, offline=True, sources=sources)


def test_pins_name_every_file_the_bundle_needs():
    assert set(prepare.SOURCES) == set(refs.REQUIRED_FILES)
    for key, source in prepare.SOURCES.items():
        assert source["url"].startswith("https://") and source["database"] and source["release"], key
    assert prepare.KEEP_Q_BELOW == json.loads((SKILL_DIR / "pem_defaults.json").read_text())["link_q_max"]["value"]


needs_rdata = pytest.mark.skipif(importlib.util.find_spec("rdata") is None, reason="needs rdata (uv sync --extra phenotype-expression-matcher)")


@needs_rdata
def test_convert_refuses_a_file_that_is_not_r_data(tmp_path):
    (tmp_path / "x.rda").write_bytes(b"not an R data file")
    with pytest.raises(Exception):
        prepare.convert_celltype_map(tmp_path / "x.rda", tmp_path / "x.tsv")
