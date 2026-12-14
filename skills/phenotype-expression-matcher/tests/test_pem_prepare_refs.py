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
from hypothesis import given, settings
from hypothesis import strategies as st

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
    # the cut is on q alone: the row with a negative coefficient stays in the bundle, verbatim,
    # so that the bundle can still be counted against the paper; the reader decides direction
    assert summary["counts"] == {"rows": 9, "kept": 6, "phenotypes": 4}
    bundle = refs.load_bundle(tmp_path / "bundle", "pem_refs.json")
    assert bundle["synthetic"] is False and "tested_phenotypes" in bundle["files"]
    original = (REFS / "phenomix_results.csv").read_text().split("\n")
    kept = bundle["files"]["phenotype_celltype"]["abs"].read_text().split("\n")
    assert kept[0] == original[0] and len(kept) == 8 and all(line in original for line in kept)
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


DEFAULTS = {name: entry["value"] for name, entry in json.loads((SKILL_DIR / "pem_defaults.json").read_text(encoding="utf-8")).items() if not name.startswith("_")}


def test_pins_name_every_file_the_bundle_needs():
    assert set(prepare.SOURCES) == set(refs.REQUIRED_FILES)
    for key, source in prepare.SOURCES.items():
        assert source["url"].startswith("https://") and source["database"] and source["release"], key


def test_pins_and_the_cut_live_in_the_defaults_file_alone():
    """PLAN.md 5.1, 'Own tunables': release pins, endpoints and thresholds sit in the one
    defaults file. The builder holds no address and no cut of its own, so its cut cannot
    drift from link_q_max: both are the same entry."""
    assert prepare.SOURCES == DEFAULTS["reference_sources"]
    assert prepare.settings(None)["link_q_max"] == DEFAULTS["link_q_max"]
    assert not hasattr(prepare, "KEEP_Q_BELOW")
    for script in ("pem_prepare_refs.py", "validation/pem_level2.py", "phenotype_expression_matcher.py", "pem_refs.py", "pem_rules.py", "pem_atlas.py"):
        assert "https://" not in (SKILL_DIR / script).read_text(encoding="utf-8"), script


def test_the_bundle_is_cut_at_link_q_max_and_says_so(tmp_path, cache):
    folder, sources = cache
    prepare.build(tmp_path / "bundle", folder, offline=True, retrieved="2026-12-06", sources=sources)
    manifest = json.loads((tmp_path / "bundle" / "pem_refs.json").read_text())
    assert manifest["files"]["phenotype_celltype"]["kept_q_below"] == DEFAULTS["link_q_max"]
    # a builder run with a stricter cut (--config) writes that cut, and a run at the default
    # threshold then refuses the bundle instead of losing links in silence
    config = tmp_path / "strict.json"
    config.write_text(json.dumps({"link_q_max": 0.001}))
    assert prepare.settings(config)["link_q_max"] == 0.001
    prepare.build(tmp_path / "strict", folder, offline=True, retrieved="2026-12-06", sources=sources, keep_below=prepare.settings(config)["link_q_max"])
    assert json.loads((tmp_path / "strict" / "pem_refs.json").read_text())["files"]["phenotype_celltype"]["kept_q_below"] == 0.001
    with pytest.raises(pem.MatchError, match="link_q_max"):
        pem.References(tmp_path / "strict", pem.load_defaults(None))
    assert pem.References(tmp_path / "strict", {**pem.load_defaults(None), "link_q_max": 0.001}).links["n_links"] == 2
    with pytest.raises(prepare.PrepareError, match="unknown"):
        bad = tmp_path / "bad.json"
        bad.write_text(json.dumps({"no_such_setting": 1}))
        prepare.settings(bad)


CUTS = [0.0001, 0.0004, 0.002, 0.004, 0.012, 0.05, 0.5, 1.0]


@given(st.sampled_from(CUTS), st.sampled_from(CUTS))
@settings(deadline=None, max_examples=64)
def test_property_a_cut_bundle_gives_the_links_of_the_full_table_or_is_refused(tmp_path_factory, cut, q_max):
    """The bundle's cut and the run's link_q_max cannot drift apart in either direction. A
    threshold looser than the cut is refused (rows between the two would be missing). A
    threshold at or below the cut reads exactly what the full table gives at that threshold:
    the same links, the same counts by direction, the same phenotypes tested."""
    folder = tmp_path_factory.mktemp("cut")
    full = folder / "phenomix_results.tsv.gz"
    full.write_bytes(gzip.compress((REFS / "phenomix_results.csv").read_bytes(), mtime=0))
    counts = prepare.cut_links(full, folder / "cut.csv", folder / "tested.txt", cut)
    entry = {"kept_q_below": cut}
    read = lambda path: refs.read_links(path, DEFAULTS["link_columns"], DEFAULTS["link_q_column"], q_max, DEFAULTS["link_estimate_column"], DEFAULTS["link_estimate_above"])  # noqa: E731
    if q_max > cut:
        with pytest.raises(refs.RefsError, match="link_q_max"):
            refs.check_cut(entry, q_max)
        return
    refs.check_cut(entry, q_max)
    from_cut, from_full = read(folder / "cut.csv"), read(full)
    assert from_cut["links"] == from_full["links"]
    for key in ("n_significant", "n_links", "n_not_positive", "n_significant_phenotypes", "n_significant_celltypes", "n_not_positive_phenotypes", "n_unusable_estimate"):
        assert from_cut[key] == from_full[key], key
    assert from_cut["tested"] | refs.read_tested(folder / "tested.txt") == from_full["tested"]
    assert counts["kept"] == from_cut["n_rows"] <= counts["rows"] == from_full["n_rows"]


needs_rdata = pytest.mark.skipif(importlib.util.find_spec("rdata") is None, reason="needs rdata (uv sync --extra phenotype-expression-matcher)")


@needs_rdata
def test_convert_refuses_a_file_that_is_not_r_data(tmp_path):
    (tmp_path / "x.rda").write_bytes(b"not an R data file")
    with pytest.raises(Exception):
        prepare.convert_celltype_map(tmp_path / "x.rda", tmp_path / "x.tsv")
