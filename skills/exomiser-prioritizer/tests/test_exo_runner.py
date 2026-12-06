"""What the skill hands Exomiser (exo_runner.py): the analysis file, the version 1 Phenopacket,
the Java command, and the install check."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml
from hypothesis import given
from hypothesis import strategies as st

from exo_test_helpers import SKILL_DIR
from exo_test_helpers import fake_install as _fake_install

DEFAULTS = json.loads((SKILL_DIR / "exo_defaults.json").read_text(encoding="utf-8"))
ANALYSIS = DEFAULTS["analysis"]["value"]


def _step_names(doc):
    return [next(iter(step)) for step in doc["steps"]]


def test_the_analysis_is_the_bundled_exome_preset_with_every_step_in_its_order(runner):
    """Order and values of examples/preset-exome-analysis.yml in exomiser-cli-15.1.0."""
    doc = runner.analysis_document(ANALYSIS, "")
    assert _step_names(doc) == ["geneBlacklistFilter", "failedVariantFilter", "alleleBalanceFilter", "variantEffectFilter", "frequencyFilter",
                                "pathogenicityFilter", "inheritanceFilter", "omimPrioritiser", "hiPhivePrioritiser"]
    steps = {next(iter(s)): s[next(iter(s))] for s in doc["steps"]}
    assert steps["hiPhivePrioritiser"] == {}
    assert steps["inheritanceFilter"] == {}
    assert steps["frequencyFilter"] == {"maxFrequency": 2.0}
    assert steps["pathogenicityFilter"] == {"keepNonPathogenic": True}
    assert "INTERGENIC_VARIANT" in steps["variantEffectFilter"]["remove"]
    assert doc["analysisMode"] == "PASS_ONLY"
    assert doc["inheritanceModes"]["AUTOSOMAL_RECESSIVE_COMP_HET"] == 2.0
    assert doc["pathogenicitySources"] == ["REVEL", "MVP", "ALPHA_MISSENSE", "SPLICE_AI"]


def test_the_analysis_text_reads_back_as_the_same_document(runner):
    for params in ("", "mouse,fish,ppi"):
        doc = runner.analysis_document(ANALYSIS, params)
        assert yaml.safe_load(runner.analysis_text(doc)) == doc


def test_a_source_subset_is_written_as_runparams(runner):
    doc = runner.analysis_document(ANALYSIS, "mouse,fish,ppi")
    assert doc["steps"][-1] == {"hiPhivePrioritiser": {"runParams": "mouse,fish,ppi"}}


@pytest.mark.parametrize("bad", ["rat", "human,human", "human,", ",", "Human", "human mouse", None, 3])
def test_hiphive_run_params_other_than_a_subset_of_the_four_are_refused(runner, bad):
    with pytest.raises(runner.RunnerError):
        runner.check_hiphive_run_params(bad)


@given(st.lists(st.sampled_from(["human", "mouse", "fish", "ppi"]), min_size=1, max_size=4, unique=True))
def test_any_nonempty_subset_of_the_four_sources_is_accepted(runner, sources):
    assert runner.check_hiphive_run_params(",".join(sources)) == sources


def test_an_empty_run_params_means_all_four_sources(runner):
    assert runner.check_hiphive_run_params("") == ["human", "mouse", "fish", "ppi"]


# ------------------------------------------------------------- phenopackets

PP2 = {
    "id": "CASE001",
    "subject": {"id": "PROBAND", "sex": "FEMALE", "timeAtLastEncounter": {"age": {"iso8601duration": "P3Y"}}},
    "phenotypicFeatures": [
        {"type": {"id": "HP:0001159", "label": "Syndactyly"}},
        {"type": {"id": "HP:0001250", "label": "Seizure"}, "excluded": True, "onset": {"age": {"iso8601duration": "P1Y"}}},
    ],
    "metaData": {"created": "2026-12-05T00:00:00Z", "createdBy": "hpo-extractor 0.1.0",
                 "resources": [{"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl", "version": "2026-09-01",
                                "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}],
                 "phenopacketSchemaVersion": "2.0"},
}


def test_a_version_2_phenopacket_becomes_a_version_1_copy(runner):
    """contracts/README.md, 'phenopacket/1.0': Exomiser 15.1.0 reads version 1; skill 3 writes
    a version 1 copy (rename excluded to negated, drop files)."""
    v1 = runner.phenopacket_v1(PP2)
    assert v1["metaData"]["phenopacketSchemaVersion"] == "1.0"
    assert v1["subject"] == {"id": "PROBAND", "sex": "FEMALE"}
    assert v1["phenotypicFeatures"] == [{"type": {"id": "HP:0001159", "label": "Syndactyly"}},
                                        {"type": {"id": "HP:0001250", "label": "Seizure"}, "negated": True}]
    assert "excluded" not in json.dumps(v1) and "htsFiles" not in v1


@given(st.lists(st.tuples(st.integers(1, 9999999), st.booleans()), min_size=1, max_size=8, unique_by=lambda t: t[0]))
def test_the_copy_keeps_every_term_and_its_status(runner, terms):
    pp = json.loads(json.dumps(PP2))
    pp["phenotypicFeatures"] = [{"type": {"id": f"HP:{n:07d}", "label": "x"}, **({"excluded": True} if ex else {})} for n, ex in terms]
    v1 = runner.phenopacket_v1(pp)
    assert [(f["type"]["id"], f.get("negated", False)) for f in v1["phenotypicFeatures"]] == [(f"HP:{n:07d}", ex) for n, ex in terms]


def test_proband_terms_of_hpo_terms_tsv_become_a_version_1_phenopacket(runner):
    rows = [
        {"case_id": "C1", "subject": "proband", "relative": None, "hpo_id": "HP:0001159", "hpo_label": "Syndactyly", "status": "observed", "hpo_release": "2026-09-01"},
        {"case_id": "C1", "subject": "proband", "relative": None, "hpo_id": "HP:0001250", "hpo_label": "Seizure", "status": "excluded", "hpo_release": "2026-09-01"},
        {"case_id": "C1", "subject": "relative", "relative": "mother", "hpo_id": "HP:0000316", "hpo_label": "Hypertelorism", "status": "observed", "hpo_release": "2026-09-01"},
    ]
    v1 = runner.phenopacket_v1_from_terms(rows, "PROBAND", "MALE", created="2026-12-06T00:00:00Z")
    assert [(f["type"]["id"], f.get("negated", False)) for f in v1["phenotypicFeatures"]] == [("HP:0001159", False), ("HP:0001250", True)]
    assert v1["subject"] == {"id": "PROBAND", "sex": "MALE"}


def test_observed_terms_unknown_to_exomisers_hpo_are_found(runner, tmp_path):
    obo = tmp_path / "hp.obo"
    obo.write_text("format-version: 1.2\ndata-version: hp/releases/2025-05-06\n\n[Term]\nid: HP:0001159\nname: Syndactyly\nalt_id: HP:0001160\n\n"
                   "[Term]\nid: HP:0000001\nname: All\n\n[Term]\nid: HP:0009999\nname: obsolete thing\nis_obsolete: true\n", encoding="utf-8")
    hpo = runner.read_obo(obo)
    assert hpo["release"] == "hp/releases/2025-05-06"
    assert runner.unknown_terms(["HP:0001159", "HP:0001160", "HP:0009999", "HP:0123456"], hpo) == {"HP:0009999": "obsolete", "HP:0123456": "not in Exomiser's HPO"}


# ------------------------------------------------------------------ command


def test_the_java_command_sets_the_data_as_system_properties_before_the_jar(runner, tmp_path):
    cmd = runner.java_command(java="java", xmx="12g", jar=tmp_path / "exomiser-cli-15.1.0.jar", data_dir=tmp_path / "data", data_version="2512",
                              assembly="hg38", analysis=tmp_path / "a.yml", vcf=tmp_path / "x.vcf.gz", ped=tmp_path / "f.ped",
                              sample=tmp_path / "pp.json", out_dir=tmp_path / "out", prefix="case")
    jar = cmd.index("-jar")
    props = cmd[:jar]
    assert props[0] == "java" and "-Xmx12g" in props
    assert f"-Dexomiser.data-directory={tmp_path / 'data'}" in props
    assert "-Dexomiser.hg38.data-version=2512" in props and "-Dexomiser.phenotype.data-version=2512" in props
    assert not any("hg19" in p for p in props)
    tail = cmd[jar + 2:]
    assert tail[0] == "analyse"
    assert tail[tail.index("--assembly") + 1] == "hg38"
    assert tail[tail.index("--ped") + 1] == str(tmp_path / "f.ped")
    assert tail[tail.index("--output-format") + 1] == "JSON,TSV_GENE,TSV_VARIANT"
    without = runner.java_command(java="java", xmx="12g", jar=tmp_path / "j.jar", data_dir=tmp_path, data_version="2512", assembly="hg19",
                                  analysis=tmp_path / "a.yml", vcf=tmp_path / "x.vcf", ped=None, sample=tmp_path / "pp.json", out_dir=tmp_path, prefix="p")
    assert "--ped" not in without and without[without.index("--assembly") + 1] == "hg19"


@pytest.mark.parametrize("text,major", [('openjdk version "21.0.13" 2025-10-21\nOpenJDK Runtime Environment', 21), ('java version "1.8.0_292"', 8), ('openjdk version "17" 2021-09-14', 17), ("garbage", None)])
def test_java_major_version_is_read_from_java_version_output(runner, text, major):
    assert runner.java_major(text) == major


def test_check_passes_on_a_complete_install(runner, tmp_path):
    home, data, java = _fake_install(tmp_path)
    items = runner.check_install(home=home, data_dir=data, java=str(java), defaults={k: v["value"] for k, v in DEFAULTS.items() if not k.startswith("_")})
    assert all(item["ok"] for item in items), items
    names = {item["item"] for item in items}
    assert {"java", "jar", "data phenotype 2512", "data hg38 2512", "data hg19 2512"} <= names


def test_check_fails_on_old_java_missing_jar_and_missing_assembly(runner, tmp_path):
    home, data, java = _fake_install(tmp_path, assemblies=("hg38",), java_major=17)
    (home / "exomiser-cli-15.1.0.jar").unlink()
    items = {i["item"]: i for i in runner.check_install(home=home, data_dir=data, java=str(java), defaults={k: v["value"] for k, v in DEFAULTS.items() if not k.startswith("_")})}
    assert items["java"]["ok"] is False and "17" in items["java"]["detail"]
    assert items["jar"]["ok"] is False
    assert items["data hg19 2512"]["ok"] is False
    assert items["data hg38 2512"]["ok"] is True


def test_check_without_a_home_or_data_says_what_to_set(runner, tmp_path):
    items = {i["item"]: i for i in runner.check_install(home=None, data_dir=None, java="java-that-does-not-exist", defaults={k: v["value"] for k, v in DEFAULTS.items() if not k.startswith("_")})}
    assert items["jar"]["ok"] is False and "EXOMISER_HOME" in items["jar"]["detail"]
    assert items["java"]["ok"] is False
