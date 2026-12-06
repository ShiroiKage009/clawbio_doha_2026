"""Tests of hpo-extractor: validating proposed HPO terms against a report and a pinned
HPO release, writing the Phenopacket and hpo_terms.tsv, and the extract entry point
with a stubbed provider.

Every output is checked with the skill's own copies of the contracts
(``hpo_contract_io.py`` and ``schemas/``), so these tests pass with the skill folder
alone. No test calls a model or the network: the ontology is the bundled verbatim slice
of HPO v2025-05-06 and the extract tests hand the skill a stub provider.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import HealthCheck, example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO = SKILL_DIR / "demo"
SLICE = DEMO / "hp_slice.obo"
FIXTURES = Path(__file__).resolve().parent / "fixtures"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


hx = _load("hpo_extractor")
cio = _load("hpo_contract_io")
ont = _load("hpo_ontology")
ctx = _load("hpo_context")

DEMO_REPORT = (DEMO / "report.txt").read_text(encoding="utf-8")
DEMO_PROPOSALS = json.loads((DEMO / "proposals.json").read_text(encoding="utf-8"))
ONTOLOGY = ont.load_obo(SLICE)
SETTINGS = hx.load_defaults(None)
LEX = ctx.Lexicon.from_defaults(SETTINGS)


def _run(tmp_path: Path, report: Path, proposals: dict | Path, *extra: str, name: str = "out") -> tuple[int, Path]:
    if isinstance(proposals, dict):
        path = tmp_path / f"{name}_proposals.json"
        path.write_text(json.dumps(proposals), encoding="utf-8")
    else:
        path = proposals
    out = tmp_path / name
    code = hx.main(["--input", str(report), "--proposals", str(path), "--hpo-obo", str(SLICE), "--output", str(out), *extra])
    return code, out


def _rows(out: Path) -> list[dict]:
    return cio.read_tsv(out / "hpo_terms.tsv", cio.load_schema("hpo-terms"))


def _decisions(proposals: list[dict], report: str = DEMO_REPORT) -> list:
    return hx.validate_terms(report, proposals, ONTOLOGY, LEX, SETTINGS)


def _term(hpo_id, label, quote, status="observed", subject="proband", relative=None, **more):
    return {"hpo_id": hpo_id, "hpo_label": label, "status": status, "subject": subject, "relative": relative, "quote": quote, **more}


def _by_reason(decisions) -> dict:
    return {(d.proposal["hpo_id"], d.proposal["quote"]): (d.decision, d.reason) for d in decisions}


# ------------------------------------------------------------------ demo


def test_demo_writes_valid_contract_files(tmp_path):
    out = tmp_path / "demo"
    assert hx.main(["--demo", "--output", str(out)]) == 0
    for name in ("report.md", "result.json", "phenopacket.json", "hpo_terms.tsv", "term_decisions.tsv", "proposals.json"):
        assert (out / name).is_file(), name
    assert cio.validate_file(out / "hpo_terms.tsv", cio.load_schema("hpo-terms")) == []
    assert cio.validate_file(out / "phenopacket.json", cio.load_schema("phenopacket")) == []
    assert cio.check_hpo_quotes(_rows(out), DEMO / "report.txt") == []
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (out / "reproducibility" / name).is_file()


def test_demo_accepts_corrects_and_rejects_as_the_rules_say(tmp_path):
    out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(out)])
    rows = {(r["subject"], r["relative"], r["hpo_id"]): r for r in _rows(out)}
    assert {k: rows[k]["status"] for k in rows} == {
        ("proband", None, "HP:0001263"): "observed",
        ("proband", None, "HP:0001290"): "observed",
        ("proband", None, "HP:0007359"): "observed",
        ("proband", None, "HP:0000252"): "excluded",
        ("relative", "maternal uncle", "HP:0001250"): "observed",
    }
    assert rows[("proband", None, "HP:0007359")]["hpo_label"] == "Focal-onset seizure"
    reasons = _by_reason(_decisions(DEMO_PROPOSALS["terms"]))
    assert reasons[("HP:0001252", "hypotonia")] == ("rejected", "redundant_ancestor")
    assert reasons[("HP:0001250", "Focal seizures")] == ("rejected", "redundant_ancestor")
    assert reasons[("HP:0000487", "Strabismus was noted at 2 years")] == ("rejected", "obsolete")
    assert reasons[("HP:0001249", "intellectual disability")] == ("rejected", "quote_not_found")
    assert reasons[("HP:0004322", "Microcephaly")] == ("rejected", "label_mismatch")
    assert reasons[("HP:9999999", "developmental assessment")] == ("rejected", "not_in_release")
    assert reasons[("HP:0000006", "A maternal uncle has seizures")] == ("rejected", "not_phenotypic_abnormality")
    # "There is no history of hearing loss." proposed observed: the context says absent, so
    # the term is rejected, not rewritten.
    assert reasons[("HP:0000365", "hearing loss")] == ("rejected", "status_disagrees_with_context")
    # "Her mother has hypertelorism" proposed for the proband: rejected, not moved (0.1.2).
    assert reasons[("HP:0000316", "Her mother has hypertelorism")] == ("rejected", "subject_disagrees_with_context")
    packet = json.loads((out / "phenopacket.json").read_text())
    assert [(f["type"]["id"], f.get("excluded", False)) for f in packet["phenotypicFeatures"]] == [
        ("HP:0001263", False), ("HP:0001290", False), ("HP:0007359", False), ("HP:0000252", True)
    ]
    assert packet["metaData"]["resources"][0]["version"] == "2025-05-06"
    assert packet["subject"]["id"] == "PROBAND" and packet["id"] == "DEMO-HPO-1"


def test_demo_records_the_hpo_release_as_its_only_dataset(tmp_path):
    """The trigger lists are the project's own, in hpo_defaults.json: not an external dataset."""
    out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(out)])
    result = json.loads((out / "result.json").read_text())
    versions = {d["name"]: d["version"] for d in result["datasets"]}
    assert versions == {"skills/hpo-extractor/demo/hp_slice.obo": "2025-05-06"}
    assert result["summary"]["hpo_release"] == "2025-05-06"
    assert result["summary"]["ontology_is_slice"] is True
    text = (out / "result.json").read_text() + (out / "report.md").read_text()
    assert str(tmp_path) not in text
    assert str(SKILL_DIR) not in text


def test_demo_needs_no_network(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the demo must not fetch anything")

    monkeypatch.setattr(ont, "ensure_release", refuse)
    monkeypatch.setattr(ont, "_download", refuse)
    assert hx.main(["--demo", "--output", str(tmp_path / "demo")]) == 0


def test_demo_runs_as_a_script_and_writes_only_under_output(tmp_path):
    before = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts)
    out = tmp_path / "demo"
    done = subprocess.run([sys.executable, str(SKILL_DIR / "hpo_extractor.py"), "--demo", "--output", str(out)], cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert (out / "hpo_terms.tsv").is_file()
    after = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts)
    assert before == after
    assert sorted(p.name for p in tmp_path.iterdir()) == ["demo"]


def test_the_reproducibility_checksums_verify(tmp_path):
    out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(out)])
    done = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=out, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("hpo-extractor", tmp_path) == snapshot({'hpo_terms.tsv': """\
#contract=hpo-terms/1.0
case_id	subject	relative	hpo_id	hpo_label	status	quote	quote_start	quote_end	report_sha256	hpo_release	producer_skill	producer_version	model	effort
DEMO-HPO-1	proband		HP:0001263	Global developmental delay	observed	global developmental delay	155	181	fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4	2025-05-06	hpo-extractor	0.3.0		
DEMO-HPO-1	proband		HP:0001290	Generalized hypotonia	observed	generalized hypotonia	186	207	fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4	2025-05-06	hpo-extractor	0.3.0		
DEMO-HPO-1	proband		HP:0007359	Focal-onset seizure	observed	Focal seizures began at age 3	223	252	fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4	2025-05-06	hpo-extractor	0.3.0		
DEMO-HPO-1	proband		HP:0000252	Microcephaly	excluded	Microcephaly was not observed	291	320	fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4	2025-05-06	hpo-extractor	0.3.0		
DEMO-HPO-1	relative	maternal uncle	HP:0001250	Seizure	observed	A maternal uncle has seizures	402	431	fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4	2025-05-06	hpo-extractor	0.3.0		
""", 'phenopacket.json': """\
{
  "id": "DEMO-HPO-1",
  "subject": {
    "id": "PROBAND"
  },
  "phenotypicFeatures": [
    {
      "type": {
        "id": "HP:0001263",
        "label": "Global developmental delay"
      }
    },
    {
      "type": {
        "id": "HP:0001290",
        "label": "Generalized hypotonia"
      }
    },
    {
      "type": {
        "id": "HP:0007359",
        "label": "Focal-onset seizure"
      }
    },
    {
      "type": {
        "id": "HP:0000252",
        "label": "Microcephaly"
      },
      "excluded": true
    }
  ],
  "metaData": {
    "created": "<TIMESTAMP>",
    "createdBy": "hpo-extractor 0.3.0",
    "resources": [
      {
        "id": "hp",
        "name": "human phenotype ontology",
        "url": "http://purl.obolibrary.org/obo/hp.owl",
        "version": "2025-05-06",
        "namespacePrefix": "HP",
        "iriPrefix": "http://purl.obolibrary.org/obo/HP_"
      }
    ],
    "phenopacketSchemaVersion": "2.0"
  }
}
""", 'proposals.json': """\
{
  "proposals_version": "1",
  "case_id": "DEMO-HPO-1",
  "subject_id": "PROBAND",
  "producer": {
    "agent": "hand-written recorded proposal for the demo; no model was called",
    "model": null,
    "effort": null
  },
  "unmapped": [],
  "terms": [
    {
      "hpo_id": "HP:0001263",
      "hpo_label": "Global developmental delay",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "global developmental delay"
    },
    {
      "hpo_id": "HP:0001290",
      "hpo_label": "Generalized hypotonia",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "generalized hypotonia"
    },
    {
      "hpo_id": "HP:0001252",
      "hpo_label": "Hypotonia",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "hypotonia"
    },
    {
      "hpo_id": "HP:0007359",
      "hpo_label": "Focal seizure",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "Focal seizures began at age 3"
    },
    {
      "hpo_id": "HP:0001250",
      "hpo_label": "Seizure",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "Focal seizures"
    },
    {
      "hpo_id": "HP:0000365",
      "hpo_label": "Hearing impairment",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "hearing loss"
    },
    {
      "hpo_id": "HP:0000252",
      "hpo_label": "Microcephaly",
      "status": "excluded",
      "subject": "proband",
      "relative": null,
      "quote": "Microcephaly was not observed"
    },
    {
      "hpo_id": "HP:0000487",
      "hpo_label": "Congenital strabismus",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "Strabismus was noted at 2 years"
    },
    {
      "hpo_id": "HP:0000316",
      "hpo_label": "Hypertelorism",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "Her mother has hypertelorism"
    },
    {
      "hpo_id": "HP:0001250",
      "hpo_label": "Seizures",
      "status": "observed",
      "subject": "relative",
      "relative": "maternal uncle",
      "quote": "A maternal uncle has seizures"
    },
    {
      "hpo_id": "HP:0001249",
      "hpo_label": "Intellectual disability",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "intellectual disability"
    },
    {
      "hpo_id": "HP:0004322",
      "hpo_label": "Microcephaly",
      "status": "excluded",
      "subject": "proband",
      "relative": null,
      "quote": "Microcephaly"
    },
    {
      "hpo_id": "HP:9999999",
      "hpo_label": "Fake demo term",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "developmental assessment"
    },
    {
      "hpo_id": "HP:0000006",
      "hpo_label": "Autosomal dominant inheritance",
      "status": "observed",
      "subject": "proband",
      "relative": null,
      "quote": "A maternal uncle has seizures"
    }
  ]
}
""", 'report.md': """\
# HPO extraction report

**Report**: `report.txt` (sha256 `fe83e3d8e3e995e5...`)  \n\
**Ontology**: bundled slice of HPO v2025-05-06 (168 terms)  \n\
**Proposed by**: hand-written recorded proposal for the demo; no model was called; model none, effort none  \n\
**Skill version**: 0.3.0

14 terms proposed, 5 accepted, 9 rejected. Proband: 3 observed, 1 excluded. Relatives: 1 rows.

## Accepted terms

| Subject | Term | Status | Quote | Location | Changed by the validator | Flags |
|---|---|---|---|---|---|---|
| proband | HP:0001263 Global developmental delay | observed | "global developmental delay" | 155..181 | - | - |
| proband | HP:0001290 Generalized hypotonia | observed | "generalized hypotonia" | 186..207 | - | - |
| proband | HP:0007359 Focal-onset seizure | observed | "Focal seizures began at age 3" | 223..252 | - | - |
| proband | HP:0000252 Microcephaly | excluded | "Microcephaly was not observed" | 291..320 | - | - |
| relative (maternal uncle) | HP:0001250 Seizure | observed | "A maternal uncle has seizures" | 402..431 | - | - |

## Rejected proposals

| Proposed term | Quote | Reason | What the rules read | Flags |
|---|---|---|---|---|
| HP:0004322 Microcephaly | "Microcephaly" | label_mismatch | HP:0000252 | - |
| HP:9999999 Fake demo term | "developmental assessment" | not_in_release | - | - |
| HP:0000006 Autosomal dominant inheritance | "A maternal uncle has seizures" | not_phenotypic_abnormality | - | - |
| HP:0000487 Congenital strabismus | "Strabismus was noted at 2 years" | obsolete | HP:0000486 | - |
| HP:0001249 Intellectual disability | "intellectual disability" | quote_not_found | - | - |
| HP:0001250 Seizure | "Focal seizures" | redundant_ancestor | HP:0007359 | - |
| HP:0001252 Hypotonia | "hypotonia" | redundant_ancestor | HP:0001290 | - |
| HP:0000365 Hearing impairment | "hearing loss" | status_disagrees_with_context | excluded | - |
| HP:0000316 Hypertelorism | "Her mother has hypertelorism" | subject_disagrees_with_context | mother | - |

"What the rules read" is not a correction to apply. For a status, subject or relative reason it is the status or the relative the context rules read in the text, and the rules are imperfect: read the sentence first. For `obsolete` and `label_mismatch` it is the identifier the ontology gives; for `conflicting_status`, `duplicate` and `redundant_ancestor` it is the other term.

## Output files

- `phenopacket.json` (phenopacket/1.0): proband terms only
- `hpo_terms.tsv` (hpo-terms/1.0): every accepted term with its quote and offsets; relatives on their own rows
- `term_decisions.tsv`: every proposal, accepted or rejected, with the reason
- `proposals.json`: the proposals that were validated

Locations are offsets into the report in Unicode code points from 0, end excluded. A term the validator rejected is not in the Phenopacket; propose it again with the ontology's identifier or a corrected quote. The validator checks that each quote is in the report and what its context says; it does not check that the quote means the term.

This product is using the Human Phenotype Ontology (version 2025-05-06). Sebastian Köhler, Sandra C Doelken, Christopher J. Mungall, Sebastian Bauer, Helen V. Firth, et al. The Human Phenotype Ontology project: linking molecular biology and disease through phenotype data. Nucl. Acids Res. (1 January 2014) 42 (D1): D966-D974 doi:10.1093/nar/gkt1026. Licence: https://human-phenotype-ontology.github.io/license.html.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "status": "ok",
  "ok": true,
  "skill": "hpo-extractor",
  "version": "0.3.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/hpo-extractor/demo/hp_slice.obo",
      "version": "2025-05-06"
    }
  ],
  "summary": {
    "report": "report.txt",
    "report_sha256": "fe83e3d8e3e995e57f9bf853f2ab9cf5b59912c389d6068ebd8ce6ca847215d4",
    "case_id": "DEMO-HPO-1",
    "subject_id": "PROBAND",
    "hpo_release": "2025-05-06",
    "ontology": "bundled slice of HPO v2025-05-06 (168 terms)",
    "ontology_is_slice": true,
    "proposed": 14,
    "accepted": 5,
    "rejected": 9,
    "proband_observed": 3,
    "proband_excluded": 1,
    "relative_rows": 1,
    "rejections": {
      "label_mismatch": 1,
      "not_in_release": 1,
      "not_phenotypic_abnormality": 1,
      "obsolete": 1,
      "quote_not_found": 1,
      "redundant_ancestor": 2,
      "status_disagrees_with_context": 1,
      "subject_disagrees_with_context": 1
    },
    "changes": {},
    "flags": {},
    "conflicts": [],
    "phenopacket_written": true,
    "model": null,
    "effort": null,
    "contracts": {
      "phenopacket": "phenopacket/1.0",
      "hpo-terms": "hpo-terms/1.0"
    },
    "config_file": null
  },
  "data": {
    "decisions": [
      {
        "decision": "rejected",
        "reason": "not_phenotypic_abnormality",
        "proposed_hpo_id": "HP:0000006",
        "proposed_label": "Autosomal dominant inheritance",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "A maternal uncle has seizures",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": null,
        "quote_end": null,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "accepted",
        "reason": null,
        "proposed_hpo_id": "HP:0000252",
        "proposed_label": "Microcephaly",
        "proposed_status": "excluded",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Microcephaly was not observed",
        "hpo_id": "HP:0000252",
        "hpo_label": "Microcephaly",
        "status": "excluded",
        "subject": "proband",
        "relative": null,
        "quote_start": 291,
        "quote_end": 320,
        "changes": [],
        "suggestions": [],
        "negation_cue": "not observed",
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "subject_disagrees_with_context",
        "proposed_hpo_id": "HP:0000316",
        "proposed_label": "Hypertelorism",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Her mother has hypertelorism",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": 372,
        "quote_end": 400,
        "changes": [],
        "suggestions": [
          "mother"
        ],
        "negation_cue": null,
        "family_reason": "section",
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "status_disagrees_with_context",
        "proposed_hpo_id": "HP:0000365",
        "proposed_label": "Hearing impairment",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "hearing loss",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": 277,
        "quote_end": 289,
        "changes": [],
        "suggestions": [
          "excluded"
        ],
        "negation_cue": "no",
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "obsolete",
        "proposed_hpo_id": "HP:0000487",
        "proposed_label": "Congenital strabismus",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Strabismus was noted at 2 years",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": null,
        "quote_end": null,
        "changes": [],
        "suggestions": [
          "HP:0000486"
        ],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "quote_not_found",
        "proposed_hpo_id": "HP:0001249",
        "proposed_label": "Intellectual disability",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "intellectual disability",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": null,
        "quote_end": null,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "redundant_ancestor",
        "proposed_hpo_id": "HP:0001250",
        "proposed_label": "Seizure",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Focal seizures",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": 223,
        "quote_end": 237,
        "changes": [],
        "suggestions": [
          "HP:0007359"
        ],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "accepted",
        "reason": null,
        "proposed_hpo_id": "HP:0001250",
        "proposed_label": "Seizures",
        "proposed_status": "observed",
        "proposed_subject": "relative",
        "proposed_relative": "maternal uncle",
        "quote": "A maternal uncle has seizures",
        "hpo_id": "HP:0001250",
        "hpo_label": "Seizure",
        "status": "observed",
        "subject": "relative",
        "relative": "maternal uncle",
        "quote_start": 402,
        "quote_end": 431,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": "section",
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "redundant_ancestor",
        "proposed_hpo_id": "HP:0001252",
        "proposed_label": "Hypotonia",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "hypotonia",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": 198,
        "quote_end": 207,
        "changes": [],
        "suggestions": [
          "HP:0001290"
        ],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "accepted",
        "reason": null,
        "proposed_hpo_id": "HP:0001263",
        "proposed_label": "Global developmental delay",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "global developmental delay",
        "hpo_id": "HP:0001263",
        "hpo_label": "Global developmental delay",
        "status": "observed",
        "subject": "proband",
        "relative": null,
        "quote_start": 155,
        "quote_end": 181,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "accepted",
        "reason": null,
        "proposed_hpo_id": "HP:0001290",
        "proposed_label": "Generalized hypotonia",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "generalized hypotonia",
        "hpo_id": "HP:0001290",
        "hpo_label": "Generalized hypotonia",
        "status": "observed",
        "subject": "proband",
        "relative": null,
        "quote_start": 186,
        "quote_end": 207,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "label_mismatch",
        "proposed_hpo_id": "HP:0004322",
        "proposed_label": "Microcephaly",
        "proposed_status": "excluded",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Microcephaly",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": null,
        "quote_end": null,
        "changes": [],
        "suggestions": [
          "HP:0000252"
        ],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "accepted",
        "reason": null,
        "proposed_hpo_id": "HP:0007359",
        "proposed_label": "Focal seizure",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "Focal seizures began at age 3",
        "hpo_id": "HP:0007359",
        "hpo_label": "Focal-onset seizure",
        "status": "observed",
        "subject": "proband",
        "relative": null,
        "quote_start": 223,
        "quote_end": 252,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      },
      {
        "decision": "rejected",
        "reason": "not_in_release",
        "proposed_hpo_id": "HP:9999999",
        "proposed_label": "Fake demo term",
        "proposed_status": "observed",
        "proposed_subject": "proband",
        "proposed_relative": null,
        "quote": "developmental assessment",
        "hpo_id": null,
        "hpo_label": null,
        "status": null,
        "subject": null,
        "relative": null,
        "quote_start": null,
        "quote_end": null,
        "changes": [],
        "suggestions": [],
        "negation_cue": null,
        "family_reason": null,
        "flags": []
      }
    ],
    "unmapped": [],
    "defaults": {
      "hpo_release": "2025-05-06",
      "hpo_obo_url": "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/hp.obo",
      "hpo_obo_size": 10151040,
      "hpo_obo_sha256": "ba2c34c78978a4df2d0d4e7af9ec28eade3c8f38a7c1f4d75d90d6ae87964d84",
      "refs_dir_env": "CLAWBIO_REFS_DIR",
      "refs_dir_fallback": "~/.cache/clawbio/refs",
      "download_timeout_seconds": 300,
      "phenotypic_abnormality_root": "HP:0000118",
      "label_synonym_scopes": [
        "EXACT",
        "BROAD",
        "NARROW",
        "RELATED"
      ],
      "negation_post_short": [
        "normal",
        "absent"
      ],
      "negation_post_short_stops": [
        "with",
        "despite",
        "after"
      ],
      "negation_onset_terminations": [
        "until"
      ],
      "relative_name_only_words": [
        "child",
        "children"
      ],
      "relative_modifiers": [
        "maternal",
        "paternal",
        "older",
        "younger",
        "elder",
        "twin",
        "half",
        "step"
      ],
      "family_history_headings": [
        "family history",
        "family medical history",
        "family and social history"
      ],
      "heading_pattern": "^[ \\\\t]*([A-Za-z][A-Za-z /&()'-]{0,60}?)[ \\\\t]*:",
      "sentence_end": ".!?;",
      "blank_line_pattern": "\\\\n[ \\\\t]*\\\\r?\\\\n",
      "bullet_pattern": "^[ \\\\t]*(?:[-*\\u2022]|\\\\d+[.)])[ \\\\t]+",
      "line_break_boundary": "\\\\n(?=[ \\\\t]*[A-Z])",
      "subject_id": "PROBAND",
      "phenopacket_hpo_resource": {
        "id": "hp",
        "name": "human phenotype ontology",
        "url": "http://purl.obolibrary.org/obo/hp.owl",
        "namespacePrefix": "HP",
        "iriPrefix": "http://purl.obolibrary.org/obo/HP_"
      },
      "extract_model_params": {},
      "extract_max_output_tokens": null,
      "extract_timeout_seconds": 120.0,
      "extract_effort_param": "reasoning_effort",
      "family_side_modifiers": [
        "maternal",
        "paternal"
      ],
      "side_relatives": [
        "aunt",
        "aunts",
        "uncle",
        "uncles",
        "cousin",
        "cousins",
        "grandmother",
        "grandmothers",
        "grandfather",
        "grandfathers",
        "grandparent",
        "grandparents"
      ],
      "family_section_headings_exact": [
        "family",
        "family members",
        "relatives"
      ],
      "relative_name_determiners": [
        "a",
        "an",
        "the",
        "her",
        "his",
        "their"
      ],
      "label_cue_ignore_words": [
        "is",
        "are",
        "was",
        "were",
        "be",
        "been",
        "has",
        "have",
        "had"
      ],
      "label_cue_synonym_scopes": [
        "EXACT"
      ],
      "finding_spelling_variants": [
        [
          "ae",
          "e"
        ],
        [
          "oe",
          "e"
        ]
      ]
    },
    "config_overrides": {}
  }
}\
""", 'term_decisions.tsv': """\
#hpo-extractor term decisions (skill-local table, not an interchange contract); HPO v2025-05-06
decision	reason	proposed_hpo_id	proposed_label	proposed_status	proposed_subject	proposed_relative	quote	hpo_id	hpo_label	status	subject	relative	quote_start	quote_end	changes	suggestions	negation_cue	family_reason	flags
accepted		HP:0001263	Global developmental delay	observed	proband		global developmental delay	HP:0001263	Global developmental delay	observed	proband		155	181					
accepted		HP:0001290	Generalized hypotonia	observed	proband		generalized hypotonia	HP:0001290	Generalized hypotonia	observed	proband		186	207					
accepted		HP:0007359	Focal seizure	observed	proband		Focal seizures began at age 3	HP:0007359	Focal-onset seizure	observed	proband		223	252					
accepted		HP:0000252	Microcephaly	excluded	proband		Microcephaly was not observed	HP:0000252	Microcephaly	excluded	proband		291	320			not observed		
accepted		HP:0001250	Seizures	observed	relative	maternal uncle	A maternal uncle has seizures	HP:0001250	Seizure	observed	relative	maternal uncle	402	431				section	
rejected	not_phenotypic_abnormality	HP:0000006	Autosomal dominant inheritance	observed	proband		A maternal uncle has seizures												
rejected	subject_disagrees_with_context	HP:0000316	Hypertelorism	observed	proband		Her mother has hypertelorism						372	400		mother		section	
rejected	status_disagrees_with_context	HP:0000365	Hearing impairment	observed	proband		hearing loss						277	289		excluded	no		
rejected	obsolete	HP:0000487	Congenital strabismus	observed	proband		Strabismus was noted at 2 years									HP:0000486			
rejected	quote_not_found	HP:0001249	Intellectual disability	observed	proband		intellectual disability												
rejected	redundant_ancestor	HP:0001250	Seizure	observed	proband		Focal seizures						223	237		HP:0007359			
rejected	redundant_ancestor	HP:0001252	Hypotonia	observed	proband		hypotonia						198	207		HP:0001290			
rejected	label_mismatch	HP:0004322	Microcephaly	excluded	proband		Microcephaly									HP:0000252			
rejected	not_in_release	HP:9999999	Fake demo term	observed	proband		developmental assessment												
"""})


# ------------------------------------------------------------------ known answers


def test_the_contract_example_is_reproduced_from_its_own_rows(tmp_path):
    """contracts/examples/hpo_terms.tsv and report.txt (hpo-terms/1.0, copied into
    tests/fixtures): written by the contract designer, with offsets counted by hand and
    terms checked in HPO v2026-09-01. Proposing the example's own terms back must give
    the example's rows: same subjects, relatives, statuses, quotes, offsets and checksum.
    The five labels are also the names of these terms in v2025-05-06."""
    folder = FIXTURES / "contract_example"
    schema = cio.load_schema("hpo-terms")
    example = cio.read_tsv(folder / "hpo_terms.tsv", schema)
    proposals = {
        "proposals_version": "1",
        "case_id": "CASE001",
        "subject_id": "PROBAND",
        "producer": {"model": "claude-fable-5-2", "effort": "high"},
        "terms": [_term(r["hpo_id"], r["hpo_label"], r["quote"], r["status"], r["subject"], r["relative"]) for r in example],
    }
    code, out = _run(tmp_path, folder / "report.txt", proposals)
    assert code == 0
    keys = ("case_id", "subject", "relative", "hpo_id", "hpo_label", "status", "quote", "quote_start", "quote_end", "report_sha256", "model", "effort")
    got = sorted(tuple(r[k] for k in keys) for r in _rows(out))
    want = sorted(tuple(r[k] for k in keys) for r in example)
    assert got == want
    packet = json.loads((out / "phenopacket.json").read_text())
    want_packet = json.loads((folder / "phenopacket.json").read_text())
    assert packet["phenotypicFeatures"] == want_packet["phenotypicFeatures"]


def test_an_obsolete_term_is_rejected_and_its_replacement_suggested():
    """hp.obo v2025-05-06: HP:0000487 is obsolete with replaced_by HP:0000486 (Strabismus)."""
    (d,) = _decisions([_term("HP:0000487", "Congenital strabismus", "Strabismus was noted at 2 years")])
    assert (d.decision, d.reason) == ("rejected", "obsolete")
    assert d.suggestions == ["HP:0000486"]


def test_an_alternative_identifier_is_mapped_to_its_term():
    """hp.obo v2025-05-06: HP:0001275 is an alt_id of HP:0001250 (Seizure), with no stanza of its own."""
    (d,) = _decisions([_term("HP:0001275", "Seizures", "A maternal uncle has seizures", subject="relative", relative="maternal uncle")])
    assert d.decision == "accepted" and d.hpo_id == "HP:0001250" and d.hpo_label == "Seizure"
    assert "alt_id_mapped:HP:0001275" in d.changes


def test_an_observed_ancestor_is_dropped_for_its_observed_descendant():
    """hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure."""
    report = "She has focal seizures."
    ds = _decisions([_term("HP:0001250", "Seizure", "seizures"), _term("HP:0007359", "Focal seizure", "focal seizures")], report)
    assert {d.hpo_id: (d.decision, d.reason) for d in ds} == {"HP:0001250": ("rejected", "redundant_ancestor"), "HP:0007359": ("accepted", None)}


def test_an_observed_term_under_an_excluded_ancestor_stays_and_the_exclusion_is_rejected():
    """hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure. Decision of
    2026-12-06 (0.3.0): a status conflict never rejects an observed term."""
    report = "Focal seizures occur. There are no seizures."
    ds = _decisions([_term("HP:0007359", "Focal seizure", "Focal seizures occur"), _term("HP:0001250", "Seizure", "no seizures", "excluded")], report)
    assert {d.hpo_id: (d.decision, d.reason) for d in ds} == {"HP:0007359": ("accepted", None), "HP:0001250": ("rejected", "conflicting_status")}


def test_an_observed_ancestor_with_an_excluded_descendant_is_consistent():
    report = "She has seizures. There are no focal seizures."
    ds = _decisions([_term("HP:0001250", "Seizure", "She has seizures"), _term("HP:0007359", "Focal seizure", "no focal seizures", "excluded")], report)
    assert all(d.decision == "accepted" for d in ds)


def test_a_term_outside_phenotypic_abnormality_is_rejected():
    """hp.obo v2025-05-06: HP:0000006 Autosomal dominant inheritance is_a HP:0034345, outside HP:0000118."""
    (d,) = _decisions([_term("HP:0000006", "Autosomal dominant inheritance", "seizures")])
    assert d.reason == "not_phenotypic_abnormality"


def test_a_label_of_another_term_is_rejected_and_that_term_suggested():
    (d,) = _decisions([_term("HP:0004322", "Microcephaly", "Microcephaly")])
    assert d.reason == "label_mismatch" and d.suggestions == ["HP:0000252"]


# ------------------------------------------------------------------ quotes, negation, family


def test_a_quote_must_be_verbatim():
    ds = _decisions([
        _term("HP:0001263", "Global developmental delay", "Global developmental delay"),
        _term("HP:0001263", "Global developmental delay", "global  developmental delay"),
        _term("HP:0001263", "Global developmental delay", ""),
    ])
    assert sorted(d.reason for d in ds) == ["quote_empty", "quote_not_found", "quote_not_found"]


def test_a_negated_term_proposed_observed_is_rejected_not_rewritten():
    """Decision of 2026-12-06 (coordinator, after review finding 2): the context rules are
    imperfect, so a status that disagrees with them is rejected for the proposer to look at,
    never flipped."""
    (d,) = _decisions([_term("HP:0000365", "Hearing impairment", "hearing loss")])
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")
    assert d.negation_cue == "no" and d.changes == []


def test_the_same_negated_term_proposed_excluded_is_accepted():
    (d,) = _decisions([_term("HP:0000365", "Hearing impairment", "hearing loss", "excluded")])
    assert (d.decision, d.status) == ("accepted", "excluded")


def test_an_excluded_term_with_no_negation_found_is_flagged():
    (d,) = _decisions([_term("HP:0001263", "Global developmental delay", "global developmental delay", "excluded")])
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", ["negation_unverified"])  # 0.2.0: no cue detected is a flag, not a rejection


def test_a_possibly_negated_term_is_neither_observed_nor_excluded():
    report = "An EEG was done to rule out seizures."
    ds = _decisions([_term("HP:0001250", "Seizure", "seizures"), _term("HP:0001250", "Seizure", "rule out seizures", "excluded")], report)
    assert [d.reason for d in ds] == ["uncertain_negation", "uncertain_negation"]


def test_a_relative_s_finding_proposed_for_the_proband_is_rejected_not_moved():
    """Decision of 2026-12-06 (round 3, item 6): reject-not-rewrite applies to the subject too."""
    (d,) = _decisions([_term("HP:0000316", "Hypertelorism", "Her mother has hypertelorism")])
    assert (d.decision, d.reason, d.suggestions, d.changes) == ("rejected", "subject_disagrees_with_context", ["mother"], [])
    (d,) = _decisions([_term("HP:0000316", "Hypertelorism", "Her mother has hypertelorism", subject="relative", relative="mother")])
    assert (d.decision, d.subject, d.relative) == ("accepted", "relative", "mother")


def test_a_relative_finding_outside_family_context_is_flagged():
    (d,) = _decisions([_term("HP:0001263", "Global developmental delay", "global developmental delay", subject="relative", relative="sister")])
    assert (d.decision, d.relative, d.flags) == ("accepted", "sister", ["family_context_unverified"])


def test_family_history_with_no_named_relative_gives_no_term():
    report = "No family history of seizures."
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", "excluded")], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "subject_disagrees_with_context", [])
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", "excluded", subject="relative", relative="mother")], report)
    assert (d.decision, d.relative, d.flags) == ("accepted", "mother", ["family_context_unverified"])


def test_an_ambiguous_quote_is_rejected_unless_its_occurrence_is_given():
    report = "She has seizures. Her brother has seizures."
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures")], report)
    assert d.reason == "ambiguous_quote"
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", occurrence=1)], report)
    assert d.decision == "accepted" and d.subject == "proband" and d.quote_start == report.index("seizures")
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", occurrence=3)], report)
    assert d.reason == "occurrence_not_found"


def test_a_repeated_quote_with_the_same_context_takes_its_first_place():
    report = "She has ptosis. Ptosis is bilateral; ptosis worsens."
    (d,) = _decisions([_term("HP:0000508", "Ptosis", "ptosis")], report)
    assert d.decision == "accepted" and d.quote_start == report.index("ptosis")


def test_duplicate_proposals_keep_the_earliest_quote():
    report = "She has ptosis. Ptosis is bilateral."
    ds = _decisions([_term("HP:0000508", "Ptosis", "Ptosis is bilateral"), _term("HP:0000508", "Ptosis", "She has ptosis")], report)
    kept = [d for d in ds if d.decision == "accepted"]
    assert len(kept) == 1 and kept[0].quote_start == 0
    assert [d.reason for d in ds if d.decision == "rejected"] == ["duplicate"]


# ------------------------------------------------------------------ review scenarios
# Each sentence is copied exactly from the skill 1 final review
# (/data/scratch/contracts-review/skill1-final-review.md, 2026-12-06). Terms are in the slice.

SEIZURE = ("HP:0001250", "Seizure")


@pytest.mark.parametrize("report", ["We cannot exclude seizures.", "A normal EEG does not exclude seizures.", "An EEG was arranged to exclude seizures."])
@pytest.mark.parametrize("status", ["observed", "excluded"])
def test_review_finding_1_uncertain_wording_never_gives_a_term(report, status):
    (d,) = _decisions([_term(*SEIZURE, "seizures", status)], report)
    assert (d.decision, d.reason) == ("rejected", "uncertain_negation")


@pytest.mark.parametrize(
    ("report", "term", "quote"),
    [
        ("She has seizures and her MRI was normal.", SEIZURE, "seizures"),
        ("He has hypotonia and absent reflexes.", ("HP:0001252", "Hypotonia"), "hypotonia"),
        ("She has seizures but no fever.", SEIZURE, "seizures but no fever"),
        ("Findings\nNo hearing loss\nHypotonia\n", ("HP:0001252", "Hypotonia"), "Hypotonia"),
    ],
)
def test_review_finding_2_a_correct_observed_proposal_stays_observed(report, term, quote):
    (d,) = _decisions([_term(*term, quote)], report)
    assert (d.decision, d.status, d.changes) == ("accepted", "observed", [])


@pytest.mark.parametrize(
    ("report", "term", "quote"),
    [
        ("Her parents report global developmental delay.", ("HP:0001263", "Global developmental delay"), "global developmental delay"),
        ("According to her mother, she has seizures.", SEIZURE, "seizures"),
    ],
)
def test_review_finding_3_a_relative_who_reports_leaves_the_finding_with_the_proband(report, term, quote):
    (d,) = _decisions([_term(*term, quote)], report)
    assert (d.decision, d.subject, d.relative, d.changes) == ("accepted", "proband", None, [])


@pytest.mark.parametrize("report", ["Relevant family history: epilepsy in two cousins.", "Family history:\nMaternal side: epilepsy in two uncles."])
def test_review_finding_4_a_finding_in_a_family_section_is_never_the_proband_s(report):
    (d,) = _decisions([_term(*SEIZURE, "epilepsy")], report)
    assert not (d.decision == "accepted" and d.subject == "proband")


def test_review_finding_4_the_proband_s_finding_after_a_family_section_stays_the_proband_s():
    report = "Family history: Her mother has migraine.\n\nShe has hypotonia."
    (d,) = _decisions([_term("HP:0001252", "Hypotonia", "hypotonia")], report)
    assert (d.decision, d.subject) == ("accepted", "proband")


@pytest.mark.parametrize(("relative", "outcome"), [("mother", ("rejected", "relative_mismatch")), ("has", ("rejected", "relative_mismatch")), ("brother", ("accepted", None))])
def test_review_finding_5_the_named_relative_must_be_the_subject_of_the_quote_s_clause(relative, outcome):
    report = "Family history: Her mother has epilepsy and her brother has autism."
    (d,) = _decisions([_term("HP:0000717", "Autism", "autism", subject="relative", relative=relative)], report)
    assert (d.decision, d.reason) == outcome
    if d.decision == "rejected":
        assert d.suggestions == ["brother"]
    else:
        assert d.relative == "brother"


CONFLICT_REPORT = "She has hypotonia.\nFocal seizures began at age 3.\nThere is no history of seizures.\n"
CONFLICT_TERMS = [
    _term("HP:0001252", "Hypotonia", "hypotonia"),
    _term("HP:0007359", "Focal seizure", "Focal seizures began at age 3"),
    _term("HP:0001250", "Seizure", "no history of seizures", "excluded"),
]


def test_review_finding_7_an_observed_child_under_an_excluded_ancestor_warns_and_lists_the_conflict(tmp_path):
    """hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure. Policy of
    2026-12-06 (0.3.0): the exclusion is rejected alone, the observed term stays, the
    conflict is listed with the observed term it met, and the run's status is "warning"."""
    report = tmp_path / "report.txt"
    report.write_text(CONFLICT_REPORT, encoding="utf-8")
    code, out = _run(tmp_path, report, {"proposals_version": "1", "terms": CONFLICT_TERMS})
    assert code == 0
    result = json.loads((out / "result.json").read_text())
    assert result["status"] == "warning"
    conflicts = sorted((c["hpo_id"], c["status"], tuple(c["conflicts_with"])) for c in result["summary"]["conflicts"])
    assert conflicts == [("HP:0001250", "excluded", ("HP:0007359",))]
    (conflict,) = result["summary"]["conflicts"]
    assert [(k["hpo_id"], k["quote"]) for k in conflict["kept_observed"]] == [("HP:0007359", "Focal seizures began at age 3")]
    md = (out / "report.md").read_text()
    assert "## Conflicts" in md and "HP:0007359" in md.split("## Conflicts", 1)[1]
    assert [r["hpo_id"] for r in _rows(out)] == ["HP:0001252", "HP:0007359"]
    packet = json.loads((out / "phenopacket.json").read_text())
    assert [(f["type"]["id"], f.get("excluded", False)) for f in packet["phenotypicFeatures"]] == [("HP:0001252", False), ("HP:0007359", False)]


def test_a_run_without_conflicts_has_status_ok(tmp_path):
    code, out = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS)
    result = json.loads((out / "result.json").read_text())
    assert code == 0 and result["status"] == "ok" and result["summary"]["conflicts"] == []


# ------------------------------------------------------------------ held-out v1 scenarios (round 3)
# Sentences copied exactly from the development set /data/scratch/hpo-heldout/v1/reports
# (2026-12-06); each was a correct blind proposal the 0.1.1 validator rejected. Identifiers
# and labels are those of the v1 truth files, read from HPO v2025-05-06 hp.obo.


@pytest.mark.parametrize(
    ("report", "term", "quote"),
    [
        ("Hearing normal on audiometry.", ("HP:0000365", "Hearing impairment"), "Hearing normal on audiometry"),  # H10
        ("Cognition normal.", ("HP:0100543", "Cognitive impairment"), "Cognition normal"),  # H10
        ("Developmental milestones: normal.", ("HP:0001263", "Global developmental delay"), "Developmental milestones: normal"),  # H13
        ("IQ testing at 12 was within the normal range.", ("HP:0001249", "Intellectual disability"), "IQ testing at 12 was within the normal range"),  # H16
        ("Skin: striae absent", ("HP:0001065", "Striae distensae"), "Skin: striae absent"),  # H04
        ("No scoliosis yet.", ("HP:0002650", "Scoliosis"), "No scoliosis yet"),  # H15
    ],
)
def test_round3_item1_a_normal_or_absent_statement_supports_an_excluded_term(report, term, quote):
    (d,) = _decisions([_term(*term, quote, "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")


REFLEXES = "Reflexes are absent at the ankles and pes cavus is absent."  # H10


def test_round3_item2_a_cue_that_is_part_of_the_term_name_is_not_a_negation():
    """hp.obo v2025-05-06: HP:0003438 'Absent Achilles reflex'. "absent" names the finding."""
    (d,) = _decisions([_term("HP:0003438", "Absent Achilles reflex", "Reflexes are absent at the ankles")], REFLEXES)
    assert (d.decision, d.status) == ("accepted", "observed")
    # 0.3.0: the cue is the term's own name, so the rules read the finding as present and an
    # exclusion disagrees with them (as in 0.1.2; 0.2.0 accepted it with a flag).
    (d,) = _decisions([_term("HP:0003438", "Absent Achilles reflex", "Reflexes are absent at the ankles", "excluded")], REFLEXES)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "status_disagrees_with_context", ["observed"])


def test_round3_a_short_post_cue_does_not_cut_the_scope_of_a_pre_negation():
    """Found on the v1 development run of round 3: H16 "Renal ultrasound: no cysts, normal
    size." with Renal cyst (HP:0000107) excluded, quoted "no cysts, normal size", was
    accepted by 0.1.1 and rejected no_negation_cue once "normal" became a short post-cue,
    because "normal" ended the scope of "no" inside the quote."""
    report = "He denies polyuria. Renal ultrasound: no cysts, normal size. Urinalysis was negative for protein."
    (d,) = _decisions([_term("HP:0000107", "Renal cyst", "no cysts, normal size", "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")
    (d,) = _decisions([_term("HP:0000107", "Renal cyst", "Renal ultrasound: no cysts", "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")


def test_round3_a_negated_short_post_cue_is_not_an_absence():
    """Found in the round-3 stress run: "not absent" and "not normal" state the finding
    present. A short post-cue cut the forward scope of "not", so 0.1.2 before this fix
    accepted Absent Achilles reflex (HP:0003438) as observed from "Achilles reflexes are
    not absent"."""
    report = "Achilles reflexes are not absent."
    (d,) = _decisions([_term("HP:0003438", "Absent Achilles reflex", "Achilles reflexes are not absent")], report)
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")
    (d,) = _decisions([_term("HP:0003438", "Absent Achilles reflex", "Achilles reflexes are not absent", "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")
    assert d.negation_cue == "not absent"
    report = "Hearing is not normal."
    # 0.3.0: a double negative is read as present, so an exclusion disagrees with the rules.
    (d,) = _decisions([_term("HP:0000365", "Hearing impairment", "Hearing is not normal", "excluded")], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "status_disagrees_with_context", ["observed"])
    (d,) = _decisions([_term("HP:0000365", "Hearing impairment", "Hearing is not normal")], report)
    assert (d.decision, d.status) == ("accepted", "observed")


H02_FAMILY = "Family history:\n- Mother: palpitations, no syncope\n- Brother: sudden cardiac death aged 19\n"


def test_round3_item3_a_cue_inside_the_quote_is_judged_against_the_finding():
    """H02: the "no" covers only "syncope"; the mother's palpitations are observed."""
    (d,) = _decisions([_term("HP:0001962", "Palpitations", "Mother: palpitations, no syncope", subject="relative", relative="mother")], H02_FAMILY)
    assert (d.decision, d.status, d.subject, d.relative) == ("accepted", "observed", "relative", "mother")


H03 = (
    "Family history\nMaternal side: a cousin with intellectual disability and a maternal aunt with epilepsy.\n"
    "Paternal side: father has dyslexia; paternal grandfather has had hearing loss since his sixties.\n"
)


@pytest.mark.parametrize(
    ("report", "term", "quote", "named", "outcome"),
    [
        (H03, ("HP:0001249", "Intellectual disability"), "a cousin with intellectual disability", "cousin (maternal side)", ("accepted", "maternal cousin")),
        (H03, ("HP:0001249", "Intellectual disability"), "a cousin with intellectual disability", "a cousin", ("accepted", "maternal cousin")),
        (H03, ("HP:0001249", "Intellectual disability"), "a cousin with intellectual disability", "Maternal Cousin", ("accepted", "maternal cousin")),
        (H03, ("HP:0001249", "Intellectual disability"), "a cousin with intellectual disability", "paternal cousin", ("rejected", "relative_mismatch")),
        (H03, ("HP:0001249", "Intellectual disability"), "a cousin with intellectual disability", "aunt", ("rejected", "relative_mismatch")),
        ("Family:\n- Father: well\n- Older brother (4 years): speech delay\n", ("HP:0000750", "Delayed speech and language development"), "Older brother (4 years): speech delay", "older brother (4 years)", ("accepted", "older brother")),
        ("Family:\n- Father: well\n- Older brother (4 years): speech delay\n", ("HP:0000750", "Delayed speech and language development"), "Older brother (4 years): speech delay", "younger brother", ("rejected", "relative_mismatch")),
        ("Family: parents are first cousins. Her younger brother, aged 9, is well; an older sister has scoliosis.", ("HP:0002650", "Scoliosis"), "an older sister has scoliosis", "an older sister", ("accepted", "older sister")),
        ("Family history: his younger sister has the same night blindness; his parents are unaffected.", ("HP:0000662", "Nyctalopia"), "his younger sister has the same night blindness", "his younger sister", ("accepted", "younger sister")),
        ("Family history: his sister has the same night blindness.", ("HP:0000662", "Nyctalopia"), "his sister has the same night blindness", "younger sister", ("rejected", "relative_mismatch")),
    ],
)
def test_round3_item4_relative_names_ignore_case_articles_and_a_trailing_age(report, term, quote, named, outcome):
    """Never a different relative or an added modifier; case, articles, possessive pronouns
    and a trailing parenthetical are ignored."""
    (d,) = _decisions([_term(*term, quote, subject="relative", relative=named)], report)
    assert (d.decision, d.relative if d.decision == "accepted" else d.reason) == outcome


def test_round3_a_conjunction_inside_the_term_name_does_not_stop_the_scope():
    """Found by Hypothesis on the round-3 slice: HP:0000750 'Delayed speech and language
    development' (hp.obo v2025-05-06) holds "and", which stopped the backward scope of
    "was not observed" halfway through the name, so the absent finding passed as observed.
    Words of the term's own name are the finding, not a clause boundary."""
    report = "Delayed speech and language development was not observed."
    label = "Delayed speech and language development"
    (d,) = _decisions([_term("HP:0000750", label, label)], report)
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")
    (d,) = _decisions([_term("HP:0000750", label, label, "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")
    # A conjunction outside the name still stops the scope.
    report = "Delayed speech and language development, and no seizures."
    (d,) = _decisions([_term("HP:0000750", label, label)], report)
    assert (d.decision, d.status) == ("accepted", "observed")


def test_round3_item5_a_test_to_exclude_with_a_normal_result_supports_an_excluded_term():
    """H02 'Investigations to exclude hypokalaemia were normal.' (the v1 README counts it excluded)."""
    report = "Investigations to exclude hypokalaemia were normal."
    (d,) = _decisions([_term("HP:0002900", "Hypokalemia", "Investigations to exclude hypokalaemia were normal", "excluded")], report)
    assert (d.decision, d.status) == ("accepted", "excluded")
    report = "Investigations to exclude hyperammonaemia are in progress."  # H06
    (d,) = _decisions([_term("HP:0001987", "Hyperammonemia", "Investigations to exclude hyperammonaemia are in progress", "excluded")], report)
    assert (d.decision, d.reason) == ("rejected", "uncertain_negation")


def test_round3_a_late_milestone_is_not_an_absence():
    """H01 'he did not walk until 26 months': HP:0031936 Delayed ability to walk, observed."""
    report = "According to his mother, he did not walk until 26 months, and he still speaks in single words only."
    (d,) = _decisions([_term("HP:0031936", "Delayed ability to walk", "he did not walk until 26 months")], report)
    assert (d.decision, d.status, d.subject) == ("accepted", "observed", "proband")


def test_round3_not_until_is_an_onset_even_when_the_quote_names_the_term():
    """Round-3 stress run: 0.1.2 before this fix accepted Seizure excluded from "She did not
    have seizures until age 5", because the finding located inside the quote lay before "until"."""
    report = "She did not have seizures until age 5."
    # 0.3.0: a late onset is read as present, so an exclusion disagrees with the rules.
    (d,) = _decisions([_term("HP:0001250", "Seizure", "She did not have seizures until age 5", "excluded")], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "status_disagrees_with_context", ["observed"])
    (d,) = _decisions([_term("HP:0001250", "Seizure", "She did not have seizures until age 5")], report)
    assert (d.decision, d.status) == ("accepted", "observed")


def test_round3_item7_report_md_acknowledges_and_cites_hpo(tmp_path):
    """https://human-phenotype-ontology.github.io/license.html, read 2026-12-06: products show
    "This service/product is using the Human Phenotype Ontology (version information)" and cite
    Koehler et al., Nucl. Acids Res. 42 (D1): D966-D974, doi:10.1093/nar/gkt1026."""
    out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(out)])
    md = (out / "report.md").read_text()
    assert "This product is using the Human Phenotype Ontology (version 2025-05-06)." in md
    assert "doi:10.1093/nar/gkt1026" in md and "D966-D974" in md
    assert "https://human-phenotype-ontology.github.io/license.html" in md


def test_round3_item7_every_output_that_carries_terms_names_the_hpo_version(tmp_path):
    """The HPO licence asks for the version in every public output (read 2026-12-06)."""
    out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(out)])
    assert (out / "term_decisions.tsv").read_text().splitlines()[0].endswith("HPO v2025-05-06")
    import csv

    rows = list(csv.DictReader((out / "hpo_terms.tsv").read_text().splitlines()[1:], delimiter="\t"))
    assert rows and {r["hpo_release"] for r in rows} == {"2025-05-06"}
    packet = json.loads((out / "phenopacket.json").read_text())
    assert [r["version"] for r in packet["metaData"]["resources"] if r["id"] == "hp"] == ["2025-05-06"]
    assert json.loads((out / "result.json").read_text())["summary"]["hpo_release"] == "2025-05-06"


# ------------------------------------------------------------------ round 4: not assessable is a flag
# Policy of 2026-12-06 (coordinator, after the held-out v2 review): the validator rejects only
# what disagrees with what its rules detect. When a rule detects nothing, the term is not
# assessable: it is accepted with a flag, never rejected. Sentences are invented for each
# principle; none comes from a held-out set.


def test_round4_a1_an_exclusion_with_no_cue_the_rules_know_is_accepted_and_flagged():
    report = "Seizures - none since the last visit."
    (d,) = _decisions([_term("HP:0001250", "Seizure", "Seizures - none since the last visit", "excluded")], report)
    assert (d.decision, d.reason, d.status, d.flags) == ("accepted", None, "excluded", ["negation_unverified"])
    # A cue the rules detect gives no flag.
    (d,) = _decisions([_term("HP:0001250", "Seizure", "no seizures", "excluded")], "There were no seizures.")
    assert (d.decision, d.flags) == ("accepted", [])


def test_round4_a1_an_observed_term_with_a_detected_negation_is_still_rejected():
    """Proband status rejections do not change: a detected cue disagrees with "observed"."""
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures")], "There were no seizures.")
    assert (d.decision, d.reason, d.flags) == ("rejected", "status_disagrees_with_context", [])


def test_round4_a2_a_relative_term_outside_detected_family_context_keeps_the_proposer_s_relative():
    report = "Scoliosis was noted at the last visit."
    (d,) = _decisions([_term("HP:0002650", "Scoliosis", "Scoliosis was noted", subject="relative", relative="an older sister")], report)
    assert (d.decision, d.subject, d.relative, d.flags) == ("accepted", "relative", "older sister", ["family_context_unverified"])


def test_round4_a2_a_named_relative_where_the_rules_find_none_is_accepted_and_flagged():
    report = "No family history of seizures."
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", "excluded", subject="relative", relative="Mother")], report)
    assert (d.decision, d.status, d.relative, d.flags) == ("accepted", "excluded", "mother", ["family_context_unverified"])
    # With no relative named anywhere, there is nothing to keep.
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures", "excluded", subject="relative", relative=None)], report)
    assert (d.decision, d.reason) == ("rejected", "relative_not_named")


def test_round4_a2_a_relative_the_rules_read_differently_is_still_rejected():
    report = "Family history: her mother has epilepsy and her brother has scoliosis."
    (d,) = _decisions([_term("HP:0002650", "Scoliosis", "her brother has scoliosis", subject="relative", relative="mother")], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "relative_mismatch", ["brother"])


def test_round4_a3_an_unverified_exclusion_never_deletes_an_observed_term():
    """hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure."""
    report = "Focal seizures occur weekly. Seizures were discussed with the family."
    ds = _decisions([
        _term("HP:0007359", "Focal seizure", "Focal seizures occur weekly"),
        _term("HP:0001250", "Seizure", "Seizures were discussed", "excluded"),
    ], report)
    by_id = {d.hpo_id: d for d in ds}
    assert (by_id["HP:0007359"].decision, by_id["HP:0007359"].reason) == ("accepted", None)
    assert (by_id["HP:0001250"].decision, by_id["HP:0001250"].reason, by_id["HP:0001250"].suggestions) == ("rejected", "conflicting_status", ["HP:0007359"])
    assert [c["hpo_id"] for c in hx._conflicts(ds)] == ["HP:0001250"]


def test_round5_a_verified_exclusion_does_not_delete_an_observed_term_either():
    """Re-check finding 1 (0.3.0): "verified" means a cue reaches the quote, not that the
    excluded term fits it. 0.2.0 rejected both sides here."""
    report = "Focal seizures occur weekly. There are no seizures."
    ds = _decisions([_term("HP:0007359", "Focal seizure", "Focal seizures occur weekly"), _term("HP:0001250", "Seizure", "no seizures", "excluded")], report)
    by_id = {d.hpo_id: d for d in ds}
    assert (by_id["HP:0007359"].decision, by_id["HP:0007359"].reason) == ("accepted", None)
    assert (by_id["HP:0001250"].decision, by_id["HP:0001250"].reason, by_id["HP:0001250"].suggestions, by_id["HP:0001250"].flags) == ("rejected", "conflicting_status", ["HP:0007359"], [])


def test_round4_a4_an_excluded_descendant_is_kept_with_its_excluded_ancestor():
    report = "There are no seizures and no focal seizures."
    ds = _decisions([_term("HP:0001250", "Seizure", "no seizures", "excluded"), _term("HP:0007359", "Focal seizure", "no focal seizures", "excluded")], report)
    assert {d.hpo_id: (d.decision, d.reason) for d in ds} == {"HP:0001250": ("accepted", None), "HP:0007359": ("accepted", None)}


def test_round4_b1_a_relative_word_inside_the_term_name_is_not_a_relative():
    """hp.obo v2025-05-06: HP:0004482 'Relative macrocephaly'; "relative" is an experiencer trigger."""
    report = "On examination she has relative macrocephaly."
    (d,) = _decisions([_term("HP:0004482", "Relative macrocephaly", "relative macrocephaly")], report)
    assert (d.decision, d.subject, d.flags) == ("accepted", "proband", [])


def test_round4_b2_a_relative_row_whose_status_the_rules_read_otherwise_is_accepted_and_flagged():
    report = "Family history: her mother has no seizures."
    (d,) = _decisions([_term("HP:0001250", "Seizure", "her mother has no seizures", subject="relative", relative="mother")], report)
    assert (d.decision, d.status, d.relative, d.flags) == ("accepted", "observed", "mother", ["status_unverified"])
    # The proband's status is still never accepted against the rules.
    (d,) = _decisions([_term("HP:0001250", "Seizure", "seizures")], "She has no seizures.")
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")


def test_round4_a5_flags_reach_the_decisions_table_result_report_and_stdout(tmp_path, capsys):
    report = tmp_path / "report.txt"
    report.write_text("She has hypotonia. Seizures - none since the last visit.\n", encoding="utf-8")
    proposals = {"proposals_version": "1", "terms": [
        _term("HP:0001252", "Hypotonia", "hypotonia"),
        _term("HP:0001250", "Seizure", "Seizures - none since the last visit", "excluded"),
    ]}
    code, out = _run(tmp_path, report, proposals)
    assert code == 0
    import csv

    lines = (out / "term_decisions.tsv").read_text().splitlines()
    rows = list(csv.DictReader(lines[1:], delimiter="\t"))
    assert {r["proposed_hpo_id"]: r["flags"] for r in rows} == {"HP:0001252": "", "HP:0001250": "negation_unverified"}
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["flags"] == {"negation_unverified": 1}
    assert result["status"] == "ok"
    md = (out / "report.md").read_text()
    assert "| Flags |" in md and "## Flagged terms" in md
    assert "flags: negation_unverified 1" in capsys.readouterr().out
    # The contract files are unchanged: the flagged term is in them, with no extra column.
    assert {r["hpo_id"] for r in _rows(out)} == {"HP:0001252", "HP:0001250"}
    packet = json.loads((out / "phenopacket.json").read_text())
    assert {f["type"]["id"] for f in packet["phenotypicFeatures"]} == {"HP:0001252", "HP:0001250"}


# ------------------------------------------------------------------ files and offsets


def test_offsets_count_code_points_with_crlf_and_non_ascii(tmp_path):
    report = tmp_path / "report.txt"
    report.write_bytes("Café visit.\r\nShe has café-au-lait macules and ptosis.\r\n".encode("utf-8"))
    proposals = {"proposals_version": "1", "terms": [_term("HP:0000508", "Ptosis", "ptosis")]}
    code, out = _run(tmp_path, report, proposals)
    assert code == 0
    (row,) = _rows(out)
    text = report.read_bytes().decode("utf-8")
    assert text[row["quote_start"] : row["quote_end"]] == "ptosis"
    assert cio.check_hpo_quotes([row], report) == []


def test_proposals_made_on_another_report_are_refused(tmp_path):
    proposals = copy.deepcopy(DEMO_PROPOSALS)
    proposals["report_sha256"] = "0" * 64
    code, out = _run(tmp_path, DEMO / "report.txt", proposals)
    assert code == 2 and not (out / "hpo_terms.tsv").exists()


def test_a_proposals_file_that_breaks_its_schema_is_refused(tmp_path):
    code, out = _run(tmp_path, DEMO / "report.txt", {"proposals_version": "1", "terms": [{"hpo_id": "HP:0001263"}]})
    assert code == 2


def test_no_accepted_proband_term_writes_no_phenopacket_and_fails(tmp_path):
    proposals = {"proposals_version": "1", "terms": [_term("HP:0001249", "Intellectual disability", "intellectual disability")]}
    code, out = _run(tmp_path, DEMO / "report.txt", proposals)
    assert code == 1
    assert not (out / "phenopacket.json").exists()
    assert (out / "term_decisions.tsv").is_file()


def test_the_cached_release_is_used_from_the_references_root(tmp_path):
    refs = tmp_path / "refs"
    cached = refs / "hpo" / "v2025-05-06" / "hp.obo"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(SLICE.read_bytes())
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"hpo_obo_sha256": hashlib.sha256(SLICE.read_bytes()).hexdigest(), "hpo_obo_size": SLICE.stat().st_size}))
    proposals = tmp_path / "p.json"
    proposals.write_text(json.dumps(DEMO_PROPOSALS))
    out = tmp_path / "out"
    code = hx.main(["--input", str(DEMO / "report.txt"), "--proposals", str(proposals), "--refs-dir", str(refs), "--config", str(config), "--output", str(out)])
    assert code == 0
    result = json.loads((out / "result.json").read_text())
    assert any(d["namespace"] == "https://github.com" and d["name"].endswith("v2025-05-06/hp.obo") for d in result["datasets"])


def test_an_unknown_config_key_is_refused(tmp_path):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"no_such_key": 1}))
    code, _ = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS, "--config", str(config))
    assert code == 2


def test_config_overrides_are_recorded_in_result_json(tmp_path):
    """Review finding 12: an override of any default, trigger lists included, leaves a trace."""
    config = tmp_path / "config.json"
    overrides = {"subject_id": "P1", "negation_pre": SETTINGS["negation_pre"] + ["sans"]}
    config.write_text(json.dumps(overrides))
    code, out = _run(tmp_path, DEMO / "report.txt", {k: v for k, v in DEMO_PROPOSALS.items() if k != "subject_id"}, "--config", str(config))
    assert code == 0
    result = json.loads((out / "result.json").read_text())
    assert result["data"]["config_overrides"] == overrides
    assert result["summary"]["config_file"] == "config.json"


def test_no_override_records_an_empty_set(tmp_path):
    code, out = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS)
    result = json.loads((out / "result.json").read_text())
    assert result["data"]["config_overrides"] == {} and result["summary"]["config_file"] is None


def test_an_invalid_phenopacket_leaves_no_output(tmp_path):
    """Review finding 12: --subject-id "P 1" broke the Phenopacket after hpo_terms.tsv was written."""
    code, out = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS, "--subject-id", "P 1")
    assert code == 2
    assert not out.exists() or list(out.iterdir()) == []


def test_existing_output_is_never_overwritten_or_deleted(tmp_path):
    """AGENTS.md: check for existing output before writing. A file of ours already in
    --output stops the run and stays as it was."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "phenopacket.json").write_text("keep me")
    proposals = {"proposals_version": "1", "terms": [_term("HP:0001249", "Intellectual disability", "intellectual disability")]}
    code, _ = _run(tmp_path, DEMO / "report.txt", proposals)
    assert code == 2
    assert (out / "phenopacket.json").read_text() == "keep me"
    assert sorted(p.name for p in out.iterdir()) == ["phenopacket.json"]


def test_an_output_folder_holding_other_files_is_used(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "notes.txt").write_text("unrelated")
    code, _ = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS)
    assert code == 0 and (out / "notes.txt").read_text() == "unrelated"


def test_the_quote_check_of_the_contract_runs_on_every_run(tmp_path, monkeypatch):
    """Review finding 12: check_hpo_quotes ran only in tests. A failure stops the run with no output."""
    calls = []

    def failing(rows, report_path):
        calls.append(len(rows))
        return ["row 1: the report does not hold the quote at 0..1"]

    monkeypatch.setattr(cio, "check_hpo_quotes", failing)
    code, out = _run(tmp_path, DEMO / "report.txt", DEMO_PROPOSALS)
    assert code == 2 and calls
    assert not out.exists() or list(out.iterdir()) == []


# ------------------------------------------------------------------ extract with a stub provider


class _StubProvider:
    def __init__(self, text: str):
        self.text = text
        self.prompts: list[tuple[str, str]] = []

    def generate(self, prompt, *, system=None, max_output_tokens=None, model_params=None):
        self.prompts.append((prompt, system))
        self.model_params = model_params
        from clawbio.providers import GenerationResult

        return GenerationResult(text=self.text, provider="stub", model="stub-model-1", finish_reason="stop")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def close(self):
        pass


def _extract(tmp_path, provider, *extra, factory_calls=None):
    out = tmp_path / "extract"

    def factory(name, **kw):
        if factory_calls is not None:
            factory_calls.append((name, kw))
        return provider

    code = hx.main(["--input", str(DEMO / "report.txt"), "--extract", "--provider", "openai", "--model", "stub-model-1", "--hpo-obo", str(SLICE), "--output", str(out), *extra], provider_factory=factory)
    return code, out


def test_extract_sends_the_report_and_the_skill_procedure_then_validates(tmp_path):
    reply = {"proposals_version": "1", "terms": DEMO_PROPOSALS["terms"]}
    stub = _StubProvider("Here are the terms:\n```json\n" + json.dumps(reply) + "\n```")
    code, out = _extract(tmp_path, stub, "--effort", "high")
    assert code == 0
    (prompt, system) = stub.prompts[0]
    assert DEMO_REPORT in prompt
    assert hx.agent_procedure() in system
    rows = _rows(out)
    assert {r["model"] for r in rows} == {"stub-model-1"} and {r["effort"] for r in rows} == {"high"}
    # Review finding 8: --effort reaches the provider. clawbio/providers/README.md names
    # reasoning_effort as the model_params key for it.
    assert stub.model_params == {"reasoning_effort": "high"}
    demo_out = tmp_path / "demo"
    hx.main(["--demo", "--output", str(demo_out)])
    strip = lambda rs: sorted((r["subject"], r["relative"], r["hpo_id"], r["status"], r["quote_start"]) for r in rs)  # noqa: E731
    assert strip(rows) == strip(_rows(demo_out))
    saved = json.loads((out / "proposals.json").read_text())
    assert saved["producer"]["model"] == "stub-model-1"
    assert saved["report_sha256"] == hashlib.sha256((DEMO / "report.txt").read_bytes()).hexdigest()


def test_extract_refuses_a_reply_that_is_not_a_proposals_file(tmp_path, capsys):
    code, out = _extract(tmp_path, _StubProvider("I cannot help with that."))
    assert code == 2
    assert not out.exists() or list(out.iterdir()) == []
    assert "I cannot help with that." in capsys.readouterr().err


def test_extract_without_effort_sends_the_configured_params_only(tmp_path):
    reply = {"proposals_version": "1", "terms": DEMO_PROPOSALS["terms"]}
    stub = _StubProvider(json.dumps(reply))
    calls = []
    code, out = _extract(tmp_path, stub, factory_calls=calls)
    assert code == 0 and stub.model_params is None
    assert calls[0][1]["timeout"] == SETTINGS["extract_timeout_seconds"]
    assert {r["effort"] for r in _rows(out)} == {"provider-default"}


def test_extract_reports_a_provider_failure(tmp_path):
    from clawbio.providers import ProviderError

    class Failing(_StubProvider):
        def generate(self, *a, **k):
            raise ProviderError("openai request timed out")

    code, out = _extract(tmp_path, Failing(""))
    assert code == 2 and not (out / "hpo_terms.tsv").exists()


def test_the_agent_procedure_is_read_from_skill_md():
    text = hx.agent_procedure()
    assert text.strip().startswith("1.")
    assert "verbatim" in text


# ------------------------------------------------------------------ properties


def _pool() -> list[dict]:
    """Proposals over the demo report: the recorded ones, and variants of each with the
    status, the subject, the quote and the identifier changed."""
    pool = []
    for t in DEMO_PROPOSALS["terms"]:
        pool.append(t)
        pool.append({**t, "status": "excluded" if t["status"] == "observed" else "observed"})
        pool.append({**t, "subject": "relative", "relative": "mother"} if t["subject"] == "proband" else {**t, "subject": "proband", "relative": None})
        pool.append({**t, "quote": t["quote"].upper()})
    return pool


POOL = _pool()

# Read by hand from demo/report.txt, not computed: for each quote of the demo proposals,
# whether the report states the finding as absent, and whose finding it is (None: the proband's).
DEMO_QUOTE_CONTEXT = {
    "global developmental delay": (False, None),
    "generalized hypotonia": (False, None),
    "hypotonia": (False, None),
    "Focal seizures began at age 3": (False, None),
    "Focal seizures": (False, None),
    "hearing loss": (True, None),  # "There is no history of hearing loss."
    "Microcephaly was not observed": (True, None),
    "Microcephaly": (True, None),
    "Strabismus was noted at 2 years": (False, None),
    "Her mother has hypertelorism": (False, "mother"),
    "A maternal uncle has seizures": (False, "maternal uncle"),
    "intellectual disability": (False, None),
    "developmental assessment": (False, None),
}


def _summary(decisions):
    rows = sorted((d.subject, d.relative or "", d.hpo_id, d.status, d.quote_start) for d in decisions if d.decision == "accepted")
    every = sorted(json.dumps([d.proposal, d.decision, d.reason, sorted(d.changes)], sort_keys=True) for d in decisions)
    return rows, every


@settings(deadline=None, max_examples=60, suppress_health_check=[HealthCheck.too_slow])
@given(st.lists(st.sampled_from(POOL), min_size=1, max_size=12), st.randoms(use_true_random=False))
def test_the_result_does_not_depend_on_the_order_of_the_proposals(proposals, rnd):
    shuffled = list(proposals)
    rnd.shuffle(shuffled)
    assert _summary(_decisions(proposals)) == _summary(_decisions(shuffled))


@settings(deadline=None, max_examples=60)
@given(st.sampled_from([t for t in DEMO_PROPOSALS["terms"]]), st.text(min_size=1, max_size=30))
def test_a_term_whose_quote_is_not_in_the_report_never_passes(term, quote):
    if quote in DEMO_REPORT:
        return
    (d,) = _decisions([{**term, "quote": quote}])
    assert d.decision == "rejected"


LABELS = sorted({(t.id, t.name) for t in ONTOLOGY.terms.values() if not t.obsolete and ONTOLOGY.is_descendant_of(t.id, "HP:0000118")})


@settings(deadline=None, max_examples=80)
# Minimal failures Hypothesis found in round 3: a negator in a RELATED synonym ("No development
# of motor milestones"), "and" inside a name, and a name that starts with a cue word.
@example(("HP:0001270", "Motor delay"), "There is no {f}.", "observed")
@example(("HP:0000750", "Delayed speech and language development"), "{f} was not observed.", "observed")
@example(("HP:0003438", "Absent Achilles reflex"), "There is no {f}.", "observed")
@given(st.sampled_from(LABELS), st.sampled_from(["There is no {f}.", "She has no {f}.", "{f} was not observed.", "The patient denies {f}.", "No {f}, but she has ptosis.", "{f} has been ruled out."]), st.sampled_from(["observed", "excluded"]))
def test_a_negated_term_is_never_observed(term, template, status):
    hpo_id, label = term
    report = template.format(f=label)
    (d,) = _decisions([_term(hpo_id, label, label, status)], report)
    assert not (d.decision == "accepted" and d.status == "observed")


@settings(deadline=None, max_examples=60, suppress_health_check=[HealthCheck.too_slow])
@given(st.lists(st.sampled_from(POOL), min_size=1, max_size=12))
def test_every_accepted_row_is_verbatim_unnegated_if_observed_and_not_redundant(proposals):
    decisions = _decisions(proposals)
    accepted = [d for d in decisions if d.decision == "accepted"]
    for d in accepted:
        assert DEMO_REPORT[d.quote_start : d.quote_end] == d.proposal["quote"]
        negated, relative = DEMO_QUOTE_CONTEXT[d.proposal["quote"]]
        # Since 0.2.0 a term the rules cannot assess is accepted with a flag; an unflagged
        # row still agrees with the context, and a flag is set only where the rules found nothing.
        if "negation_unverified" in d.flags:
            assert d.status == "excluded" and not negated
        elif "status_unverified" in d.flags:
            assert d.subject == "relative" and (d.status == "observed") == negated
        else:
            assert d.status == ("excluded" if negated else "observed")
        if "family_context_unverified" in d.flags:
            assert d.subject == "relative" and not relative
        else:
            assert (d.subject, d.relative) == (("relative", relative) if relative else ("proband", None))
        if d.subject == "proband":
            assert "status_unverified" not in d.flags
    groups: dict = {}
    for d in accepted:
        groups.setdefault((d.subject, d.relative, d.status), []).append(d.hpo_id)
    for (subject, relative, status), ids in groups.items():
        assert len(ids) == len(set(ids))
        if status != "observed":
            continue  # excluded descendants are kept since 0.2.0 (round 4, A4)
        for a in ids:
            for b in ids:
                if a != b:
                    assert a not in ONTOLOGY.ancestors(b), (a, b)
    keys = [(d.subject, d.relative, d.hpo_id) for d in accepted]
    assert len(keys) == len(set(keys))


NO_CUE_SENTENCES = ["{f} was assessed.", "{f}: reviewed.", "History of {f}.", "{f} - none.", "Asked about {f}."]


@settings(deadline=None, max_examples=60)
@given(st.sampled_from(LABELS), st.sampled_from(NO_CUE_SENTENCES))
def test_round4_a_missing_cue_is_never_a_rejection_of_an_exclusion(term, template):
    """Not assessable is never negative. These sentences hold no cue the rules know, and
    the quote is the term's own name, so the rules detect nothing: every such exclusion is
    accepted, as proposed, with the flag. A rejection for any reason fails this test."""
    hpo_id, label = term
    report = template.format(f=label)
    (d,) = _decisions([_term(hpo_id, label, label, "excluded")], report)
    assert (d.decision, d.reason, d.status, d.subject, d.flags, d.negation_cue) == ("accepted", None, "excluded", "proband", ["negation_unverified"], None)


# ------------------------------------------------------------------ round 5 (0.3.0): the release re-check
# Decisions of 2026-12-06 after the 0.2.0 release re-check
# (/data/scratch/contracts-review/skill1-020-recheck.md). The principle is unchanged: the
# validator rejects only what disagrees with what its rules detect. Every sentence below is
# invented; none comes from a held-out or development set. Term relations are those of
# hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure, HP:0001290
# Generalized hypotonia is_a HP:0001252 Hypotonia.

HYPOTONIA = ("HP:0001252", "Hypotonia")
FOCAL = ("HP:0007359", "Focal seizure")
HEARING = ("HP:0000365", "Hearing impairment")


# --- decision 1: a status conflict never rejects an observed term


def test_round5_a_same_term_conflict_keeps_the_observed_side():
    report = "No seizures in infancy. Seizures began at age 3."
    ds = _decisions([_term(*SEIZURE, "No seizures in infancy", "excluded"), _term(*SEIZURE, "Seizures began at age 3")], report)
    by_status = {d.proposal["status"]: d for d in ds}
    assert (by_status["observed"].decision, by_status["observed"].reason) == ("accepted", None)
    assert (by_status["excluded"].decision, by_status["excluded"].reason, by_status["excluded"].suggestions) == ("rejected", "conflicting_status", ["HP:0001250"])
    # The same term both ways on one quote: the exclusion has no cue, and its flag stays on the rejected row.
    ds = _decisions([_term(*SEIZURE, "Seizures began", "excluded"), _term(*SEIZURE, "Seizures began at age 3")], report)
    by_status = {d.proposal["status"]: d for d in ds}
    assert by_status["observed"].decision == "accepted"
    assert (by_status["excluded"].reason, by_status["excluded"].flags) == ("conflicting_status", ["negation_unverified"])


def test_round5_one_term_excluded_twice_against_an_observed_term_rejects_both_exclusions():
    """One exclusion has a cue the rules detect, the other has none: neither deletes the
    observed term, and both are rejected as conflicts."""
    report = "Focal seizures occur weekly. There are no seizures. Seizures - nil."
    ds = _decisions([
        _term(*FOCAL, "Focal seizures occur weekly"),
        _term(*SEIZURE, "There are no seizures", "excluded"),
        _term(*SEIZURE, "Seizures - nil", "excluded"),
    ], report)
    got = {d.proposal["quote"]: (d.decision, d.reason, d.flags) for d in ds}
    assert got == {
        "Focal seizures occur weekly": ("accepted", None, []),
        "There are no seizures": ("rejected", "conflicting_status", []),
        "Seizures - nil": ("rejected", "conflicting_status", ["negation_unverified"]),
    }
    assert sorted((c["quote"], tuple(c["conflicts_with"])) for c in hx._conflicts(ds)) == [("Seizures - nil", ("HP:0007359",)), ("There are no seizures", ("HP:0007359",))]


def test_round5_a_conflict_in_a_relative_s_group_keeps_the_relative_s_observed_term():
    report = "She has no seizures.\nFamily history: her mother has focal seizures by day; her mother has no seizures at night.\n"
    ds = _decisions([
        _term(*SEIZURE, "She has no seizures", "excluded"),
        _term(*FOCAL, "her mother has focal seizures by day", subject="relative", relative="mother"),
        _term(*SEIZURE, "her mother has no seizures at night", "excluded", subject="relative", relative="mother"),
    ], report)
    got = {d.proposal["quote"]: (d.decision, d.reason, d.subject, d.relative) for d in ds}
    assert got == {
        # The proband's exclusion meets no observed term of the proband: groups are apart.
        "She has no seizures": ("accepted", None, "proband", None),
        "her mother has focal seizures by day": ("accepted", None, "relative", "mother"),
        "her mother has no seizures at night": ("rejected", "conflicting_status", "relative", "mother"),
    }
    (conflict,) = hx._conflicts(ds)
    assert (conflict["subject"], conflict["relative"], conflict["status"], conflict["conflicts_with"]) == ("relative", "mother", "excluded", ["HP:0007359"])


CONFLICT_POOL_REPORT = (
    "On examination she has focal seizures and generalized hypotonia.\n"
    "There are no seizures at night.\n"
    "Hypotonia was discussed with her carers.\n"
    "Family history: her mother has focal seizures by day; her mother has no seizures at night.\n"
)
CONFLICT_POOL = [
    _term(*FOCAL, "she has focal seizures"),
    _term(*SEIZURE, "she has focal seizures"),
    _term("HP:0001290", "Generalized hypotonia", "generalized hypotonia"),
    _term(*HYPOTONIA, "Hypotonia was discussed"),
    _term(*SEIZURE, "There are no seizures at night", "excluded"),  # a cue the rules detect
    _term(*SEIZURE, "she has focal seizures", "excluded"),  # no cue
    _term(*FOCAL, "she has focal seizures", "excluded"),  # the same term both ways
    _term(*HYPOTONIA, "Hypotonia was discussed", "excluded"),
    _term(*FOCAL, "her mother has focal seizures by day", subject="relative", relative="mother"),
    _term(*SEIZURE, "her mother has no seizures at night", "excluded", subject="relative", relative="mother"),
    _term(*SEIZURE, "her mother has focal seizures by day", "excluded", subject="relative", relative="mother"),
    _term(*FOCAL, "her mother has no seizures at night", "excluded", subject="relative", relative="mother"),
]


def _accepted_observed(decisions) -> list[str]:
    return sorted(hx._canonical(d.proposal) for d in decisions if d.decision == "accepted" and d.status == "observed")


def test_the_conflict_pool_holds_conflicts_of_every_kind():
    """The pool is only useful to the property below if its exclusions do meet observed
    terms: with and without a detected cue, on the same term and on an ancestor, for the
    proband and for a relative."""
    ds = _decisions(CONFLICT_POOL, CONFLICT_POOL_REPORT)
    conflicts = {(d.subject, d.proposal["quote"], d.hpo_id, bool(d.flags)) for d in ds if d.reason == "conflicting_status"}
    assert conflicts == {
        ("proband", "There are no seizures at night", "HP:0001250", False),
        ("proband", "she has focal seizures", "HP:0001250", True),
        ("proband", "she has focal seizures", "HP:0007359", True),
        ("proband", "Hypotonia was discussed", "HP:0001252", True),
        ("relative", "her mother has no seizures at night", "HP:0001250", False),
        ("relative", "her mother has focal seizures by day", "HP:0001250", True),
        ("relative", "her mother has no seizures at night", "HP:0007359", False),
    }


_CONFLICT_CASES = st.sampled_from([(CONFLICT_POOL_REPORT, CONFLICT_POOL), (DEMO_REPORT, POOL)]).flatmap(
    lambda rp: st.tuples(
        st.just(rp[0]),
        st.lists(st.sampled_from(rp[1]), max_size=8),
        st.lists(st.sampled_from([t for t in rp[1] if t["status"] == "excluded"]), min_size=1, max_size=3),
    )
)


@settings(deadline=None, max_examples=150, suppress_health_check=[HealthCheck.too_slow])
# The two-proposal cases 0.2.0 failed: an exclusion with a detected cue deleted the observed term.
@example((CONFLICT_POOL_REPORT, [CONFLICT_POOL[0]], [CONFLICT_POOL[4]]))
@example((CONFLICT_POOL_REPORT, [CONFLICT_POOL[8]], [CONFLICT_POOL[9]]))
@given(_CONFLICT_CASES)
def test_adding_an_exclusion_never_removes_an_accepted_observed_term(case):
    """Decision 1 of 2026-12-06 (0.3.0), extending A3 of 0.2.0: whatever exclusions are added
    to a set of proposals, for the proband or a relative, with or without a negation cue the
    rules detect, every proposal that was accepted as observed is still accepted as observed.
    The observed proband set is the only one scored downstream."""
    report, base, exclusions = case
    before = _accepted_observed(_decisions(base, report))
    after = _accepted_observed(_decisions(base + exclusions, report))
    assert before == after


# --- decision 2: "normal" and "absent" do not reach back over "with"


@pytest.mark.parametrize(
    ("report", "term", "quote"),
    [
        ("She has seizures with a normal EEG.", SEIZURE, "seizures"),
        ("He has hypotonia with absent reflexes.", HYPOTONIA, "hypotonia"),
    ],
)
def test_round5_a_finding_before_with_is_not_negated_by_a_later_normal_or_absent(report, term, quote):
    """Re-check finding 2: 0.2.0 rejected both as status_disagrees_with_context."""
    (d,) = _decisions([_term(*term, quote)], report)
    assert (d.decision, d.status, d.flags, d.negation_cue) == ("accepted", "observed", [], None)
    # Proposed excluded, the rules detect nothing either way: accepted with the flag.
    (d,) = _decisions([_term(*term, quote, "excluded")], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", ["negation_unverified"])


# --- decision 3: an exclusion where the rules read the finding as present

PRESENT_ON_A_RELATIVE = [
    ("Family history: her mother's hearing is not normal.", HEARING, "hearing is not normal", "mother"),  # a double negative
    ("Family history: her brother did not have seizures until age 5.", SEIZURE, "did not have seizures until age 5", "brother"),  # a late onset
    ("Family history: her father's reflexes are absent at the ankles.", ("HP:0003438", "Absent Achilles reflex"), "reflexes are absent at the ankles", "father"),  # the cue is the term's name
]


@pytest.mark.parametrize(("report", "term", "quote", "relative"), PRESENT_ON_A_RELATIVE)
def test_round5_an_exclusion_the_rules_read_as_present_is_flagged_on_a_relative_s_row(report, term, quote, relative):
    """On a relative's row, which never reaches the Phenopacket, the disagreement is a flag."""
    (d,) = _decisions([_term(*term, quote, "excluded", subject="relative", relative=relative)], report)
    assert (d.decision, d.status, d.relative, d.flags) == ("accepted", "excluded", relative, ["status_unverified"])
    assert d.negation_cue is not None
    (d,) = _decisions([_term(*term, quote, subject="relative", relative=relative)], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "observed", [])


@pytest.mark.parametrize(
    ("report", "term", "quote", "cue"),
    [
        ("Hearing is not normal.", HEARING, "Hearing is not normal", "not normal"),
        ("She did not have seizures until age 5.", SEIZURE, "seizures", "not ... until"),
        ("Reflexes are absent at the ankles.", ("HP:0003438", "Absent Achilles reflex"), "Reflexes are absent at the ankles", "are absent"),
    ],
)
def test_round5_the_rejected_proband_exclusion_names_the_cue_the_rules_read(report, term, quote, cue):
    (d,) = _decisions([_term(*term, quote, "excluded")], report)
    assert (d.decision, d.reason, d.suggestions, d.flags) == ("rejected", "status_disagrees_with_context", ["observed"], [])
    assert d.negation_cue.startswith(cue)


PRESENT_TEMPLATES = ["{f} is not normal.", "She did not have {f} until age 5.", "No {f} until last year."]


@settings(deadline=None, max_examples=80)
@given(st.sampled_from(LABELS), st.sampled_from(PRESENT_TEMPLATES))
def test_a_proband_term_the_rules_read_as_present_is_never_accepted_excluded(term, template):
    """Decision 3: a double negative and a late onset say the finding is present; the same
    sentence accepts the term as observed and rejects it as excluded."""
    hpo_id, label = term
    report = template.format(f=label)
    (d,) = _decisions([_term(hpo_id, label, label, "excluded")], report)
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")
    (d,) = _decisions([_term(hpo_id, label, label)], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "observed", [])


def test_round5_only_the_last_negation_before_until_is_a_late_onset():
    """Found while writing decision 3: "never ... and did not ... until" let "never" run into
    "until" too, so 0.2.0 accepted Seizure observed here. HP:0031936 Delayed ability to walk."""
    report = "She never had seizures and did not walk until 2 years."
    (d,) = _decisions([_term(*SEIZURE, "seizures")], report)
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")
    (d,) = _decisions([_term(*SEIZURE, "seizures", "excluded")], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", [])
    (d,) = _decisions([_term("HP:0031936", "Delayed ability to walk", "did not walk until 2 years")], report)
    assert (d.decision, d.status) == ("accepted", "observed")


# --- decision 4: relative names


@pytest.mark.parametrize("relative", ["has", "the neighbour", "Mr Smith", "x", "person"])
def test_round5_a_relative_name_with_no_kinship_word_is_not_a_relative(relative):
    """Re-check finding 8: where the rules find no family clause, 0.2.0 kept any string."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=relative)], "She has seizures.")
    assert (d.decision, d.reason) == ("rejected", "relative_not_named")


@pytest.mark.parametrize(
    ("relative", "kept"),
    [
        ("an older sister", "older sister"), ("Mum", "mum"), ("great-aunt", "great-aunt"), ("Twin sister", "twin sister"), ("maternal half-sister", "maternal half-sister"),
        ("twins", "twins"), ("II-2 (maternal grandmother)", "ii-2"),  # the kinship word may stand in a trailing parenthetical, which the stored name drops
    ],
)
def test_round5_a_relative_name_with_a_kinship_word_is_kept_and_flagged(relative, kept):
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=relative)], "She has seizures.")
    assert (d.decision, d.relative, d.flags) == ("accepted", kept, ["family_context_unverified"])


@settings(deadline=None, max_examples=40)
@given(st.lists(st.text(alphabet="qxzjkv", min_size=1, max_size=8), min_size=1, max_size=3))
def test_a_relative_made_of_no_kinship_word_is_never_accepted(words):
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=" ".join(words))], "She has seizures.")
    assert (d.decision, d.reason) == ("rejected", "relative_not_named")


TWIN_REPORT = "Family history:\n- Twin brother has the same hearing loss.\n"


@pytest.mark.parametrize(
    ("named", "outcome"),
    [
        ("Twin brother", ("accepted", "twin brother", [])),
        ("twin brother", ("accepted", "twin brother", [])),
        ("brother", ("accepted", "twin brother", ["relative_renamed:twin brother"])),  # a modifier may be left out
        ("Twin sister", ("rejected", "relative_mismatch", ["twin brother"])),
        ("older brother", ("rejected", "relative_mismatch", ["twin brother"])),
    ],
)
def test_round5_twin_and_the_relative_word_after_it_are_one_relative(named, outcome):
    """Re-check finding 8: a true "Twin <relative>" row was rejected relative_mismatch, because
    "twin" and the word after it were two relative words and only the second was kept."""
    (d,) = _decisions([_term(*HEARING, "the same hearing loss", subject="relative", relative=named)], TWIN_REPORT)
    got = (d.decision, d.relative, d.changes) if d.decision == "accepted" else (d.decision, d.reason, d.suggestions)
    assert got == outcome


# --- decision 5: the reason list


def test_round5_the_reason_and_flag_lists_are_exactly_what_the_code_can_emit():
    """Re-check finding 7: no_negation_cue and no_family_context were still listed after the
    code stopped emitting them."""
    import re

    source = (SKILL_DIR / "hpo_extractor.py").read_text(encoding="utf-8")
    emitted = set(re.findall(r'\.reject\(\s*"([a-z_]+)"', source))
    assert emitted == set(hx.REASONS) and len(hx.REASONS) == len(set(hx.REASONS))
    assert not {"no_negation_cue", "no_family_context", "redundant_descendant"} & set(hx.REASONS)
    assert set(re.findall(r'flags\.append\("([a-z_]+)"\)', source)) == set(hx.FLAGS)
    for report, pool in ((CONFLICT_POOL_REPORT, CONFLICT_POOL), (DEMO_REPORT, POOL)):
        for d in _decisions(pool, report):
            assert d.reason is None or d.reason in hx.REASONS
            assert set(d.flags) <= set(hx.FLAGS)


# --- decision 6: flags on rejected rows, duplicates, and the report's wording


def test_round5_a_verified_duplicate_is_kept_over_an_earlier_flagged_one():
    report = "Hearing loss - none. There is no hearing loss."
    ds = _decisions([_term(*HEARING, "Hearing loss - none", "excluded"), _term(*HEARING, "There is no hearing loss", "excluded")], report)
    got = {d.proposal["quote"]: (d.decision, d.reason, d.flags) for d in ds}
    assert got == {"There is no hearing loss": ("accepted", None, []), "Hearing loss - none": ("rejected", "duplicate", ["negation_unverified"])}
    # Two rows the rules cannot tell apart still keep the earliest quote.
    report = "Hearing loss - none. Hearing loss: nil at review."
    ds = _decisions([_term(*HEARING, "Hearing loss: nil", "excluded"), _term(*HEARING, "Hearing loss - none", "excluded")], report)
    assert [d.proposal["quote"] for d in ds if d.decision == "accepted"] == ["Hearing loss - none"]


def test_round5_flags_stay_on_rejected_rows_and_the_report_says_what_the_rules_read(tmp_path, capsys):
    report = tmp_path / "report.txt"
    report.write_text("Focal seizures occur weekly. Seizures - nil.\nHearing loss - none. There is no hearing loss.\nPtosis was not seen.\n", encoding="utf-8")
    proposals = {"proposals_version": "1", "terms": [
        _term(*FOCAL, "Focal seizures occur weekly"),
        _term(*SEIZURE, "Seizures - nil", "excluded"),
        _term(*HEARING, "Hearing loss - none", "excluded"),
        _term(*HEARING, "There is no hearing loss", "excluded"),
        _term("HP:0000508", "Ptosis", "Ptosis"),
    ]}
    code, out = _run(tmp_path, report, proposals)
    assert code == 0
    import csv

    rows = list(csv.DictReader((out / "term_decisions.tsv").read_text().splitlines()[1:], delimiter="\t"))
    assert {r["quote"]: (r["decision"], r["reason"], r["flags"]) for r in rows} == {
        "Focal seizures occur weekly": ("accepted", "", ""),
        "Seizures - nil": ("rejected", "conflicting_status", "negation_unverified"),
        "Hearing loss - none": ("rejected", "duplicate", "negation_unverified"),
        "There is no hearing loss": ("accepted", "", ""),
        "Ptosis": ("rejected", "status_disagrees_with_context", ""),
    }
    result = json.loads((out / "result.json").read_text())
    assert {d["quote"]: d["flags"] for d in result["data"]["decisions"]} == {
        "Focal seizures occur weekly": [], "Seizures - nil": ["negation_unverified"], "Hearing loss - none": ["negation_unverified"],
        "There is no hearing loss": [], "Ptosis": [],
    }
    # The summary counts flags of accepted terms only.
    assert result["summary"]["flags"] == {} and result["status"] == "warning"
    md = (out / "report.md").read_text()
    assert "| Proposed term | Quote | Reason | What the rules read | Flags |" in md
    assert "Suggestion" not in md and "not a correction" in md
    assert "1 excluded term" in capsys.readouterr().err
    assert [(r["hpo_id"], r["status"]) for r in _rows(out)] == [("HP:0007359", "observed"), ("HP:0000365", "excluded")]


# --- found by running the label properties over the full pinned release (0.3.0 stress run)

MOTOR_SYNONYM = "motor developmental milestones not achieved"


def test_round5_a_cue_outside_the_quote_is_never_the_term_s_own_name():
    """hp.obo v2025-05-06: HP:0001270 Motor delay has the EXACT synonym "Motor developmental
    milestones not achieved". The "not" that negates stands before the quote; 0.2.0 found the
    word "not" inside the quote too, took the cue for a word of the name, and accepted the
    absent finding as observed (in the full release: "There is no Bleeding with minor or no
    trauma." for HP:0011889)."""
    report = f"She does not have {MOTOR_SYNONYM}."
    (d,) = _decisions([_term("HP:0001270", "Motor delay", MOTOR_SYNONYM)], report)
    assert (d.decision, d.reason, d.negation_cue) == ("rejected", "status_disagrees_with_context", "not")
    (d,) = _decisions([_term("HP:0001270", "Motor delay", MOTOR_SYNONYM, "excluded")], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", [])
    # Stated plainly, the synonym's own "not" is the finding.
    report = f"She has {MOTOR_SYNONYM}."
    (d,) = _decisions([_term("HP:0001270", "Motor delay", MOTOR_SYNONYM)], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "observed", [])


EXACT_SYNONYMS = sorted(
    {(t.id, t.name, text) for t in ONTOLOGY.terms.values() if not t.obsolete and ONTOLOGY.is_descendant_of(t.id, "HP:0000118") for text, scope in t.synonyms if scope == "EXACT"}
)


@settings(deadline=None, max_examples=120)
@example(("HP:0001270", "Motor delay", "Motor developmental milestones not achieved"), "She does not have {f}.")
@given(st.sampled_from(EXACT_SYNONYMS), st.sampled_from(["There is no {f}.", "She does not have {f}.", "{f} was not observed.", "The patient denies {f}.", "{f} has been ruled out."]))
def test_a_negated_term_quoted_by_an_exact_synonym_is_never_observed(term, template):
    hpo_id, label, synonym = term
    report = template.format(f=synonym)
    (d,) = _decisions([_term(hpo_id, label, synonym)], report)
    assert not (d.decision == "accepted" and d.status == "observed")


# ------------------------------------------------------------ round 6 (0.3.0, before the v3 scoring)
# Decisions of the main session, 2026-12-06. Every sentence here is invented.


@pytest.mark.parametrize(
    ("report", "term", "quote"),
    [
        ("Seizures persist despite a normal EEG.", SEIZURE, "Seizures"),
        ("She had seizures after a normal pregnancy.", SEIZURE, "seizures"),
    ],
)
def test_round6_a_finding_before_despite_or_after_is_not_negated_by_a_later_normal(report, term, quote):
    """0.3.0 as first built rejected both as status_disagrees_with_context (its Gotcha)."""
    (d,) = _decisions([_term(*term, quote)], report)
    assert (d.decision, d.status, d.flags, d.negation_cue) == ("accepted", "observed", [], None)
    (d,) = _decisions([_term(*term, quote, "excluded")], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", ["negation_unverified"])


@pytest.mark.parametrize("report", ["Hearing with aids normal.", "Hearing after grommets normal.", "Hearing despite aids normal."])
def test_round6_the_documented_cost_of_a_stop_word(report):
    """The price of the stop, pinned so that it stays in the Gotchas: a bare "normal" that
    does describe the finding before the stop word is no longer read, so the exclusion is
    only flagged and the same quote proposed observed passes."""
    quote = report.rstrip(".")
    (d,) = _decisions([_term(*HEARING, quote, "excluded")], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "excluded", ["negation_unverified"])
    (d,) = _decisions([_term(*HEARING, quote)], report)
    assert (d.decision, d.status, d.flags) == ("accepted", "observed", [])
    # With a verb the cue is read, whatever stands between.
    with_verb = report.replace(" normal.", " was normal.")
    (d,) = _decisions([_term(*HEARING, "Hearing")], with_verb)
    assert (d.decision, d.reason) == ("rejected", "status_disagrees_with_context")


KIN_IN_TEXT = [
    ("Her stepmother has seizures.", "stepmother"),  # step-
    ("Her step-father has seizures.", "step-father"),
    ("Family history: a granddaughter has seizures.", "granddaughter"),  # grand-
    ("Family history: two grandchildren have seizures.", "grandchildren"),
    ("Her mother-in-law has seizures.", "mother-in-law"),  # in-law
    ("Her partner has seizures.", "partner"),  # partner
    ("Her husband has seizures.", "husband"),
    ("Family history: spouse with seizures.", "spouse"),
]


@pytest.mark.parametrize(("report", "relative"), KIN_IN_TEXT)
def test_round6_a_relative_of_each_kind_named_in_the_text_is_accepted_and_checked(report, relative):
    """Step-, grand-, in-law and partner words are family triggers: the row is checked
    against the text (no flag), and the same quote is not the proband's."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=relative.capitalize())], report)
    assert (d.decision, d.subject, d.relative, d.flags) == ("accepted", "relative", relative, [])
    (d,) = _decisions([_term(*SEIZURE, "seizures")], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "subject_disagrees_with_context", [relative])


@pytest.mark.parametrize(
    ("report", "named", "in_text"),
    [
        ("Her stepmother has seizures.", "mother", "stepmother"),
        ("Her mother-in-law has seizures.", "mother", "mother-in-law"),
        ("Family history: a granddaughter has seizures.", "daughter", "granddaughter"),
        ("Family history: two sisters-in-law have seizures.", "sisters", "sisters-in-law"),
    ],
)
def test_round6_the_shorter_kinship_word_is_another_person(report, named, in_text):
    """Before round 6 the rules did not know the longer word, found no relative, and kept
    "mother" for a stepmother with a flag."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=named)], report)
    assert (d.decision, d.reason, d.suggestions) == ("rejected", "relative_mismatch", [in_text])


@pytest.mark.parametrize(
    ("relative", "kept"),
    [
        ("stepmother", "stepmother"), ("Step-brother", "step-brother"), ("stepchild", "stepchild"),  # step-
        ("grandson", "grandson"), ("a grandchild", "grandchild"),  # grand-
        ("sister-in-law", "sister-in-law"), ("his father-in-law", "father-in-law"),  # in-law
        ("partner", "partner"), ("Husband", "husband"), ("wife", "wife"), ("spouse", "spouse"),  # partner
        ("child", "child"), ("her children", "children"),
    ],
)
def test_round6_a_real_relative_is_not_rejected_for_missing_from_the_list(relative, kept):
    """Where the rules find no relative in the text the name is kept and flagged, as for
    "mother"; 0.3.0 as first built rejected each of these relative_not_named."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=relative)], "She has seizures.")
    assert (d.decision, d.relative, d.flags) == ("accepted", kept, ["family_context_unverified"])


@pytest.mark.parametrize("relative", ["step", "in-law", "godmother", "childhood friend", "partnership", "the neighbour"])
def test_round6_a_name_with_no_kinship_word_is_still_not_a_relative(relative):
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=relative)], "She has seizures.")
    assert (d.decision, d.reason) == ("rejected", "relative_not_named")


@pytest.mark.parametrize("report", ["This child has seizures.", "The child has seizures.", "A 3-year-old child with seizures."])
def test_round6_the_proband_called_a_child_keeps_her_findings(report):
    """"child" is a kinship word for a proposed name only. As a family trigger it would send
    every one of these back as subject_disagrees_with_context (run 2026-12-06 with the word
    added to experiencer_relatives through --config)."""
    (d,) = _decisions([_term(*SEIZURE, "seizures")], report)
    assert (d.decision, d.subject, d.status, d.flags) == ("accepted", "proband", "observed", [])
    # Proposed for a relative named "child", the rules cannot tell: kept and flagged.
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative="child")], report)
    assert (d.decision, d.relative, d.flags) == ("accepted", "child", ["family_context_unverified"])


@pytest.mark.parametrize(
    ("report", "named", "kept"),
    [
        ("Her step-mother has seizures.", "stepmother", "step-mother"),
        ("Her stepmother has seizures.", "Step-mother", "stepmother"),
        ("Her brother-in-law has seizures.", "brother in law", "brother-in-law"),
        ("A paternal half-brother has seizures.", "half brother", "paternal half-brother"),
    ],
)
def test_round6_a_hyphen_does_not_make_another_relative(report, named, kept):
    """"step-mother" and "stepmother" name one person: the text's spelling is kept."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=named)], report)
    assert (d.decision, d.relative, d.changes) == ("accepted", kept, [f"relative_renamed:{kept}"])


@settings(deadline=None, max_examples=60)
@given(st.sampled_from(SETTINGS["experiencer_relatives"]), st.sampled_from(["Her {r} has seizures.", "Family history: {r} with seizures.", "Seizures in the {r}."]))
def test_every_kinship_word_of_the_list_is_accepted_as_its_own_name(word, shape):
    """Whatever the rules read in the sentence, a relative named by a word of the list, in a
    sentence that names nobody else, is never relative_not_named and never another person."""
    (d,) = _decisions([_term(*SEIZURE, "seizures" if "seizures" in shape else "Seizures", subject="relative", relative=word)], shape.format(r=word))
    assert (d.decision, d.subject) == ("accepted", "relative")
    assert d.relative == word


@pytest.mark.parametrize(
    ("report", "named", "kept", "changes"),
    [
        ("Her half brother has seizures.", "half brother", "half brother", []),
        ("Her half brother has seizures.", "Half-brother", "half brother", ["relative_renamed:half brother"]),
        ("Her step sister has seizures.", "stepsister", "step sister", ["relative_renamed:step sister"]),
        ("Her half-brother has seizures.", "half brother", "half-brother", ["relative_renamed:half-brother"]),
    ],
)
def test_round6_a_half_or_step_relative_written_apart_is_the_same_relative(report, named, kept, changes):
    """Before round 6 "half brother" in the text read as "brother", and a row that named the
    half brother was rejected relative_mismatch."""
    (d,) = _decisions([_term(*SEIZURE, "seizures", subject="relative", relative=named)], report)
    assert (d.decision, d.relative, d.flags, d.changes) == ("accepted", kept, [], changes)
