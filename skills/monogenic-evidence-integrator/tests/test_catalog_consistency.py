"""Tests of monogenic-evidence-integrator that need the repository: the catalog, the CLI
registry, the project's dependency table and the catalog's demo command.

``scripts/standalone_check.py`` leaves this file out (PLAN.md 5.1, "Proof"): everything
here reads something outside the skill folder.
"""

from __future__ import annotations

import json
import tomllib
from pathlib import Path

import pytest
import yaml
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL = "monogenic-evidence-integrator"
_SKILL_DIR = Path(__file__).resolve().parent.parent
_REPO = _SKILL_DIR.parent.parent
_CATALOG = _SKILL_DIR.parent / "catalog.json"
_EXTRA_FLAGS = {"--candidates", "--evidence", "--must-review", "--config"}


def _read_frontmatter() -> dict:
    text = (_SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    assert text.startswith("---"), "SKILL.md must open with a YAML frontmatter block"
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _catalog_entry() -> dict:
    catalog = json.loads(_CATALOG.read_text(encoding="utf-8"))
    return next(entry for entry in catalog["skills"] if entry.get("name") == SKILL)


def test_catalog_entry_mirrors_skill_frontmatter():
    fm = _read_frontmatter()
    meta = fm["metadata"]
    entry = _catalog_entry()
    assert entry["description"] == fm["description"]
    assert entry["version"] == meta["version"]
    assert entry["tags"] == meta["tags"]
    assert entry["trigger_keywords"] == meta["openclaw"]["trigger_keywords"]


def test_catalog_says_the_skill_is_registered_and_has_a_demo():
    entry = _catalog_entry()
    assert entry["maturity_tier"] == "cli-registered"
    assert entry["has_script"] is True
    assert entry["demo_command"] and "--demo" in entry["demo_command"]
    assert f"skills/{SKILL}/monogenic_evidence_integrator.py" in entry["demo_command"] or SKILL in entry["demo_command"]


def test_frontmatter_holds_no_model_or_effort():
    """CLAUDE.md: model and effort live in .claude/, never in SKILL.md frontmatter."""
    fm = _read_frontmatter()

    def keys(node):
        if isinstance(node, dict):
            for key, value in node.items():
                yield key
                yield from keys(value)
        elif isinstance(node, list):
            for item in node:
                yield from keys(item)

    assert not {"model", "effort"} & set(keys(fm))


def test_the_cli_registry_runs_this_skill_with_its_file_flags():
    from clawbio import cli

    entry = cli.SKILLS[SKILL]
    assert Path(entry["script"]).resolve() == (_SKILL_DIR / "monogenic_evidence_integrator.py").resolve()
    assert entry["demo_args"] == ["--demo"]
    assert set(entry["allowed_extra_flags"]) == _EXTRA_FLAGS
    assert set(entry["extra_path_flags"]) == _EXTRA_FLAGS
    assert entry["accepts_genotypes"] is False
    assert cli.resolve_skill_name(SKILL) == SKILL


def test_every_allowed_flag_is_a_flag_of_the_script():
    import importlib.util

    spec = importlib.util.spec_from_file_location("monogenic_evidence_integrator_for_registry", _SKILL_DIR / "monogenic_evidence_integrator.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    known = {option for action in module.build_parser()._actions for option in action.option_strings}
    assert _EXTRA_FLAGS <= known
    assert {"--input", "--output", "--demo"} <= known


def test_the_declared_packages_are_an_extra_of_the_project():
    """PLAN.md 10.9: a skill's extra packages go in a pyproject.toml extra named after the
    skill and in its frontmatter. Packages the project already requires need no extra."""
    project = tomllib.loads((_REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    extra = set(project["optional-dependencies"][SKILL])
    core = set(project["dependencies"])
    declared = set(_read_frontmatter()["metadata"]["dependencies"]["packages"])
    assert extra <= declared
    assert declared <= extra | core


def test_clawbio_run_passes_the_files_and_refuses_an_unknown_flag(tmp_path):
    from clawbio import cli

    examples = _SKILL_DIR / "examples"
    result = cli.run_skill(
        SKILL,
        input_path=str(examples / "base_scores.tsv"),
        output_dir=str(tmp_path / "out"),
        extra_args=["--candidates", str(examples / "candidates.tsv"), "--evidence", str(examples / "evidence.jsonl"), "--config", str(examples / "demo_config.yaml")],
    )
    assert result["success"], result["stderr"]
    assert (tmp_path / "out" / "tables" / "ranked_genes.tsv").is_file()
    refused = cli.run_skill(SKILL, demo=True, output_dir=str(tmp_path / "refused"), extra_args=["--weights", "x"])
    assert not refused["success"]


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs(SKILL, tmp_path) == snapshot({'report.md': """\
# Monogenic Evidence Integrator Report

**Date**: <TIMESTAMP> UTC
**Skill**: monogenic-evidence-integrator
**Version**: 0.1.0
**Mode**: demo (synthetic example case)
**Input files**:
- `base_scores.tsv`: `613eb83ea2da6a8812eb373a4f86078425519020d2cc805a3283696b3aff56ad`
- `candidates.tsv`: `1bee28e55f56aece33ffe305bf538e7f33402af5f03984638ae0fe44e2f78422`
- `evidence.jsonl`: `de00f5b29a4412cee30ca72b7181116fdb2047a9275deee2d48773a10b46cca6`
- `must_review.tsv`: `ac7bac3ce3a2f3e47ccd82a9916457ac9fa803c0dfd843418c3f0d1b2066f106`
- `demo_config.yaml`: `1777d241ee4e1f525d1870e9ef2b480d9b3523bdd354c03710c4f256108d1d2e`

---

## Summary

- Cases: 1; genes ranked: 4; base rows scored (gene and inheritance mode): 4.
- Evidence rows: 39. Counted: 10; covered by a counted RNA row of the same observation: 0; zeroed because the base already counts them: 2; reported and not counted: 0; not assessable: 4; looked, nothing found: 16; joined no base row: 7.
- Candidates: 5; without a base row, so not scored: 1.
- Gaps (never examined; not a zero): 0. A gap is a candidate, line and variant with no evidence row, or a base mode or variant of a candidate gene that is in no candidate row.
- Base rows without a candidate row, so no evidence skill was given them: 0.
- Base rows at exactly 0: 1; at exactly 1: 0. Such a base stays beyond every other base whatever the evidence; see the warning.
- RNA rows that add nothing because a counted row cites the same line of the outlier table: 0.
- RNA rows for and against one gene that cite the same outlier table, of which the rows against are not counted: 0.
- Must-review file: given, 8 rows (contract must-review/0.9, provisional).
- Defaults changed by `--config`: 1.
- Warnings: 1.

The score is a ranking aid on a prior scale, not a probability that has been calibrated: which line gets which tier is a project prior (PLAN.md 7.1).

## Warnings

- 1 of 4 base rows hold a base of exactly 0, which stays below every other base, whatever the evidence (base_bounds.margin_log_odds). Exomiser's genes.tsv is rounded to four decimals and its JSON is not (contracts/README.md, 'The combined score as base'): a base file filled from genes.tsv holds every score that rounds to 0.0000 or 1.0000 as that end value, and no evidence brings it back among the other bases. Check that base_scores.tsv was filled from the JSON.

## Ranked genes

| Case | Rank | Gene | Score | Mode | Base | Exomiser rank | D literature | D rna | D expression | Label | Evidence | Must review |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CASE001 | 1 | FAKE1 | 0.9997 | AD | 0.9131 | 1 | 2.929 | 2.929 | 0.5126 | known disease gene | complete | no |
| CASE001 | 2 | FAKE2 | 0.4127 | AR | 0.4127 | 2 | 0 | 0 | 0 | known gene, new phenotype | complete | yes |
| CASE001 | 3 | FAKE3 | 0.0487 | AD | 0.0522 | 3 | 0.3661 | -0.7322 | 0.2929 | novel candidate | complete | no |
| CASE001 | 4 | FAKE-CLONE.4 | 0 | AD | 0 (exact) | 4 | 0 | 0 | 0 | novel candidate | complete | no |

`D` is the contribution of a modality in log odds, after its caps. A base marked `(exact)` is exactly 0 or 1: it stays beyond every other base whatever the evidence, and a score below 1e-30 is printed as `<1e-30`. `Evidence` is that of the mode the gene is ranked on: `complete` when the mode is in the candidates file with every variant and has a row on every line, `gaps (n)` when n combinations were never examined, `mode_not_a_candidate` when the gene is a candidate under another mode only, so nothing was examined for this one, and `not_a_candidate` when the gene has a base row and is not in the candidates file. Gaps of the gene's other modes are counted apart. `Must review` says the gene has a row in the must-review block below.

- **FAKE1** (known disease gene): Tied to OMIM:999999. Phenotype match: human phenotype score 0.7214 at or above 0.51; PP4 assigned by the base.
- **FAKE2** (known gene, new phenotype): Tied to OMIM:999998. No phenotype match: human phenotype score 0 below 0.51 and none of PP4 assigned.
- **FAKE3** (novel candidate): The disease lookup ran and ties no disease of a counted type (DISEASE) to the gene.
- **FAKE-CLONE.4** (novel candidate): The disease lookup ran and ties no disease of a counted type (DISEASE) to the gene.

## How each score was reached

`logit(score) = logit(base) + min(D_rna + D_literature + D_expression, ln 350)` (PLAN.md 7.1). One block per base row; the gene's score is its best mode.

### FAKE-CLONE.4, AD

Base 0 -> score **0**; D literature 0, D rna 0, D expression 0. Note: a base of exactly 0 has no logit; it is placed 1 log odds below the smallest base above 0 that a float holds (logit -745.4401).

| Line | Rows | Counted | Sum | Cap for | Cap against | Term |
|---|---|---|---|---|---|---|
| Literature 1: same variant | 1 | 0 | 0 | - | -0.7322 | 0 |
| Literature 2: similar variants | 1 | 0 | 0 | - | none | 0 |
| Literature 3: same gene in other patients | 1 | 0 | 0 | - | none | 0 |
| Literature 4: animal and knockout models | 1 | 0 | 0 | - | none | 0 |
| Literature 5: gene function | 1 | 0 | 0 | - | none | 0 |
| RNA: observed outlier | 1 | 0 | 0 | - | -1.4645 | 0 |
| Expression: cell-type match | 1 | 0 | 0 | - | none | 0 |

| Evidence row | Line | Value | Tier | Decision | Reason | Term | Sources |
|---|---|---|---|---|---|---|---|
| CASE001.literature-evidence.019 | same_variant | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.020 | similar_variants | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.021 | same_gene_other_patients | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.022 | model_organism | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.023 | gene_function | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.rna-evidence-linker.005 | observed_outlier | 0 | - | not_assessable | not_assessable | 0 | file:outliers.tsv |
| CASE001.phenotype-expression-matcher.004 | celltype_match | 0 | - | not_assessable | not_assessable | 0 | - |

### FAKE1, AD

Base 0.9131 -> score **0.9997**; D literature 2.929, D rna 2.929, D expression 0.5126. Note: the sum 6.3705 was capped at ln 350 = 5.8579.

| Line | Rows | Counted | Sum | Cap for | Cap against | Term |
|---|---|---|---|---|---|---|
| Literature 1: same variant | 3 | 2 | 2.6361 | 2.929 | -0.7322 | 2.6361 |
| Literature 2: similar variants | 1 | 1 | 1.1716 | 1.4645 | none | 1.1716 |
| Literature 3: same gene in other patients | 1 | 0 | 0 | - | none | 0 |
| Literature 4: animal and knockout models | 2 | 1 | 0.8787 | 1.4645 | none | 0.8787 |
| Literature 5: gene function | 1 | 1 | 0.2929 | 0.7322 | none | 0.2929 |
| RNA: observed outlier | 1 | 1 | 2.929 | 2.929 | -1.4645 | 2.929 |
| Expression: cell-type match | 1 | 1 | 0.5126 | 0.7322 | none | 0.5126 |

| Evidence row | Line | Value | Tier | Decision | Reason | Term | Sources |
|---|---|---|---|---|---|---|---|
| CASE001.literature-evidence.001 | same_variant | 1 | moderate | counted | counted | 1.4645 | pmid:999999901 |
| CASE001.literature-evidence.002 | same_variant | 0 | - | no_support | clinvar_label_never_counted | 0 | clinvar:999999901 |
| CASE001.literature-evidence.003 | same_variant | 0.8 | moderate | counted | counted | 1.1716 | doi:10.0000/fake.0001 |
| CASE001.literature-evidence.004 | similar_variants | 0.8 | moderate | counted | counted | 1.1716 | pmid:999999902 |
| CASE001.literature-evidence.005 | same_gene_other_patients | 0.5 | supporting | zeroed | not_newer_than_release | 0 | pmid:999999903 |
| CASE001.literature-evidence.006 | model_organism | 0.6 | moderate | counted | counted | 0.8787 | pmid:999999905 |
| CASE001.literature-evidence.007 | model_organism | 0.7 | moderate | zeroed | not_newer_than_release | 0 | database:FAKE:0000001 |
| CASE001.literature-evidence.008 | gene_function | 0.4 | supporting | counted | counted | 0.2929 | pmid:999999904 |
| CASE001.rna-evidence-linker.001 | observed_outlier | 1 | strong | counted | counted | 2.929 | file:candidates.tsv; file:outliers.tsv |
| CASE001.phenotype-expression-matcher.001 | celltype_match | 0.7 | supporting | counted | counted | 0.5126 | database:HP:0001159\\|CL:9999999; file:atlas_slice.json |

### FAKE2, AR

Base 0.4127 -> score **0.4127**; D literature 0, D rna 0, D expression 0.

| Line | Rows | Counted | Sum | Cap for | Cap against | Term |
|---|---|---|---|---|---|---|
| Literature 1: same variant | 1 | 0 | 0 | - | -0.7322 | 0 |
| Literature 2: similar variants | 1 | 0 | 0 | - | none | 0 |
| Literature 3: same gene in other patients | 1 | 0 | 0 | - | none | 0 |
| Literature 4: animal and knockout models | 1 | 0 | 0 | - | none | 0 |
| Literature 5: gene function | 1 | 0 | 0 | - | none | 0 |
| RNA: observed outlier | 2 | 0 | 0 | - | -1.4645 | 0 |
| Expression: cell-type match | 1 | 0 | 0 | - | none | 0 |

| Evidence row | Line | Value | Tier | Decision | Reason | Term | Sources |
|---|---|---|---|---|---|---|---|
| CASE001.literature-evidence.009 | same_variant | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.010 | similar_variants | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.011 | same_gene_other_patients | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.012 | model_organism | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.013 | gene_function | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.rna-evidence-linker.002 | observed_outlier | 0 | - | not_assessable | not_assessable | 0 | file:blood_expression.tsv |
| CASE001.rna-evidence-linker.003 | observed_outlier | 0 | - | not_assessable | not_assessable | 0 | file:blood_expression.tsv |
| CASE001.phenotype-expression-matcher.002 | celltype_match | 0 | - | no_support | looked_nothing_found | 0 | - |

### FAKE3, AD

Base 0.0522 -> score **0.0487**; D literature 0.3661, D rna -0.7322, D expression 0.2929.

| Line | Rows | Counted | Sum | Cap for | Cap against | Term |
|---|---|---|---|---|---|---|
| Literature 1: same variant | 1 | 0 | 0 | - | -0.7322 | 0 |
| Literature 2: similar variants | 1 | 0 | 0 | - | none | 0 |
| Literature 3: same gene in other patients | 1 | 1 | 0.3661 | 0.7322 | none | 0.3661 |
| Literature 4: animal and knockout models | 1 | 0 | 0 | - | none | 0 |
| Literature 5: gene function | 1 | 0 | 0 | - | none | 0 |
| RNA: observed outlier | 1 | 1 | -0.7322 | - | -1.4645 | -0.7322 |
| Expression: cell-type match | 1 | 1 | 0.2929 | 0.7322 | none | 0.2929 |

| Evidence row | Line | Value | Tier | Decision | Reason | Term | Sources |
|---|---|---|---|---|---|---|---|
| CASE001.literature-evidence.014 | same_variant | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.015 | similar_variants | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.016 | same_gene_other_patients | 0.5 | supporting | counted | counted | 0.3661 | pmid:999999906 |
| CASE001.literature-evidence.017 | model_organism | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.literature-evidence.018 | gene_function | 0 | - | no_support | looked_nothing_found | 0 | - |
| CASE001.rna-evidence-linker.004 | observed_outlier | -0.5 | moderate | counted | counted | -0.7322 | file:candidates.tsv; file:outliers.tsv |
| CASE001.phenotype-expression-matcher.003 | celltype_match | 0.4 | supporting | counted | counted | 0.2929 | database:HP:0001159\\|UBERON:9999999; public_table:synthetic_rna_tissue_consensus.tsv |

## Evidence that was not counted

Rows that carry a value, or a label, and add nothing to a score, with the reason. A zeroed row is one the base already counts (PLAN.md 7.3); a row that is not counted failed a check of its own; a covered row is an RNA row that cites a line of the outlier table a counted row cites.

| Evidence row | Gene | Mode | Line | Decision | Reason | Why |
|---|---|---|---|---|---|---|
| CASE001.literature-evidence.002 | FAKE1 | AD | same_variant | no_support | clinvar_label_never_counted | ClinVar's label is shown and never counted (PLAN.md 7.3) |
| CASE001.literature-evidence.005 | FAKE1 | AD | same_gene_other_patients | zeroed | not_newer_than_release | other_patient_same_gene: no source is certainly newer than the phenotype data release (2025-12-01), and the base took human data for the gene |
| CASE001.literature-evidence.007 | FAKE1 | AD | model_organism | zeroed | not_newer_than_release | mouse_model: no source is certainly newer than the phenotype data release (2025-12-01), and the run used the mouse source |

## Not assessable and gaps

Not assessable is never negative: these rows contribute zero and do not lower a score. A gap was never examined and is not a zero either: a candidate, line and variant for which the evidence file holds no row at all (`no_evidence_row`), a base mode of a candidate gene that is in no candidate row (`no_candidate_row_for_mode`), or a variant of a base row that no candidate row names (`no_candidate_row_for_variant`).

| Evidence row | Gene | Line | Reason given by the producer |
|---|---|---|---|
| CASE001.rna-evidence-linker.005 | FAKE-CLONE.4 | observed_outlier | Gene below the read-support cut-off applied (gene_split_reads 9); not assessable is never evidence against. |
| CASE001.phenotype-expression-matcher.004 | FAKE-CLONE.4 | celltype_match | No cells of the phenotype-linked cell types in the atlas slice. |
| CASE001.rna-evidence-linker.002 | FAKE2 | observed_outlier | Gene not expressed in whole blood (blood_status not_expressed). |
| CASE001.rna-evidence-linker.003 | FAKE2 | observed_outlier | Gene not expressed in whole blood (blood_status not_expressed). |

No gap: every candidate has a row on every line, for every variant where the line is variant-level, and every base mode of a candidate gene is in the candidates file with its variants.

## Not scored

Only genes with a row in the base file are scored (PLAN.md 7.1). Candidates and evidence rows without one are listed, never dropped.

| Case | Gene | Mode | Reason |
|---|---|---|---|
| CASE001 | FAKE5 | ANY | no_base_row_for_gene |

| Evidence row | Gene | Mode | Line | Value | Reason |
|---|---|---|---|---|---|
| CASE001.literature-evidence.024 | FAKE5 | ANY | same_variant | 0 | no_base_row_for_gene |
| CASE001.literature-evidence.025 | FAKE5 | ANY | similar_variants | 0 | no_base_row_for_gene |
| CASE001.literature-evidence.026 | FAKE5 | ANY | same_gene_other_patients | 0 | no_base_row_for_gene |
| CASE001.literature-evidence.027 | FAKE5 | ANY | model_organism | 0 | no_base_row_for_gene |
| CASE001.literature-evidence.028 | FAKE5 | ANY | gene_function | 0 | no_base_row_for_gene |
| CASE001.rna-evidence-linker.006 | FAKE5 | ANY | observed_outlier | 0 | no_base_row_for_gene |
| CASE001.phenotype-expression-matcher.005 | FAKE5 | ANY | celltype_match | 0 | no_base_row_for_gene |

## Must review (provisional contract must-review/0.9)

This block follows the contract `must-review/0.9`, which is provisional: its layout has not been confirmed against real caller output, and the rule-based score below has not been validated. Read every row yourself.

Calls the base has no model for (PLAN.md 7.4). They are shown beside the ranking and never move a score.

| Case | Proband sample | Call type | Statement | Rows by status |
|---|---|---|---|---|
| CASE001 | PROBAND | repeat_expansion | call | call=1 |
| CASE001 | PROBAND | smn1_copy_number | not_assessed | not_assessed=1 |
| CASE001 | PROBAND | mitochondrial_deletion | nothing_reported | measurement=3;nothing_reported=1 |

`no_statement` means the file holds no row for that sample and call type: nothing is known, which is not a normal result. `nothing_reported` means the caller ran and reported no call. `not_assessed` means it could not be evaluated.

| Sample | Role | Call type | Status | Gene | Locus | Measure | Values | Rule class | Rule score | Note |
|---|---|---|---|---|---|---|---|---|---|---|
| FATHER | relative | repeat_expansion | call | FAKE2 | FAKE2_SYNTHETIC_REPEAT | REPCN | 22;23 | normal_range | 0 | largest allele 23 within the catalogue's normal maximum 30 |
| MOTHER | relative | repeat_expansion | not_assessed | FAKE2 | FAKE2_SYNTHETIC_REPEAT | REPCN | 20;24 | not_assessed | - | Synthetic example: the locus failed the caller's depth filter. The values are what the caller wrote and are not read as a call. |
| PROBAND | proband | mitochondrial_deletion | nothing_reported | - | - | - | - | nothing_reported | - | the caller ran and reported no call |
| PROBAND | proband | mitochondrial_deletion | measurement | - | - | intermediate discordant | 3 | measurement_without_rule | - | a number the tool writes for every sample; the defaults hold no rule for it |
| PROBAND | proband | mitochondrial_deletion | measurement | - | - | normal | 7997 | measurement_without_rule | - | a number the tool writes for every sample; the defaults hold no rule for it |
| PROBAND | proband | mitochondrial_deletion | measurement | - | - | ratio ppk | 0.375 | measurement_without_rule | - | a number the tool writes for every sample; the defaults hold no rule for it |
| PROBAND | proband | repeat_expansion | call | FAKE2 | FAKE2_SYNTHETIC_REPEAT | REPCN | 22;71 | pathological_range | 1 | largest allele 71 at or above the catalogue's pathological minimum 60 |
| PROBAND | proband | smn1_copy_number | not_assessed | - | - | - | - | not_assessed | - | Synthetic example: the copy-number caller did not run. |

The rule score is given only to a call the defaults hold a rule for; a call without a rule gets no score, never a normal one. The inheritance mode of a locus is not read by the rule.

## Cross-checks

What the base file holds about each contributing variant. GENMOD's rank score is kept as a cross-check and is not summed (PLAN.md 7.4); ClinVar's label is shown and never counted (PLAN.md 7.3).

| Gene | Mode | Variant | ACMG class (Exomiser) | ACMG criteria | ClinVar | GENMOD rank score |
|---|---|---|---|---|---|---|
| FAKE-CLONE.4 | AD | 4-40000-CT-C | UNCERTAIN_SIGNIFICANCE | - | NOT_PROVIDED | - |
| FAKE1 | AD | 1-12345-A-G | LIKELY_PATHOGENIC | PM2_Supporting;PP3_Strong;PP4;PP5 | LIKELY_PATHOGENIC | 21 |
| FAKE2 | AR | 2-20000-C-T | UNCERTAIN_SIGNIFICANCE | PM2_Supporting;PP3 | CONFLICTING_PATHOGENICITY_INTERPRETATIONS | 14 |
| FAKE2 | AR | 2-20500-25000-N-<DEL> | NOT_AVAILABLE | - | NOT_PROVIDED | - |
| FAKE3 | AD | 3-30000-G-A | UNCERTAIN_SIGNIFICANCE | PM2_Supporting | NOT_PROVIDED | 9 |

## Producers

Who wrote the evidence rows, as each row records it. A model and effort are recorded for rows an agent produced.

| Skill | Version | Model | Effort | Rows |
|---|---|---|---|---|
| literature-evidence | 0.1.0 | claude-fable-5-2 | high | 28 |
| phenotype-expression-matcher | 0.1.0 | - | - | 5 |
| rna-evidence-linker | 0.1.0 | - | - | 6 |

## Defaults

Every number of the method is in `monogenic_integrator_defaults.yaml` (layout version 1); `--config` changes it. Values this project chose, because neither PLAN.md section 7 nor the contracts fix them (project priors):

| Key | Value | Why |
|---|---|---|
| `base_bounds` | `{"margin_log_odds": 1}` | project prior. PLAN.md 7.1 does not define the logit of a base of 0 or 1, and Exomiser writes both (contracts/README.md, 'A base of 0 or 1'). Bases come from Exomiser's JSON, which is not rounded: in the smoke run the smallest is 1.3e-07 and 123 of 264 rows are below 0.0001 (contracts/README.md, 'The combined score as base'), so a base inside 0 and 1 is never moved. For an exact 0 or 1 any margin above 0 keeps the order of bases; with 1, a base of 0 stays below 1e-300 whatever the evidence, which is the formula's own limit for a base of 0. |
| `defaults_version` | `1` | project prior: version of this file's layout, raised when a key changes meaning. |
| `labels.counted_disease_types` | `["DISEASE"]` | project prior. PLAN.md 7.4 names the three labels; which of Exomiser's disease types count is left to the integrator (contracts/README.md, 'Gene labels'). Only DISEASE counts; a gene's diseases of other types are listed in the report. |
| `labels.human_pheno_match_min` | `0.51` | project prior in how the threshold is applied; the value is Exomiser's own. Not calibrated. Exomiser 15.1.0 assigns PP4 at supporting strength when the highest phenotype score among the disease models it is given is >= 0.51, and at moderate strength when it is >= 0.7: Acmg2015EvidenceAssigner.assignPP4 holds 'dload_3; ldc2_w 0.5099999904632568d; dcmpl; iflt' before the SUPPORTING branch (skipped when the score is below the constant, so the comparison is >=) and the same comparison with 0.699999988079071d before the MODERATE branch; the constants are the floats 0.51 and 0.7 widened to doubles. Bytecode read 2026-12-06 with: javap -p -c -constants -classpath exomiser-cli-15.1.0/lib/exomiser-core-15.1.0.jar org.monarchinitiative.exomiser.core.analysis.acmg.Acmg2015EvidenceAssigner. Exomiser's shipped README.md, CHANGELOG.md and application.properties do not mention PP4, so the bytecode is the only source. What is a match is left to the integrator (contracts/README.md, 'Gene labels'). The project's choice: the threshold is applied, with the same >=, to the human phenotype score of the gene's base rows, whatever disease models Exomiser passed to assignPP4 for the mode. The two differ in Exomiser's own Pfeiffer example (smoke run of 15.1.0 on this machine, read 2026-12-06): SYNE1, AD has a human phenotype score of 0.5119 and no PP4; COL4A1, AD has 0.5141 and PP4. A score from 0.5099999904632568 to below 0.51 gets PP4 from Exomiser and no match from the score here. A PP4 that the base assigned makes a match by itself through labels.match_criteria. |
| `labels.match_criteria` | `["PP4"]` | project prior. PP4 is the criterion PLAN.md 7.3 names beside the human phenotype score for a known gene-phenotype match. |
| `must_review.repeat_expansion.measures` | `["REPCN"]` | project prior. REPCN is the measure the contract's notes fill 'values' from for a repeat (contracts/README.md, 'must-review/0.9'). The contract is provisional. |
| `must_review.repeat_expansion.scores` | `{"between_normal_and_pathological": 0.5, "normal_range": 0.0, "pathological_range": 1.0}` | project prior. PLAN.md 7.4 asks for a rule-based score and gives no rule; the ranges compared are the catalogue's own, carried on each row. Not validated against real output. |
| `overlap.disease_lookup_off` | `"not_looked_up"` | project prior. contracts/README.md: 'disease_lookup false is not no disease', and an unknown leans towards 'already in the base', because a wrong 'no' counts one report twice. |
| `rna_against.read_support_floors.gene.gene_split_reads` | `20` | project prior. 20 is what nf-core/drop 1.0.0 asks of one intron in at least one sample before it tests it (as_min_expression_in_one_sample; nextflow_schema.json, read 2026-12-06): a gene-level cut-off below that asks less of the whole gene than the pipeline asks of one junction. |
| `rna_against.read_support_floors.junction.junction_counts` | `1` | project prior. A junction-level entry may be added to a row and never suffices (contracts/README.md, 'Well covered'), so it can only tighten the row; the floor asks for one read. |
| `rna_against.read_support_floors.junction.junction_total_counts` | `1` | project prior. As junction_counts. |
| `rna_call.effect_cutoff_not_required` | `{"rna_allelic_outlier": [], "rna_expression_outlier": ["zScore", "l2fc"], "rna_splicing_outlier": []}` | project prior. nf-core/drop 1.0.0 calls expression outliers on the adjusted p-value alone by default (ae_z_score_cutoff 0; nextflow_schema.json, read 2026-12-06), and the contract writes effect_at_least as null where no cut-off was applied and refuses a cut-off of 0 (contracts/README.md, 'Evidence for records how it was called'), so without this exemption no expression outlier of a default run could count. It holds for OUTRIDER's zScore and l2fc on expression calls only; a splicing or allelic call needs a cut-off on a statistic of its own kind. |
| `rna_call.effect_floors` | `{"rna_allelic_outlier": {"altRatio": 0.8}, "rna_expression_outlier": {}, "rna_splicing_outlier": {"deltaPsi": 0.1, "synthetic change in splicing ratio": 0.1}}` | project prior. The lowest cut-off the nextflow_schema.json of nf-core/drop 1.0.0 names for each statistic (read 2026-12-06): as_delta_psi_cutoff, 'Recommand 0.3 for FRASER, 0.1 for FRASER2'; mae_allelic_ratio_cutoff, default 0.8. The statistic names are the tool columns the outlier table takes them from, and each is keyed by the kind of call its tool makes: FRASER deltaPsi for splicing, MAE altRatio for allelic calls (contracts/README.md, 'RNA evidence and the tested set', effect_metric). Expression calls have no floor because they need no effect cut-off, see effect_cutoff_not_required. |
| `rna_call.effect_floors.rna_splicing_outlier.synthetic change in splicing ratio` | `0.1` | project prior, for the demo only: a synthetic statistic of the contract examples, held to the floor of deltaPsi. |
| `rna_call.effect_statistic_not_required` | `[]` | project prior. An entry that names no effect statistic gives nothing to key a floor on; no writer known at gate 1 needs the exemption, so none is granted (contracts/README.md, 'The cut-offs a positive RNA row records'). |
| `rna_call.p_ceilings` | `{"rna_allelic_outlier": {"padj": 0.05}, "rna_expression_outlier": {"padj": 0.05}, "rna_splicing_outlier": {"padj": 0.1, "padj_gene": 0.1}}` | project prior. PLAN.md 7.2 does not say how an outlier is called. Each ceiling is the adjusted p-value default of nf-core/drop 1.0.0 for that kind of call (its nextflow_schema.json, read 2026-12-06): as_padj_cutoff 0.1 for splicing calls, ae_padj_cutoff 0.05 for expression calls, mae_padj_cutoff 0.05 for allelic calls. A call made at a looser cut-off than the pipeline's default for its kind is not counted. The statistic names are those of the outlier table: padj, the row's own test, for every kind of call, and padj_gene, FRASER's gene-level test, for splicing calls only (contracts/README.md, 'RNA evidence and the tested set': 'FRASER pValueGene, padjustGene'). |
| `rna_observations.exhaustive_max_rows` | `16` | project prior. Trying every set of n rows that share lines visits fewer than 2^n sets, 65,536 for 16. A writer gives a candidate one RNA row per variant and observation, so 16 rows of one sign that share lines on one base row is far above what a case is expected to hold; the bound only keeps a malformed evidence file from stalling a run. |
| `row_combination` | `"sum"` | project prior. PLAN.md 7.2 gives each line's cap and, for lines 1 and 3, the cap by number of independent items; it does not say how rows combine (contracts/README.md, 'Combining rows within a line'). Summing log odds is the formula's own operation, and two items at the single-item cap come exactly to the two-item cap of 7.2 (each tier is the square of the one below it: tier_scale). |

### Overridden

- `rna_call.effect_floors.rna_splicing_outlier.synthetic change in splicing ratio` = `0.1` (source given by the config: project prior, for the demo only: a synthetic statistic of the contract examples, held to the floor of deltaPsi.)

## Method

- Tier weights (PLAN.md 7.1; Tavtigian 2018, https://doi.org/10.1038/gim.2017.210): each tier is a power of the odds 350, and its weight is the exponent x ln 350: supporting 0.125 (odds 2.0797, ln 0.7322), moderate 0.25 (odds 4.3253, ln 1.4645), strong 0.5 (odds 18.7083, ln 2.929), very_strong 1 (odds 350, ln 5.8579).
- A row's term is the tier weight x value, capped by what one row may give; the terms of a line are summed and capped by the line's cap for the number of counted rows (PLAN.md 7.2); lines are summed and clipped to the modality cap; the three modalities are summed and capped.
- A row the base already counts is zeroed, with the reason (PLAN.md 7.3). A positive RNA row counts only when the cut-offs it records meet the defaults; RNA evidence against counts only with gene-level read support and a confirmed splice prediction, and never beside RNA evidence for the same gene that cites the same outlier table: one of the two is then wrong, and the run warns. RNA rows that cite the same line of the outlier table are one observation: for each base row, and apart for rows for and rows against, the rows that count are the heaviest set in which no two share a line.
- Every file was validated against its contract before anything was scored; a file that breaks its contract stops the run.


---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'tables/evidence_trail.tsv': """\
case_id	gene_id	gene_symbol	base_moi	evidence_id	evidence_moi	modality	line	basis	variant_keys	joined_variant_keys	value	tier	assessable	decision	reason	term	term_uncapped	row_cap	detail	sources	earliest_published	covered_by	conflicts_with	producer_skill	producer_version	producer_model	producer_effort
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.literature-evidence.019	AD	literature	same_variant		4-40000-CT-C	4-40000-CT-C	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.literature-evidence.020	AD	literature	similar_variants		4-40000-CT-C	4-40000-CT-C	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.literature-evidence.021	AD	literature	same_gene_other_patients				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.literature-evidence.022	AD	literature	model_organism				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.literature-evidence.023	AD	literature	gene_function				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.rna-evidence-linker.005	AD	rna	observed_outlier		4-40000-CT-C	4-40000-CT-C	0		no	not_assessable	not_assessable	0	0		Gene below the read-support cut-off applied (gene_split_reads 9); not assessable is never evidence against.	file:outliers.tsv				rna-evidence-linker	0.1.0		
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	CASE001.phenotype-expression-matcher.004	AD	expression	celltype_match				0		no	not_assessable	not_assessable	0	0		No cells of the phenotype-linked cell types in the atlas slice.					phenotype-expression-matcher	0.1.0		
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.001	AD	literature	same_variant	published_patient_same_variant	1-12345-A-G	1-12345-A-G	1	moderate	yes	counted	counted	1.464483289	1.464483289	1.464483289		pmid:999999901	2026-03-14			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.002	AD	literature	same_variant	clinvar_assertion	1-12345-A-G	1-12345-A-G	0		yes	no_support	clinvar_label_never_counted	0	0		ClinVar's label is shown and never counted (PLAN.md 7.3)	clinvar:999999901	2024-05-01			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.003	AD	literature	same_variant	functional_assay_same_variant	1-12345-A-G	1-12345-A-G	0.8	moderate	yes	counted	counted	1.171586631	1.171586631	1.464483289		doi:10.0000/fake.0001	2023-11			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.004	AD	literature	similar_variants	same_residue_variant;similar_variant_not_in_clinvar	1-12345-A-G	1-12345-A-G	0.8	moderate	yes	counted	counted	1.171586631	1.171586631	1.464483289		pmid:999999902	2022-08-30			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.005	AD	literature	same_gene_other_patients	other_patient_same_gene			0.5	supporting	yes	zeroed	not_newer_than_release	0	0		other_patient_same_gene: no source is certainly newer than the phenotype data release (2025-12-01), and the base took human data for the gene	pmid:999999903	2019-06			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.006	AD	literature	model_organism	rescue_experiment			0.6	moderate	yes	counted	counted	0.878689973	0.878689973	1.464483289		pmid:999999905	2020-01-01			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.007	AD	literature	model_organism	mouse_model			0.7	moderate	yes	zeroed	not_newer_than_release	0	0		mouse_model: no source is certainly newer than the phenotype data release (2025-12-01), and the run used the mouse source	database:FAKE:0000001	2021-02-10			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.literature-evidence.008	AD	literature	gene_function	direct_interaction			0.4	supporting	yes	counted	counted	0.292896658	0.292896658	0.732241644		pmid:999999904	2018			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999901	FAKE1	AD	CASE001.rna-evidence-linker.001	AD	rna	observed_outlier	rna_splicing_outlier	1-12345-A-G	1-12345-A-G	1	strong	yes	counted	counted	2.928966577	2.928966577	2.928966577		file:candidates.tsv;file:outliers.tsv				rna-evidence-linker	0.1.0		
CASE001	HGNC:99999901	FAKE1	AD	CASE001.phenotype-expression-matcher.001	AD	expression	celltype_match	celltype_expression			0.7	supporting	yes	counted	counted	0.512569151	0.512569151	0.732241644		database:HP:0001159|CL:9999999;file:atlas_slice.json				phenotype-expression-matcher	0.1.0		
CASE001	HGNC:99999902	FAKE2	AR	CASE001.literature-evidence.009	AR	literature	same_variant		2-20000-C-T;2-20500-25000-N-<DEL>	2-20000-C-T;2-20500-25000-N-<DEL>	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999902	FAKE2	AR	CASE001.literature-evidence.010	AR	literature	similar_variants		2-20000-C-T;2-20500-25000-N-<DEL>	2-20000-C-T;2-20500-25000-N-<DEL>	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999902	FAKE2	AR	CASE001.literature-evidence.011	AR	literature	same_gene_other_patients				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999902	FAKE2	AR	CASE001.literature-evidence.012	AR	literature	model_organism				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999902	FAKE2	AR	CASE001.literature-evidence.013	AR	literature	gene_function				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999902	FAKE2	AR	CASE001.rna-evidence-linker.002	AR	rna	observed_outlier		2-20000-C-T	2-20000-C-T	0		no	not_assessable	not_assessable	0	0		Gene not expressed in whole blood (blood_status not_expressed).	file:blood_expression.tsv				rna-evidence-linker	0.1.0		
CASE001	HGNC:99999902	FAKE2	AR	CASE001.rna-evidence-linker.003	AR	rna	observed_outlier		2-20500-25000-N-<DEL>	2-20500-25000-N-<DEL>	0		no	not_assessable	not_assessable	0	0		Gene not expressed in whole blood (blood_status not_expressed).	file:blood_expression.tsv				rna-evidence-linker	0.1.0		
CASE001	HGNC:99999902	FAKE2	AR	CASE001.phenotype-expression-matcher.002	AR	expression	celltype_match				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					phenotype-expression-matcher	0.1.0		
CASE001	HGNC:99999903	FAKE3	AD	CASE001.literature-evidence.014	AD	literature	same_variant		3-30000-G-A	3-30000-G-A	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999903	FAKE3	AD	CASE001.literature-evidence.015	AD	literature	similar_variants		3-30000-G-A	3-30000-G-A	0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999903	FAKE3	AD	CASE001.literature-evidence.016	AD	literature	same_gene_other_patients	other_patient_same_gene			0.5	supporting	yes	counted	counted	0.366120822	0.366120822	0.732241644		pmid:999999906	2019-03			literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999903	FAKE3	AD	CASE001.literature-evidence.017	AD	literature	model_organism				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999903	FAKE3	AD	CASE001.literature-evidence.018	AD	literature	gene_function				0		yes	no_support	looked_nothing_found	0	0		assessed; value 0					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999903	FAKE3	AD	CASE001.rna-evidence-linker.004	AD	rna	observed_outlier	rna_no_outlier;splice_prediction	3-30000-G-A	3-30000-G-A	-0.5	moderate	yes	counted	counted	-0.732241644	-0.732241644	-1.464483289		file:candidates.tsv;file:outliers.tsv				rna-evidence-linker	0.1.0		
CASE001	HGNC:99999903	FAKE3	AD	CASE001.phenotype-expression-matcher.003	AD	expression	celltype_match	anatomy_expression			0.4	supporting	yes	counted	counted	0.292896658	0.292896658	0.732241644		database:HP:0001159|UBERON:9999999;public_table:synthetic_rna_tissue_consensus.tsv				phenotype-expression-matcher	0.1.0		
CASE001	HGNC:99999905	FAKE5		CASE001.literature-evidence.024	ANY	literature	same_variant				0		no	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999905	FAKE5		CASE001.literature-evidence.025	ANY	literature	similar_variants				0		no	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999905	FAKE5		CASE001.literature-evidence.026	ANY	literature	same_gene_other_patients				0		yes	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999905	FAKE5		CASE001.literature-evidence.027	ANY	literature	model_organism				0		yes	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999905	FAKE5		CASE001.literature-evidence.028	ANY	literature	gene_function				0		yes	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					literature-evidence	0.1.0	claude-fable-5-2	high
CASE001	HGNC:99999905	FAKE5		CASE001.rna-evidence-linker.006	ANY	rna	observed_outlier				0		no	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored	file:blood_expression.tsv				rna-evidence-linker	0.1.0		
CASE001	HGNC:99999905	FAKE5		CASE001.phenotype-expression-matcher.005	ANY	expression	celltype_match				0		yes	not_joined	no_base_row_for_gene	0	0		joins no row of base_scores.tsv; reported and not scored					phenotype-expression-matcher	0.1.0		
""", 'tables/gaps.tsv': 'case_id\tgene_id\tgene_symbol\tmoi\treason\tline\tvariant_key\n', 'tables/mode_scores.tsv': """\
case_id	gene_id	gene_symbol	moi	exomiser_rank	base	base_logit	base_at_bound	score	score_logit	d_literature	d_rna	d_expression	d_sum	total_capped	group_capped	term_same_variant	sum_same_variant	n_counted_same_variant	term_similar_variants	sum_similar_variants	n_counted_similar_variants	term_same_gene_other_patients	sum_same_gene_other_patients	n_counted_same_gene_other_patients	term_model_organism	sum_model_organism	n_counted_model_organism	term_gene_function	sum_gene_function	n_counted_gene_function	term_observed_outlier	sum_observed_outlier	n_counted_observed_outlier	term_celltype_match	sum_celltype_match	n_counted_celltype_match	counted	covered	zeroed	not_counted	not_assessable	no_support	candidate_gap	variant_keys	acmg_classification	clinvar_interpretation	genmod_rank_score
CASE001	ENSG99999999904	FAKE-CLONE.4	AD	4	0	-745.440071921	yes	0	-745.440071921	0	0	0	0	no		0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	2	5		4-40000-CT-C	UNCERTAIN_SIGNIFICANCE	NOT_PROVIDED	
CASE001	HGNC:99999901	FAKE1	AD	1	0.9131	2.352087371	no	0.999728159	8.210020526	2.928966577	2.928966577	0.512569151	6.370502306	yes		2.63606992	2.63606992	2	1.171586631	1.171586631	1	0	0	0	0.878689973	0.878689973	1	0.292896658	0.292896658	1	2.928966577	2.928966577	1	0.512569151	0.512569151	1	7	0	2	0	0	1		1-12345-A-G	LIKELY_PATHOGENIC	LIKELY_PATHOGENIC	21
CASE001	HGNC:99999902	FAKE2	AR	2	0.4127	-0.352814826	no	0.4127	-0.352814826	0	0	0	0	no		0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0	2	6		2-20000-C-T;2-20500-25000-N-<DEL>	UNCERTAIN_SIGNIFICANCE;NOT_AVAILABLE	CONFLICTING_PATHOGENICITY_INTERPRETATIONS;NOT_PROVIDED	14;
CASE001	HGNC:99999903	FAKE3	AD	3	0.0522	-2.899061015	no	0.048693758	-2.972285179	0.366120822	-0.732241644	0.292896658	-0.073224164	no		0	0	0	0	0	0	0.366120822	0.366120822	1	0	0	0	0	0	0	-0.732241644	-0.732241644	1	0.292896658	0.292896658	1	3	0	0	0	0	4		3-30000-G-A	UNCERTAIN_SIGNIFICANCE	NOT_PROVIDED	9
""", 'tables/must_review_rows.tsv': """\
case_id	sample_id	sample_role	call_type	status	gene_id	gene_symbol	locus	measure	values	catalogue_normal_max	catalogue_pathologic_min	inheritance_mode	disease_label	filters	tool	tool_version	source_file	rule_class	rule_score	rule_note	detail
CASE001	FATHER	relative	repeat_expansion	call	HGNC:99999902	FAKE2	FAKE2_SYNTHETIC_REPEAT	REPCN	22;23	30	60	AD	SYNTHETIC-DISEASE-2	PASS	synthetic-caller	synthetic	FATHER_repeat_expansion.vcf	normal_range	0	largest allele 23 within the catalogue's normal maximum 30	
CASE001	MOTHER	relative	repeat_expansion	not_assessed	HGNC:99999902	FAKE2	FAKE2_SYNTHETIC_REPEAT	REPCN	20;24	30	60	AD	SYNTHETIC-DISEASE-2	LowDepth	synthetic-caller	synthetic	MOTHER_repeat_expansion.vcf	not_assessed		Synthetic example: the locus failed the caller's depth filter. The values are what the caller wrote and are not read as a call.	Synthetic example: the locus failed the caller's depth filter. The values are what the caller wrote and are not read as a call.
CASE001	PROBAND	proband	mitochondrial_deletion	nothing_reported											synthetic-caller	synthetic	CASE_sv_ranked_research.vcf.gz	nothing_reported		the caller ran and reported no call	
CASE001	PROBAND	proband	mitochondrial_deletion	measurement				intermediate discordant	3						synthetic-caller	synthetic	PROBAND_mitochondria_deletions.txt	measurement_without_rule		a number the tool writes for every sample; the defaults hold no rule for it	
CASE001	PROBAND	proband	mitochondrial_deletion	measurement				normal	7997						synthetic-caller	synthetic	PROBAND_mitochondria_deletions.txt	measurement_without_rule		a number the tool writes for every sample; the defaults hold no rule for it	
CASE001	PROBAND	proband	mitochondrial_deletion	measurement				ratio ppk	0.375						synthetic-caller	synthetic	PROBAND_mitochondria_deletions.txt	measurement_without_rule		a number the tool writes for every sample; the defaults hold no rule for it	
CASE001	PROBAND	proband	repeat_expansion	call	HGNC:99999902	FAKE2	FAKE2_SYNTHETIC_REPEAT	REPCN	22;71	30	60	AD	SYNTHETIC-DISEASE-2	PASS	synthetic-caller	synthetic	PROBAND_repeat_expansion.vcf	pathological_range	1	largest allele 71 at or above the catalogue's pathological minimum 60	
CASE001	PROBAND	proband	smn1_copy_number	not_assessed											synthetic-caller	synthetic		not_assessed		Synthetic example: the copy-number caller did not run.	Synthetic example: the copy-number caller did not run.
""", 'tables/must_review_statements.tsv': """\
case_id	sample_id	call_type	statement	statuses
CASE001	PROBAND	repeat_expansion	call	call=1
CASE001	PROBAND	smn1_copy_number	not_assessed	not_assessed=1
CASE001	PROBAND	mitochondrial_deletion	nothing_reported	measurement=3;nothing_reported=1
""", 'tables/ranked_genes.tsv': """\
case_id	rank	gene_id	gene_symbol	score	score_logit	best_moi	base	base_logit	base_at_bound	exomiser_rank	d_literature	d_rna	d_expression	total_capped	label	evidence_status	n_gaps	n_gaps_other_modes	counted	covered	zeroed	not_counted	not_assessable	no_support	in_must_review	modes	variant_keys	genmod_rank_score	label_reason
CASE001	1	HGNC:99999901	FAKE1	0.999728159	8.210020526	AD	0.9131	2.352087371	no	1	2.928966577	2.928966577	0.512569151	yes	known_disease_gene	complete	0	0	7	0	2	0	0	1	no	AD	1-12345-A-G	21	Tied to OMIM:999999. Phenotype match: human phenotype score 0.7214 at or above 0.51; PP4 assigned by the base.
CASE001	2	HGNC:99999902	FAKE2	0.4127	-0.352814826	AR	0.4127	-0.352814826	no	2	0	0	0	no	known_gene_new_phenotype	complete	0	0	0	0	0	0	2	6	yes	AR	2-20000-C-T;2-20500-25000-N-<DEL>	14;	Tied to OMIM:999998. No phenotype match: human phenotype score 0 below 0.51 and none of PP4 assigned.
CASE001	3	HGNC:99999903	FAKE3	0.048693758	-2.972285179	AD	0.0522	-2.899061015	no	3	0.366120822	-0.732241644	0.292896658	no	novel_candidate	complete	0	0	3	0	0	0	0	4	no	AD	3-30000-G-A	9	The disease lookup ran and ties no disease of a counted type (DISEASE) to the gene.
CASE001	4	ENSG99999999904	FAKE-CLONE.4	0	-745.440071921	AD	0	-745.440071921	yes	4	0	0	0	no	novel_candidate	complete	0	0	0	0	0	0	2	5	no	AD	4-40000-CT-C		The disease lookup ran and ties no disease of a counted type (DISEASE) to the gene.
"""})
