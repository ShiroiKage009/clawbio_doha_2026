"""Tests that need the repository: the catalog entry, the CLI registry and contracts/.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
none of them (PLAN.md 5.1, "Proof").
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
REPO = SKILL_DIR.parents[1]
CATALOG = SKILL_DIR.parent / "catalog.json"
NAME = "literature-evidence"


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == NAME)


def test_catalog_entry_mirrors_skill_frontmatter():
    fm = _frontmatter()
    entry = _entry()
    assert entry["description"] == fm["description"]
    assert entry["version"] == fm["metadata"]["version"]
    assert entry["tags"] == fm["metadata"]["tags"]
    assert entry["trigger_keywords"] == fm["metadata"]["openclaw"]["trigger_keywords"]
    assert "model" not in fm and "effort" not in fm and "model" not in fm["metadata"] and "effort" not in fm["metadata"]


def test_catalog_shows_the_skill_cli_registered_with_its_demo():
    entry = _entry()
    assert entry["maturity_tier"] == "cli-registered"
    assert entry["cli_alias"] == NAME
    assert entry["demo_command"] == f"python clawbio.py run {NAME} --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS[NAME]
    assert spec["script"] == SKILL_DIR / "literature_evidence.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--hpo-terms", "--gene-facts", "--cutoff", "--exclude-source", "--bundle", "--claims", "--replay-dir", "--config", "--retrieved"} <= spec["allowed_extra_flags"]


def test_clawbio_run_demo_writes_evidence(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", NAME, "--demo", "--output", str(out)], capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "evidence.jsonl").is_file()


def test_schema_copies_are_the_contracts():
    """The skill carries the schema of every contract contracts/index.json says it reads or
    writes, and its contract_io copy, byte for byte."""
    index = json.loads((REPO / "contracts" / "index.json").read_text(encoding="utf-8"))
    mine = sorted(c["name"] for c in index["contracts"] if NAME in c.get("written_by", []) + c.get("read_by", []))
    assert mine == ["candidates", "evidence-row", "gene-facts", "hpo-terms", "phenopacket"]
    assert sorted(p.name[: -len(".schema.json")] for p in (SKILL_DIR / "schemas").glob("*.schema.json")) == mine
    for name in mine:
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "litev_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()


def test_basis_tags_of_the_defaults_are_the_literature_tags_of_the_contract():
    """Every tag evidence-row/1.0 files under a literature line (x-basis-tags) has a cap in
    the defaults under that line, but the ClinVar label and the two status tags, which
    code writes and no claim may carry."""
    schema = json.loads((REPO / "contracts" / "schemas" / "evidence-row.schema.json").read_text(encoding="utf-8"))
    caps = json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8"))["row_caps_for"]["value"]
    contract = {(entry["line"], tag) for tag, entry in schema["x-basis-tags"].items() if entry["line"] in caps}
    written_by_code = {("same_variant", "clinvar_assertion"), ("similar_variants", "similar_variant_in_clinvar"), ("similar_variants", "similar_variant_not_in_clinvar")}
    assert {(line, tag) for line, tags in caps.items() for tag in tags} == contract - written_by_code
    claims_schema = json.loads((SKILL_DIR / "litev_claims.schema.json").read_text(encoding="utf-8"))
    allowed = set(claims_schema["properties"]["claims"]["items"]["properties"]["basis"]["items"]["enum"])
    assert allowed == {tag for _, tag in contract - written_by_code}


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs(NAME, tmp_path) == snapshot({'evidence.jsonl': """\
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.2203214e0360", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["10-121520163-G-C"], "modality": "literature", "line": "same_variant", "basis": ["clinvar_assertion"], "value": 0, "tier": null, "assessable": true, "rationale": "ClinVar Variation 13272 is this allele; its germline classification reads 'Pathogenic'. Recorded for the report; the label is never counted.", "sources": [{"type": "clinvar", "id": "13272", "published": null, "quote": "Pathogenic", "locator": "germline_classification.description", "retrieved": "2026-12-13", "verified": true, "url": "https://www.ncbi.nlm.nih.gov/clinvar/variation/13272/"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.c73058e8421a", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["10-121520163-G-C"], "modality": "literature", "line": "same_variant", "basis": ["published_patient_same_variant"], "value": 0, "tier": null, "assessable": true, "rationale": "Not counted: no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, an rsID by every allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant. The claim was: Deliberately wrong for the demo: the abstract names the protein change only. p.Ser252Trp does not show that the proband carries c.755C>G, so this is no same-variant report.", "sources": [{"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction.", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}, {"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp).", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.cadce646a890", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["10-121520163-G-C"], "modality": "literature", "line": "same_variant", "basis": ["published_patient_same_variant"], "value": 0, "tier": null, "assessable": true, "rationale": "Not counted: the quote is not in the fetched text of pmid:43017432. The claim was: Deliberately wrong for the demo: the quote is not in the fetched text of the article.", "sources": [{"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "This sentence is not in the article; it stands for a quote the reader misremembered.", "locator": "not located", "retrieved": "2026-12-13", "verified": false, "url": "https://europepmc.org/article/MED/43017432"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.d9259ce82e21", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["10-121520163-G-C"], "modality": "literature", "line": "similar_variants", "basis": ["similar_variant_in_clinvar", "variant_cluster"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "A proband of a syndromic craniosynostosis cohort carries the change of the neighbouring residue, p.Pro253Arg: a cluster at residues 252 and 253. Craniosynostosis is shared; the abstract reports no syndactyly for this proband.", "sources": [{"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction.", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}, {"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp).", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.810eb8b82529", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "same_gene_other_patients", "basis": ["other_patient_same_gene"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "Another proband of the cohort carries a different FGFR2 variant, p.Asp336Gly, and has syndromic craniosynostosis. The sources of claim c06 are in this row: the reader gave the same item, 'Ghanaian cohort, proband with p.Asp336Gly'.", "sources": [{"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction.", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}, {"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp).", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}, {"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "These variants affected multiple cranial suture types, including coronal, sagittal, metopic, and lambdoid, and were associated with the clinical diagnoses of Apert and Crouzon syndromes.", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.e87518c92271", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "same_gene_other_patients", "basis": ["other_patient_same_gene"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "A further proband of the same cohort, with p.Cys342Ser: another family than the one of c04, so another item.", "sources": [{"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction.", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}, {"type": "pmid", "id": "43017432", "published": "2026-11-11", "quote": "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp).", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/43017432"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.66ecf1ec898b", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "model_organism", "basis": ["mouse_model"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "Mice heterozygous for the Fgfr2 P253R change have coronal synostosis at birth. One of the patient's two features is reproduced; no syndactyly is reported for the mice.", "sources": [{"type": "pmid", "id": "20175913", "published": "2010-02-22", "quote": "HRCT images revealed similar patterns of calvarial suture fusion in Fgfr2+/P253R and Fgfr2+/S252W mice. Coronal synostosis was present in most P0 mutant mice, whereas these sutures were patent in littermate controls (Figure 2a-d and Table 2).", "locator": "RESULTS, passage 37", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/20175913"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.a58c294c8a2d", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "model_organism", "basis": ["mouse_model"], "value": 0, "tier": null, "assessable": true, "rationale": "Not counted: pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: a review that restates a report takes the date of that report, or null when the review gives none. The claim was: Deliberately incomplete for the demo: the source is a review and the claim does not say which earlier report it restates.", "sources": [{"type": "pmid", "id": "38021759", "published": "2023-10-18", "quote": "In the cultured calvaria of FGFR2+/P253R mice, PD98059, an MEK1 inhibitor, has been observed to lessen coronal suture fusion.", "locator": "INTRO, passage 36", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/38021759"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.e3badccb160c", "case_id": "DEMO001", "gene_id": "HGNC:3689", "gene_symbol": "FGFR2", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "gene_function", "basis": ["direct_function"], "value": 0, "tier": null, "assessable": true, "rationale": "Not counted: the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it; no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has. The claim was: Deliberately incomplete for the demo: a statement about the gene with no feature of the patient matched and no share.", "sources": [{"type": "pmid", "id": "15310757", "published": "2004-08-13", "quote": "These results show that the S252W mutation in the FGFR2 gene enhances the osteoblast phenotype in human osteoblasts", "locator": "ABSTRACT, passage 1", "retrieved": "2026-12-13", "verified": true, "url": "https://europepmc.org/article/MED/15310757"}], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": "claude-fable-5-2", "effort": "high"}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.762ae88c91db", "case_id": "DEMO001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "same_variant", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The candidate names a gene and no variant, so there is no variant to search for.", "sources": [], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}, "not_assessable_reason": "The candidate names no variant."}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.b611eea49743", "case_id": "DEMO001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "similar_variants", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The candidate names a gene and no variant, so there is no variant to search for.", "sources": [], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}, "not_assessable_reason": "The candidate names no variant."}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.1b93ccd49d8a", "case_id": "DEMO001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "same_gene_other_patients", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked).", "sources": [], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.fb0850c1b766", "case_id": "DEMO001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "model_organism", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked).", "sources": [], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "DEMO001.literature-evidence.08811b8cc907", "case_id": "DEMO001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "literature", "line": "gene_function", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked).", "sources": [], "producer": {"skill": "literature-evidence", "version": "0.2.2", "model": null, "effort": null}}
""", 'reading/DEMO001__FAKE5__ANY.txt': """\
# FAKE5 (HGNC:99999905), mode ANY, case DEMO001

Observed HPO terms of the patient: HP:0001159 Syndactyly; HP:0001363 Craniosynostosis

The candidate names no variant.
Search not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked)
Leads found by the searches: 0; fetched below: 0; not fetched (at most 12 per candidate): 0; left out (after the cutoff, excluded or without text): 0

## documents
key | text | passages | characters | passages naming the gene or a searched variant name (marked *) | first line

""", 'report.md': """\
# Literature evidence

literature-evidence 0.2.2. Candidates: candidates.tsv. HPO terms: hpo_terms.tsv. Gene facts: none given. Retrieved 2026-12-13. Literature cutoff: none. Excluded sources: none.

Claims read by claude-fable-5-2 at effort high: 9 claims, 4 counted, 4 scored zero by the checks, 0 not assessable, 1 merged as the same item.

## Evidence by candidate

### FGFR2 (AD)

Variants: 10-121520163-G-C. Documents retrieved: 12. Leads found: 261; not fetched under the limit of 12 publications: 249; left out (after the cutoff, excluded or without text): 0. Services that failed: none. Searches not asked: none.

| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |
|---|---|---|---|---|---|---|---|
| same_variant | label, never counted | - | 0 | clinvar_assertion | clinvar:13272 | unknown | ClinVar Variation 13272 is this allele; its germline classification reads 'Pathogenic'. Recorded for the report; the label is never counted. |
| same_variant | scored zero | - | 0 | published_patient_same_variant | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | Not counted: no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, an rsID by every allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant. The claim was: Deliberately wrong for the demo: the abstract names the protein change only. p.Ser252Trp does not… |
| same_variant | scored zero | - | 0 | published_patient_same_variant | pmid:43017432 | 2026-11-11 | Not counted: the quote is not in the fetched text of pmid:43017432. The claim was: Deliberately wrong for the demo: the quote is not in the fetched text of the article. |
| similar_variants | for | supporting | 0.5 | similar_variant_in_clinvar, variant_cluster | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)." |
| same_gene_other_patients | for | supporting | 0.5 | other_patient_same_gene | pmid:43017432; pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)."; "These variants affected multiple cranial suture types, including coronal, sagittal, metopic, and lambdoid, and were associa… |
| same_gene_other_patients | for | supporting | 0.5 | other_patient_same_gene | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)." |
| model_organism | for | supporting | 0.5 | mouse_model | pmid:20175913 | 2010-02-22 | "HRCT images revealed similar patterns of calvarial suture fusion in Fgfr2+/P253R and Fgfr2+/S252W mice. Coronal synostosis was present in most P0 mutant mice, …" |
| model_organism | scored zero | - | 0 | mouse_model | pmid:38021759 | 2023-10-18 | Not counted: pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: a review that restates a report takes the date of that report, or null when the review gives none. The claim was: Deliberately incomplete for the demo: the source is a review and the claim does not say which earlier report it restates. |
| gene_function | scored zero | - | 0 | direct_function | pmid:15310757 | 2004-08-13 | Not counted: the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it; no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has. The claim was: Deliberately incomplete for the demo: a statement about the gene with no feature of the patient matched and no share. |

### FAKE5 (ANY)

Variants: none. Documents retrieved: 0. Leads found: 0; not fetched under the limit of 12 publications: 0; left out (after the cutoff, excluded or without text): 0. Services that failed: none. Searches not asked: pubtator3 gene_phenotype.

| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |
|---|---|---|---|---|---|---|---|
| same_variant | not assessable | - | 0 | - | - | - | The candidate names no variant. |
| similar_variants | not assessable | - | 0 | - | - | - | The candidate names no variant. |
| same_gene_other_patients | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |
| model_organism | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |
| gene_function | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |

## Searches

| Candidate | Service | Purpose | Status | Hits | Query |
|---|---|---|---|---|---|
| FGFR2 | europepmc | gene_phenotype | ok | 610 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED |
| FGFR2 | europepmc | gene_phenotype | ok | 610 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED [sort: CITED desc] |
| FGFR2 | europepmc | gene_models | ok | 1715 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED |
| FGFR2 | europepmc | gene_models | ok | 1715 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc] |
| FGFR2 | europepmc | gene_function | ok | 2783 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED |
| FGFR2 | europepmc | gene_function | ok | 2783 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc] |
| FGFR2 | pubtator3 | gene_entity | ok | 1 | FGFR2 |
| FGFR2 | pubtator3 | gene_phenotype | ok | 331 | @GENE_FGFR2 AND Syndactyly |
| FGFR2 | pubtator3 | gene_phenotype | ok | 987 | @GENE_FGFR2 AND Craniosynostosis |
| FGFR2 | clinvar | variant_position | ok | 5 | 10[CHR] AND 121520163[CPOS] |
| FGFR2 | clinvar | records | ok | 5 | id=4724910,549484,13280,13279,13272 |
| FGFR2 | europepmc | variant | ok | 493 | "FGFR2" AND ("755C>G" OR "S252W" OR "Ser252Trp" OR "c.755C>G" OR "p.(S252W)" OR "p.(Ser252Trp)" OR "p.S252W" OR "p.Ser252Trp" OR "rs79184941") AND SRC:MED |
| FGFR2 | europepmc | variant | ok | 493 | "FGFR2" AND ("755C>G" OR "S252W" OR "Ser252Trp" OR "c.755C>G" OR "p.(S252W)" OR "p.(Ser252Trp)" OR "p.S252W" OR "p.Ser252Trp" OR "rs79184941") AND SRC:MED [sort: CITED desc] |
| FGFR2 | litvar2 | variant | ok | 1 | rs79184941 |
| FGFR2 | litvar2 | variant_publications | ok | 495 | litvar@rs79184941## |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:7668257 OR ext_id:7719344 OR ext_id:8651276 OR ext_id:8676562 OR ext_id:9002682 OR ext_id:9502772 OR ext_id:9586546 OR ext_id:9677057 OR ext_id:9700203 OR ext_id:9719378 OR ext_id:10067911 OR ext_id:10341409 OR ext_id:10541159 OR ext_id:10739663 OR ext_id:10820409 OR ext_id:10851026 OR ext_id:10910582 OR ext_id:11121055 OR ext_id:11277076 OR ext_id:11315998 OR ext_id:11337381 OR ext_id:11… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:18039182 OR ext_id:18076769 OR ext_id:18215098 OR ext_id:18242159 OR ext_id:18373495 OR ext_id:18407821 OR ext_id:18632557 OR ext_id:18726952 OR ext_id:19047043 OR ext_id:19117954 OR ext_id:19147536 OR ext_id:19186770 OR ext_id:19201948 OR ext_id:19247306 OR ext_id:19389359 OR ext_id:19403560 OR ext_id:19488047 OR ext_id:19581825 OR ext_id:19593369 OR ext_id:19627528 OR ext_id:19755431 OR… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:22171155 OR ext_id:22359510 OR ext_id:22383975 OR ext_id:22438645 OR ext_id:22532473 OR ext_id:22558232 OR ext_id:22563320 OR ext_id:22565872 OR ext_id:22664175 OR ext_id:22673519 OR ext_id:22687409 OR ext_id:22701813 OR ext_id:22872262 OR ext_id:22872267 OR ext_id:22879958 OR ext_id:22881429 OR ext_id:22888282 OR ext_id:22937127 OR ext_id:23154351 OR ext_id:23243591 OR ext_id:23244462 OR… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:24580805 OR ext_id:24632501 OR ext_id:24656465 OR ext_id:24711160 OR ext_id:25003013 OR ext_id:25003957 OR ext_id:25206089 OR ext_id:25206244 OR ext_id:25249557 OR ext_id:25254335 OR ext_id:25326804 OR ext_id:25372287 OR ext_id:25426492 OR ext_id:25433548 OR ext_id:25506526 OR ext_id:25523272 OR ext_id:25679016 OR ext_id:25684228 OR ext_id:25693202 OR ext_id:25742471 OR ext_id:25772309 OR… |
| FGFR2 | europepmc | document_metadata | ok | 14 | (ext_id:33937142 OR ext_id:34667527 OR ext_id:35549993 OR ext_id:35812652 OR ext_id:35885943 OR ext_id:36231091 OR ext_id:36457643 OR ext_id:37165329 OR ext_id:37325554 OR ext_id:38021759 OR ext_id:38409943 OR ext_id:41705932 OR ext_id:42299403 OR ext_id:42547069) AND src:med |
| FAKE5 | europepmc | gene_phenotype | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED |
| FAKE5 | europepmc | gene_phenotype | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED [sort: CITED desc] |
| FAKE5 | europepmc | gene_models | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED |
| FAKE5 | europepmc | gene_models | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc] |
| FAKE5 | europepmc | gene_function | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED |
| FAKE5 | europepmc | gene_function | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc] |
| FAKE5 | pubtator3 | gene_entity | ok | 0 | FAKE5 |
| FAKE5 | pubtator3 | gene_phenotype | not_queried |  | PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked |

## ClinVar status of similar variants

| Similar variant | Status | ClinVar Variation IDs |
|---|---|---|
| FGFR2 p.(Pro253Arg)  | in_clinvar | 13273 |

## How a claim is graded

A claim counts only when every source is a document of the candidate in the bundle and its quote is found character for character in that document's fetched text. The tier is the lower of the proposed tier and the cap below; a claim that fails a check is written with value 0 and the reason. A same-variant claim needs a quote that spells the coding change (c. notation) of the candidate's allele, with the gene named in the passage the quote stands in. The change must stand whole in that passage: a quote that holds it only as part of a longer position or allele (100A>G out of c.2100A>G or c.88+100A>G) shows another variant. A claim without a share scores zero. Claims the reader files under one item are one row with all their sources; different items are different rows.

| Line | Kind | Cap for one item |
|---|---|---|
| same_variant | published_patient_same_variant | moderate |
| same_variant | functional_assay_same_variant | moderate |
| similar_variants | same_amino_acid_change | moderate |
| similar_variants | same_residue_variant | moderate |
| similar_variants | same_splice_site_variant | moderate |
| similar_variants | variant_cluster | supporting |
| similar_variants | same_domain_variant | supporting |
| similar_variants | paralogue_equivalent_variant | supporting |
| same_gene_other_patients | other_patient_same_gene | supporting |
| model_organism | mouse_model | moderate |
| model_organism | zebrafish_model | moderate |
| model_organism | other_model_organism | moderate |
| model_organism | rescue_experiment | moderate |
| model_organism | cell_model | supporting |
| gene_function | direct_function | supporting |
| gene_function | direct_interaction | supporting |
| gene_function | interactome_proximity | supporting |

Cap against: {"same_variant": {"functional_assay_same_variant": "supporting"}} (every other line: none). Source: PLAN.md 7.2, column 'Cap for', read for one item alone. Line 1: 'Moderate; strong with two independent lines' (one row is one item, so moderate; two rows are combined by the integrator). Line 2: 'Moderate; supporting for the same domain, cluster or paralogue-equivalent position'. Line 3: 'Moderate with two unrelated families; supporting with one' (one row is one family). Line 4: 'Moderate; supporting for a partial match or a cell-level model only'. Line 5: 'Supporting'. contracts/README.md, 'Tiers': the tier on a row is the producer's grade of that item alone

A model row is moderate only with at least 2 matched features of the patient or a rescue experiment; otherwise supporting. The ClinVar label is recorded with value 0 and never counted. No point value of any published scoring scheme is used: tiers are ordered names, and the integrator gives them weights. Of several claims about one item, the one whose row would add most by the plan's tier table (PLAN.md 7.1: ln of the tier's odds times the value) gives the row its tier and value.

## Limits of this run

- The quote check shows that the words are in the source. It cannot show that the source means what the claim says; the rationale and the quote are there to be read.
- Which claims are one family or one model (the item), whether a published patient is unrelated to this patient, which features a text reports and the date of a report a review restates are the reader's statements. No code checks them. That the documents were read is the reader's statement as well: a line counts as read when the claims file lists it.
- A paper that writes the variant only by its protein change, an rsID or an older numbering gives no same-variant row, also when it is the report of this very variant.
- Only the given gene symbol is searched in Europe PMC; PubTator3 is asked for the gene as an entity. Preprints are not searched.
- LitVar2 files publications under an rsID, which can cover several alleles; its lists are leads. The names taken from the exact ClinVar record are search names and never evidence.
- ClinVar is read as it is on the day of the run, also under a literature cutoff: the record of the allele when the bundle is made, the status of a similar variant when the claims are graded, which can be a later day. A source without a date is left out under a cutoff.
- At most 12 publications are fetched per candidate; "nothing found" speaks for those documents only, and each such row says how many leads were not fetched.
- The patient's excluded HPO terms are not sent to any service, are not in the bundle and are not shown to the reader; they raise, lower or remove no row.

## Settings without a published source (project priors)

`clinvar_esearch_retmax`, `clinvar_esummary_batch`, `clinvar_names_as_search_names`, `clinvar_plp_descriptions`, `clinvar_record_url_template`, `epmc_metadata_batch`, `epmc_page_size`, `europepmc_gene_fields`, `europepmc_range_start`, `europepmc_sorts`, `function_terms`, `lead_ranking_keys`, `line_searches`, `line_services`, `litvar_max_pmids`, `min_interval_seconds`, `model_terms`, `moderate_similar_kinds_need_names`, `passage_sections_skipped`, `phenotype_min_features`, `publication_only_tags`, `pubmed_record_url_template`, `pubtator_autocomplete_limit`, `pubtator_search_max_labels`, `pubtator_search_page`, `quote_min_chars`, `retries`, `retry_wait_seconds`, `review_pub_types`, `timeout_seconds`, `user_agent`, `variant_named_tags`. Each is explained in `litev_defaults.json`.

Settings overridden for this run: `max_documents_per_candidate` = 12.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "literature-evidence",
  "version": "0.2.2",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:0c0c43245087f0bb26d26386e4e6a3af599ff9f92f88f54ed19360db4edae3dc",
  "datasets": [
    {
      "namespace": "https://eutils.ncbi.nlm.nih.gov",
      "name": "entrez/eutils db=clinvar",
      "version": "2026-12-13"
    },
    {
      "namespace": "https://www.ebi.ac.uk",
      "name": "europepmc/webservices/rest",
      "version": "2026-12-13"
    },
    {
      "namespace": "https://www.ncbi.nlm.nih.gov",
      "name": "research/litvar2-api",
      "version": "2026-12-13"
    },
    {
      "namespace": "https://www.ncbi.nlm.nih.gov",
      "name": "research/pubtator3-api",
      "version": "2026-12-13"
    }
  ],
  "summary": {
    "n_candidates": 2,
    "n_documents": 13,
    "n_rows": 14,
    "rows": {
      "for": 4,
      "against": 0,
      "nothing_found": 3,
      "scored_zero": 4,
      "clinvar_label": 1,
      "not_assessable": 2
    },
    "claims": {
      "counted": 4,
      "zero": 4,
      "not_assessable": 0,
      "duplicate": 1
    },
    "claims_read": true,
    "failed_services": [],
    "searches_not_asked": 1,
    "leads": {
      "found": 261,
      "not_fetched": 249,
      "left_out": 0
    },
    "n_excluded_terms_not_shown": 0,
    "cutoff": null,
    "bundle_sha256": "9c083bfe85e7eb37f7168f8bdfd29e15f4ae3dba7eb706f084e455ba552575bd",
    "contracts": {
      "candidates": "candidates/1.0",
      "hpo-terms": "hpo-terms/1.0",
      "gene-facts": "gene-facts/1.0",
      "phenopacket": "phenopacket/1.0",
      "evidence-row": "evidence-row/1.0"
    }
  },
  "data": {
    "inputs": {
      "candidates": "candidates.tsv",
      "hpo_terms": "hpo_terms.tsv",
      "gene_facts": null
    },
    "retrieved": "2026-12-13",
    "excluded_sources": [],
    "overridden_settings": {
      "max_documents_per_candidate": 12
    },
    "reading_files": [
      "DEMO001__FGFR2__AD.txt",
      "DEMO001__FAKE5__ANY.txt"
    ],
    "claims_producer": {
      "model": "claude-fable-5-2",
      "effort": "high"
    },
    "decisions": [
      {
        "claim_id": "c01",
        "gene_symbol": "FGFR2",
        "line": "same_variant",
        "item": "Ghanaian cohort, proband with p.Ser252Trp",
        "outcome": "zero",
        "proposed_tier": "moderate",
        "tier": null,
        "value": 0,
        "reasons": [
          "no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, an rsID by every allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant"
        ],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.c73058e8421a"
      },
      {
        "claim_id": "c02",
        "gene_symbol": "FGFR2",
        "line": "same_variant",
        "item": "Ghanaian cohort, a second proband",
        "outcome": "zero",
        "proposed_tier": "moderate",
        "tier": null,
        "value": 0,
        "reasons": [
          "the quote is not in the fetched text of pmid:43017432"
        ],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.cadce646a890"
      },
      {
        "claim_id": "c03",
        "gene_symbol": "FGFR2",
        "line": "similar_variants",
        "item": "Ghanaian cohort, proband with p.Pro253Arg",
        "outcome": "counted",
        "proposed_tier": "moderate",
        "tier": "supporting",
        "value": 0.5,
        "reasons": [],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.d9259ce82e21"
      },
      {
        "claim_id": "c04",
        "gene_symbol": "FGFR2",
        "line": "same_gene_other_patients",
        "item": "Ghanaian cohort, proband with p.Asp336Gly",
        "outcome": "counted",
        "proposed_tier": "moderate",
        "tier": "supporting",
        "value": 0.5,
        "reasons": [],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.810eb8b82529"
      },
      {
        "claim_id": "c05",
        "gene_symbol": "FGFR2",
        "line": "same_gene_other_patients",
        "item": "Ghanaian cohort, proband with p.Cys342Ser",
        "outcome": "counted",
        "proposed_tier": "supporting",
        "tier": "supporting",
        "value": 0.5,
        "reasons": [],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.e87518c92271"
      },
      {
        "claim_id": "c06",
        "gene_symbol": "FGFR2",
        "line": "same_gene_other_patients",
        "item": "Ghanaian cohort, proband with p.asp336gly",
        "outcome": "duplicate",
        "proposed_tier": "supporting",
        "tier": null,
        "value": 0,
        "reasons": [
          "the same item as claim c04: the reader gives both the item 'Ghanaian cohort, proband with p.Asp336Gly'; its sources are in that claim's row"
        ],
        "duplicate_of": "c04",
        "evidence_id": "DEMO001.literature-evidence.810eb8b82529"
      },
      {
        "claim_id": "c07",
        "gene_symbol": "FGFR2",
        "line": "model_organism",
        "item": "Fgfr2+/P253R inbred mouse",
        "outcome": "counted",
        "proposed_tier": "moderate",
        "tier": "supporting",
        "value": 0.5,
        "reasons": [],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.66ecf1ec898b"
      },
      {
        "claim_id": "c08",
        "gene_symbol": "FGFR2",
        "line": "model_organism",
        "item": "Fgfr2+/P253R inbred mouse",
        "outcome": "zero",
        "proposed_tier": "supporting",
        "tier": null,
        "value": 0,
        "reasons": [
          "pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: a review that restates a report takes the date of that report, or null when the review gives none"
        ],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.a58c294c8a2d"
      },
      {
        "claim_id": "c09",
        "gene_symbol": "FGFR2",
        "line": "gene_function",
        "item": "FGFR2 S252W in human osteoblasts",
        "outcome": "zero",
        "proposed_tier": "supporting",
        "tier": null,
        "value": 0,
        "reasons": [
          "the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it",
          "no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has"
        ],
        "duplicate_of": null,
        "evidence_id": "DEMO001.literature-evidence.e3badccb160c"
      }
    ],
    "similar_variants": {
      "FGFR2|p.(Pro253Arg)|": {
        "status": "in_clinvar",
        "variation_ids": [
          "13273"
        ],
        "detail": null
      }
    },
    "recordings_used": 41
  }
}\
""", 'tables/claims.tsv': """\
claim_id	gene_symbol	line	item	outcome	proposed_tier	tier	value	duplicate_of	evidence_id	reasons
c01	FGFR2	same_variant	Ghanaian cohort, proband with p.Ser252Trp	zero	moderate		0		DEMO001.literature-evidence.c73058e8421a	no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, an rsID by every allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant
c02	FGFR2	same_variant	Ghanaian cohort, a second proband	zero	moderate		0		DEMO001.literature-evidence.cadce646a890	the quote is not in the fetched text of pmid:43017432
c03	FGFR2	similar_variants	Ghanaian cohort, proband with p.Pro253Arg	counted	moderate	supporting	0.5		DEMO001.literature-evidence.d9259ce82e21	
c04	FGFR2	same_gene_other_patients	Ghanaian cohort, proband with p.Asp336Gly	counted	moderate	supporting	0.5		DEMO001.literature-evidence.810eb8b82529	
c05	FGFR2	same_gene_other_patients	Ghanaian cohort, proband with p.Cys342Ser	counted	supporting	supporting	0.5		DEMO001.literature-evidence.e87518c92271	
c06	FGFR2	same_gene_other_patients	Ghanaian cohort, proband with p.asp336gly	duplicate	supporting		0	c04	DEMO001.literature-evidence.810eb8b82529	the same item as claim c04: the reader gives both the item 'Ghanaian cohort, proband with p.Asp336Gly'; its sources are in that claim's row
c07	FGFR2	model_organism	Fgfr2+/P253R inbred mouse	counted	moderate	supporting	0.5		DEMO001.literature-evidence.66ecf1ec898b	
c08	FGFR2	model_organism	Fgfr2+/P253R inbred mouse	zero	supporting		0		DEMO001.literature-evidence.a58c294c8a2d	pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: a review that restates a report takes the date of that report, or null when the review gives none
c09	FGFR2	gene_function	FGFR2 S252W in human osteoblasts	zero	supporting		0		DEMO001.literature-evidence.e3badccb160c	the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it | no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has
""", 'tables/documents.tsv': """\
document	type	published	published_basis	text	licence	n_passages	found_by	title
clinvar:13272	clinvar			record		4		NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp)
pmid:15310757	pmid	2004-08-13	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:variant	A soluble form of fibroblast growth factor receptor 2 (FGFR2) with S252W mutation acts as an efficient inhibitor for the enhanced osteoblastic differentiation caused by FGFR2 activation in Apert syndrome.
pmid:20175913	pmid	2010-02-22	Europe PMC firstPublicationDate	full_text	cc by	80	FGFR2:variant	Activation of p38 MAPK pathway in the skull abnormalities of Apert syndrome Fgfr2(+P253R) mice.
pmid:23593218	pmid	2013-04-04	Europe PMC firstPublicationDate	full_text	cc by	64	FGFR2:variant	Novel molecular pathways elicited by mutant FGFR2 may account for brain abnormalities in Apert syndrome.
pmid:24580805	pmid	2014-02-28	Europe PMC firstPublicationDate	full_text	cc by	72	FGFR2:variant	Craniofacial divergence by distinct prenatal growth patterns in Fgfr2 mutant mice.
pmid:35885943	pmid	2022-06-27	Europe PMC firstPublicationDate	full_text	cc by	43	FGFR2:gene_phenotype	Mother and Daughter Carrying of the Same Pathogenic Variant in FGFR2 with Discordant Phenotype.
pmid:38021759	pmid	2023-10-18	Europe PMC firstPublicationDate	full_text	cc by	39	FGFR2:gene_phenotype	Unraveling the Complexity of Apert Syndrome: Genetics, Clinical Insights, and Future Frontiers.
pmid:41268110	pmid	2025-11-05	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:gene_phenotype	From FGFR2 mutations to precision management: a review of prenatal diagnosis and multidisciplinary interventions in apert syndrome.
pmid:42480814	pmid	2026-07-21	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:gene_models;FGFR2:gene_function	FGFR2 fusion-driven cholangiocarcinoma is characterized by a distinct neutrophil-enriched tumor microenvironment in a syngeneic murine model.
pmid:42757257	pmid	2026-09-03	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:gene_models;FGFR2:gene_function	Prenatal stress selectively enhances locomotor hyperactivity in male mice with embryonic loss of Fgfr2 .
pmid:42836417	pmid	2026-10-06	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:gene_phenotype;FGFR2:gene_models	Biomechanical strain patterns in Meckel's cartilage underlie mandibular variation in FGFR2 mouse models.
pmid:43017432	pmid	2026-11-11	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:variant;FGFR2:gene_phenotype;FGFR2:gene_function	Spectrum of FGFR2 Mutations and Plausible Phenotypic Modifiers Contributing to the Etiology of Syndromic Craniosynostosis in Sub-Saharan Africans.
pmid:43082702	pmid	2026-11-10	Europe PMC firstPublicationDate	abstract	cc by	2	FGFR2:gene_models;FGFR2:gene_function	DIAPH3 Loss Enhances Chemoresistance in MGMT-Methylated Glioblastoma Cells Through FGFR2 Upregulation.
""", 'tables/lookups.tsv': '''\
case_id	gene_symbol	moi	service	purpose	variant_key	status	n_hits	query	detail
DEMO001	FGFR2	AD	europepmc	gene_phenotype		ok	610	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (""Syndactyly"" OR ""Craniosynostosis"") AND SRC:MED"	
DEMO001	FGFR2	AD	europepmc	gene_phenotype		ok	610	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (""Syndactyly"" OR ""Craniosynostosis"") AND SRC:MED [sort: CITED desc]"	
DEMO001	FGFR2	AD	europepmc	gene_models		ok	1715	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED"	
DEMO001	FGFR2	AD	europepmc	gene_models		ok	1715	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc]"	
DEMO001	FGFR2	AD	europepmc	gene_function		ok	2783	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED"	
DEMO001	FGFR2	AD	europepmc	gene_function		ok	2783	"(TITLE:""FGFR2"" OR ABSTRACT:""FGFR2"") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc]"	
DEMO001	FGFR2	AD	pubtator3	gene_entity		ok	1	FGFR2	
DEMO001	FGFR2	AD	pubtator3	gene_phenotype		ok	331	@GENE_FGFR2 AND Syndactyly	
DEMO001	FGFR2	AD	pubtator3	gene_phenotype		ok	987	@GENE_FGFR2 AND Craniosynostosis	
DEMO001	FGFR2	AD	clinvar	variant_position	10-121520163-G-C	ok	5	10[CHR] AND 121520163[CPOS]	
DEMO001	FGFR2	AD	clinvar	records	10-121520163-G-C	ok	5	id=4724910,549484,13280,13279,13272	
DEMO001	FGFR2	AD	europepmc	variant	10-121520163-G-C	ok	493	"""FGFR2"" AND (""755C>G"" OR ""S252W"" OR ""Ser252Trp"" OR ""c.755C>G"" OR ""p.(S252W)"" OR ""p.(Ser252Trp)"" OR ""p.S252W"" OR ""p.Ser252Trp"" OR ""rs79184941"") AND SRC:MED"	
DEMO001	FGFR2	AD	europepmc	variant	10-121520163-G-C	ok	493	"""FGFR2"" AND (""755C>G"" OR ""S252W"" OR ""Ser252Trp"" OR ""c.755C>G"" OR ""p.(S252W)"" OR ""p.(Ser252Trp)"" OR ""p.S252W"" OR ""p.Ser252Trp"" OR ""rs79184941"") AND SRC:MED [sort: CITED desc]"	
DEMO001	FGFR2	AD	litvar2	variant	10-121520163-G-C	ok	1	rs79184941	
DEMO001	FGFR2	AD	litvar2	variant_publications	10-121520163-G-C	ok	495	litvar@rs79184941##	
DEMO001	FGFR2	AD	europepmc	document_metadata		ok	50	(ext_id:7668257 OR ext_id:7719344 OR ext_id:8651276 OR ext_id:8676562 OR ext_id:9002682 OR ext_id:9502772 OR ext_id:9586546 OR ext_id:9677057 OR ext_id:9700203 OR ext_id:9719378 OR ext_id:10067911 OR ext_id:10341409 OR ext_id:10541159 OR ext_id:10739663 OR ext_id:10820409 OR ext_id:10851026 OR ext_id:10910582 OR ext_id:11121055 OR ext_id:11277076 OR ext_id:11315998 OR ext_id:11337381 OR ext_id:11341328 OR ext_id:11390973 OR ext_id:11596961 OR ext_id:11711827 OR ext_id:12019011 OR ext_id:12357470 OR ext_id:12544231 OR ext_id:13130264 OR ext_id:14499350 OR ext_id:15041782 OR ext_id:15190072 OR ext_id:15282208 OR ext_id:15310757 OR ext_id:15781477 OR ext_id:15840724 OR ext_id:15975938 OR ext_id:16313680 OR ext_id:16373332 OR ext_id:16381868 OR ext_id:16440883 OR ext_id:16906598 OR ext_id:16951439 OR ext_id:17189145 OR ext_id:17251833 OR ext_id:17357067 OR ext_id:17525745 OR ext_id:17622301 OR ext_id:17694057 OR ext_id:17760502) AND src:med	
DEMO001	FGFR2	AD	europepmc	document_metadata		ok	50	(ext_id:18039182 OR ext_id:18076769 OR ext_id:18215098 OR ext_id:18242159 OR ext_id:18373495 OR ext_id:18407821 OR ext_id:18632557 OR ext_id:18726952 OR ext_id:19047043 OR ext_id:19117954 OR ext_id:19147536 OR ext_id:19186770 OR ext_id:19201948 OR ext_id:19247306 OR ext_id:19389359 OR ext_id:19403560 OR ext_id:19488047 OR ext_id:19581825 OR ext_id:19593369 OR ext_id:19627528 OR ext_id:19755431 OR ext_id:19855393 OR ext_id:19924296 OR ext_id:20077479 OR ext_id:20106510 OR ext_id:20108486 OR ext_id:20175913 OR ext_id:20489730 OR ext_id:20507906 OR ext_id:20643727 OR ext_id:20670946 OR ext_id:20842696 OR ext_id:21154333 OR ext_id:21189955 OR ext_id:21268044 OR ext_id:21285871 OR ext_id:21367659 OR ext_id:21533266 OR ext_id:21538817 OR ext_id:21725289 OR ext_id:21727090 OR ext_id:21748247 OR ext_id:21840295 OR ext_id:21919107 OR ext_id:21943124 OR ext_id:21998814 OR ext_id:22028906 OR ext_id:22048896 OR ext_id:22053191 OR ext_id:22105374) AND src:med	
DEMO001	FGFR2	AD	europepmc	document_metadata		ok	50	(ext_id:22171155 OR ext_id:22359510 OR ext_id:22383975 OR ext_id:22438645 OR ext_id:22532473 OR ext_id:22558232 OR ext_id:22563320 OR ext_id:22565872 OR ext_id:22664175 OR ext_id:22673519 OR ext_id:22687409 OR ext_id:22701813 OR ext_id:22872262 OR ext_id:22872267 OR ext_id:22879958 OR ext_id:22881429 OR ext_id:22888282 OR ext_id:22937127 OR ext_id:23154351 OR ext_id:23243591 OR ext_id:23244462 OR ext_id:23281127 OR ext_id:23300780 OR ext_id:23358860 OR ext_id:23378035 OR ext_id:23420874 OR ext_id:23443805 OR ext_id:23495007 OR ext_id:23495236 OR ext_id:23519026 OR ext_id:23525521 OR ext_id:23546041 OR ext_id:23593218 OR ext_id:23732477 OR ext_id:23740942 OR ext_id:23762837 OR ext_id:23819521 OR ext_id:23888253 OR ext_id:23900974 OR ext_id:24192036 OR ext_id:24213504 OR ext_id:24250097 OR ext_id:24259495 OR ext_id:24486773 OR ext_id:24489893 OR ext_id:24497711 OR ext_id:24504751 OR ext_id:24508317 OR ext_id:24509233 OR ext_id:24578066) AND src:med	
DEMO001	FGFR2	AD	europepmc	document_metadata		ok	50	(ext_id:24580805 OR ext_id:24632501 OR ext_id:24656465 OR ext_id:24711160 OR ext_id:25003013 OR ext_id:25003957 OR ext_id:25206089 OR ext_id:25206244 OR ext_id:25249557 OR ext_id:25254335 OR ext_id:25326804 OR ext_id:25372287 OR ext_id:25426492 OR ext_id:25433548 OR ext_id:25506526 OR ext_id:25523272 OR ext_id:25679016 OR ext_id:25684228 OR ext_id:25693202 OR ext_id:25742471 OR ext_id:25772309 OR ext_id:25794154 OR ext_id:25867380 OR ext_id:25873956 OR ext_id:25925381 OR ext_id:25986173 OR ext_id:25987937 OR ext_id:26009992 OR ext_id:26110843 OR ext_id:26167768 OR ext_id:26220993 OR ext_id:26224133 OR ext_id:26273516 OR ext_id:26296973 OR ext_id:26351052 OR ext_id:26355968 OR ext_id:26380986 OR ext_id:26436102 OR ext_id:26527317 OR ext_id:26557159 OR ext_id:26562615 OR ext_id:26574622 OR ext_id:26589935 OR ext_id:26600631 OR ext_id:26613250 OR ext_id:26689913 OR ext_id:26806567 OR ext_id:26934580 OR ext_id:26975491 OR ext_id:26986070) AND src:med	
DEMO001	FGFR2	AD	europepmc	document_metadata		ok	14	(ext_id:33937142 OR ext_id:34667527 OR ext_id:35549993 OR ext_id:35812652 OR ext_id:35885943 OR ext_id:36231091 OR ext_id:36457643 OR ext_id:37165329 OR ext_id:37325554 OR ext_id:38021759 OR ext_id:38409943 OR ext_id:41705932 OR ext_id:42299403 OR ext_id:42547069) AND src:med	
DEMO001	FAKE5	ANY	europepmc	gene_phenotype		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (""Syndactyly"" OR ""Craniosynostosis"") AND SRC:MED"	
DEMO001	FAKE5	ANY	europepmc	gene_phenotype		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (""Syndactyly"" OR ""Craniosynostosis"") AND SRC:MED [sort: CITED desc]"	
DEMO001	FAKE5	ANY	europepmc	gene_models		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED"	
DEMO001	FAKE5	ANY	europepmc	gene_models		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc]"	
DEMO001	FAKE5	ANY	europepmc	gene_function		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED"	
DEMO001	FAKE5	ANY	europepmc	gene_function		ok	0	"(TITLE:""FAKE5"" OR ABSTRACT:""FAKE5"") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc]"	
DEMO001	FAKE5	ANY	pubtator3	gene_entity		ok	0	FAKE5	
DEMO001	FAKE5	ANY	pubtator3	gene_phenotype		not_queried			PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked
'''})
