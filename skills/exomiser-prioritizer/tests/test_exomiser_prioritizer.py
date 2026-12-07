"""The skill end to end: --demo (parse), parse of a given output folder, a run through a fake
Java that stands in for Exomiser, --check, and the refusals."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from inline_snapshot import snapshot

from exo_test_helpers import DEMO_OUT, SKILL_DIR

SCRIPT = SKILL_DIR / "exomiser_prioritizer.py"
DISCLAIMER = "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."


def _run(args, cwd=None, env=None):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True, timeout=300, cwd=cwd, env=env)


def _copy_demo(tmp_path: Path) -> Path:
    folder = tmp_path / "exo"
    shutil.copytree(DEMO_OUT, folder)
    return folder


# ----------------------------------------------------------------------- demo


def test_demo_writes_both_contract_files_report_result_and_bundle(tmp_path, cio, skill):
    out = tmp_path / "out"
    proc = _run(["--demo", "--output", out])
    assert proc.returncode == 0, proc.stderr
    for name in ("base_scores.tsv", "candidates.tsv", "report.md", "result.json", "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (out / name).is_file(), name
    assert cio.validate_file(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR)) == []
    assert cio.validate_file(out / "candidates.tsv", cio.load_schema("candidates", skill.SCHEMA_DIR)) == []
    report = (out / "report.md").read_text(encoding="utf-8")
    assert DISCLAIMER in report
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["n_base_rows"] == 9
    assert result["summary"]["hiphive_sources"] == ["human", "mouse", "fish", "ppi"]
    assert result["summary"]["hiphive_default"] is True
    assert str(tmp_path) not in (out / "report.md").read_text(encoding="utf-8")
    assert str(tmp_path) not in (out / "result.json").read_text(encoding="utf-8")


def test_demo_rows_hold_the_releases_and_their_dates(tmp_path, cio, skill):
    out = tmp_path / "out"
    assert _run(["--demo", "--output", out]).returncode == 0
    rows = cio.read_tsv(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR))
    first = rows[0]
    assert (first["gene_symbol"], first["rank"], first["case_id"]) == ("FAKE1", 1, "DEMO-TRIO")
    assert (first["genome_build"], first["genome_data_release"], first["phenotype_data_release"]) == ("GRCh38", "2512", "2512")
    assert first["phenotype_data_date"] == "2025-11-06" and first["phenotype_data_date_for_release"] == "2512"
    assert first["clinvar_data_date"] == "2025-12-04"
    assert first["hiphive_sources"] == ["human", "mouse", "fish", "ppi"]
    assert first["exomiser_version"] == "15.1.0"


def test_demo_writes_only_under_output(tmp_path):
    before = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts and ".pytest_cache" not in p.parts)
    work = tmp_path / "cwd"
    work.mkdir()
    assert _run(["--demo", "--output", tmp_path / "out"], cwd=work).returncode == 0
    after = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts and ".pytest_cache" not in p.parts)
    assert after == before
    assert list(work.iterdir()) == []


def test_reproducibility_checksums_verify(tmp_path):
    out = tmp_path / "out"
    assert _run(["--demo", "--output", out]).returncode == 0
    proc = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=out, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_the_demo_files_are_the_generators_output(tmp_path):
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "demo" / "make_demo_output.py"), str(tmp_path)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    for path in sorted(DEMO_OUT.iterdir()):
        assert (tmp_path / path.name).read_bytes() == path.read_bytes(), path.name


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("exomiser-prioritizer", tmp_path) == snapshot({'base_scores.tsv': """\
#contract=base-scores/1.0
case_id	rank	gene_id	gene_symbol	ensembl_gene_id	entrez_gene_id	moi	combined_score	pheno_score	variant_score	p_value	human_pheno_score	mouse_pheno_score	fish_pheno_score	ppi_score	hiphive_score	omim_score	disease_lookup	disease_ids	disease_types	variant_keys	acmg_classification	acmg_evidence	clinvar_whitelist	clinvar_variation_id	clinvar_interpretation	clinvar_star_rating	genmod_rank_score	hiphive_sources	exomiser_version	genome_build	genome_data_release	clinvar_data_release	phenotype_data_release	clinvar_data_date	phenotype_data_date	phenotype_data_date_for_release	phenotype_data_date_source
DEMO-TRIO	1	HGNC:99999901	FAKE1	ENSG99999999901	999999901	AD	0.9131402777	0.7214031	1.0	0.0004	0.7214031	0.5532118	0.0	0.5021346	0.7214031	1.0	true	OMIM:999999	DISEASE	1-12345-A-G	LIKELY_PATHOGENIC	PM2_Supporting,PP3_Strong,PP4,PP5	true	999999901	LIKELY_PATHOGENIC	1	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	2	HGNC:99999902	FAKE2	ENSG99999999902	999999902	AR	0.4127335	0.5012345	0.9388112	0.0121	0.0	0.5012345	0.3107654	0.5003001	0.5012345	1.0	true	OMIM:999998;OMIM:999999	DISEASE;SUSCEPTIBILITY	2-20000-C-T;2-20500-25000-N-<DEL>	UNCERTAIN_SIGNIFICANCE;NOT_AVAILABLE	PM2_Supporting,PP3;.	false;false	999999902;.	CONFLICTING_PATHOGENICITY_INTERPRETATIONS;NOT_PROVIDED	1;0	.;.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	3	HGNC:99999903	FAKE3	ENSG99999999903	999999903	AD	0.0522441	0.2511877	0.8644203	0.2048	0.0	0.0	0.0	0.2511877	0.2511877	1.0	true			3-30000-G-A	UNCERTAIN_SIGNIFICANCE	PM2_Supporting	false	.	NOT_PROVIDED	0	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	4	ENSG99999999904	FAKE-CLONE.4	ENSG99999999904		AD	1.3e-07	0.0	0.7026418	0.6412	0.0	0.0	0.0	0.0	0.0	1.0	true			4-40000-CT-C	UNCERTAIN_SIGNIFICANCE	.	false	.	NOT_PROVIDED	0	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	5	HGNC:99999902	FAKE2	ENSG99999999902	999999902	AD	0.0731156	0.5012345	0.8420077	0.1503	0.0	0.5012345	0.3107654	0.5003001	0.5012345	1.0	true	OMIM:999998;OMIM:999999	DISEASE;SUSCEPTIBILITY	2-21000-G-A	UNCERTAIN_SIGNIFICANCE	PM2_Supporting,PP3_Moderate	false	.	NOT_PROVIDED	0	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	6	HGNC:99999905	FAKE5	ENSG99999999905	999999905	XR	0.0389904	0.4411002	0.74	0.2301	0.4411002	0.0	0.0	0.0	0.4411002	1.0	true	OMIM:999998	UNCONFIRMED	X-50000-A-G	UNCERTAIN_SIGNIFICANCE	PM2_Supporting,PP3_Moderate	false	.	NOT_PROVIDED	0	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	7	HGNC:99999906	FAKE6	ENSG99999999906	999999906	AD	0.0101001	0.330125	0.61	0.412	0.0	0.330125	0.0	0.0	0.330125	1.0	true			6-60000-T-C	UNCERTAIN_SIGNIFICANCE	PM2_Supporting	false	.	NOT_PROVIDED	0	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	7	HGNC:99999908	FAKE8	ENSG99999999908	999999908	MT	0.0101001	0.27	0.69	0.412	0.0	0.0	0.27	0.0	0.27	1.0	true			MT-3460-G-A	UNCERTAIN_SIGNIFICANCE	PM2_Supporting	false	999999903	UNCERTAIN_SIGNIFICANCE	1	.	human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
DEMO-TRIO	9	HGNC:99999907	FAKE7	ENSG99999999907	999999907	ANY	0.0	0.0	0.0	1.0	0.0	0.0	0.0	0.0	0.0	1.0	true											human;mouse;fish;ppi	15.1.0	GRCh38	2512	2512	2512	2025-12-04	2025-11-06	2512	Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06.
""", 'candidates.tsv': """\
#contract=candidates/1.0
case_id	gene_id	gene_symbol	ensembl_gene_id	moi	genome_build	variant_key	proband_genotype	consequence	transcript_id	hgvs_c	hgvs_p	rs_id	spliceai_score	spliceai_source
DEMO-TRIO	ENSG99999999904	FAKE-CLONE.4	ENSG99999999904	AD	GRCh38	4-40000-CT-C	0/1	frameshift_truncation	ENST99999999904.1	c.50del	p.(Leu17fs)			
DEMO-TRIO	HGNC:99999901	FAKE1	ENSG99999999901	AD	GRCh38	1-12345-A-G	0/1	missense_variant	ENST99999999901.1	c.100A>G	p.(Lys34Glu)			
DEMO-TRIO	HGNC:99999902	FAKE2	ENSG99999999902	AD	GRCh38	2-21000-G-A	0/1	missense_variant	ENST99999999902.1	c.410G>A	p.(Arg137His)			
DEMO-TRIO	HGNC:99999902	FAKE2	ENSG99999999902	AR	GRCh38	2-20000-C-T	0/1	splice_region_variant	ENST99999999902.1	c.200+5C>T	p.?		0.31	Exomiser 15.1.0, data 2512: variants.tsv ALL_PATH entry SPLICE_AI
DEMO-TRIO	HGNC:99999902	FAKE2	ENSG99999999902	AR	GRCh38	2-20500-25000-N-<DEL>	0/1	exon_loss_variant	ENST99999999902.1					
DEMO-TRIO	HGNC:99999903	FAKE3	ENSG99999999903	AD	GRCh38	3-30000-G-A	0/1	splice_region_variant	ENST99999999903.1	c.300-4G>A	p.?		0.62	Exomiser 15.1.0, data 2512: variants.tsv ALL_PATH entry SPLICE_AI
DEMO-TRIO	HGNC:99999905	FAKE5	ENSG99999999905	XR	GRCh38	X-50000-A-G	1/1	missense_variant	ENST99999999905.1	c.500A>G	p.(Asn167Ser)			
DEMO-TRIO	HGNC:99999906	FAKE6	ENSG99999999906	AD	GRCh38	6-60000-T-C	0/1	missense_variant	ENST99999999906.1	c.600T>C	p.(Leu200Pro)			
DEMO-TRIO	HGNC:99999907	FAKE7	ENSG99999999907	ANY	GRCh38									
DEMO-TRIO	HGNC:99999908	FAKE8	ENSG99999999908	MT	GRCh38	MT-3460-G-A	1/1	missense_variant	ENST99999999908.1	c.154G>A	p.(Ala52Thr)			
""", 'report.md': """\
# Exomiser base ranking (exomiser-prioritizer 0.1.1)

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

## Run

- Mode: demo (bundled synthetic Exomiser output; genes FAKE1 to FAKE8 resolve to nothing)
- Case: DEMO-TRIO; proband PROBAND (sample 2 of 3 in the VCF)
- Exomiser 15.1.0, assembly hg38 (GRCh38), analysis mode from the bundled exome preset
- Data releases: genome 2512, ClinVar 2512 (dated 2025-12-04), phenotype 2512 (dated 2025-11-06)
- hiPHIVE sources: human, mouse, fish, ppi
- Inheritance filter: on; OMIM prioritiser: on
- Exomiser analysed 11 filtered variants in 8 genes
- RS_ID: 0 variants.tsv rows held an identifier that is not dbSNP

## Ranking (9 gene and mode rows)

| Rank | Gene | Mode | Combined | Phenotype | Variant | p | Human | Mouse | Fish | PPI | Diseases | Contributing variants |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1 | FAKE1 | AD | 0.9131 | 0.7214 | 1.0000 | 0.0004 | 0.7214 | 0.5532 | 0.0000 | 0.5021 | OMIM:999999 | 1-12345-A-G |
| 2 | FAKE2 | AR | 0.4127 | 0.5012 | 0.9388 | 0.0121 | 0.0000 | 0.5012 | 0.3108 | 0.5003 | OMIM:999998, OMIM:999999 | 2-20000-C-T, 2-20500-25000-N-<DEL> |
| 3 | FAKE3 | AD | 0.0522 | 0.2512 | 0.8644 | 0.2048 | 0.0000 | 0.0000 | 0.0000 | 0.2512 |  | 3-30000-G-A |
| 4 | FAKE-CLONE.4 | AD | 0.0000 | 0.0000 | 0.7026 | 0.6412 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |  | 4-40000-CT-C |
| 5 | FAKE2 | AD | 0.0731 | 0.5012 | 0.8420 | 0.1503 | 0.0000 | 0.5012 | 0.3108 | 0.5003 | OMIM:999998, OMIM:999999 | 2-21000-G-A |
| 6 | FAKE5 | XR | 0.0390 | 0.4411 | 0.7400 | 0.2301 | 0.4411 | 0.0000 | 0.0000 | 0.0000 | OMIM:999998 | X-50000-A-G |
| 7 | FAKE6 | AD | 0.0101 | 0.3301 | 0.6100 | 0.4120 | 0.0000 | 0.3301 | 0.0000 | 0.0000 |  | 6-60000-T-C |
| 7 | FAKE8 | MT | 0.0101 | 0.2700 | 0.6900 | 0.4120 | 0.0000 | 0.0000 | 0.2700 | 0.0000 |  | MT-3460-G-A |
| 9 | FAKE7 | ANY | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |  |  |

## Shortlist

candidates.tsv holds 10 rows: every mode and contributing variant of the 8 genes in the first 10 places of the ranking (ties kept). It carries no score and no rank; base_scores.tsv keeps every gene Exomiser ranked.

## Warnings

- FAKE7: mode ANY (no inheritance mode applied); its scores are the four decimals of genes.tsv, as the JSON holds no ANY entry

## Known limits

- The exome preset prioritises coding and splice-region variants only: REMM is not installed, so non-coding variants of a genome are filtered out, not scored.
- One VCF per run: structural variants and repeat expansions in other files of the manifest are not analysed here.
- The ranking is Exomiser's; this skill adds no score of its own.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "exomiser-prioritizer",
  "version": "0.1.1",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:dca6029281937885ce9ea1c46e8423b697cd471081fa2973f16b81afd5d96917",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/exomiser-prioritizer/demo/exomiser_output",
      "version": "0.1.1"
    }
  ],
  "summary": {
    "mode": "demo",
    "n_base_rows": 9,
    "n_genes": 8,
    "n_candidate_rows": 10,
    "n_shortlisted_genes": 8,
    "top_genes": [
      "FAKE1",
      "FAKE2",
      "FAKE3",
      "FAKE-CLONE.4",
      "FAKE2",
      "FAKE5",
      "FAKE6",
      "FAKE8",
      "FAKE7"
    ],
    "hiphive_sources": [
      "human",
      "mouse",
      "fish",
      "ppi"
    ],
    "hiphive_default": true,
    "exomiser_version": "15.1.0",
    "genome_build": "GRCh38",
    "rs_id_not_dbsnp": {
      "n_rows": 0,
      "n_dbvar": 0,
      "n_other": 0,
      "by_prefix": {}
    },
    "contracts": {
      "base_scores": "base-scores/1.0",
      "candidates": "candidates/1.0"
    },
    "warnings": [
      "FAKE7: mode ANY (no inheritance mode applied); its scores are the four decimals of genes.tsv, as the JSON holds no ANY entry"
    ]
  },
  "data": {
    "exomiser_output": {
      "prefix": "demo-trio",
      "files": [
        "demo-trio.genes.tsv",
        "demo-trio.jsonl",
        "demo-trio.log",
        "demo-trio.variants.tsv"
      ]
    },
    "releases": {
      "exomiser_version": "15.1.0",
      "genome_build": "GRCh38",
      "genome_data_release": "2512",
      "clinvar_data_release": "2512",
      "phenotype_data_release": "2512",
      "clinvar_data_date": "2025-12-04",
      "phenotype_data_date": "2025-11-06",
      "phenotype_data_date_for_release": "2512",
      "phenotype_data_date_source": "Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06."
    },
    "log": {
      "assembly": "hg38",
      "proband": "PROBAND",
      "proband_index": 2,
      "n_samples": 3,
      "inheritance_filter": true,
      "omim_prioritiser": true,
      "hiphive_flags": {
        "human": true,
        "mouse": true,
        "fish": true,
        "ppi": true
      },
      "analysed_genes": 8,
      "analysed_variants": 11
    },
    "shortlisted_gene_ids": [
      "ENSG99999999904",
      "HGNC:99999901",
      "HGNC:99999902",
      "HGNC:99999903",
      "HGNC:99999905",
      "HGNC:99999906",
      "HGNC:99999907",
      "HGNC:99999908"
    ],
    "settings": {
      "exomiser_version": "15.1.0",
      "data_version": "2512",
      "java_min_major": 21,
      "java_xmx": "12g",
      "required_data_files": {
        "phenotype": [
          "{v}_phenotype/{v}_phenotype.mv.db",
          "{v}_phenotype/hp.obo",
          "{v}_phenotype/rw_string_10.mv"
        ],
        "assembly": [
          "{v}_{a}/{v}_{a}_variants.mv.db",
          "{v}_{a}/{v}_{a}_genome.mv.db",
          "{v}_{a}/{v}_{a}_clinvar.mv.db",
          "{v}_{a}/{v}_{a}_transcripts_ensembl.ser"
        ]
      },
      "release_dates": {
        "phenotype": {
          "2512": {
            "date": "2025-11-06",
            "source": "Entry date of 2512_phenotype/2512_phenotype.mv.db in 2512_phenotype.zip (<TIMESTAMP>), from 'unzip -l' of the archive fetched from data.monarchinitiative.org/exomiser/data/, read 2026-12-06. The phenotype database cannot hold data newer than the day it was written. The archive's folder entry is dated 2025-12-04; the bundled hp.obo says data-version hp/releases/2025-05-06."
          }
        },
        "clinvar": {
          "hg38": {
            "2512": {
              "date": "2025-12-04",
              "source": "Entry date of 2512_hg38/2512_hg38_clinvar.mv.db in 2512_hg38.zip (<TIMESTAMP>), from 'unzip -l', read 2026-12-06."
            }
          },
          "hg19": {
            "2512": {
              "date": "2025-12-04",
              "source": "Entry date of 2512_hg19/2512_hg19_clinvar.mv.db in 2512_hg19.zip (<TIMESTAMP>), from 'unzip -l', read 2026-12-06."
            }
          }
        }
      },
      "analysis": {
        "analysisMode": "PASS_ONLY",
        "inheritanceModes": {
          "AUTOSOMAL_DOMINANT": 0.1,
          "AUTOSOMAL_RECESSIVE_HOM_ALT": 0.1,
          "AUTOSOMAL_RECESSIVE_COMP_HET": 2.0,
          "X_DOMINANT": 0.1,
          "X_RECESSIVE_HOM_ALT": 0.1,
          "X_RECESSIVE_COMP_HET": 2.0,
          "MITOCHONDRIAL": 0.2
        },
        "frequencySources": [
          "UK10K",
          "GNOMAD_E_AFR",
          "GNOMAD_E_AMR",
          "GNOMAD_E_EAS",
          "GNOMAD_E_NFE",
          "GNOMAD_E_SAS",
          "GNOMAD_G_AFR",
          "GNOMAD_G_AMR",
          "GNOMAD_G_EAS",
          "GNOMAD_G_NFE",
          "GNOMAD_G_SAS"
        ],
        "pathogenicitySources": [
          "REVEL",
          "MVP",
          "ALPHA_MISSENSE",
          "SPLICE_AI"
        ],
        "variantEffectFilterRemove": [
          "FIVE_PRIME_UTR_EXON_VARIANT",
          "FIVE_PRIME_UTR_INTRON_VARIANT",
          "THREE_PRIME_UTR_EXON_VARIANT",
          "THREE_PRIME_UTR_INTRON_VARIANT",
          "NON_CODING_TRANSCRIPT_EXON_VARIANT",
          "NON_CODING_TRANSCRIPT_INTRON_VARIANT",
          "CODING_TRANSCRIPT_INTRON_VARIANT",
          "UPSTREAM_GENE_VARIANT",
          "DOWNSTREAM_GENE_VARIANT",
          "INTERGENIC_VARIANT",
          "REGULATORY_REGION_VARIANT"
        ],
        "maxFrequency": 2.0,
        "keepNonPathogenic": true
      },
      "hiphive_run_params": "",
      "variant_class": "snv_indel",
      "vcf_selection": "research",
      "shortlist_top_genes": 10,
      "qc_refuse_status": [
        "fail"
      ],
      "tsv_json_tolerance": 5.0001e-05,
      "spliceai_source": "Exomiser {version}, data {release}: variants.tsv ALL_PATH entry SPLICE_AI",
      "dbvar_id_prefixes": [
        "nsv",
        "esv"
      ],
      "demo_case_id": "DEMO-TRIO"
    }
  }
}\
"""})


# ---------------------------------------------------------------------- parse


def test_parse_of_a_given_output_folder_matches_the_demo(tmp_path, cio, skill):
    folder = _copy_demo(tmp_path)
    out = tmp_path / "out"
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--case-id", "DEMO-TRIO", "--output", out])
    assert proc.returncode == 0, proc.stderr
    demo = tmp_path / "demo"
    assert _run(["--demo", "--output", demo]).returncode == 0
    assert (out / "base_scores.tsv").read_bytes() == (demo / "base_scores.tsv").read_bytes()
    assert (out / "candidates.tsv").read_bytes() == (demo / "candidates.tsv").read_bytes()


def test_dbvar_identifiers_in_rs_id_are_left_out_and_counted(tmp_path, cio, skill):
    """Reproduced live on 2026-12-07: Exomiser 15.1.0 (data 2512, GRCh38) wrote dbVar accessions
    in RS_ID (REAL-00031312.variants.tsv under /data/work/exomiser-l2real-cfb5a88b/runs/cases/:
    19 nsvN, 8 esvN), and the parse stopped on "$.rs_id: 'nsv3281164' does not match
    '^rs[1-9][0-9]*$'". Now rs_id is left empty for them and the run counts them."""
    folder = _copy_demo(tmp_path)
    path = folder / "demo-trio.variants.tsv"
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    put = {"1-12345-A-G_AD": "nsv3281164", "2-20000-C-T_AR": "esv3558241", "3-30000-G-A_AD": "rs121918506", "4-40000-CT-C_AD": "COSV1"}
    out = [lines[0]]
    for line in lines[1:]:
        cells = line.split("\t")
        cells[header.index("RS_ID")] = put.get(cells[header.index("ID")], "")
        out.append("\t".join(cells))
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    res = tmp_path / "out"
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--case-id", "DEMO-TRIO", "--output", res])
    assert proc.returncode == 0, proc.stderr
    schema = cio.load_schema("candidates", skill.SCHEMA_DIR)
    assert cio.validate_file(res / "candidates.tsv", schema) == []
    by = {c["variant_key"]: c["rs_id"] for c in cio.read_tsv(res / "candidates.tsv", schema)}
    assert by["1-12345-A-G"] is None and by["2-20000-C-T"] is None and by["4-40000-CT-C"] is None
    assert by["3-30000-G-A"] == "rs121918506"
    summary = json.loads((res / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["rs_id_not_dbsnp"] == {"n_rows": 3, "n_dbvar": 2, "n_other": 1, "by_prefix": {"COSV": 1, "esv": 1, "nsv": 1}}
    report = (res / "report.md").read_text(encoding="utf-8")
    assert "3 variants.tsv rows" in report and "dbVar" in report and "not dbSNP" in report


def test_the_demo_reports_no_dropped_rs_id(tmp_path):
    out = tmp_path / "out"
    assert _run(["--demo", "--output", out]).returncode == 0
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["rs_id_not_dbsnp"] == {"n_rows": 0, "n_dbvar": 0, "n_other": 0, "by_prefix": {}}
    assert "RS_ID: 0 variants.tsv rows" in (out / "report.md").read_text(encoding="utf-8")


def _edit_log(folder: Path, drop: str | None = None, replace: tuple[str, str] | None = None):
    log = folder / "demo-trio.log"
    text = log.read_text(encoding="utf-8")
    if drop:
        text = "".join(line for line in text.splitlines(keepends=True) if drop not in line)
    if replace:
        text = text.replace(*replace)
    log.write_text(text, encoding="utf-8")


@pytest.mark.parametrize("drop,message", [("HiPhive", "hiPHIVE"), ("InheritanceFilter", "inheritanceFilter"), ("Exomising finished", "did not finish")])
def test_a_run_without_hiphive_or_the_inheritance_filter_or_unfinished_is_refused(tmp_path, drop, message):
    folder = _copy_demo(tmp_path)
    _edit_log(folder, drop=drop)
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", tmp_path / "out"])
    assert proc.returncode == 2
    assert message in proc.stderr
    assert not (tmp_path / "out" / "base_scores.tsv").exists()


def test_another_exomiser_version_is_refused(tmp_path):
    folder = _copy_demo(tmp_path)
    _edit_log(folder, replace=("Starting Main v15.1.0", "Starting Main v14.0.0"))
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "14.0.0" in proc.stderr


def test_a_release_without_a_recorded_date_is_refused(tmp_path):
    folder = _copy_demo(tmp_path)
    _edit_log(folder, replace=("exomiser.phenotype.data-version: 2512", "exomiser.phenotype.data-version: 2602"))
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "2602" in proc.stderr


def test_header_only_tables_from_a_run_that_analysed_variants_are_refused(tmp_path):
    """contracts/README.md: skill 3 'treats a header-only variants.tsv from a VCF that has
    records as a failed run to look into, never as no candidates'."""
    folder = _copy_demo(tmp_path)
    for name in ("demo-trio.genes.tsv", "demo-trio.variants.tsv"):
        path = folder / name
        path.write_text(path.read_text(encoding="utf-8").splitlines(keepends=True)[0], encoding="utf-8")
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "header-only" in proc.stderr


def test_a_non_default_source_set_is_recorded_and_labelled(tmp_path, cio, skill):
    """A run with runParams 'human' (log flags runPpi=false, runMouse=false, runFish=false):
    the sources not run are recorded as not run, not as scores of zero."""
    folder = _copy_demo(tmp_path)
    _edit_log(folder, replace=("runPpi=true, runHuman=true, runMouse=true, runFish=true", "runPpi=false, runHuman=true, runMouse=false, runFish=false"))
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", tmp_path / "out"])
    # The demo's JSON holds mouse, fish and ppi matches, which a human-only run cannot have.
    assert proc.returncode == 2 and "not run" in proc.stderr
    # Make the files agree with a human-only run: strip the other sources from the JSON and genes.tsv.
    lines = []
    for line in (folder / "demo-trio.jsonl").read_text(encoding="utf-8").splitlines():
        g = json.loads(line)
        h = g["priorityResults"]["HIPHIVE_PRIORITY"]
        h.pop("ppiScore", None)
        ev = [e for e in h.get("phenotypeEvidence", []) if e["model"]["organism"] == "HUMAN"]
        if ev:
            h["phenotypeEvidence"] = ev
        else:
            h.pop("phenotypeEvidence", None)
        lines.append(json.dumps(g, separators=(",", ":")))
    (folder / "demo-trio.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    genes = (folder / "demo-trio.genes.tsv").read_text(encoding="utf-8").splitlines()
    header = genes[0].split("\t")
    fixed = [genes[0]]
    for line in genes[1:]:
        cells = line.split("\t")
        for col in ("MOUSE_PHENO_SCORE", "FISH_PHENO_SCORE", "WALKER_SCORE"):
            cells[header.index(col)] = "0.0000"
        fixed.append("\t".join(cells))
    (folder / "demo-trio.genes.tsv").write_text("\n".join(fixed) + "\n", encoding="utf-8")
    out = tmp_path / "out2"
    proc = _run(["--parse", folder, "--prefix", "demo-trio", "--output", out])
    assert proc.returncode == 0, proc.stderr
    rows = cio.read_tsv(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR))
    assert {tuple(r["hiphive_sources"]) for r in rows} == {("human",)}
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["hiphive_default"] is False
    assert "non-default" in (out / "report.md").read_text(encoding="utf-8")


def test_an_existing_output_is_not_overwritten(tmp_path):
    out = tmp_path / "out"
    assert _run(["--demo", "--output", out]).returncode == 0
    proc = _run(["--demo", "--output", out])
    assert proc.returncode == 2 and "already" in proc.stderr


def test_a_config_with_an_unknown_setting_or_bad_run_params_is_refused(tmp_path):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"no_such_setting": 1}), encoding="utf-8")
    assert _run(["--demo", "--config", cfg, "--output", tmp_path / "o1"]).returncode == 2
    cfg.write_text(json.dumps({"hiphive_run_params": "rat"}), encoding="utf-8")
    proc = _run(["--demo", "--config", cfg, "--output", tmp_path / "o2"])
    assert proc.returncode == 2 and "runParams" in proc.stderr


def test_a_smaller_shortlist_keeps_every_base_row(tmp_path, cio, skill):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"shortlist_top_genes": 2}), encoding="utf-8")
    out = tmp_path / "out"
    assert _run(["--demo", "--config", cfg, "--output", out]).returncode == 0
    base = cio.read_tsv(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR))
    cands = cio.read_tsv(out / "candidates.tsv", cio.load_schema("candidates", skill.SCHEMA_DIR))
    assert len(base) == 9
    assert {c["gene_symbol"] for c in cands} == {"FAKE1", "FAKE2"}
    assert {(c["moi"], c["variant_key"]) for c in cands if c["gene_symbol"] == "FAKE2"} == {("AR", "2-20000-C-T"), ("AR", "2-20500-25000-N-<DEL>"), ("AD", "2-21000-G-A")}


# --------------------------------------------------------- run, fake Exomiser

FAKE_JAVA = '''#!{python}
"""Stands in for 'java ... -jar exomiser-cli.jar analyse ...' in tests: records its arguments,
copies the demo output under --output-directory/--output-filename and prints the demo log."""
import json, shutil, sys
from pathlib import Path
args = sys.argv[1:]
if args and args[0] == "-version":
    sys.stderr.write('openjdk version "21.0.13" 2025-10-21\\n')
    sys.exit(0)
record = Path({record!r})
record.write_text(json.dumps(args))
out = Path(args[args.index("--output-directory") + 1])
prefix = args[args.index("--output-filename") + 1]
out.mkdir(parents=True, exist_ok=True)
demo = Path({demo!r})
for suffix in ("genes.tsv", "variants.tsv", "jsonl"):
    shutil.copy(demo / f"demo-trio.{{suffix}}", out / f"{{prefix}}.{{suffix}}")
sys.stdout.write((demo / "demo-trio.log").read_text())
sys.exit({code})
'''

VCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFATHER\tPROBAND\tMOTHER\n"
    "chr1\t12345\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1\t0/0\n"
)


def _fake_env(tmp_path: Path, code: int = 0):
    from exo_test_helpers import fake_install as _fake_install

    home, data, _ = _fake_install(tmp_path)
    record = tmp_path / "java_args.json"
    java = tmp_path / "fakejava"
    java.write_text(FAKE_JAVA.format(python=sys.executable, record=str(record), demo=str(DEMO_OUT), code=code), encoding="utf-8")
    java.chmod(0o755)
    return home, data, java, record


def _case(tmp_path: Path, pp_sex="MALE") -> Path:
    case = tmp_path / "case"
    case.mkdir()
    (case / "calls.vcf").write_text(VCF, encoding="utf-8")
    shutil.copy(SKILL_DIR / "demo" / "family.ped", case / "family.ped")
    pp = {"id": "DEMO-TRIO", "subject": {"id": "PROBAND", "sex": pp_sex},
          "phenotypicFeatures": [{"type": {"id": "HP:0001159", "label": "Syndactyly"}}, {"type": {"id": "HP:0001250", "label": "Seizure"}, "excluded": True}],
          "metaData": {"created": "2026-12-06T00:00:00Z", "createdBy": "test", "resources": [{"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl", "version": "2026-09-01", "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}], "phenopacketSchemaVersion": "2.0"}}
    (case / "phenopacket.json").write_text(json.dumps(pp), encoding="utf-8")
    return case


def test_a_run_writes_the_analysis_and_phenopacket_and_parses_what_exomiser_wrote(tmp_path, cio, skill):
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    out = tmp_path / "out"
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "phenopacket.json", "--case-id", "DEMO-TRIO",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", out])
    assert proc.returncode == 0, proc.stderr
    args = json.loads(record.read_text())
    assert "-Dexomiser.hg38.data-version=2512" in args and args[args.index("--assembly") + 1] == "hg38"
    analysis = (out / "exomiser" / "input" / "analysis.yml").read_text(encoding="utf-8")
    assert "inheritanceFilter" in analysis and "hiPhivePrioritiser" in analysis
    v1 = json.loads((out / "exomiser" / "input" / "phenopacket.v1.json").read_text(encoding="utf-8"))
    assert v1["metaData"]["phenopacketSchemaVersion"] == "1.0"
    assert [f.get("negated", False) for f in v1["phenotypicFeatures"]] == [False, True]
    assert cio.validate_file(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR)) == []
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["phenopacket_given_to_exomiser"] == "1.0"
    assert result["data"]["vcf"]["file"] == "calls.vcf"
    assert (out / "exomiser" / "output" / "DEMO-TRIO.log").is_file()


def test_a_run_from_a_manifest_takes_the_research_snv_file_and_records_the_choice(tmp_path, cio, skill):
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    (case / "calls.clinical.vcf").write_text(VCF, encoding="utf-8")
    manifest = {"contract": "variant-calls/0.9", "case_id": "DEMO-TRIO", "genome_build": "GRCh38", "contig_style": "chr",
                "reference": {"name": "x.fasta", "sha256": None}, "proband_id": "PROBAND",
                "pedigree": {"path": "family.ped", "sha256": cio.sha256_of(case / "family.ped")},
                "files": [
                    {"path": "calls.clinical.vcf", "sha256": cio.sha256_of(case / "calls.clinical.vcf"), "variant_class": "snv_indel", "selection": "clinical",
                     "samples": ["FATHER", "PROBAND", "MOTHER"], "callers": ["synthetic"], "normalised": True, "info_fields": [], "format_fields": []},
                    {"path": "calls.vcf", "sha256": cio.sha256_of(case / "calls.vcf"), "variant_class": "snv_indel", "selection": "research",
                     "samples": ["FATHER", "PROBAND", "MOTHER"], "callers": ["synthetic"], "normalised": True, "info_fields": [], "format_fields": []}],
                "producer": {"skill": "test", "version": "0.0.0"}}
    (case / "variant_calls.json").write_text(json.dumps(manifest), encoding="utf-8")
    out = tmp_path / "out"
    proc = _run(["--input", case, "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", out])
    assert proc.returncode == 0, proc.stderr
    args = json.loads(record.read_text())
    assert args[args.index("--vcf") + 1].endswith("calls.vcf") and not args[args.index("--vcf") + 1].endswith("clinical.vcf")
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["vcf"] == {"file": "calls.vcf", "variant_class": "snv_indel", "selection": "research"}
    assert result["data"]["vcf_not_analysed"] == [{"file": "calls.clinical.vcf", "variant_class": "snv_indel", "selection": "clinical"}]
    rows = cio.read_tsv(out / "base_scores.tsv", cio.load_schema("base-scores", skill.SCHEMA_DIR))
    assert {r["case_id"] for r in rows} == {"DEMO-TRIO"}


def test_a_failed_qc_stops_the_run_before_exomiser(tmp_path):
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    qc = json.loads((SKILL_DIR / "tests" / "fixtures" / "qc_fail.json").read_text(encoding="utf-8"))
    (case / "qc.json").write_text(json.dumps(qc), encoding="utf-8")
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "phenopacket.json", "--qc", case / "qc.json",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "qc" in proc.stderr.lower()
    assert not record.exists()


def test_a_proband_missing_from_the_vcf_or_unaffected_in_the_ped_is_refused(tmp_path):
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    (case / "calls.vcf").write_text(VCF.replace("\tPROBAND\t", "\tCHILD\t"), encoding="utf-8")
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "phenopacket.json",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "PROBAND" in proc.stderr
    (case / "calls.vcf").write_text(VCF, encoding="utf-8")
    (case / "family.ped").write_text((case / "family.ped").read_text().replace("\t1\t2\n", "\t1\t1\n"), encoding="utf-8")
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "phenopacket.json",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", tmp_path / "out2"])
    assert proc.returncode == 2 and "affected" in proc.stderr
    assert not record.exists()


def test_a_multisample_vcf_without_a_ped_is_refused(tmp_path):
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    proc = _run(["--vcf", case / "calls.vcf", "--phenopacket", case / "phenopacket.json",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", tmp_path / "out"])
    assert proc.returncode == 2 and "PED" in proc.stderr


def test_a_failing_exomiser_is_reported_with_its_log(tmp_path):
    home, data, java, record = _fake_env(tmp_path, code=1)
    case = _case(tmp_path)
    out = tmp_path / "out"
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "phenopacket.json",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", out])
    assert proc.returncode == 2 and "exit code 1" in proc.stderr
    assert not (out / "base_scores.tsv").exists()


def test_an_upstream_version_1_phenopacket_is_passed_as_it_is(tmp_path, skill):
    """PLAN.md 5.1: a skill's own validation may feed the wrapped tool its bundled example files
    as they are; the Pfeiffer example's Phenopacket is version 1 YAML."""
    home, data, java, record = _fake_env(tmp_path)
    case = _case(tmp_path)
    (case / "pp1.yml").write_text(
        "id: manuel\nsubject:\n  id: PROBAND\n  sex: MALE\nphenotypicFeatures:\n  - type:\n      id: HP:0001159\n      label: Syndactyly\n"
        "metaData:\n  created: '2019-11-12T13:47:51.948Z'\n  createdBy: julesj\n  phenopacketSchemaVersion: 1.0\n", encoding="utf-8")
    out = tmp_path / "out"
    proc = _run(["--vcf", case / "calls.vcf", "--ped", case / "family.ped", "--phenopacket", case / "pp1.yml",
                 "--exomiser-home", home, "--exomiser-data", data, "--java", java, "--output", out])
    assert proc.returncode == 0, proc.stderr
    args = json.loads(record.read_text())
    assert args[args.index("--sample") + 1].endswith("pp1.yml")
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["phenopacket_given_to_exomiser"] == "1.0 (upstream file, passed as given)"


def test_check_reports_each_item(tmp_path):
    from exo_test_helpers import fake_install as _fake_install

    home, data, java = _fake_install(tmp_path)
    proc = _run(["--check", "--exomiser-home", home, "--exomiser-data", data, "--java", java])
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "PASS" in proc.stdout and "data hg38 2512" in proc.stdout
    shutil.rmtree(data / "2512_hg19")
    proc = _run(["--check", "--exomiser-home", home, "--exomiser-data", data, "--java", java])
    assert proc.returncode == 1 and "FAIL" in proc.stdout
