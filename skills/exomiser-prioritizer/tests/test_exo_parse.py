"""Parsers of Exomiser 15.1.0 output (exo_parse.py): the log, genes.tsv, variants.tsv and the
JSON lines file, and the rows of base_scores.tsv and candidates.tsv built from them."""

from __future__ import annotations

import math
import random
from pathlib import Path

import pytest
from hypothesis import assume, example, given, settings
from hypothesis import strategies as st

from exo_test_helpers import DEMO_OUT, FIXTURES

LOG_HIPHIVE = "2026-12-06T00:58:35.199+03:00  INFO 33970 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running Prioritiser: HiPhivePriority{{options=HiPhiveOptions{{diseaseId='', candidateGeneSymbol='', isBenchmarkingEnabled=false, runPpi={ppi}, runHuman={human}, runMouse={mouse}, runFish={fish}}}}}"


def _demo_log(parse):
    return parse.parse_log((DEMO_OUT / "demo-trio.log").read_text(encoding="utf-8"))


# ------------------------------------------------------------------- the log


def test_log_gives_version_assembly_releases_proband_and_steps(parse):
    log = _demo_log(parse)
    assert log["exomiser_version"] == "15.1.0"
    assert log["assembly"] == "hg38"
    assert log["genome_data_release"] == "2512"
    assert log["clinvar_data_release"] == "2512"
    assert log["phenotype_data_release"] == "2512"
    assert log["proband"] == "PROBAND"
    assert log["proband_index"] == 2
    assert log["n_samples"] == 3
    assert log["inheritance_filter"] is True
    assert log["omim_prioritiser"] is True
    assert log["hiphive_flags"] == {"human": True, "mouse": True, "fish": True, "ppi": True}
    assert log["analysed_variants"] == 11
    assert log["finished"] is True


def test_log_lines_from_the_real_pfeiffer_run_are_read(parse):
    """Lines copied verbatim from the log of the step 0.5 smoke run (Exomiser 15.1.0, data
    2512, Pfeiffer example, /data/runs/smoke-exomiser/pfeiffer.log, 2026-12-06)."""
    text = "\n".join([
        "2026-12-06T00:56:00.479+03:00  INFO 33970 --- [           main] o.monarchinitiative.exomiser.cli.Main    : Starting Main v15.1.0 using Java 21.0.13.1 with PID 33970 (/x/exomiser-cli-15.1.0.jar started by bio in /x)",
        "2026-12-06T00:57:06.719+03:00  INFO 33970 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg19.data-version: 2512",
        "2026-12-06T00:57:06.719+03:00  INFO 33970 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg19.clinvar-data-version: 2512",
        "2026-12-06T00:57:06.719+03:00  INFO 33970 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg38.data-version: 2512",
        "2026-12-06T00:57:06.720+03:00  INFO 33970 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg38.clinvar-data-version: 2512",
        "2026-12-06T00:57:06.720+03:00  INFO 33970 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.phenotype.data-version: 2512",
        "2026-12-06T00:57:07.624+03:00  INFO 33970 --- [           main] o.m.exomiser.core.Exomiser               : Running analysis using hg19 assembly with mode: PASS_ONLY",
        "2026-12-06T00:57:07.879+03:00  INFO 33970 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running analysis for proband manuel (sample 1 in VCF) from samples: [manuel]. Using coordinates for genome assembly hg19.",
        "2026-12-06T00:58:30.181+03:00  INFO 33970 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running GeneFilter: InheritanceFilter{compatibleModes=[AUTOSOMAL_DOMINANT, AUTOSOMAL_RECESSIVE, X_RECESSIVE, X_DOMINANT, MITOCHONDRIAL]}",
        "2026-12-06T00:58:30.238+03:00  INFO 33970 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running Prioritiser: OmimPrioritiser{}",
        LOG_HIPHIVE.format(ppi="true", human="true", mouse="true", fish="true"),
        "2026-12-06T00:58:56.805+03:00  INFO 33970 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Analysed sample manuel with 249 genes containing 292 filtered variants",
        "2026-12-06T00:59:00.772+03:00  INFO 33970 --- [           main] o.m.e.c.c.analyse.AnalyseCommandRunner   : Exomising finished - Bye!",
    ])
    log = parse.parse_log(text)
    assert log["assembly"] == "hg19"
    # The releases are those of the run's own assembly, not of the other one configured.
    assert (log["genome_data_release"], log["clinvar_data_release"]) == ("2512", "2512")
    assert (log["proband"], log["proband_index"], log["n_samples"]) == ("manuel", 1, 1)
    assert log["analysed_genes"] == 249 and log["analysed_variants"] == 292


@given(st.fixed_dictionaries({s: st.booleans() for s in ("human", "mouse", "fish", "ppi")}))
def test_hiphive_sources_follow_the_log_flags_in_canonical_order(parse, flags):
    line = LOG_HIPHIVE.format(**{k: str(v).lower() for k, v in flags.items()})
    log = parse.parse_log(line)
    assert log["hiphive_flags"] == flags
    sources = parse.hiphive_sources(log["hiphive_flags"])
    assert sources == [s for s in ("human", "mouse", "fish", "ppi") if flags[s]]


def test_a_log_without_hiphive_has_no_flags(parse):
    text = (DEMO_OUT / "demo-trio.log").read_text(encoding="utf-8")
    without = "\n".join(line for line in text.splitlines() if "HiPhive" not in line)
    assert parse.parse_log(without)["hiphive_flags"] is None


def test_a_log_without_the_inheritance_filter_says_so(parse):
    text = (DEMO_OUT / "demo-trio.log").read_text(encoding="utf-8")
    without = "\n".join(line for line in text.splitlines() if "InheritanceFilter" not in line)
    assert parse.parse_log(without)["inheritance_filter"] is False


# ------------------------------------------------------------- cell parsers


def test_split_hgvs_reads_transcript_coding_and_protein(parse):
    assert parse.split_hgvs("FGFR2:ENST00000346997.2:c.1688A>C:p.(Glu563Ala)") == ("ENST00000346997.2", "c.1688A>C", "p.(Glu563Ala)")
    # A structural variant in the real smoke run: empty coding and protein fields.
    assert parse.split_hgvs("FGFR2:ENST00000346997.2::") == ("ENST00000346997.2", None, None)
    assert parse.split_hgvs("") == (None, None, None)


@given(st.lists(st.tuples(st.sampled_from(["REVEL", "MVP", "ALPHA_MISSENSE", "CADD", "POLYPHEN"]), st.floats(0, 1, allow_nan=False)), max_size=4, unique_by=lambda t: t[0]),
       st.one_of(st.none(), st.floats(0, 1, allow_nan=False)), st.randoms())
@example([], 0.97, random.Random(0))
def test_spliceai_score_is_read_from_all_path_wherever_it_stands(parse, others, splice, rnd):
    entries = [f"{k}={v!r}" for k, v in others]
    if splice is not None:
        entries.append(f"SPLICE_AI={splice!r}")
    rnd.shuffle(entries)
    got = parse.spliceai_score(",".join(entries))
    assert got == splice


@pytest.mark.parametrize("cell", ["SPLICE_AI=NaN", "SPLICE_AI=inf", "SPLICE_AI=1.5", "SPLICE_AI=-0.1", "SPLICE_AI=", "SPLICE_AI=0.2,SPLICE_AI=0.3"])
def test_a_spliceai_value_that_is_not_one_probability_is_refused(parse, cell):
    with pytest.raises(parse.ParseError):
        parse.spliceai_score(cell)


@pytest.mark.parametrize("cell", ["NaN", "nan", "inf", "-inf", "", "0.5.1", "1.0001", "-0.0001"])
def test_a_score_cell_that_is_not_a_finite_unit_number_is_refused(parse, cell):
    with pytest.raises(parse.ParseError):
        parse.unit_score(cell, "EXOMISER_GENE_COMBINED_SCORE")


_CONTIG = st.sampled_from([str(i) for i in range(1, 23)] + ["X", "Y", "MT"])
_BASES = st.text("ACGT", min_size=1, max_size=6)


@given(_CONTIG, st.integers(1, 10**8), _BASES, _BASES, st.sampled_from(["AD", "AR", "XD", "XR", "MT", "ANY"]))
def test_variant_ids_split_into_the_key_and_the_mode(parse, contig, pos, ref, alt, moi):
    key = parse.vcf_allele_key(contig, pos, ref, alt, end=None)
    assume(key is not None)
    assert parse.split_variant_id(f"{key}_{moi}") == (key, moi)


@given(_CONTIG, st.integers(2, 10**8), _BASES, _BASES, st.text("ACGT", max_size=4), st.text("ACGT", max_size=4))
@example("7", 76069617, "G", "", "T", "")  # 7-76069617-TG-T stays as it is: the anchor base is kept
def test_padding_alleles_with_shared_bases_never_changes_the_key(parse, contig, pos, core_ref, core_alt, left, right):
    """A VCF allele padded with bases shared by REF and ALT names the same variant: its key is
    the parsimonious one, with the anchor base kept (contracts/README.md, 'Variant key')."""
    ref, alt = left + core_ref + right, left + core_alt + right
    assume(ref != alt and ref and alt and pos - 0 >= 1)
    key = parse.vcf_allele_key(contig, pos, ref, alt, end=None)
    assert key is not None
    cio = parse.cio
    assert cio.variant_key_problems(key) == []
    # trimming again changes nothing
    parts = cio.parse_variant_key(key)
    assert parse.vcf_allele_key(contig, parts["pos"], parts["ref"], parts["alt"], end=None) == key


def test_symbolic_and_chr_prefixed_alleles_get_contract_keys(parse):
    assert parse.vcf_allele_key("chr2", 20500, "N", "<DEL>", end=25000) == "2-20500-25000-N-<DEL>"
    assert parse.vcf_allele_key("chrM", 3460, "G", "A", end=None) == "MT-3460-G-A"
    assert parse.vcf_allele_key("chr1", 100, "A", "*", end=None) is None  # spanning deletion: no key
    assert parse.vcf_allele_key("chr1_KI270706v1_random", 100, "A", "G", end=None) is None


@given(st.integers(1, 6), st.data())
def test_the_proband_genotype_is_the_part_at_the_logged_vcf_index(parse, n, data):
    parts = data.draw(st.lists(st.sampled_from(["0/0", "0/1", "1/1", "./.", "1|0", "-/1"]), min_size=n, max_size=n))
    index = data.draw(st.integers(1, n))
    assert parse.proband_genotype(":".join(parts), index, n) == parts[index - 1]


def test_a_genotype_with_the_wrong_number_of_samples_is_refused(parse):
    with pytest.raises(parse.ParseError):
        parse.proband_genotype("0/1:0/0", 1, 3)


# --------------------------------------------- known answer: Exomiser's documentation


def test_documented_fgfr2_rows_parse_to_their_documented_values(parse):
    """Known answer from outside the repository: the example genes.tsv and variants.tsv rows
    for FGFR2 in Exomiser's own documentation, docs/result_interpretation.rst at tag 15.1.0
    (https://raw.githubusercontent.com/exomiser/Exomiser/15.1.0/docs/result_interpretation.rst,
    read 2026-12-06). The documented values: genes.tsv '1 FGFR2_AD FGFR2 2263 AD 0.0000 0.9981
    1.0000 1.0000 0.8808 1.0000 0.0000 0.5095 1.0000 1.0000 0'; variants.tsv
    '1 10-123256215-T-G_AD FGFR2 2263 AD ... 1 1 ... rs121918506 10 123256215 123256215 T G 0
    100.0000 PASS 1|0 missense_variant FGFR2:ENST00000346997.2:c.1688A>C:p.(Glu563Ala)
    LIKELY_PATHOGENIC PM2,PP3_Strong,PP4,PP5'. The fixture puts them in the column layout of a
    real Exomiser 15.1.0 run; columns the documentation does not show are left empty."""
    genes = parse.read_exomiser_tsv(FIXTURES / "docs_fgfr2" / "fgfr2.genes.tsv", parse.GENE_COLUMNS)
    assert len(genes) == 1
    g = parse.tsv_gene_scores(genes[0])
    assert (g["rank"], g["gene_symbol"], g["moi"], g["entrez_gene_id"]) == (1, "FGFR2", "AD", "2263")
    assert (g["combined_score"], g["pheno_score"], g["variant_score"], g["p_value"]) == (0.9981, 1.0, 1.0, 0.0)
    assert (g["human_pheno_score"], g["mouse_pheno_score"], g["fish_pheno_score"], g["ppi_score"], g["hiphive_score"], g["omim_score"]) == (0.8808, 1.0, 0.0, 0.5095, 1.0, 1.0)
    variants = parse.read_exomiser_tsv(FIXTURES / "docs_fgfr2" / "fgfr2.variants.tsv", parse.VARIANT_COLUMNS)
    v = parse.parse_variant_row(variants[0], proband_index=1, n_samples=1)
    assert v["variant_key"] == "10-123256215-T-G" and v["moi"] == "AD"
    assert v["contributing"] is True and v["whitelist"] is True
    assert v["proband_genotype"] == "1|0"
    assert v["consequence"] == "missense_variant"
    assert (v["transcript_id"], v["hgvs_c"], v["hgvs_p"]) == ("ENST00000346997.2", "c.1688A>C", "p.(Glu563Ala)")
    assert v["rs_id"] == "rs121918506"
    assert v["acmg_classification"] == "LIKELY_PATHOGENIC"
    assert v["acmg_evidence"] == ["PM2", "PP3_Strong", "PP4", "PP5"]


# ------------------------------------------------------------ rows from the demo


def _demo_rows(parse, **kw):
    log = _demo_log(parse)
    genes = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.genes.tsv", parse.GENE_COLUMNS)
    variants = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.variants.tsv", parse.VARIANT_COLUMNS)
    gene_json = parse.read_gene_json(DEMO_OUT / "demo-trio.jsonl")
    release = {"hiphive_sources": ["human", "mouse", "fish", "ppi"], "exomiser_version": "15.1.0", "genome_build": "GRCh38",
               "genome_data_release": "2512", "clinvar_data_release": "2512", "phenotype_data_release": "2512",
               "clinvar_data_date": "2025-12-04", "phenotype_data_date": "2025-11-06", "phenotype_data_date_for_release": "2512",
               "phenotype_data_date_source": "test"}
    return parse.build_base_rows(genes, variants, gene_json, log, case_id=kw.get("case_id", "DEMO-TRIO"), release=release, tolerance=5.0001e-05, genmod=kw.get("genmod"))


def test_base_rows_take_unrounded_scores_from_the_json(parse):
    rows, details, warnings = _demo_rows(parse)
    by = {(r["gene_symbol"], r["moi"]): r for r in rows}
    assert by[("FAKE1", "AD")]["combined_score"] == 0.9131402777
    # genes.tsv prints 0.0000 for this one; the JSON keeps it.
    assert by[("FAKE-CLONE.4", "AD")]["combined_score"] == 1.3e-07
    assert by[("FAKE1", "AD")]["human_pheno_score"] == 0.7214031
    assert by[("FAKE2", "AR")]["fish_pheno_score"] == 0.3107654


def test_base_rows_carry_identifiers_diseases_and_per_variant_lists(parse, cio):
    rows, details, warnings = _demo_rows(parse)
    by = {(r["gene_symbol"], r["moi"]): r for r in rows}
    fake1 = by[("FAKE1", "AD")]
    assert fake1["gene_id"] == "HGNC:99999901" and fake1["ensembl_gene_id"] == "ENSG99999999901" and fake1["entrez_gene_id"] == "999999901"
    assert fake1["disease_lookup"] is True and fake1["disease_ids"] == ["OMIM:999999"] and fake1["disease_types"] == ["DISEASE"]
    # The non-contributing synonymous variant is not in the row.
    assert fake1["variant_keys"] == ["1-12345-A-G"]
    assert fake1["acmg_evidence"] == [["PM2_Supporting", "PP3_Strong", "PP4", "PP5"]]
    assert fake1["clinvar_whitelist"] == [True] and fake1["clinvar_variation_id"] == ["999999901"] and fake1["clinvar_star_rating"] == [1]
    assert fake1["genmod_rank_score"] == [None]
    fake2 = by[("FAKE2", "AR")]
    assert fake2["variant_keys"] == ["2-20000-C-T", "2-20500-25000-N-<DEL>"]
    assert fake2["acmg_evidence"] == [["PM2_Supporting", "PP3"], []]
    assert fake2["clinvar_variation_id"] == ["999999902", None]
    clone = by[("FAKE-CLONE.4", "AD")]
    assert clone["gene_id"] == "ENSG99999999904" and clone["entrez_gene_id"] is None
    assert clone["disease_ids"] == [] and clone["disease_lookup"] is True
    assert cio.validate_rows(rows, cio.load_schema("base-scores", parse.SCHEMA_DIR)) == []


def test_an_any_row_takes_its_scores_from_genes_tsv(parse):
    rows, details, warnings = _demo_rows(parse)
    fake7 = next(r for r in rows if r["gene_symbol"] == "FAKE7")
    assert fake7["moi"] == "ANY" and fake7["combined_score"] == 0.0 and fake7["p_value"] == 1.0
    assert fake7["variant_keys"] == []
    assert any("ANY" in w for w in warnings)


def test_base_rows_are_in_exomiser_rank_order_with_ties_kept(parse):
    rows, _, _ = _demo_rows(parse)
    assert [r["rank"] for r in rows] == sorted(r["rank"] for r in rows)
    assert [r["gene_symbol"] for r in rows if r["rank"] == 7] == ["FAKE6", "FAKE8"]


def test_a_tsv_score_that_disagrees_with_the_json_stops_the_parse(parse, tmp_path):
    text = (DEMO_OUT / "demo-trio.genes.tsv").read_text(encoding="utf-8").replace("\t0.9131\t", "\t0.9200\t")
    (tmp_path / "g.tsv").write_text(text, encoding="utf-8")
    genes = parse.read_exomiser_tsv(tmp_path / "g.tsv", parse.GENE_COLUMNS)
    variants = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.variants.tsv", parse.VARIANT_COLUMNS)
    with pytest.raises(parse.ParseError, match="FAKE1"):
        parse.build_base_rows(genes, variants, parse.read_gene_json(DEMO_OUT / "demo-trio.jsonl"), _demo_log(parse), case_id=None,
                              release={"hiphive_sources": ["human", "mouse", "fish", "ppi"]}, tolerance=5.0001e-05)


def test_a_gene_row_missing_from_the_json_stops_the_parse(parse, tmp_path):
    lines = (DEMO_OUT / "demo-trio.jsonl").read_text(encoding="utf-8").splitlines()
    (tmp_path / "x.jsonl").write_text("\n".join(l for l in lines if '"geneSymbol":"FAKE3"' not in l[:40]) + "\n", encoding="utf-8")
    genes = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.genes.tsv", parse.GENE_COLUMNS)
    variants = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.variants.tsv", parse.VARIANT_COLUMNS)
    with pytest.raises(parse.ParseError, match="FAKE3"):
        parse.build_base_rows(genes, variants, parse.read_gene_json(tmp_path / "x.jsonl"), _demo_log(parse), case_id=None,
                              release={"hiphive_sources": ["human", "mouse", "fish", "ppi"]}, tolerance=5.0001e-05)


def test_a_tsv_without_its_columns_is_refused(parse, tmp_path):
    (tmp_path / "g.tsv").write_text("#RANK\tID\tGENE_SYMBOL\n1\tA_AD\tA\n", encoding="utf-8")
    with pytest.raises(parse.ParseError, match="EXOMISER_GENE_COMBINED_SCORE"):
        parse.read_exomiser_tsv(tmp_path / "g.tsv", parse.GENE_COLUMNS)


# ------------------------------------------------ sources that were not run


def test_an_unrun_source_must_be_zero_in_the_json_and_the_tsv(parse):
    """hiPHIVE sources not run are recorded as not run (left out of hiphive_sources); a score
    for one of them in the JSON or genes.tsv means the files and the log disagree."""
    genes = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.genes.tsv", parse.GENE_COLUMNS)
    gene_json = parse.read_gene_json(DEMO_OUT / "demo-trio.jsonl")
    problems = parse.unrun_source_problems(genes, gene_json, ["human", "mouse", "fish", "ppi"])
    assert problems == []
    problems = parse.unrun_source_problems(genes, gene_json, ["human"])
    assert any("FAKE1" in p and "mouse" in p for p in problems)
    assert any("FAKE2" in p and "fish" in p for p in problems)
    assert any("ppi" in p for p in problems)
    # FAKE5 has only a human match: with human alone it is consistent.
    assert not any(p.startswith("FAKE5") for p in problems)


# ------------------------------------------------------------ candidates


def test_shortlist_keeps_genes_of_the_first_places_and_ties(parse):
    rows, _, _ = _demo_rows(parse)
    assert parse.shortlist(rows, 1) == {"HGNC:99999901"}
    assert parse.shortlist(rows, 2) == {"HGNC:99999901", "HGNC:99999902"}
    # FAKE6 and FAKE8 share place 7: asking for 6 genes keeps both.
    six = parse.shortlist(rows, 6)
    assert {"HGNC:99999906", "HGNC:99999908"} <= six and len(six) == 7


@given(st.integers(1, 12), st.randoms())
@settings(deadline=None, max_examples=40)
def test_shortlist_does_not_depend_on_row_order_and_grows_with_n(parse, n, rnd):
    rows, _, _ = _demo_rows(parse)
    shuffled = list(rows)
    rnd.shuffle(shuffled)
    assert parse.shortlist(shuffled, n) == parse.shortlist(rows, n)
    assert parse.shortlist(rows, n) <= parse.shortlist(rows, n + 1)


def test_candidate_rows_cover_every_mode_and_contributing_variant_of_a_shortlisted_gene(parse, cio):
    rows, details, _ = _demo_rows(parse)
    cands, warnings = parse.candidate_rows(rows, details, parse.shortlist(rows, 10), spliceai_source="test source")
    keys = {(c["gene_symbol"], c["moi"], c["variant_key"]) for c in cands}
    assert ("FAKE2", "AR", "2-20000-C-T") in keys and ("FAKE2", "AR", "2-20500-25000-N-<DEL>") in keys and ("FAKE2", "AD", "2-21000-G-A") in keys
    assert ("FAKE1", "AD", "1-13001-C-T") not in keys  # not contributing
    fake7 = [c for c in cands if c["gene_symbol"] == "FAKE7"]
    assert fake7 == [] or fake7[0]["variant_key"] is None  # an ANY row with no contributing variant is a gene-only candidate
    by = {(c["gene_symbol"], c["moi"], c["variant_key"]): c for c in cands}
    c = by[("FAKE2", "AR", "2-20000-C-T")]
    assert c["proband_genotype"] == "0/1" and c["spliceai_score"] == 0.31 and c["spliceai_source"] == "test source"
    assert c["hgvs_c"] == "c.200+5C>T" and c["hgvs_p"] == "p.?" and c["transcript_id"] == "ENST99999999902.1"
    assert by[("FAKE8", "MT", "MT-3460-G-A")]["proband_genotype"] == "1/1"
    assert by[("FAKE1", "AD", "1-12345-A-G")]["spliceai_score"] is None and by[("FAKE1", "AD", "1-12345-A-G")]["spliceai_source"] is None
    schema = cio.load_schema("candidates", parse.SCHEMA_DIR)
    assert cio.validate_rows(cio.sorted_rows(cands, schema), schema) == []
    # No score and no rank travel to the evidence skills.
    assert not any(k in c for k in ("combined_score", "rank"))


def test_genmod_scores_are_aligned_with_variant_keys(parse):
    rows, _, _ = _demo_rows(parse, genmod={"2-20000-C-T": -3.0})
    fake2 = next(r for r in rows if (r["gene_symbol"], r["moi"]) == ("FAKE2", "AR"))
    assert fake2["genmod_rank_score"] == [-3.0, None]


def test_genmod_scores_are_read_for_the_family_only(parse, tmp_path):
    vcf = tmp_path / "ranked.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=RankScore,Number=.,Type=String,Description="The rank score for this variant in this family. family_id:rank_score.">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
        "chr2\t20000\t.\tC\tT\t50\tPASS\tRankScore=FAM:-3.0,OTHER:9\tGT\t0/1\n"
        "chr2\t30000\t.\tGA\tGT,G\t50\tPASS\tRankScore=FAM:12\tGT\t1/2\n"
        "chr3\t100\t.\tA\tG\t50\tPASS\tRankScore=OTHER:4\tGT\t0/1\n",
        encoding="utf-8")
    scores = parse.genmod_scores(vcf, "FAM")
    assert scores == {"2-20000-C-T": -3.0, "2-30001-A-T": 12.0, "2-30000-GA-G": 12.0}


def test_genmod_scores_are_empty_for_a_vcf_without_the_tag(parse, tmp_path):
    vcf = tmp_path / "plain.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tA\tG\t5\tPASS\t.\n", encoding="utf-8")
    assert parse.genmod_scores(vcf, "FAM") == {}


def test_omim_score_is_the_score_of_the_rows_mode(parse, tmp_path):
    """Known answer from a real run: in the step 0.5 smoke run of the Pfeiffer example
    (Exomiser 15.1.0, data 2512, /data/runs/smoke-exomiser/out/pfeiffer, read 2026-12-06),
    genes.tsv gives DNAH8_AD an OMIM_SCORE of 0.5000 and DNAH8_AR 1.0000, while the JSON's
    OMIM_PRIORITY has score 1.0 and scoresByMode AUTOSOMAL_DOMINANT 0.5, AUTOSOMAL_RECESSIVE
    1.0. The row's OMIM score is the one of its mode. Here FAKE1 AD is given the same shape."""
    import json

    lines = []
    for line in (DEMO_OUT / "demo-trio.jsonl").read_text(encoding="utf-8").splitlines():
        g = json.loads(line)
        if g["geneSymbol"] == "FAKE1":
            g["priorityResults"]["OMIM_PRIORITY"]["scoresByMode"]["AUTOSOMAL_DOMINANT"] = 0.5
        lines.append(json.dumps(g, separators=(",", ":")))
    (tmp_path / "x.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    text = (DEMO_OUT / "demo-trio.genes.tsv").read_text(encoding="utf-8").splitlines()
    header = text[0].split("\t")
    out = [text[0]]
    for line in text[1:]:
        cells = line.split("\t")
        if cells[header.index("ID")] == "FAKE1_AD":
            cells[header.index("OMIM_SCORE")] = "0.5000"
        out.append("\t".join(cells))
    (tmp_path / "g.tsv").write_text("\n".join(out) + "\n", encoding="utf-8")
    genes = parse.read_exomiser_tsv(tmp_path / "g.tsv", parse.GENE_COLUMNS)
    variants = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.variants.tsv", parse.VARIANT_COLUMNS)
    rows, _, _ = parse.build_base_rows(genes, variants, parse.read_gene_json(tmp_path / "x.jsonl"), _demo_log(parse), case_id=None,
                                       release={"hiphive_sources": ["human", "mouse", "fish", "ppi"]}, tolerance=5.0001e-05)
    assert next(r for r in rows if r["gene_symbol"] == "FAKE1")["omim_score"] == 0.5


# ------------------------------------------- RS_ID: dbSNP only (real-variant cases)

RS_ID_FIXTURE = FIXTURES / "real_rs_id" / "rs_id.variants.tsv"
DBVAR_PREFIXES = ["nsv", "esv"]


def test_rs_id_keeps_dbsnp_identifiers_and_drops_dbvar_ones(parse):
    """Known answer from outside the repository. The header of the fixture is copied from a real
    Exomiser 15.1.0 run (data 2512, GRCh38) on a synthetic-case-builder 0.2.0 real-variant case,
    /data/work/exomiser-l2real-cfb5a88b/runs/cases/REAL-00031312/exomiser/output/REAL-00031312.variants.tsv,
    captured 2026-12-07. Its RS_ID column held 1246 rsN, 475 empty, 19 nsvN and 8 esvN cells,
    and the parse stopped on "row 11 $.rs_id: 'nsv3281164' does not match '^rs[1-9][0-9]*$'".
    nsv3281164 and esv3558241 are RS_ID cells of that file; NCBI E-utilities esummary
    (db=dbvar, uids 47136477 and 17281185, read 2026-12-07) gives both as dbVar VARIANT records
    (studies nstd152 and estd215, copy number variation). The rows of the fixture are synthetic;
    rs123 stands for a dbSNP identifier. candidates/1.0 defines rs_id as 'dbSNP identifier',
    pattern ^rs[1-9][0-9]*$."""
    rows = parse.read_exomiser_tsv(RS_ID_FIXTURE, parse.VARIANT_COLUMNS)
    assert [r["RS_ID"] for r in rows] == ["", "rs123", "nsv3281164", "esv3558241"]
    parsed = [parse.parse_variant_row(r, proband_index=2, n_samples=3) for r in rows]
    assert [v["rs_id"] for v in parsed] == [None, "rs123", None, None]
    counts = parse.non_dbsnp_rs_ids(rows, DBVAR_PREFIXES)
    assert counts == {"n_rows": 2, "n_dbvar": 2, "n_other": 0, "by_prefix": {"esv": 1, "nsv": 1}}


def test_an_rs_id_that_is_neither_dbsnp_nor_dbvar_is_counted_as_other(parse):
    """A cell of letters then digits is counted under its letters; any other shape under 'other'."""
    rows = [{"RS_ID": v} for v in ("", "rs1", "rs0", "dgv1n100", "COSV123", "rs12;rs13", "nsv1")]
    counts = parse.non_dbsnp_rs_ids(rows, DBVAR_PREFIXES)
    assert counts == {"n_rows": 5, "n_dbvar": 1, "n_other": 4, "by_prefix": {"COSV": 1, "nsv": 1, "other": 2, "rs": 1}}


_RS_CELLS = st.one_of(
    st.text(st.characters(blacklist_characters="\t\n\r", blacklist_categories=("Cs",)), max_size=12),
    st.builds(lambda p, n: f"{p}{n}", st.sampled_from(["rs", "nsv", "esv", "dgv", "ss", "RS", "rs0", " rs"]), st.integers(0, 10**9)),
)


@given(_RS_CELLS)
@example("nsv3281164")
@example("rs0123")
@example("rs123 ")
@settings(deadline=None, max_examples=60)
def test_rs_id_is_null_or_dbsnp_and_candidates_always_validate(parse, cio, cell):
    """Whatever Exomiser writes in RS_ID, rs_id is null or a dbSNP identifier, and the candidate
    rows meet the skill's own copy of candidates/1.0."""
    import re

    schema = cio.load_schema("candidates", parse.SCHEMA_DIR)
    pattern = re.compile(schema["properties"]["rs_id"]["pattern"])
    log = _demo_log(parse)
    genes = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.genes.tsv", parse.GENE_COLUMNS)
    variants = parse.read_exomiser_tsv(DEMO_OUT / "demo-trio.variants.tsv", parse.VARIANT_COLUMNS)
    for row in variants:
        row["RS_ID"] = cell
    v = parse.parse_variant_row(variants[0], log["proband_index"], log["n_samples"])
    assert v["rs_id"] is None or pattern.fullmatch(v["rs_id"])
    assert (v["rs_id"] is not None) == bool(pattern.fullmatch(cell))
    gene_json = parse.read_gene_json(DEMO_OUT / "demo-trio.jsonl")
    release = {"hiphive_sources": ["human", "mouse", "fish", "ppi"], "exomiser_version": "15.1.0", "genome_build": "GRCh38",
               "genome_data_release": "2512", "clinvar_data_release": "2512", "phenotype_data_release": "2512",
               "clinvar_data_date": "2025-12-04", "phenotype_data_date": "2025-11-06", "phenotype_data_date_for_release": "2512",
               "phenotype_data_date_source": "test"}
    rows, details, _ = parse.build_base_rows(genes, variants, gene_json, log, case_id="DEMO-TRIO", release=release, tolerance=5.0001e-05)
    cands, _ = parse.candidate_rows(rows, details, parse.shortlist(rows, 10), spliceai_source="test source")
    assert cio.validate_rows(cio.sorted_rows(cands, schema), schema) == []
    counts = parse.non_dbsnp_rs_ids(variants, DBVAR_PREFIXES)
    assert counts["n_rows"] == (0 if cell == "" or pattern.fullmatch(cell) else len(variants))
    assert counts["n_rows"] == counts["n_dbvar"] + counts["n_other"] == sum(counts["by_prefix"].values())
