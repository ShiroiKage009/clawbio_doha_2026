"""Tests for wic_vcf: contig names, INFO and FORMAT parsing, ExpansionHunter fields, the
mitochondrial deletion screen line."""

from __future__ import annotations

import math

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

PRIMARY = [str(n) for n in range(1, 23)] + ["X", "Y", "MT"]


@given(st.sampled_from(PRIMARY))
def test_contig_round_trip(vcf, contig):
    """A key-style contig gets the chr prefix and loses it again (chrM <-> MT)."""
    assert vcf.strip_chr(vcf.add_chr(contig)) == contig


@given(st.text(alphabet="chrMTXYUn_0123456789v", min_size=1, max_size=12))
@example("chrMT")
@example("chrUn_KI270302v1")
@example("1")
@example("chr23")
def test_strip_chr_accepts_only_primary_chr_contigs(vcf, name):
    """Only chr1..chr22, chrX, chrY and chrM map to a key contig; anything else is None,
    never a guess (contracts/README.md, Contigs)."""
    result = vcf.strip_chr(name)
    allowed = {f"chr{c}" for c in PRIMARY if c != "MT"} | {"chrM"}
    if name in allowed:
        assert result in PRIMARY
    else:
        assert result is None


def test_info_parsing_keeps_flags_and_values(vcf):
    info = vcf.parse_info("END=38756;IMPRECISE;REPID=FAKEREP1;CSQ=a|b,c|d")
    assert info == {"END": "38756", "IMPRECISE": True, "REPID": "FAKEREP1", "CSQ": "a|b,c|d"}
    assert vcf.parse_info(".") == {}


allele = st.integers(min_value=0, max_value=2000)


@given(st.lists(allele, min_size=1, max_size=2), st.data())
def test_repcn_and_repci_round_trip(vcf, values, data):
    """ExpansionHunter writes REPCN '12/95' and REPCI '12-12/80-110' (real ExpansionHunter 5.0.0
    VCF of the smoke run); formatting and parsing give the same numbers back."""
    intervals = []
    for v in values:
        low = data.draw(st.integers(min_value=0, max_value=v))
        high = data.draw(st.integers(min_value=v, max_value=v + 50))
        intervals.append([low, high])
    assert vcf.parse_repcn(vcf.format_repcn(values)) == [float(v) for v in values]
    assert vcf.parse_repci(vcf.format_repci(intervals)) == [[float(a), float(b)] for a, b in intervals]


@pytest.mark.parametrize("text", [".", "", "./.", "12/.", "1-2/."])
def test_missing_repeat_fields_read_as_none(vcf, text):
    """A missing allele makes the whole field missing: never a zero repeat count."""
    assert vcf.parse_repcn(text) is None
    assert vcf.parse_repci(text) is None


@given(
    st.integers(min_value=0, max_value=10**7),
    st.integers(min_value=0, max_value=10**7),
    st.floats(min_value=0, max_value=1000, allow_nan=False, allow_infinity=False),
)
def test_mt_deletion_line_round_trip(vcf, discordant, normal, ratio):
    """The screen's one line, 'intermediate discordant  0 normal  8139 ratio ppk 0' (real file of
    the smoke run), parses into its three labelled numbers."""
    line = vcf.format_mt_deletions({"intermediate discordant": discordant, "normal": normal, "ratio ppk": ratio})
    parsed = vcf.parse_mt_deletions(line)
    assert parsed["intermediate discordant"] == discordant
    assert parsed["normal"] == normal
    assert math.isclose(parsed["ratio ppk"], ratio, rel_tol=1e-9, abs_tol=1e-9)


def test_mt_deletion_line_known_answer(vcf):
    """Known answer: the proband's line of the step 0.5 smoke run,
    /data/runs/smoke-raredisease/results/call_sv/ACC13778A1_mitochondria_deletions.txt
    (read 2026-12-06), as quoted in contracts/README.md 'What the real raredisease output showed'."""
    assert vcf.parse_mt_deletions("intermediate discordant  0 normal  8139 ratio ppk 0\n") == {
        "intermediate discordant": 0.0, "normal": 8139.0, "ratio ppk": 0.0}


@pytest.mark.parametrize("line", ["", "intermediate discordant 0", "normal 5 ratio ppk 1", "intermediate discordant x normal 1 ratio ppk 0",
                                  "intermediate discordant nan normal 1 ratio ppk 0"])
def test_mt_deletion_line_refuses_anything_else(vcf, line):
    with pytest.raises(ValueError):
        vcf.parse_mt_deletions(line)


@settings(deadline=None)
@given(st.permutations(["PROBAND", "MOTHER", "FATHER"]))
def test_read_vcf_reads_samples_by_name(vcf, tmp_path_factory, order):
    """A sample's FORMAT values are read by the sample's column name, whatever the column order."""
    path = tmp_path_factory.mktemp("v") / "x.vcf"
    gts = {"PROBAND": "0/1", "MOTHER": "0/0", "FATHER": "1/1"}
    path.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(order)
                    + "\nchr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gts[s] for s in order) + "\n")
    header, samples, records = vcf.read_vcf(path)
    assert samples == list(order)
    assert {s: records[0]["samples"][s]["GT"] for s in samples} == gts
    assert records[0]["filter"] == ["PASS"]


@pytest.mark.parametrize("gt, dosage", [("0/0", 0), ("0/1", 1), ("1/0", 1), ("0|1", 1), ("1/1", 2), ("1|1", 2),
                                        ("./.", None), ("./1", None), ("0/.", None), (".", None), ("1/2", None), ("0/2", None),
                                        ("0", 0), ("1", 2), ("0/1/1", None), ("", None)])
def test_gt_dosage(vcf, gt, dosage):
    """ALT dosage for the pair and trio estimates: a haploid call counts as homozygous; a partial
    call, another ALT or a polyploid call is no call (stricter than cyvcf2, below)."""
    assert vcf.gt_dosage(gt) == dosage


def test_cyvcf2_gt_type_known_answer(vcf):
    """Known answer: cyvcf2 0.31 (container community.wave.seqera.io/library/peddy_numpy:a2456db0b53651ad,
    2026-12-06), VCF(..., gts012=True).gt_types on one record with ALT G,T gave
    {'0/0': 0, '0/1': 1, '1/1': 2, './.': 3, './1': 1, '0/.': 0, '1': 2, '0': 0, '1/2': 1, '0|1': 1}.
    peddy's sex check counts with these classes, so the sex estimate uses them too."""
    seen = {'0/0': 0, '0/1': 1, '1/1': 2, './.': 3, './1': 1, '0/.': 0, '1': 2, '0': 0, '1/2': 1, '0|1': 1}
    assert {gt: vcf.cyvcf2_gt_type(gt) for gt in seen} == seen


@given(st.sampled_from(["0", "1"]), st.sampled_from(["0", "1"]), st.sampled_from(["/", "|"]))
def test_gt_dosage_counts_alt_alleles_in_any_order(vcf, a, b, sep):
    assert vcf.gt_dosage(f"{a}{sep}{b}") == vcf.gt_dosage(f"{b}{sep}{a}") == [a, b].count("1")


def test_scan_vcf_reads_the_header_and_counts_records(vcf, demo_dir):
    path = demo_dir / "rank_and_filter" / "democase_sv_ranked_research.vcf.gz"
    seen = []
    info = vcf.scan_vcf(path, caller_field="svdb_origin", fields=["CSQ", "END"], on_record=seen.append)
    assert info["fileformat"] == "VCFv4.2"
    assert info["samples"] == ["PROBAND", "MOTHER", "FATHER"]
    assert dict(info["contigs"])["chr1"] == 248956422
    assert "SVTYPE" in info["info_ids"] and "GT" in info["format_ids"]
    assert info["records"] == 2 == len(seen)
    assert info["multi_alt_records"] == 0
    assert info["caller_values"] == ["cnvnator", "manta|tiddit"]
    assert info["records_with_field"] == {"CSQ": 1, "END": 2}


def test_scan_vcf_counts_multi_allelic_records(vcf, tmp_path):
    path = tmp_path / "m.vcf"
    path.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                    "chr1\t5\t.\tA\tG,T\t.\t.\t.\tGT\t1/2\nchr1\t6\t.\tA\tG\t.\t.\t.\tGT\t0/1\n")
    info = vcf.scan_vcf(path)
    assert (info["records"], info["multi_alt_records"]) == (2, 1)


def test_scan_vcf_without_header_line_is_an_error(vcf, tmp_path):
    path = tmp_path / "bad.vcf"
    path.write_text("chr1\t5\t.\tA\tG\t.\t.\t.\n")
    with pytest.raises(ValueError, match="fileformat"):
        vcf.scan_vcf(path)
