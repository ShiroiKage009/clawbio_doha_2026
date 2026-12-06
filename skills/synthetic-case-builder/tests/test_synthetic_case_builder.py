"""Tests of synthetic-case-builder: building cases from a plan, phenopackets and a template trio.

Every file a case holds is checked with the skill's own copy of the contract reader
(``scb_contract_io.py`` and ``schemas/``), never with the repository's ``contracts/``,
so these tests pass when the skill folder stands alone.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO = SKILL_DIR / "demo"
CASE_FILES = ["phenopacket.json", "hpo_terms.tsv", "family.ped", "calls.snv_indel.vcf", "variant_calls.json", "qc.json", "must_review.tsv", "truth.json"]
CONTRACT_OF = {
    "phenopacket.json": "phenopacket",
    "hpo_terms.tsv": "hpo-terms",
    "family.ped": "pedigree",
    "variant_calls.json": "variant-calls",
    "qc.json": "qc",
    "must_review.tsv": "must-review",
    "truth.json": "truth",
}


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


scb = _load("synthetic_case_builder")
cio = _load("scb_contract_io")
inh = _load("scb_inheritance")


# ------------------------------------------------------------------ helpers


def _plan(tmp_path: Path, cases: list[dict], **top) -> Path:
    """A plan file in tmp_path whose paths point at the bundled demo inputs."""
    doc = {
        "plan_version": "1",
        "template_vcf": str(DEMO / "synthetic_template_trio.vcf"),
        "template_ped": str(DEMO / "synthetic_template_trio.ped"),
        "cases": cases,
    }
    doc.update(top)
    path = tmp_path / f"plan_{hashlib.sha256(json.dumps(doc, sort_keys=True).encode()).hexdigest()[:8]}.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    return path


def _case(case_id: str, pattern: str, keys: list[str], packet: str = "synthetic-pp-0003", gene: int = 1) -> dict:
    planted = pattern != "none"
    return {
        "case_id": case_id,
        "phenopacket": str(DEMO / "phenopackets" / f"{packet}.json"),
        "pattern": pattern,
        "gene_id": f"HGNC:9999990{gene}" if planted else None,
        "gene_symbol": f"FAKE{gene}" if planted else None,
        "variants": [{"variant_key": k} for k in keys],
    }


def _tree(folder: Path) -> dict[str, str]:
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob("*")) if p.is_file()}


def _records(vcf: Path) -> list[list[str]]:
    return [line.split("\t") for line in vcf.read_text(encoding="utf-8").splitlines() if line and not line.startswith("#")]


def _samples(vcf: Path) -> list[str]:
    line = next(line for line in vcf.read_text(encoding="utf-8").splitlines() if line.startswith("#CHROM"))
    return line.split("\t")[9:]


def _family(case_dir: Path) -> dict:
    rows = cio.read_tsv(case_dir / "family.ped", cio.load_schema("pedigree"))
    return {r["individual_id"]: {"father": None if r["paternal_id"] == "0" else r["paternal_id"], "mother": None if r["maternal_id"] == "0" else r["maternal_id"], "sex": r["sex"], "affected": r["phenotype"] == "2"} for r in rows}


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("demo") / "out"
    assert scb.main(["--demo", "--output", str(out)]) == 0
    return out


# ------------------------------------------------------------------ demo


def test_demo_builds_three_cases_with_every_contract_file(demo_out):
    cases = sorted(p.name for p in (demo_out / "cases").iterdir())
    assert cases == ["DEMO-COMPHET", "DEMO-DENOVO", "DEMO-XR"]
    for case in cases:
        assert sorted(p.name for p in (demo_out / "cases" / case).iterdir()) == sorted(CASE_FILES)
    for name in ["report.md", "result.json", "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"]:
        assert (demo_out / name).is_file(), name


def test_every_file_a_case_holds_passes_its_contract(demo_out):
    for case_dir in sorted((demo_out / "cases").iterdir()):
        for name, contract in CONTRACT_OF.items():
            assert cio.validate_file(case_dir / name, cio.load_schema(contract)) == [], (case_dir.name, name)
        assert cio.check_variant_calls(case_dir / "variant_calls.json") == []
        assert cio.check_qc(case_dir / "qc.json", case_dir / "family.ped") == []


def test_spiked_genotypes_in_the_vcf_are_the_truth_and_fit_the_mode(demo_out):
    patterns = {"DEMO-DENOVO": "de_novo", "DEMO-COMPHET": "ar_comp_het", "DEMO-XR": "xr"}
    for case, pattern in patterns.items():
        case_dir = demo_out / "cases" / case
        truth = json.loads((case_dir / "truth.json").read_text(encoding="utf-8"))
        samples = _samples(case_dir / "calls.snv_indel.vcf")
        records = _records(case_dir / "calls.snv_indel.vcf")
        found = []
        for variant in truth["variants"]:
            parts = cio.parse_variant_key(variant["variant_key"])
            chrom = "chrM" if parts["contig"] == "MT" else "chr" + parts["contig"]
            hits = [r for r in records if r[0] == chrom and r[1] == str(parts["pos"]) and r[3] == parts["ref"] and r[4] == parts["alt"]]
            assert len(hits) == 1, variant["variant_key"]
            gt_index = hits[0][8].split(":").index("GT")
            gts = {s: cell.split(":")[gt_index] for s, cell in zip(samples, hits[0][9:])}
            assert gts == variant["genotypes"]
            found.append(gts)
        family = _family(case_dir)
        assert inh.fit_problems(pattern, found, family) == []
        assert truth["moi"] == inh.PATTERNS[pattern].moi


def test_the_report_says_which_contracts_are_provisional(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    for contract in ["variant-calls/0.9", "qc/0.9", "must-review/0.9"]:
        assert contract in report
    assert "not a medical device" in report


def test_outputs_hold_no_absolute_input_path(demo_out):
    for path in demo_out.rglob("*"):
        if path.is_file() and "reproducibility" not in path.parts:
            assert str(SKILL_DIR) not in path.read_text(encoding="utf-8"), path


def test_demo_writes_only_under_output(tmp_path):
    work = tmp_path / "cwd"
    work.mkdir()
    before = _tree(SKILL_DIR)
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "synthetic_case_builder.py"), "--demo", "--output", str(out)], cwd=work, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert list(work.iterdir()) == []
    after = {k: v for k, v in _tree(SKILL_DIR).items() if "__pycache__" not in k and ".hypothesis" not in k}
    assert after == {k: v for k, v in before.items() if "__pycache__" not in k and ".hypothesis" not in k}


def test_verify_accepts_the_demo_and_catches_a_changed_genotype(demo_out, tmp_path):
    assert scb.verify_output(demo_out) == []
    copy_dir = tmp_path / "copy"
    import shutil

    shutil.copytree(demo_out, copy_dir)
    vcf = copy_dir / "cases" / "DEMO-DENOVO" / "calls.snv_indel.vcf"
    lines = vcf.read_text(encoding="utf-8").split("\n")
    for i, line in enumerate(lines):
        if line.startswith("chr1\t1500000\t"):
            cells = line.split("\t")
            cells[9:] = [c.replace("0/0", "0/1", 1) if c.startswith("0/0") else c for c in cells[9:]]
            lines[i] = "\t".join(cells)
    vcf.write_text("\n".join(lines), encoding="utf-8")
    problems = scb.verify_output(copy_dir)
    assert problems and any("DEMO-DENOVO" in p for p in problems)


# --------------------------------------------------------------- properties


@settings(max_examples=6, deadline=None)
@given(seed=st.integers(0, 2**31))
def test_the_same_seed_builds_identical_files(tmp_path_factory, seed):
    tmp = tmp_path_factory.mktemp("same")
    plan = _plan(tmp, [_case("C1", "ar_comp_het", ["2-1400000-G-A", "2-1400250-CT-C"]), _case("C2", "xd", ["X-3000000-A-G"], packet="synthetic-pp-0001")])
    scb.build(plan, tmp / "a", seed=seed)
    scb.build(plan, tmp / "b", seed=seed)
    assert _tree(tmp / "a" / "cases") == _tree(tmp / "b" / "cases")
    truth = json.loads((tmp / "a" / "cases" / "C1" / "truth.json").read_text(encoding="utf-8"))
    assert truth["seed"] == seed


@settings(max_examples=5, deadline=None)
@given(order=st.permutations([0, 1, 2, 3]))
def test_output_does_not_depend_on_the_order_of_the_cases(tmp_path_factory, order):
    tmp = tmp_path_factory.mktemp("order")
    cases = [
        _case("A", "ad", ["1-1500000-C-T"]),
        _case("B", "ar_hom", ["7-1500000-G-A"]),
        _case("C", "xr", ["X-3000000-A-G"]),
        _case("D", "none", []),
    ]
    scb.build(_plan(tmp, cases), tmp / "ref")
    scb.build(_plan(tmp, [cases[i] for i in order]), tmp / "shuffled")
    assert _tree(tmp / "ref" / "cases") == _tree(tmp / "shuffled" / "cases")


def _keys_for(pattern: str, rng: random.Random) -> list[str]:
    contig = "X" if inh.PATTERNS[pattern].chromosome == "X" else rng.choice(["1", "2", "12", "21"])
    base = rng.randint(3_000_000, 9_000_000)
    keys = []
    for i in range(inh.PATTERNS[pattern].n_variants):
        ref = rng.choice("ACGT")
        alt = rng.choice([b for b in "ACGT" if b != ref])
        keys.append(f"{contig}-{base + 1000 * i}-{ref}-{alt}")
    return keys


@settings(max_examples=25, deadline=None)
@given(pattern=st.sampled_from(["ad", "de_novo", "ar_hom", "ar_comp_het", "xr", "xd"]), seed=st.integers(0, 2**31), packet=st.sampled_from(["synthetic-pp-0001", "synthetic-pp-0003", "synthetic-pp-0005"]))
def test_the_spiked_variant_is_always_in_truth_and_fits_in_every_member(tmp_path_factory, pattern, seed, packet):
    if pattern == "xr" and packet == "synthetic-pp-0001":  # a female proband; xr refuses her (tested below)
        packet = "synthetic-pp-0003"
    tmp = tmp_path_factory.mktemp("spike")
    keys = _keys_for(pattern, random.Random(seed))
    scb.build(_plan(tmp, [_case("P", pattern, keys, packet=packet)]), tmp / "out", seed=seed)
    case_dir = tmp / "out" / "cases" / "P"
    truth = json.loads((case_dir / "truth.json").read_text(encoding="utf-8"))
    assert truth["planted"] is True
    assert [v["variant_key"] for v in truth["variants"]] == keys
    family = _family(case_dir)
    assert set(truth["variants"][0]["genotypes"]) == set(family)
    assert inh.fit_problems(pattern, [v["genotypes"] for v in truth["variants"]], family) == []
    assert scb.verify_output(tmp / "out") == []


# ------------------------------------------------------------------- inputs


def test_the_phenopacket_written_holds_the_terms_and_nothing_that_gives_the_answer(tmp_path):
    packet = json.loads((DEMO / "phenopackets" / "synthetic-pp-0003.json").read_text(encoding="utf-8"))
    packet["interpretations"] = [{"id": "answer", "note": "synthetic stand-in for a diagnosis block"}]
    packet["diseases"] = [{"term": {"id": "OMIM:999999", "label": "SYNTHETIC-DISEASE"}}]
    source = tmp_path / "packet.json"
    source.write_text(json.dumps(packet), encoding="utf-8")
    case = _case("P", "xr", ["X-3000000-A-G"])
    case["phenopacket"] = str(source)
    scb.build(_plan(tmp_path, [case]), tmp_path / "out")
    written = json.loads((tmp_path / "out" / "cases" / "P" / "phenopacket.json").read_text(encoding="utf-8"))
    assert "interpretations" not in written and "diseases" not in written
    assert written["id"] == "P" and written["subject"]["id"] == "PROBAND"
    terms = {(f["type"]["id"], bool(f.get("excluded"))) for f in written["phenotypicFeatures"]}
    assert terms == {(f["type"]["id"], bool(f.get("excluded"))) for f in packet["phenotypicFeatures"]}
    rows = cio.read_tsv(tmp_path / "out" / "cases" / "P" / "hpo_terms.tsv", cio.load_schema("hpo-terms"))
    assert {(r["hpo_id"], r["status"] == "excluded") for r in rows} == terms
    truth = json.loads((tmp_path / "out" / "cases" / "P" / "truth.json").read_text(encoding="utf-8"))
    assert {t["id"] for t in truth["hpo_terms"]["observed"]} == {i for i, ex in terms if not ex}
    assert truth["source"]["phenopacket_id"] == "synthetic-pp-0003"


def test_a_template_record_at_the_spike_is_replaced(tmp_path):
    first = _records(DEMO / "synthetic_template_trio.vcf")[0]
    key = f"{first[0][3:]}-{first[1]}-{first[3]}-{'T' if first[4] != 'T' and first[3] != 'T' else 'G'}"
    scb.build(_plan(tmp_path, [_case("P", "de_novo", [key])]), tmp_path / "out")
    records = _records(tmp_path / "out" / "cases" / "P" / "calls.snv_indel.vcf")
    at = [r for r in records if r[0] == first[0] and r[1] == first[1]]
    assert len(at) == 1 and at[0][4] == key.split("-")[3]
    result = json.loads((tmp_path / "out" / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["cases"][0]["template_records_replaced"] == 1


def test_a_negative_case_keeps_the_template_records_and_plants_nothing(tmp_path):
    scb.build(_plan(tmp_path, [_case("N", "none", [])]), tmp_path / "out")
    case_dir = tmp_path / "out" / "cases" / "N"
    assert _records(case_dir / "calls.snv_indel.vcf") == _records(DEMO / "synthetic_template_trio.vcf")
    truth = json.loads((case_dir / "truth.json").read_text(encoding="utf-8"))
    assert truth["planted"] is False and truth["variants"] == [] and truth["gene_id"] is None


def test_records_stay_sorted_by_contig_and_position(demo_out):
    vcf = demo_out / "cases" / "DEMO-COMPHET" / "calls.snv_indel.vcf"
    order = [line.split("=", 2)[2].split(",")[0] for line in vcf.read_text(encoding="utf-8").splitlines() if line.startswith("##contig=<ID=")]
    keys = [(order.index(r[0]), int(r[1])) for r in _records(vcf)]
    assert keys == sorted(keys)


def test_a_config_file_overrides_a_default(tmp_path):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"spike_depth_min": 33, "spike_depth_max": 33}), encoding="utf-8")
    scb.build(_plan(tmp_path, [_case("P", "de_novo", ["1-1500000-C-T"])]), tmp_path / "out", config=config)
    record = next(r for r in _records(tmp_path / "out" / "cases" / "P" / "calls.snv_indel.vcf") if r[1] == "1500000")
    dp = record[8].split(":").index("DP")
    assert {cell.split(":")[dp] for cell in record[9:]} == {"33"}


def test_an_unknown_config_key_is_refused(tmp_path):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"spike_depth": 33}), encoding="utf-8")
    with pytest.raises(scb.BuildError, match="spike_depth"):
        scb.load_defaults(config)


def test_every_default_states_its_source():
    raw = json.loads((SKILL_DIR / "scb_defaults.json").read_text(encoding="utf-8"))
    for name, entry in raw.items():
        if name.startswith("_"):
            continue
        assert set(entry) == {"value", "source"} and entry["source"].strip(), name


BAD_CASES = [
    ("xr in a female proband", _case("P", "xr", ["X-3000000-A-G"], packet="synthetic-pp-0001"), "male"),
    ("autosomal pattern on X", _case("P", "ad", ["X-3000000-A-G"]), "autosome"),
    ("X pattern on an autosome", _case("P", "xd", ["1-3000000-A-G"]), "X"),
    ("X pattern in a PAR", _case("P", "xr", ["X-20000-A-G"]), "pseudoautosomal"),
    ("past the contig's end", _case("P", "ad", ["21-99999999-A-G"]), "length"),
    ("one variant for a compound", _case("P", "ar_comp_het", ["1-3000000-A-G"]), "2 variant"),
    ("symbolic allele", _case("P", "ad", ["1-3000000-3001000-N-<DEL>"]), "sequence"),
    ("not parsimonious", _case("P", "ad", ["1-3000000-AT-AG"]), "parsimonious"),
    ("gene missing", {**_case("P", "ad", ["1-3000000-A-G"]), "gene_id": None}, "gene"),
]


@pytest.mark.parametrize("label,case,message", BAD_CASES, ids=[b[0] for b in BAD_CASES])
def test_a_case_that_cannot_be_built_is_refused(tmp_path, label, case, message):
    with pytest.raises(scb.BuildError, match=message):
        scb.build(_plan(tmp_path, [case]), tmp_path / "out")


def test_a_contig_the_template_lacks_is_refused(tmp_path):
    vcf = tmp_path / "no_chr22.vcf"
    vcf.write_text("".join(line for line in (DEMO / "synthetic_template_trio.vcf").read_text(encoding="utf-8").splitlines(keepends=True) if not line.startswith("##contig=<ID=chr22,")), encoding="utf-8")
    with pytest.raises(scb.BuildError, match="contig chr22"):
        scb.build(_plan(tmp_path, [_case("P", "ad", ["22-3000000-A-G"])], template_vcf=str(vcf)), tmp_path / "out")


def test_duplicate_case_ids_are_refused(tmp_path):
    with pytest.raises(scb.BuildError, match="twice"):
        scb.build(_plan(tmp_path, [_case("P", "ad", ["1-3000000-A-G"]), _case("P", "ad", ["1-3000500-A-G"])]), tmp_path / "out")


def test_a_template_that_is_not_a_trio_is_refused(tmp_path):
    ped = tmp_path / "duo.ped"
    ped.write_text("F\tPROBAND\t0\tMOTHER\t1\t2\nF\tMOTHER\t0\t0\t2\t1\n", encoding="utf-8")
    with pytest.raises(scb.BuildError, match="trio"):
        scb.build(_plan(tmp_path, [_case("P", "ad", ["1-3000000-A-G"])], template_ped=str(ped)), tmp_path / "out")


def test_an_output_folder_with_cases_is_not_overwritten(tmp_path):
    plan = _plan(tmp_path, [_case("P", "ad", ["1-3000000-A-G"])])
    scb.build(plan, tmp_path / "out")
    with pytest.raises(scb.BuildError, match="already"):
        scb.build(plan, tmp_path / "out")


def test_an_invalid_phenopacket_is_refused(tmp_path):
    packet = json.loads((DEMO / "phenopackets" / "synthetic-pp-0003.json").read_text(encoding="utf-8"))
    packet["phenotypicFeatures"][0]["negated"] = True  # version 1's flag; the profile refuses it
    source = tmp_path / "packet.json"
    source.write_text(json.dumps(packet), encoding="utf-8")
    case = _case("P", "xr", ["X-3000000-A-G"])
    case["phenopacket"] = str(source)
    with pytest.raises(scb.BuildError, match="phenopacket"):
        scb.build(_plan(tmp_path, [case]), tmp_path / "out")


def test_the_case_seed_depends_on_the_seed_and_the_case_only():
    assert scb.case_seed(1, "A") == scb.case_seed(1, "A")
    assert scb.case_seed(1, "A") != scb.case_seed(2, "A")
    assert scb.case_seed(1, "A") != scb.case_seed(1, "B")


def test_the_level2_plan_builds_twenty_cases_covering_every_pattern(tmp_path):
    out = tmp_path / "out"
    scb.build(SKILL_DIR / "examples" / "level2_plan.json", out)
    plan = json.loads((SKILL_DIR / "examples" / "level2_plan.json").read_text(encoding="utf-8"))
    assert len(plan["cases"]) == 20
    assert {c["pattern"] for c in plan["cases"]} == set(inh.PATTERNS)
    assert len(list((out / "cases").iterdir())) == 20
    assert scb.verify_output(out) == []


# ------------------------------------------------------------------ snapshot


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("synthetic-case-builder", tmp_path) == snapshot({'cases/DEMO-COMPHET/calls.snv_indel.vcf': """\
##fileformat=VCFv4.2
##source=synthetic template trio for synthetic-case-builder; synthetic rows in the layout of an nf-core/raredisease 4.0.0 small-variant VCF; not real calls
##FILTER=<ID=PASS,Description="All filters passed">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype Likelihoods">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">
##INFO=<ID=AQ,Number=A,Type=Integer,Description="Allele Quality score reflecting evidence for each alternate allele (Phred scale)">
##INFO=<ID=FOUND_IN,Number=1,Type=String,Description="Program that called the variant">
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr4,length=190214555>
##contig=<ID=chr5,length=181538259>
##contig=<ID=chr6,length=170805979>
##contig=<ID=chr7,length=159345973>
##contig=<ID=chr8,length=145138636>
##contig=<ID=chr9,length=138394717>
##contig=<ID=chr10,length=133797422>
##contig=<ID=chr11,length=135086622>
##contig=<ID=chr12,length=133275309>
##contig=<ID=chr13,length=114364328>
##contig=<ID=chr14,length=107043718>
##contig=<ID=chr15,length=101991189>
##contig=<ID=chr16,length=90338345>
##contig=<ID=chr17,length=83257441>
##contig=<ID=chr18,length=80373285>
##contig=<ID=chr19,length=58617616>
##contig=<ID=chr20,length=64444167>
##contig=<ID=chr21,length=46709983>
##contig=<ID=chr22,length=50818468>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	PROBAND	MOTHER	FATHER
chr1	1073053	chr1_1073053_G_C	G	C	31	.	AF=0.333333;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:34:18,16:45:40,0,50	0/1:22:10,12:31:40,0,50	0/0:23:23,0:49:0,60,600
chr1	1284368	chr1_1284368_C_A	C	A	43	.	AF=0.666667;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:13,14:42:40,0,50	1/1:31:0,31:30:55,50,0	0/1:42:21,21:44:40,0,50
chr1	1333494	chr1_1333494_A_C	A	C	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:41:0,60,600	0/1:28:15,13:34:40,0,50	0/1:43:26,17:48:40,0,50
chr1	1570948	chr1_1570948_C_G	C	G	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:40:23,17:33:40,0,50	0/0:39:39,0:33:0,60,600	0/1:23:13,10:49:40,0,50
chr1	1623542	chr1_1623542_A_T	A	T	34	.	AF=0.166667;AQ=34;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:49:0,60,600	0/1:35:19,16:45:40,0,50	0/0:40:40,0:45:0,60,600
chr1	1686181	chr1_1686181_T_A	T	A	55	.	AF=0.833333;AQ=55;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:41:0,41:50:55,50,0	1/1:44:0,44:44:55,50,0	0/1:28:15,13:37:40,0,50
chr1	1794441	chr1_1794441_C_T	C	T	58	.	AF=0.166667;AQ=58;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:44:44,0:48:0,60,600	0/1:25:11,14:42:40,0,50	0/0:45:45,0:31:0,60,600
chr1	1848621	chr1_1848621_C_T	C	T	45	.	AF=0.166667;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:43:43,0:35:0,60,600	0/1:44:23,21:39:40,0,50	0/0:23:23,0:42:0,60,600
chr1	1875434	chr1_1875434_A_G	A	G	50	.	AF=0.5;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:41:21,20:45:40,0,50	0/1:43:24,19:47:40,0,50	0/1:23:9,14:39:40,0,50
chr1	1908289	chr1_1908289_C_T	C	T	33	.	AF=0.833333;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:42:0,42:38:55,50,0	0/1:35:14,21:38:40,0,50	1/1:21:0,21:44:55,50,0
chr1	1910010	chr1_1910010_T_A	T	A	42	.	AF=0.833333;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:45:0,45:44:55,50,0	1/1:21:0,21:39:55,50,0	0/1:37:16,21:40:40,0,50
chr1	1944657	chr1_1944657_T_G	T	G	42	.	AF=0.666667;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:39:0,39:47:55,50,0	0/1:38:21,17:45:40,0,50	0/1:45:24,21:42:40,0,50
chr2	1013905	chr2_1013905_C_G	C	G	57	.	AF=1;AQ=57;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:33:55,50,0	1/1:36:0,36:34:55,50,0	1/1:29:0,29:35:55,50,0
chr2	1396953	chr2_1396953_T_A	T	A	56	.	AF=0.833333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:40:0,40:30:55,50,0	1/1:39:0,39:31:55,50,0	0/1:34:22,12:50:40,0,50
chr2	1400000	chr2_1400000_G_A	G	A	50	.	.	GT:DP:AD:GQ:PL	0/1:44:24,20:50:.	0/1:29:16,13:50:.	0/0:32:32,0:50:.
chr2	1400250	chr2_1400250_CT_C	CT	C	50	.	.	GT:DP:AD:GQ:PL	0/1:29:17,12:50:.	0/0:37:37,0:50:.	0/1:27:11,16:50:.
chr2	1400418	chr2_1400418_A_T	A	T	53	.	AF=0.666667;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:23:16,7:45:40,0,50	0/1:21:8,13:37:40,0,50	1/1:33:0,33:32:55,50,0
chr2	1734948	chr2_1734948_G_T	G	T	47	.	AF=0.833333;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:48:55,50,0	1/1:20:0,20:39:55,50,0	0/1:44:18,26:42:40,0,50
chr2	1753071	chr2_1753071_C_T	C	T	54	.	AF=0.666667;AQ=54;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:43:55,50,0	0/1:21:9,12:40:40,0,50	0/1:20:11,9:42:40,0,50
chr2	1829448	chr2_1829448_T_A	T	A	47	.	AF=0.5;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:35:21,14:30:40,0,50	0/0:44:44,0:34:0,60,600	1/1:39:0,39:43:55,50,0
chr7	1266603	chr7_1266603_C_A	C	A	31	.	AF=0.5;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:36:18,18:48:40,0,50	0/1:38:13,25:40:40,0,50	0/1:26:14,12:45:40,0,50
chr7	1313255	chr7_1313255_C_T	C	T	33	.	AF=0.5;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:31:17,14:43:40,0,50	0/0:29:29,0:33:0,60,600	1/1:21:0,21:37:55,50,0
chr7	1361570	chr7_1361570_A_C	A	C	46	.	AF=0.333333;AQ=46;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:16,11:32:40,0,50	0/0:29:29,0:46:0,60,600	0/1:22:14,8:33:40,0,50
chr7	1489245	chr7_1489245_G_C	G	C	45	.	AF=0.333333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:30:15,15:46:40,0,50	0/1:42:27,15:37:40,0,50	0/0:44:44,0:37:0,60,600
chr7	1619969	chr7_1619969_G_C	G	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:43:0,43:35:55,50,0	0/1:29:18,11:43:40,0,50	0/1:40:18,22:43:40,0,50
chr7	1749348	chr7_1749348_G_A	G	A	39	.	AF=0.5;AQ=39;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:43:15,28:39:40,0,50	0/0:34:34,0:31:0,60,600	1/1:35:0,35:43:55,50,0
chr12	1293714	chr12_1293714_T_A	T	A	40	.	AF=0.166667;AQ=40;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:45:0,60,600	0/1:41:23,18:33:40,0,50	0/0:43:43,0:35:0,60,600
chr12	1338134	chr12_1338134_T_A	T	A	45	.	AF=0.833333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:38:55,50,0	0/1:41:25,16:41:40,0,50	1/1:42:0,42:36:55,50,0
chr12	1667332	chr12_1667332_C_T	C	T	52	.	AF=0.166667;AQ=52;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:31:31,0:46:0,60,600	0/1:45:19,26:31:40,0,50	0/0:43:43,0:38:0,60,600
chr12	1682082	chr12_1682082_G_T	G	T	48	.	AF=0.833333;AQ=48;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:31:55,50,0	1/1:36:0,36:30:55,50,0	0/1:35:17,18:34:40,0,50
chr12	1697104	chr12_1697104_C_T	C	T	47	.	AF=1;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:24:0,24:50:55,50,0	1/1:33:0,33:33:55,50,0	1/1:32:0,32:41:55,50,0
chr12	1906427	chr12_1906427_G_C	G	C	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:38:38,0:41:0,60,600	0/1:26:11,15:31:40,0,50	0/0:36:36,0:35:0,60,600
chrX	1239741	chrX_1239741_C_G	C	G	45	.	AF=1;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:28:0,28:32:55,50,0	1/1:42:0,42:31:55,50,0	1/1:43:0,43:47:55,50,0
chrX	1327797	chrX_1327797_G_T	G	T	43	.	AF=1;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:39:55,50,0	1/1:35:0,35:49:55,50,0	1/1:44:0,44:42:55,50,0
chrX	1554635	chrX_1554635_G_C	G	C	53	.	AF=0.833333;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:30:55,50,0	0/1:30:14,16:43:40,0,50	1/1:21:0,21:41:55,50,0
chrX	1589474	chrX_1589474_A_C	A	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:34:0,34:32:55,50,0	1/1:22:0,22:47:55,50,0	0/0:31:31,0:31:0,60,600
chrX	1776820	chrX_1776820_C_A	C	A	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:35:35,0:43:0,60,600	0/1:20:11,9:36:40,0,50	0/0:25:25,0:47:0,60,600
chrX	1882243	chrX_1882243_T_A	T	A	51	.	AF=0.166667;AQ=51;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:22:22,0:31:0,60,600	0/1:28:11,17:30:40,0,50	0/0:42:42,0:43:0,60,600
""", 'cases/DEMO-COMPHET/family.ped': """\
DEMO-COMPHET	PROBAND	FATHER	MOTHER	2	2
DEMO-COMPHET	MOTHER	0	0	2	1
DEMO-COMPHET	FATHER	0	0	1	1
""", 'cases/DEMO-COMPHET/hpo_terms.tsv': """\
#contract=hpo-terms/1.0
case_id	subject	relative	hpo_id	hpo_label	status	quote	quote_start	quote_end	report_sha256	hpo_release	producer_skill	producer_version	model	effort
DEMO-COMPHET	proband		HP:0000316	Hypertelorism	excluded					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-COMPHET	proband		HP:0000486	Strabismus	observed					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-COMPHET	proband		HP:0001250	Seizure	observed					2026-09-01	synthetic-case-builder	0.1.0		
""", 'cases/DEMO-COMPHET/must_review.tsv': """\
#contract=must-review/0.9
case_id	sample_id	sample_role	call_type	status	gene_id	gene_symbol	locus	genome_build	contig	start	end	measure	values	value_intervals	locus_coverage	filters	tool_calls	catalogue_normal_max	catalogue_pathologic_min	reference_source	inheritance_mode	disease_label	tool	tool_version	source_file	detail
DEMO-COMPHET	PROBAND	proband	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	PROBAND	proband	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	PROBAND	proband	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	MOTHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	MOTHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	MOTHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	FATHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	FATHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-COMPHET	FATHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
""", 'cases/DEMO-COMPHET/phenopacket.json': """\
{
  "id": "DEMO-COMPHET",
  "subject": {
    "id": "PROBAND",
    "sex": "FEMALE"
  },
  "phenotypicFeatures": [
    {
      "type": {
        "id": "HP:0000486",
        "label": "Strabismus"
      }
    },
    {
      "type": {
        "id": "HP:0001250",
        "label": "Seizure"
      }
    },
    {
      "type": {
        "id": "HP:0000316",
        "label": "Hypertelorism"
      },
      "excluded": true
    }
  ],
  "metaData": {
    "created": "<TIMESTAMP>",
    "createdBy": "synthetic-case-builder 0.1.0",
    "resources": [
      {
        "id": "hp",
        "name": "human phenotype ontology",
        "url": "http://purl.obolibrary.org/obo/hp.owl",
        "version": "2026-09-01",
        "namespacePrefix": "HP",
        "iriPrefix": "http://purl.obolibrary.org/obo/HP_"
      }
    ],
    "phenopacketSchemaVersion": "2.0"
  }
}
""", 'cases/DEMO-COMPHET/qc.json': """\
{
  "contract": "qc/0.9",
  "case_id": "DEMO-COMPHET",
  "genome_build": "GRCh38",
  "samples": [
    "PROBAND",
    "MOTHER",
    "FATHER"
  ],
  "overall_status": "pass",
  "checks": [
    {
      "check": "sex",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "female",
      "expected": "female",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "female",
      "expected": "female",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "male",
      "expected": "male",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "MOTHER",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.0,
      "expected": 0.0,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-COMPHET/truth.json': """\
{
  "contract": "truth/1.0",
  "case_id": "DEMO-COMPHET",
  "seed": 20261206,
  "genome_build": "GRCh38",
  "planted": true,
  "gene_id": "HGNC:99999902",
  "gene_symbol": "FAKE2",
  "moi": "AR",
  "variants": [
    {
      "variant_key": "2-1400000-G-A",
      "genotypes": {
        "PROBAND": "0/1",
        "MOTHER": "0/1",
        "FATHER": "0/0"
      },
      "clinvar": {
        "status": "not_checked",
        "variation_id": null,
        "classification": null,
        "checked": null,
        "release": null
      }
    },
    {
      "variant_key": "2-1400250-CT-C",
      "genotypes": {
        "PROBAND": "0/1",
        "MOTHER": "0/0",
        "FATHER": "0/1"
      },
      "clinvar": {
        "status": "not_checked",
        "variation_id": null,
        "classification": null,
        "checked": null,
        "release": null
      }
    }
  ],
  "hpo_terms": {
    "observed": [
      {
        "id": "HP:0000486",
        "label": "Strabismus"
      },
      {
        "id": "HP:0001250",
        "label": "Seizure"
      }
    ],
    "excluded": [
      {
        "id": "HP:0000316",
        "label": "Hypertelorism"
      }
    ]
  },
  "rna_signal": null,
  "source": {
    "phenopacket_id": "synthetic-pp-0002",
    "template_vcf": "synthetic_template_trio.vcf",
    "source_paper": null,
    "gene_first_disease_report": null,
    "note": "Synthetic case built by synthetic-case-builder 0.1.0; pattern ar_comp_het."
  },
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-COMPHET/variant_calls.json': """\
{
  "contract": "variant-calls/0.9",
  "case_id": "DEMO-COMPHET",
  "genome_build": "GRCh38",
  "contig_style": "chr",
  "reference": {
    "name": "not stated in the template VCF",
    "sha256": null
  },
  "proband_id": "PROBAND",
  "pedigree": {
    "path": "family.ped",
    "sha256": "08e105b343ec87378922c57f01fcfc4bd325a06db1bff8c11006f1474eecd6b1"
  },
  "files": [
    {
      "path": "calls.snv_indel.vcf",
      "sha256": "1bd9592a98523c45589dd066b69509dd3e7cf389e4401206301b95b868ec9fd1",
      "variant_class": "snv_indel",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "deepvariant",
        "synthetic-case-builder"
      ],
      "normalised": false,
      "info_fields": [],
      "format_fields": []
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-DENOVO/calls.snv_indel.vcf': """\
##fileformat=VCFv4.2
##source=synthetic template trio for synthetic-case-builder; synthetic rows in the layout of an nf-core/raredisease 4.0.0 small-variant VCF; not real calls
##FILTER=<ID=PASS,Description="All filters passed">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype Likelihoods">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">
##INFO=<ID=AQ,Number=A,Type=Integer,Description="Allele Quality score reflecting evidence for each alternate allele (Phred scale)">
##INFO=<ID=FOUND_IN,Number=1,Type=String,Description="Program that called the variant">
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr4,length=190214555>
##contig=<ID=chr5,length=181538259>
##contig=<ID=chr6,length=170805979>
##contig=<ID=chr7,length=159345973>
##contig=<ID=chr8,length=145138636>
##contig=<ID=chr9,length=138394717>
##contig=<ID=chr10,length=133797422>
##contig=<ID=chr11,length=135086622>
##contig=<ID=chr12,length=133275309>
##contig=<ID=chr13,length=114364328>
##contig=<ID=chr14,length=107043718>
##contig=<ID=chr15,length=101991189>
##contig=<ID=chr16,length=90338345>
##contig=<ID=chr17,length=83257441>
##contig=<ID=chr18,length=80373285>
##contig=<ID=chr19,length=58617616>
##contig=<ID=chr20,length=64444167>
##contig=<ID=chr21,length=46709983>
##contig=<ID=chr22,length=50818468>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	PROBAND	MOTHER	FATHER
chr1	1073053	chr1_1073053_G_C	G	C	31	.	AF=0.333333;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:34:18,16:45:40,0,50	0/1:22:10,12:31:40,0,50	0/0:23:23,0:49:0,60,600
chr1	1284368	chr1_1284368_C_A	C	A	43	.	AF=0.666667;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:13,14:42:40,0,50	1/1:31:0,31:30:55,50,0	0/1:42:21,21:44:40,0,50
chr1	1333494	chr1_1333494_A_C	A	C	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:41:0,60,600	0/1:28:15,13:34:40,0,50	0/1:43:26,17:48:40,0,50
chr1	1500000	chr1_1500000_C_T	C	T	50	.	.	GT:DP:AD:GQ:PL	0/1:33:20,13:50:.	0/0:29:29,0:50:.	0/0:37:37,0:50:.
chr1	1570948	chr1_1570948_C_G	C	G	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:40:23,17:33:40,0,50	0/0:39:39,0:33:0,60,600	0/1:23:13,10:49:40,0,50
chr1	1623542	chr1_1623542_A_T	A	T	34	.	AF=0.166667;AQ=34;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:49:0,60,600	0/1:35:19,16:45:40,0,50	0/0:40:40,0:45:0,60,600
chr1	1686181	chr1_1686181_T_A	T	A	55	.	AF=0.833333;AQ=55;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:41:0,41:50:55,50,0	1/1:44:0,44:44:55,50,0	0/1:28:15,13:37:40,0,50
chr1	1794441	chr1_1794441_C_T	C	T	58	.	AF=0.166667;AQ=58;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:44:44,0:48:0,60,600	0/1:25:11,14:42:40,0,50	0/0:45:45,0:31:0,60,600
chr1	1848621	chr1_1848621_C_T	C	T	45	.	AF=0.166667;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:43:43,0:35:0,60,600	0/1:44:23,21:39:40,0,50	0/0:23:23,0:42:0,60,600
chr1	1875434	chr1_1875434_A_G	A	G	50	.	AF=0.5;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:41:21,20:45:40,0,50	0/1:43:24,19:47:40,0,50	0/1:23:9,14:39:40,0,50
chr1	1908289	chr1_1908289_C_T	C	T	33	.	AF=0.833333;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:42:0,42:38:55,50,0	0/1:35:14,21:38:40,0,50	1/1:21:0,21:44:55,50,0
chr1	1910010	chr1_1910010_T_A	T	A	42	.	AF=0.833333;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:45:0,45:44:55,50,0	1/1:21:0,21:39:55,50,0	0/1:37:16,21:40:40,0,50
chr1	1944657	chr1_1944657_T_G	T	G	42	.	AF=0.666667;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:39:0,39:47:55,50,0	0/1:38:21,17:45:40,0,50	0/1:45:24,21:42:40,0,50
chr2	1013905	chr2_1013905_C_G	C	G	57	.	AF=1;AQ=57;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:33:55,50,0	1/1:36:0,36:34:55,50,0	1/1:29:0,29:35:55,50,0
chr2	1396953	chr2_1396953_T_A	T	A	56	.	AF=0.833333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:40:0,40:30:55,50,0	1/1:39:0,39:31:55,50,0	0/1:34:22,12:50:40,0,50
chr2	1400418	chr2_1400418_A_T	A	T	53	.	AF=0.666667;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:23:16,7:45:40,0,50	0/1:21:8,13:37:40,0,50	1/1:33:0,33:32:55,50,0
chr2	1734948	chr2_1734948_G_T	G	T	47	.	AF=0.833333;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:48:55,50,0	1/1:20:0,20:39:55,50,0	0/1:44:18,26:42:40,0,50
chr2	1753071	chr2_1753071_C_T	C	T	54	.	AF=0.666667;AQ=54;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:43:55,50,0	0/1:21:9,12:40:40,0,50	0/1:20:11,9:42:40,0,50
chr2	1829448	chr2_1829448_T_A	T	A	47	.	AF=0.5;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:35:21,14:30:40,0,50	0/0:44:44,0:34:0,60,600	1/1:39:0,39:43:55,50,0
chr7	1266603	chr7_1266603_C_A	C	A	31	.	AF=0.5;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:36:18,18:48:40,0,50	0/1:38:13,25:40:40,0,50	0/1:26:14,12:45:40,0,50
chr7	1313255	chr7_1313255_C_T	C	T	33	.	AF=0.5;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:31:17,14:43:40,0,50	0/0:29:29,0:33:0,60,600	1/1:21:0,21:37:55,50,0
chr7	1361570	chr7_1361570_A_C	A	C	46	.	AF=0.333333;AQ=46;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:16,11:32:40,0,50	0/0:29:29,0:46:0,60,600	0/1:22:14,8:33:40,0,50
chr7	1489245	chr7_1489245_G_C	G	C	45	.	AF=0.333333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:30:15,15:46:40,0,50	0/1:42:27,15:37:40,0,50	0/0:44:44,0:37:0,60,600
chr7	1619969	chr7_1619969_G_C	G	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:43:0,43:35:55,50,0	0/1:29:18,11:43:40,0,50	0/1:40:18,22:43:40,0,50
chr7	1749348	chr7_1749348_G_A	G	A	39	.	AF=0.5;AQ=39;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:43:15,28:39:40,0,50	0/0:34:34,0:31:0,60,600	1/1:35:0,35:43:55,50,0
chr12	1293714	chr12_1293714_T_A	T	A	40	.	AF=0.166667;AQ=40;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:45:0,60,600	0/1:41:23,18:33:40,0,50	0/0:43:43,0:35:0,60,600
chr12	1338134	chr12_1338134_T_A	T	A	45	.	AF=0.833333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:38:55,50,0	0/1:41:25,16:41:40,0,50	1/1:42:0,42:36:55,50,0
chr12	1667332	chr12_1667332_C_T	C	T	52	.	AF=0.166667;AQ=52;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:31:31,0:46:0,60,600	0/1:45:19,26:31:40,0,50	0/0:43:43,0:38:0,60,600
chr12	1682082	chr12_1682082_G_T	G	T	48	.	AF=0.833333;AQ=48;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:31:55,50,0	1/1:36:0,36:30:55,50,0	0/1:35:17,18:34:40,0,50
chr12	1697104	chr12_1697104_C_T	C	T	47	.	AF=1;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:24:0,24:50:55,50,0	1/1:33:0,33:33:55,50,0	1/1:32:0,32:41:55,50,0
chr12	1906427	chr12_1906427_G_C	G	C	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:38:38,0:41:0,60,600	0/1:26:11,15:31:40,0,50	0/0:36:36,0:35:0,60,600
chrX	1239741	chrX_1239741_C_G	C	G	45	.	AF=1;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:28:0,28:32:55,50,0	1/1:42:0,42:31:55,50,0	1/1:43:0,43:47:55,50,0
chrX	1327797	chrX_1327797_G_T	G	T	43	.	AF=1;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:39:55,50,0	1/1:35:0,35:49:55,50,0	1/1:44:0,44:42:55,50,0
chrX	1554635	chrX_1554635_G_C	G	C	53	.	AF=0.833333;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:30:55,50,0	0/1:30:14,16:43:40,0,50	1/1:21:0,21:41:55,50,0
chrX	1589474	chrX_1589474_A_C	A	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:34:0,34:32:55,50,0	1/1:22:0,22:47:55,50,0	0/0:31:31,0:31:0,60,600
chrX	1776820	chrX_1776820_C_A	C	A	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:35:35,0:43:0,60,600	0/1:20:11,9:36:40,0,50	0/0:25:25,0:47:0,60,600
chrX	1882243	chrX_1882243_T_A	T	A	51	.	AF=0.166667;AQ=51;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:22:22,0:31:0,60,600	0/1:28:11,17:30:40,0,50	0/0:42:42,0:43:0,60,600
""", 'cases/DEMO-DENOVO/family.ped': """\
DEMO-DENOVO	PROBAND	FATHER	MOTHER	2	2
DEMO-DENOVO	MOTHER	0	0	2	1
DEMO-DENOVO	FATHER	0	0	1	1
""", 'cases/DEMO-DENOVO/hpo_terms.tsv': """\
#contract=hpo-terms/1.0
case_id	subject	relative	hpo_id	hpo_label	status	quote	quote_start	quote_end	report_sha256	hpo_release	producer_skill	producer_version	model	effort
DEMO-DENOVO	proband		HP:0001159	Syndactyly	observed					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-DENOVO	proband		HP:0001250	Seizure	excluded					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-DENOVO	proband		HP:0001363	Craniosynostosis	observed					2026-09-01	synthetic-case-builder	0.1.0		
""", 'cases/DEMO-DENOVO/must_review.tsv': """\
#contract=must-review/0.9
case_id	sample_id	sample_role	call_type	status	gene_id	gene_symbol	locus	genome_build	contig	start	end	measure	values	value_intervals	locus_coverage	filters	tool_calls	catalogue_normal_max	catalogue_pathologic_min	reference_source	inheritance_mode	disease_label	tool	tool_version	source_file	detail
DEMO-DENOVO	PROBAND	proband	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	PROBAND	proband	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	PROBAND	proband	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	MOTHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	MOTHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	MOTHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	FATHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	FATHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-DENOVO	FATHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
""", 'cases/DEMO-DENOVO/phenopacket.json': """\
{
  "id": "DEMO-DENOVO",
  "subject": {
    "id": "PROBAND",
    "sex": "FEMALE"
  },
  "phenotypicFeatures": [
    {
      "type": {
        "id": "HP:0001159",
        "label": "Syndactyly"
      }
    },
    {
      "type": {
        "id": "HP:0001363",
        "label": "Craniosynostosis"
      }
    },
    {
      "type": {
        "id": "HP:0001250",
        "label": "Seizure"
      },
      "excluded": true
    }
  ],
  "metaData": {
    "created": "<TIMESTAMP>",
    "createdBy": "synthetic-case-builder 0.1.0",
    "resources": [
      {
        "id": "hp",
        "name": "human phenotype ontology",
        "url": "http://purl.obolibrary.org/obo/hp.owl",
        "version": "2026-09-01",
        "namespacePrefix": "HP",
        "iriPrefix": "http://purl.obolibrary.org/obo/HP_"
      }
    ],
    "phenopacketSchemaVersion": "2.0"
  }
}
""", 'cases/DEMO-DENOVO/qc.json': """\
{
  "contract": "qc/0.9",
  "case_id": "DEMO-DENOVO",
  "genome_build": "GRCh38",
  "samples": [
    "PROBAND",
    "MOTHER",
    "FATHER"
  ],
  "overall_status": "pass",
  "checks": [
    {
      "check": "sex",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "female",
      "expected": "female",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "female",
      "expected": "female",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "male",
      "expected": "male",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "MOTHER",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.0,
      "expected": 0.0,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-DENOVO/truth.json': """\
{
  "contract": "truth/1.0",
  "case_id": "DEMO-DENOVO",
  "seed": 20261206,
  "genome_build": "GRCh38",
  "planted": true,
  "gene_id": "HGNC:99999901",
  "gene_symbol": "FAKE1",
  "moi": "AD",
  "variants": [
    {
      "variant_key": "1-1500000-C-T",
      "genotypes": {
        "PROBAND": "0/1",
        "MOTHER": "0/0",
        "FATHER": "0/0"
      },
      "clinvar": {
        "status": "not_checked",
        "variation_id": null,
        "classification": null,
        "checked": null,
        "release": null
      }
    }
  ],
  "hpo_terms": {
    "observed": [
      {
        "id": "HP:0001159",
        "label": "Syndactyly"
      },
      {
        "id": "HP:0001363",
        "label": "Craniosynostosis"
      }
    ],
    "excluded": [
      {
        "id": "HP:0001250",
        "label": "Seizure"
      }
    ]
  },
  "rna_signal": null,
  "source": {
    "phenopacket_id": "synthetic-pp-0001",
    "template_vcf": "synthetic_template_trio.vcf",
    "source_paper": null,
    "gene_first_disease_report": null,
    "note": "Synthetic case built by synthetic-case-builder 0.1.0; pattern de_novo."
  },
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-DENOVO/variant_calls.json': """\
{
  "contract": "variant-calls/0.9",
  "case_id": "DEMO-DENOVO",
  "genome_build": "GRCh38",
  "contig_style": "chr",
  "reference": {
    "name": "not stated in the template VCF",
    "sha256": null
  },
  "proband_id": "PROBAND",
  "pedigree": {
    "path": "family.ped",
    "sha256": "af70cbd78929b70df465439e7907f25a73ec17cdc4aaf4d2e99cbf11d3858ffe"
  },
  "files": [
    {
      "path": "calls.snv_indel.vcf",
      "sha256": "606609598c3142aa29c7d6087a6215b6afa6d04261c5df1131d65ea886b9474b",
      "variant_class": "snv_indel",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "deepvariant",
        "synthetic-case-builder"
      ],
      "normalised": false,
      "info_fields": [],
      "format_fields": []
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-XR/calls.snv_indel.vcf': """\
##fileformat=VCFv4.2
##source=synthetic template trio for synthetic-case-builder; synthetic rows in the layout of an nf-core/raredisease 4.0.0 small-variant VCF; not real calls
##FILTER=<ID=PASS,Description="All filters passed">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype Likelihoods">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">
##INFO=<ID=AQ,Number=A,Type=Integer,Description="Allele Quality score reflecting evidence for each alternate allele (Phred scale)">
##INFO=<ID=FOUND_IN,Number=1,Type=String,Description="Program that called the variant">
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr4,length=190214555>
##contig=<ID=chr5,length=181538259>
##contig=<ID=chr6,length=170805979>
##contig=<ID=chr7,length=159345973>
##contig=<ID=chr8,length=145138636>
##contig=<ID=chr9,length=138394717>
##contig=<ID=chr10,length=133797422>
##contig=<ID=chr11,length=135086622>
##contig=<ID=chr12,length=133275309>
##contig=<ID=chr13,length=114364328>
##contig=<ID=chr14,length=107043718>
##contig=<ID=chr15,length=101991189>
##contig=<ID=chr16,length=90338345>
##contig=<ID=chr17,length=83257441>
##contig=<ID=chr18,length=80373285>
##contig=<ID=chr19,length=58617616>
##contig=<ID=chr20,length=64444167>
##contig=<ID=chr21,length=46709983>
##contig=<ID=chr22,length=50818468>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	PROBAND	MOTHER	FATHER
chr1	1073053	chr1_1073053_G_C	G	C	31	.	AF=0.333333;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:34:18,16:45:40,0,50	0/1:22:10,12:31:40,0,50	0/0:23:23,0:49:0,60,600
chr1	1284368	chr1_1284368_C_A	C	A	43	.	AF=0.666667;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:13,14:42:40,0,50	1/1:31:0,31:30:55,50,0	0/1:42:21,21:44:40,0,50
chr1	1333494	chr1_1333494_A_C	A	C	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:41:0,60,600	0/1:28:15,13:34:40,0,50	0/1:43:26,17:48:40,0,50
chr1	1570948	chr1_1570948_C_G	C	G	56	.	AF=0.333333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:40:23,17:33:40,0,50	0/0:39:39,0:33:0,60,600	0/1:23:13,10:49:40,0,50
chr1	1623542	chr1_1623542_A_T	A	T	34	.	AF=0.166667;AQ=34;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:49:0,60,600	0/1:35:19,16:45:40,0,50	0/0:40:40,0:45:0,60,600
chr1	1686181	chr1_1686181_T_A	T	A	55	.	AF=0.833333;AQ=55;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:41:0,41:50:55,50,0	1/1:44:0,44:44:55,50,0	0/1:28:15,13:37:40,0,50
chr1	1794441	chr1_1794441_C_T	C	T	58	.	AF=0.166667;AQ=58;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:44:44,0:48:0,60,600	0/1:25:11,14:42:40,0,50	0/0:45:45,0:31:0,60,600
chr1	1848621	chr1_1848621_C_T	C	T	45	.	AF=0.166667;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:43:43,0:35:0,60,600	0/1:44:23,21:39:40,0,50	0/0:23:23,0:42:0,60,600
chr1	1875434	chr1_1875434_A_G	A	G	50	.	AF=0.5;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:41:21,20:45:40,0,50	0/1:43:24,19:47:40,0,50	0/1:23:9,14:39:40,0,50
chr1	1908289	chr1_1908289_C_T	C	T	33	.	AF=0.833333;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:42:0,42:38:55,50,0	0/1:35:14,21:38:40,0,50	1/1:21:0,21:44:55,50,0
chr1	1910010	chr1_1910010_T_A	T	A	42	.	AF=0.833333;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:45:0,45:44:55,50,0	1/1:21:0,21:39:55,50,0	0/1:37:16,21:40:40,0,50
chr1	1944657	chr1_1944657_T_G	T	G	42	.	AF=0.666667;AQ=42;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:39:0,39:47:55,50,0	0/1:38:21,17:45:40,0,50	0/1:45:24,21:42:40,0,50
chr2	1013905	chr2_1013905_C_G	C	G	57	.	AF=1;AQ=57;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:33:55,50,0	1/1:36:0,36:34:55,50,0	1/1:29:0,29:35:55,50,0
chr2	1396953	chr2_1396953_T_A	T	A	56	.	AF=0.833333;AQ=56;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:40:0,40:30:55,50,0	1/1:39:0,39:31:55,50,0	0/1:34:22,12:50:40,0,50
chr2	1400418	chr2_1400418_A_T	A	T	53	.	AF=0.666667;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:23:16,7:45:40,0,50	0/1:21:8,13:37:40,0,50	1/1:33:0,33:32:55,50,0
chr2	1734948	chr2_1734948_G_T	G	T	47	.	AF=0.833333;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:48:55,50,0	1/1:20:0,20:39:55,50,0	0/1:44:18,26:42:40,0,50
chr2	1753071	chr2_1753071_C_T	C	T	54	.	AF=0.666667;AQ=54;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:43:55,50,0	0/1:21:9,12:40:40,0,50	0/1:20:11,9:42:40,0,50
chr2	1829448	chr2_1829448_T_A	T	A	47	.	AF=0.5;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:35:21,14:30:40,0,50	0/0:44:44,0:34:0,60,600	1/1:39:0,39:43:55,50,0
chr7	1266603	chr7_1266603_C_A	C	A	31	.	AF=0.5;AQ=31;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:36:18,18:48:40,0,50	0/1:38:13,25:40:40,0,50	0/1:26:14,12:45:40,0,50
chr7	1313255	chr7_1313255_C_T	C	T	33	.	AF=0.5;AQ=33;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:31:17,14:43:40,0,50	0/0:29:29,0:33:0,60,600	1/1:21:0,21:37:55,50,0
chr7	1361570	chr7_1361570_A_C	A	C	46	.	AF=0.333333;AQ=46;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:27:16,11:32:40,0,50	0/0:29:29,0:46:0,60,600	0/1:22:14,8:33:40,0,50
chr7	1489245	chr7_1489245_G_C	G	C	45	.	AF=0.333333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:30:15,15:46:40,0,50	0/1:42:27,15:37:40,0,50	0/0:44:44,0:37:0,60,600
chr7	1619969	chr7_1619969_G_C	G	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:43:0,43:35:55,50,0	0/1:29:18,11:43:40,0,50	0/1:40:18,22:43:40,0,50
chr7	1749348	chr7_1749348_G_A	G	A	39	.	AF=0.5;AQ=39;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/1:43:15,28:39:40,0,50	0/0:34:34,0:31:0,60,600	1/1:35:0,35:43:55,50,0
chr12	1293714	chr12_1293714_T_A	T	A	40	.	AF=0.166667;AQ=40;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:40:40,0:45:0,60,600	0/1:41:23,18:33:40,0,50	0/0:43:43,0:35:0,60,600
chr12	1338134	chr12_1338134_T_A	T	A	45	.	AF=0.833333;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:36:0,36:38:55,50,0	0/1:41:25,16:41:40,0,50	1/1:42:0,42:36:55,50,0
chr12	1667332	chr12_1667332_C_T	C	T	52	.	AF=0.166667;AQ=52;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:31:31,0:46:0,60,600	0/1:45:19,26:31:40,0,50	0/0:43:43,0:38:0,60,600
chr12	1682082	chr12_1682082_G_T	G	T	48	.	AF=0.833333;AQ=48;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:31:55,50,0	1/1:36:0,36:30:55,50,0	0/1:35:17,18:34:40,0,50
chr12	1697104	chr12_1697104_C_T	C	T	47	.	AF=1;AQ=47;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:24:0,24:50:55,50,0	1/1:33:0,33:33:55,50,0	1/1:32:0,32:41:55,50,0
chr12	1906427	chr12_1906427_G_C	G	C	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:38:38,0:41:0,60,600	0/1:26:11,15:31:40,0,50	0/0:36:36,0:35:0,60,600
chrX	1239741	chrX_1239741_C_G	C	G	45	.	AF=1;AQ=45;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:28:0,28:32:55,50,0	1/1:42:0,42:31:55,50,0	1/1:43:0,43:47:55,50,0
chrX	1327797	chrX_1327797_G_T	G	T	43	.	AF=1;AQ=43;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:22:0,22:39:55,50,0	1/1:35:0,35:49:55,50,0	1/1:44:0,44:42:55,50,0
chrX	1554635	chrX_1554635_G_C	G	C	53	.	AF=0.833333;AQ=53;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:33:0,33:30:55,50,0	0/1:30:14,16:43:40,0,50	1/1:21:0,21:41:55,50,0
chrX	1589474	chrX_1589474_A_C	A	C	50	.	AF=0.666667;AQ=50;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	1/1:34:0,34:32:55,50,0	1/1:22:0,22:47:55,50,0	0/0:31:31,0:31:0,60,600
chrX	1776820	chrX_1776820_C_A	C	A	38	.	AF=0.166667;AQ=38;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:35:35,0:43:0,60,600	0/1:20:11,9:36:40,0,50	0/0:25:25,0:47:0,60,600
chrX	1882243	chrX_1882243_T_A	T	A	51	.	AF=0.166667;AQ=51;FOUND_IN=deepvariant	GT:DP:AD:GQ:PL	0/0:22:22,0:31:0,60,600	0/1:28:11,17:30:40,0,50	0/0:42:42,0:43:0,60,600
chrX	3000000	chrX_3000000_A_G	A	G	50	.	.	GT:DP:AD:GQ:PL	1/1:26:0,26:50:.	0/1:34:13,21:50:.	0/0:32:32,0:50:.
""", 'cases/DEMO-XR/family.ped': """\
DEMO-XR	PROBAND	FATHER	MOTHER	1	2
DEMO-XR	MOTHER	0	0	2	1
DEMO-XR	FATHER	0	0	1	1
""", 'cases/DEMO-XR/hpo_terms.tsv': """\
#contract=hpo-terms/1.0
case_id	subject	relative	hpo_id	hpo_label	status	quote	quote_start	quote_end	report_sha256	hpo_release	producer_skill	producer_version	model	effort
DEMO-XR	proband		HP:0000316	Hypertelorism	observed					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-XR	proband		HP:0000486	Strabismus	observed					2026-09-01	synthetic-case-builder	0.1.0		
DEMO-XR	proband		HP:0001159	Syndactyly	excluded					2026-09-01	synthetic-case-builder	0.1.0		
""", 'cases/DEMO-XR/must_review.tsv': """\
#contract=must-review/0.9
case_id	sample_id	sample_role	call_type	status	gene_id	gene_symbol	locus	genome_build	contig	start	end	measure	values	value_intervals	locus_coverage	filters	tool_calls	catalogue_normal_max	catalogue_pathologic_min	reference_source	inheritance_mode	disease_label	tool	tool_version	source_file	detail
DEMO-XR	PROBAND	proband	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	PROBAND	proband	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	PROBAND	proband	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	MOTHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	MOTHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	MOTHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	FATHER	relative	repeat_expansion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	FATHER	relative	smn1_copy_number	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
DEMO-XR	FATHER	relative	mitochondrial_deletion	not_assessed				GRCh38															synthetic-case-builder	0.1.0		Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.
""", 'cases/DEMO-XR/phenopacket.json': """\
{
  "id": "DEMO-XR",
  "subject": {
    "id": "PROBAND",
    "sex": "MALE"
  },
  "phenotypicFeatures": [
    {
      "type": {
        "id": "HP:0000316",
        "label": "Hypertelorism"
      }
    },
    {
      "type": {
        "id": "HP:0000486",
        "label": "Strabismus"
      }
    },
    {
      "type": {
        "id": "HP:0001159",
        "label": "Syndactyly"
      },
      "excluded": true
    }
  ],
  "metaData": {
    "created": "<TIMESTAMP>",
    "createdBy": "synthetic-case-builder 0.1.0",
    "resources": [
      {
        "id": "hp",
        "name": "human phenotype ontology",
        "url": "http://purl.obolibrary.org/obo/hp.owl",
        "version": "2026-09-01",
        "namespacePrefix": "HP",
        "iriPrefix": "http://purl.obolibrary.org/obo/HP_"
      }
    ],
    "phenopacketSchemaVersion": "2.0"
  }
}
""", 'cases/DEMO-XR/qc.json': """\
{
  "contract": "qc/0.9",
  "case_id": "DEMO-XR",
  "genome_build": "GRCh38",
  "samples": [
    "PROBAND",
    "MOTHER",
    "FATHER"
  ],
  "overall_status": "pass",
  "checks": [
    {
      "check": "sex",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "male",
      "expected": "male",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "female",
      "expected": "female",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "sex",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: sex set by construction",
      "value": "male",
      "expected": "male",
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "PROBAND",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.5,
      "expected": 0.5,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "MOTHER",
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: relatedness set by construction",
      "value": 0.0,
      "expected": 0.0,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "contamination",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: contamination set by construction",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    },
    {
      "check": "coverage",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "synthetic: mean coverage set by construction",
      "value": 30.0,
      "expected": null,
      "region": "total",
      "tool": "synthetic-case-builder",
      "tool_version": "0.1.0",
      "source_file": null,
      "detail": "Synthetic case: set by construction from the pedigree, not measured from reads."
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-XR/truth.json': """\
{
  "contract": "truth/1.0",
  "case_id": "DEMO-XR",
  "seed": 20261206,
  "genome_build": "GRCh38",
  "planted": true,
  "gene_id": "HGNC:99999903",
  "gene_symbol": "FAKE3",
  "moi": "XR",
  "variants": [
    {
      "variant_key": "X-3000000-A-G",
      "genotypes": {
        "PROBAND": "1/1",
        "MOTHER": "0/1",
        "FATHER": "0/0"
      },
      "clinvar": {
        "status": "not_checked",
        "variation_id": null,
        "classification": null,
        "checked": null,
        "release": null
      }
    }
  ],
  "hpo_terms": {
    "observed": [
      {
        "id": "HP:0000316",
        "label": "Hypertelorism"
      },
      {
        "id": "HP:0000486",
        "label": "Strabismus"
      }
    ],
    "excluded": [
      {
        "id": "HP:0001159",
        "label": "Syndactyly"
      }
    ]
  },
  "rna_signal": null,
  "source": {
    "phenopacket_id": "synthetic-pp-0003",
    "template_vcf": "synthetic_template_trio.vcf",
    "source_paper": null,
    "gene_first_disease_report": null,
    "note": "Synthetic case built by synthetic-case-builder 0.1.0; pattern xr."
  },
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'cases/DEMO-XR/variant_calls.json': """\
{
  "contract": "variant-calls/0.9",
  "case_id": "DEMO-XR",
  "genome_build": "GRCh38",
  "contig_style": "chr",
  "reference": {
    "name": "not stated in the template VCF",
    "sha256": null
  },
  "proband_id": "PROBAND",
  "pedigree": {
    "path": "family.ped",
    "sha256": "b8c9d5e480dafec8ae1611f31facca8ec7e1a2ac3c9a3d0207480a3d29c8aa6d"
  },
  "files": [
    {
      "path": "calls.snv_indel.vcf",
      "sha256": "f312ed730685833ea0bdec6b9cf83e9ecc2f0253f0c933a9f47a58c33a4ce913",
      "variant_class": "snv_indel",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "deepvariant",
        "synthetic-case-builder"
      ],
      "normalised": false,
      "info_fields": [],
      "format_fields": []
    }
  ],
  "producer": {
    "skill": "synthetic-case-builder",
    "version": "0.1.0"
  }
}
""", 'report.md': """\
# Synthetic case builder report

**Plan**: `demo_plan.json` (3 cases)  \n\
**Template trio**: `synthetic_template_trio.vcf` (proband PROBAND, father FATHER, mother MOTHER; 36 records)  \n\
**Seed**: 20261206  \n\
**Skill version**: 0.1.0

## Cases

| Case | Pattern | Mode | Gene | Planted variants | Genotypes (proband / father / mother) | Affected | Template records replaced |
|---|---|---|---|---|---|---|---|
| DEMO-COMPHET | ar_comp_het | AR | FAKE2 (HGNC:99999902) | 2-1400000-G-A, 2-1400250-CT-C | 0/1 / 0/0 / 0/1 ; 0/1 / 0/1 / 0/0 | PROBAND | 0 |
| DEMO-DENOVO | de_novo | AD | FAKE1 (HGNC:99999901) | 1-1500000-C-T | 0/1 / 0/0 / 0/0 | PROBAND | 0 |
| DEMO-XR | xr | XR | FAKE3 (HGNC:99999903) | X-3000000-A-G | 1/1 / 0/0 / 0/1 | PROBAND | 0 |

Each case folder under `cases/` holds `phenopacket.json`, `hpo_terms.tsv`, `family.ped`, `calls.snv_indel.vcf`, `variant_calls.json`, `qc.json`, `must_review.tsv` and `truth.json`. Every file passed its contract with the skill's own reader, and the spiked genotypes were read back from the VCF and checked against GENMOD 3.10.2's conditions for the case's genetic model.

## Contract versions

| File | Contract |
|---|---|
| `phenopacket.json` | `phenopacket/1.0` |
| `hpo_terms.tsv` | `hpo-terms/1.0` |
| `family.ped` | `pedigree/1.0` |
| `variant_calls.json` | `variant-calls/0.9` |
| `qc.json` | `qc/0.9` |
| `must_review.tsv` | `must-review/0.9` |
| `truth.json` | `truth/1.0` |

Three of these contracts are provisional: `variant-calls/0.9`, `qc/0.9` and `must-review/0.9`. They change when real nf-core/raredisease output confirms them, and the files written here are then built again.

## What is synthetic

- `qc.json` states sex, relatedness, contamination and coverage set by construction, not measured: there are no reads.
- `must_review.tsv` states for every sample that repeat expansions, SMN1 copy number and mitochondrial deletions were not assessed.
- Spiked records carry simulated depths and allele counts and an empty INFO column; they can be told apart from template records by reading the VCF.
- `truth.json` holds the answer. Give the tool under test the other files only.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "synthetic-case-builder",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:5c94e2f9942fa62583f02297d53eb979cf27d250d6e9402afce23d323e3a13a2",
  "datasets": [
    {
      "namespace": "https://storage.googleapis.com",
      "name": "deepvariant/case-study-testdata/GRCh38_PAR.bed",
      "version": "2026-12-06"
    }
  ],
  "summary": {
    "n_cases": 3,
    "n_planted": 3,
    "n_negative": 0,
    "seed": 20261206,
    "contracts": {
      "phenopacket": "phenopacket/1.0",
      "hpo-terms": "hpo-terms/1.0",
      "pedigree": "pedigree/1.0",
      "variant-calls": "variant-calls/0.9",
      "qc": "qc/0.9",
      "must-review": "must-review/0.9",
      "truth": "truth/1.0"
    },
    "provisional_contracts": [
      "must-review/0.9",
      "qc/0.9",
      "variant-calls/0.9"
    ]
  },
  "data": {
    "plan": "demo_plan.json",
    "template_vcf": "synthetic_template_trio.vcf",
    "template_ped": "synthetic_template_trio.ped",
    "defaults": {
      "seed": 20261206,
      "spike_depth_min": 25,
      "spike_depth_max": 45,
      "het_alt_allele_fraction": 0.5,
      "spike_qual": 50,
      "spike_gq": 50,
      "male_x_style": "diploid",
      "par_x_bed_grch38": [
        [
          10000,
          44821
        ],
        [
          94821,
          133871
        ],
        [
          222346,
          226276
        ],
        [
          226351,
          1949345
        ],
        [
          2132994,
          2137388
        ],
        [
          2137488,
          2781479
        ],
        [
          155701383,
          156030895
        ]
      ],
      "qc_mean_coverage": 30.0,
      "qc_contamination": 0.0,
      "template_vcf_normalised": false
    },
    "cases": [
      {
        "case_id": "DEMO-COMPHET",
        "pattern": "ar_comp_het",
        "moi": "AR",
        "gene_id": "HGNC:99999902",
        "gene_symbol": "FAKE2",
        "variant_keys": [
          "2-1400000-G-A",
          "2-1400250-CT-C"
        ],
        "genotypes": [
          {
            "PROBAND": "0/1",
            "MOTHER": "0/1",
            "FATHER": "0/0"
          },
          {
            "PROBAND": "0/1",
            "MOTHER": "0/0",
            "FATHER": "0/1"
          }
        ],
        "affected": [
          "PROBAND"
        ],
        "proband_sex": "female",
        "phenopacket_id": "synthetic-pp-0002",
        "n_observed_terms": 2,
        "n_excluded_terms": 1,
        "template_records_replaced": 0,
        "files": [
          "calls.snv_indel.vcf",
          "family.ped",
          "hpo_terms.tsv",
          "must_review.tsv",
          "phenopacket.json",
          "qc.json",
          "truth.json",
          "variant_calls.json"
        ]
      },
      {
        "case_id": "DEMO-DENOVO",
        "pattern": "de_novo",
        "moi": "AD",
        "gene_id": "HGNC:99999901",
        "gene_symbol": "FAKE1",
        "variant_keys": [
          "1-1500000-C-T"
        ],
        "genotypes": [
          {
            "PROBAND": "0/1",
            "MOTHER": "0/0",
            "FATHER": "0/0"
          }
        ],
        "affected": [
          "PROBAND"
        ],
        "proband_sex": "female",
        "phenopacket_id": "synthetic-pp-0001",
        "n_observed_terms": 2,
        "n_excluded_terms": 1,
        "template_records_replaced": 0,
        "files": [
          "calls.snv_indel.vcf",
          "family.ped",
          "hpo_terms.tsv",
          "must_review.tsv",
          "phenopacket.json",
          "qc.json",
          "truth.json",
          "variant_calls.json"
        ]
      },
      {
        "case_id": "DEMO-XR",
        "pattern": "xr",
        "moi": "XR",
        "gene_id": "HGNC:99999903",
        "gene_symbol": "FAKE3",
        "variant_keys": [
          "X-3000000-A-G"
        ],
        "genotypes": [
          {
            "PROBAND": "1/1",
            "MOTHER": "0/1",
            "FATHER": "0/0"
          }
        ],
        "affected": [
          "PROBAND"
        ],
        "proband_sex": "male",
        "phenopacket_id": "synthetic-pp-0003",
        "n_observed_terms": 2,
        "n_excluded_terms": 1,
        "template_records_replaced": 0,
        "files": [
          "calls.snv_indel.vcf",
          "family.ped",
          "hpo_terms.tsv",
          "must_review.tsv",
          "phenopacket.json",
          "qc.json",
          "truth.json",
          "variant_calls.json"
        ]
      }
    ]
  }
}\
"""})
