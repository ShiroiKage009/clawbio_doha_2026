"""The literature-evidence command end to end, on the recorded responses in recorded/.

No test here opens a connection: the demo and every run below replay the responses in
recorded/ (captured 2026-12-06 and 2026-12-13; Europe PMC records without a CC BY licence
are synthetic rows, recorded/NOTICE.md), and the claims are recorded files.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import random
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
SCHEMAS = SKILL_DIR / "schemas"
DEMO = SKILL_DIR / "demo"
RECORDED = SKILL_DIR / "recorded"
LINES = ["same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function"]
DISCLAIMER = "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses."


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


skill = _load("literature_evidence")
cio = _load("litev_contract_io")
REPLAY_ARGS = ["--input", str(DEMO / "candidates.tsv"), "--hpo-terms", str(DEMO / "hpo_terms.tsv"), "--replay-dir", str(RECORDED), "--config", str(DEMO / "demo_config.json"), "--retrieved", "2026-12-13"]


def rows_of(folder: Path) -> list[dict]:
    return cio.read_jsonl(folder / "evidence.jsonl")


@pytest.fixture(scope="module")
def demo(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("litev") / "demo"
    assert skill.main(["--demo", "--output", str(out)]) == 0
    return out


# ----------------------------------------------------------------------- demo


def test_demo_writes_every_output(demo):
    for name in ("report.md", "result.json", "evidence.jsonl", "retrieval_bundle.json", "tables/claims.tsv", "tables/lookups.tsv", "tables/documents.tsv",
                 "reading/DEMO001__FGFR2__AD.txt", "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (demo / name).is_file(), name
    report = (demo / "report.md").read_text(encoding="utf-8")
    assert DISCLAIMER in report
    for line in (demo / "reproducibility" / "checksums.sha256").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256((demo / name.lstrip("*")).read_bytes()).hexdigest() == digest, name


def test_reading_file_lists_every_document_with_its_size_and_marks_passages_that_name_the_candidate(demo):
    """A real bundle of 30 publications ran to 0.4-1.2 MB of text (level 2, 2026-12-06):
    the reader needs to see each document's size and where the gene is named before it
    plans its reading. The marks are a reading aid; they decide nothing."""
    bundle = json.loads((demo / "retrieval_bundle.json").read_text(encoding="utf-8"))
    cand = next(c for c in bundle["candidates"] if c["gene_symbol"] == "FGFR2")
    lines = (demo / "reading" / "DEMO001__FGFR2__AD.txt").read_text(encoding="utf-8").splitlines()
    start = lines.index("## documents")
    index = {}
    for line in lines[start + 2:]:
        if not line:
            break
        key, access, passages, characters, naming, first_line = line.split(" | ")
        index[key] = (access, int(passages), int(characters), int(naming), int(first_line))
    assert list(index) == cand["documents"]
    marked = 0
    for key, (access, passages, characters, naming, first_line) in index.items():
        doc = bundle["documents"][key]
        assert lines[first_line - 1] == f"## document {key}"
        assert (access, passages, characters) == (doc["access"], len(doc["passages"]), sum(len(p["text"]) for p in doc["passages"]))
        body = lines[first_line + 1: first_line + 1 + passages]
        assert [line.split("] ", 1)[1] for line in body] == [p["text"] for p in doc["passages"]]
        assert sum(line.split("] ", 1)[0].endswith("*") for line in body) == naming
        marked += naming
    assert marked > 0
    listed = json.loads((demo / "result.json").read_text(encoding="utf-8"))["data"]["reading_files"]
    assert sorted(listed) == sorted(f.name for f in (demo / "reading").iterdir())
    one = bundle["documents"]["pmid:43017432"]
    title = next(line for line in lines if line.startswith("[TITLE 0") and one["passages"][0]["text"] in line)
    assert title.startswith("[TITLE 0 *] ") == ("FGFR2" in one["passages"][0]["text"])
    assert any(line.startswith("[") and "] " in line and not line.split("] ", 1)[0].endswith("*") for line in lines)


def test_demo_rows_are_valid_and_cover_every_candidate_and_line(demo):
    rows = rows_of(demo)
    schema = cio.load_schema("evidence-row", SCHEMAS)
    assert cio.validate_rows(rows, schema) == []
    assert cio.check_file_sources(rows, {}, SCHEMAS) == []
    candidates = cio.read_tsv(DEMO / "candidates.tsv", cio.load_schema("candidates", SCHEMAS))
    assert cio.missing_evidence(candidates, rows, LINES, SCHEMAS) == []
    assert {(r["gene_symbol"], r["line"]) for r in rows} == {(g, line) for g in ("FGFR2", "FAKE5") for line in LINES}
    assert all(r["modality"] == "literature" and r["producer"]["skill"] == "literature-evidence" for r in rows)
    assert all(r.get("read_support") is None and r.get("splice_cutoff") is None and r.get("call_cutoffs") is None for r in rows)


def test_demo_known_answers(demo):
    """Each expected grade is typed from PLAN.md 7.2, the agent procedure of SKILL.md and
    the recorded records; the values are the shares typed in demo/claims.json.

    - c01 cites the abstract of PMID 43017432 (as Europe PMC returned it on 2026-12-06),
      which lists p.Ser252Trp among the variants of five probands and gives no coding
      change. Line 1 is the same variant: a protein name does not show the allele, so the
      claim scores zero.
    - c02 quotes a sentence that is not in the fetched text: zero, and on record.
    - c03 names p.Pro253Arg as a cluster: 'supporting for the same domain, cluster or
      paralogue-equivalent position', so the proposed 'moderate' is lowered; ClinVar
      Variation 13273 is that change, classified 'Pathogenic/Likely pathogenic', so the row
      says ClinVar already holds it.
    - c04 and c05 are two probands of one paper with two other variants: two families,
      two rows, each 'supporting with one'; the proposed 'moderate' of c04 is lowered.
    - c06 is filed under the item of c04 (in another case and spacing): the same family,
      one row, which carries the quote of c06 as well.
    - c07 is a mouse model matched on one of the patient's two features: 'supporting for a
      partial match', so the proposed 'moderate' is lowered.
    - c08 cites a review (Europe PMC publication type 'Review' for PMID 38021759) for a
      mouse model and does not say which report it restates: zero.
    - c09 matches no feature of the patient and gives no share: zero.
    - ClinVar Variation 13272 is the candidate allele, 'Pathogenic': recorded, value 0.
    """
    decisions = {d["claim_id"]: d for d in json.loads((demo / "result.json").read_text(encoding="utf-8"))["data"]["decisions"]}
    assert {k: (d["outcome"], d["tier"], d["value"]) for k, d in decisions.items()} == {
        "c01": ("zero", None, 0), "c02": ("zero", None, 0), "c03": ("counted", "supporting", 0.5), "c04": ("counted", "supporting", 0.5),
        "c05": ("counted", "supporting", 0.5), "c06": ("duplicate", None, 0), "c07": ("counted", "supporting", 0.5), "c08": ("zero", None, 0), "c09": ("zero", None, 0)}
    rows = {r["evidence_id"]: r for r in rows_of(demo)}

    protein_only = rows[decisions["c01"]["evidence_id"]]
    assert (protein_only["value"], protein_only["tier"], protein_only["assessable"]) == (0, None, True)
    assert all(s["verified"] for s in protein_only["sources"]), "the quotes are in the text; they do not show the allele"
    assert "c.755C>G" in decisions["c01"]["reasons"][0] and "coding change" in decisions["c01"]["reasons"][0]
    wrong = rows[decisions["c02"]["evidence_id"]]
    assert (wrong["value"], wrong["tier"], wrong["assessable"], wrong["sources"][0]["verified"]) == (0, None, True, False)

    cluster = rows[decisions["c03"]["evidence_id"]]
    assert cluster["basis"] == ["similar_variant_in_clinvar", "variant_cluster"] and cluster["variant_keys"] == ["10-121520163-G-C"]
    assert {(s["type"], s["id"], s["published"], s["verified"], s["locator"]) for s in cluster["sources"]} == {("pmid", "43017432", "2026-11-11", True, "ABSTRACT, passage 1")}
    assert any("p.Pro253Arg" in s["quote"] for s in cluster["sources"])
    assert cluster["producer"]["model"] == "claude-fable-5-2" and cluster["producer"]["effort"] == "high"

    family_a, family_b = rows[decisions["c04"]["evidence_id"]], rows[decisions["c05"]["evidence_id"]]
    assert family_a["evidence_id"] != family_b["evidence_id"], "two families of one paper are two rows"
    assert decisions["c06"]["duplicate_of"] == "c04" and decisions["c06"]["evidence_id"] == family_a["evidence_id"]
    assert len(family_a["sources"]) == 3 and len(family_b["sources"]) == 2, "the row of c04 carries the quote of c06 as well"
    assert all(s["id"] == "43017432" and s["verified"] for s in [*family_a["sources"], *family_b["sources"]])

    mouse = rows[decisions["c07"]["evidence_id"]]
    assert mouse["basis"] == ["mouse_model"] and [(s["id"], s["published"]) for s in mouse["sources"]] == [("20175913", "2010-02-22")]
    assert "review" in decisions["c08"]["reasons"][0] and "restates_published" in decisions["c08"]["reasons"][0]
    assert len(decisions["c09"]["reasons"]) == 2 and any("share" in r for r in decisions["c09"]["reasons"])

    (label,) = [r for r in rows.values() if r["basis"] == ["clinvar_assertion"]]
    assert (label["value"], label["sources"][0]["id"], label["sources"][0]["quote"], label["producer"]["model"]) == (0, "13272", "Pathogenic", None)
    fake5 = [r for r in rows.values() if r["gene_symbol"] == "FAKE5"]
    assert [r["assessable"] for r in fake5] == [False, False, True, True, True], "no variant to search; the gene searches answered with nothing"
    assert all(r["value"] == 0 and r["producer"]["model"] is None for r in fake5)


def test_demo_says_what_was_not_looked_at(demo):
    """A row that found nothing is only as good as the search behind it (PLAN.md 5.2,
    'not assessable is never negative'): the demo fetches 12 of the leads its searches
    gave, and the run says how many it left."""
    bundle = json.loads((demo / "retrieval_bundle.json").read_text(encoding="utf-8"))
    cand = next(c for c in bundle["candidates"] if c["gene_symbol"] == "FGFR2")
    n_leads = len(cand["fetch_order"])
    assert bundle["max_documents_per_candidate"] == 12 and n_leads > 12
    assert f"not fetched under the limit of 12 publications: {n_leads - 12};" in (demo / "report.md").read_text(encoding="utf-8")


def test_report_states_the_limits_no_code_can_lift(demo):
    """Final review of 2026-12-06, F13 and F14, fix 15: ClinVar is read on the day of the
    run, at grading as well and also under a literature cutoff; that the documents were
    read is the reader's statement. Fix 7: 'unrelated' cannot be checked."""
    report = (demo / "report.md").read_text(encoding="utf-8")
    limits = report[report.index("## Limits of this run"):report.index("## Settings without a published source")]
    assert "whether a published patient is unrelated to this patient" in limits
    assert "That the documents were read is the reader's statement" in limits
    assert "when the claims are graded" in limits and "also under a literature cutoff" in limits


def test_every_quote_of_a_counted_row_is_in_the_fetched_text(demo):
    """PLAN.md 9.2, skill 4: 'every quote found in the fetched text'."""
    bundle = json.loads((demo / "retrieval_bundle.json").read_text(encoding="utf-8"))
    counted = [r for r in rows_of(demo) if r["value"] != 0]
    assert len(counted) == 4
    for row in counted:
        assert row["producer"]["model"] and row["producer"]["effort"], "PLAN.md 6.2: an agent-made row names its model and effort"
        for source in row["sources"]:
            passages = bundle["documents"][f"{source['type']}:{source['id']}"]["passages"]
            assert any(source["quote"] in p["text"] for p in passages)


def test_outputs_name_no_absolute_path(demo):
    for name in ("report.md", "result.json", "evidence.jsonl", "retrieval_bundle.json", "tables/claims.tsv", "tables/lookups.tsv", "tables/documents.tsv"):
        text = (demo / name).read_text(encoding="utf-8")
        assert str(SKILL_DIR.parents[1]) not in text and str(demo.parent) not in text, name


# ------------------------------------------------------------- the two steps


def test_retrieval_alone_marks_unread_documents_not_assessable(tmp_path, capsys):
    assert skill.main([*REPLAY_ARGS, "--output", str(tmp_path / "ret")]) == 0
    assert "were not read" in capsys.readouterr().out
    rows = rows_of(tmp_path / "ret")
    fgfr2 = [r for r in rows if r["gene_symbol"] == "FGFR2" and r["basis"] != ["clinvar_assertion"]]
    assert len(fgfr2) == 5 and all(not r["assessable"] and r["value"] == 0 and "not read" in r["not_assessable_reason"] for r in fgfr2)
    assert all(r["producer"]["model"] is None and r["producer"]["effort"] is None for r in rows), "no model read anything in this run"
    assert "**No claims file was given" in (tmp_path / "ret" / "report.md").read_text(encoding="utf-8")


def test_grading_an_earlier_bundle_gives_the_rows_of_the_one_step_run(tmp_path, demo):
    assert skill.main([*REPLAY_ARGS, "--output", str(tmp_path / "ret")]) == 0
    args = ["--input", str(DEMO / "candidates.tsv"), "--bundle", str(tmp_path / "ret" / "retrieval_bundle.json"), "--claims", str(DEMO / "claims.json"), "--replay-dir", str(RECORDED)]
    assert skill.main([*args, "--output", str(tmp_path / "graded")]) == 0
    assert rows_of(tmp_path / "graded") == rows_of(demo)
    claims = json.loads((DEMO / "claims.json").read_text(encoding="utf-8"))
    random.Random(7).shuffle(claims["claims"])
    claims["reviewed"].reverse()
    (tmp_path / "shuffled.json").write_text(json.dumps(claims), encoding="utf-8")
    args[args.index("--claims") + 1] = str(tmp_path / "shuffled.json")
    assert skill.main([*args, "--output", str(tmp_path / "shuffled")]) == 0
    assert rows_of(tmp_path / "shuffled") == rows_of(demo), "the order of the claims does not matter"


def test_claims_made_for_another_bundle_are_refused(tmp_path, capsys):
    """A cutoff changes the bundle, so the claims recorded for the uncut bundle no longer
    belong to it; nothing is graded."""
    code = skill.main([*REPLAY_ARGS, "--cutoff", "1996-01-01", "--claims", str(DEMO / "claims.json"), "--output", str(tmp_path / "out")])
    assert code == 2 and "another bundle" in capsys.readouterr().err
    assert not (tmp_path / "out" / "evidence.jsonl").exists()


def test_source_paper_is_found_without_a_cutoff_and_absent_with_one_before_it(tmp_path):
    """PLAN.md 9.2, skill 4, on the recorded case: the 2026 cohort paper (PMID 43017432,
    Europe PMC firstPublicationDate 2026-11-11 as recorded) is in the bundle without a
    cutoff and not under a cutoff of 1996-01-01, while an article Europe PMC dates
    1995-04-01 (PMID 7730327, as recorded on 2026-12-13) is in the cut bundle."""
    assert skill.main([*REPLAY_ARGS, "--output", str(tmp_path / "all")]) == 0
    assert skill.main([*REPLAY_ARGS, "--cutoff", "1996-01-01", "--output", str(tmp_path / "cut")]) == 0
    full = json.loads((tmp_path / "all" / "retrieval_bundle.json").read_text(encoding="utf-8"))["documents"]
    cut = json.loads((tmp_path / "cut" / "retrieval_bundle.json").read_text(encoding="utf-8"))["documents"]
    assert "pmid:43017432" in full and "pmid:43017432" not in cut
    assert cut["pmid:7730327"]["published"] == "1995-04-01"
    assert all(d["published"] and d["published"] < "1996" for d in cut.values() if d["type"] == "pmid")


def test_an_excluded_source_is_in_no_output(tmp_path):
    """PLAN.md 9.2: a benchmark case's own source paper can be left out by name."""
    assert skill.main([*REPLAY_ARGS, "--exclude-source", "pmid:43017432", "--output", str(tmp_path / "exc")]) == 0
    bundle = json.loads((tmp_path / "exc" / "retrieval_bundle.json").read_text(encoding="utf-8"))
    assert "pmid:43017432" not in bundle["documents"] and bundle["excluded_sources"] == ["pmid:43017432"]
    assert "Gowans" not in (tmp_path / "exc" / "reading" / "DEMO001__FGFR2__AD.txt").read_text(encoding="utf-8")
    assert len([d for d in bundle["documents"].values() if d["type"] == "pmid"]) == 12, "the next lead takes its place"


def test_without_any_answer_every_row_is_not_assessable_and_none_is_negative(tmp_path, capsys):
    """An empty folder of recordings stands for a machine without network: every request
    fails. The run still ends, and says so; nothing is reported as 'found nothing'."""
    (tmp_path / "empty").mkdir()
    args = ["--input", str(DEMO / "candidates.tsv"), "--hpo-terms", str(DEMO / "hpo_terms.tsv"), "--replay-dir", str(tmp_path / "empty"), "--retrieved", "2026-12-06"]
    assert skill.main([*args, "--output", str(tmp_path / "out")]) == 0
    assert "did not answer" in capsys.readouterr().err
    rows = rows_of(tmp_path / "out")
    assert len(rows) == 10 and all(not r["assessable"] and r["value"] == 0 for r in rows)
    summary = json.loads((tmp_path / "out" / "result.json").read_text(encoding="utf-8"))["summary"]
    assert summary["failed_services"] == ["clinvar", "europepmc", "litvar2", "pubtator3"]


# -------------------------------------------------------------------- refusals


def test_bad_inputs_are_refused_with_a_reason(tmp_path, capsys):
    assert skill.main(["--input", str(DEMO / "candidates.tsv")]) == 2
    assert skill.main(["--output", str(tmp_path / "o")]) == 2
    assert skill.main([*REPLAY_ARGS, "--cutoff", "last year", "--output", str(tmp_path / "o")]) == 2
    assert skill.main([*REPLAY_ARGS, "--retrieved", "yesterday", "--output", str(tmp_path / "o")]) == 2
    lines = (DEMO / "candidates.tsv").read_text(encoding="utf-8").splitlines()
    unsorted = tmp_path / "candidates.tsv"
    unsorted.write_text("\n".join([*lines[:2], lines[3], lines[2]]) + "\n", encoding="utf-8")
    assert skill.main(["--input", str(unsorted), "--replay-dir", str(RECORDED), "--output", str(tmp_path / "o")]) == 2
    other = tmp_path / "other.tsv"
    other.write_text("\n".join(lines[:3]) + "\n", encoding="utf-8")
    assert skill.main([*REPLAY_ARGS, "--output", str(tmp_path / "ret")]) == 0
    assert skill.main(["--input", str(other), "--bundle", str(tmp_path / "ret" / "retrieval_bundle.json"), "--replay-dir", str(RECORDED), "--output", str(tmp_path / "o")]) == 2
    err = capsys.readouterr().err
    for word in ("--output is required", "--input", "--cutoff", "--retrieved", "candidates/1.0", "another candidates file"):
        assert word in err
    assert not (tmp_path / "o" / "evidence.jsonl").exists()


def test_a_config_can_override_a_setting_and_the_report_says_so(tmp_path):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"max_documents_per_candidate": 12, "quote_min_chars": 500}), encoding="utf-8")
    args = ["--input", str(DEMO / "candidates.tsv"), "--hpo-terms", str(DEMO / "hpo_terms.tsv"), "--replay-dir", str(RECORDED), "--config", str(config), "--retrieved", "2026-12-13", "--claims", str(DEMO / "claims.json")]
    assert skill.main([*args, "--output", str(tmp_path / "out")]) == 0
    assert not [r for r in rows_of(tmp_path / "out") if r["value"] != 0], "no quote of the demo has 500 characters"
    assert "`quote_min_chars` = 500" in (tmp_path / "out" / "report.md").read_text(encoding="utf-8")
    config.write_text(json.dumps({"no_such_setting": 1}), encoding="utf-8")
    assert skill.main([*args, "--output", str(tmp_path / "bad")]) == 2


def test_every_default_names_its_source():
    raw = json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8"))
    for name, entry in raw.items():
        if not name.startswith("_"):
            assert set(entry) == {"value", "source"} and len(entry["source"]) > 10, name
