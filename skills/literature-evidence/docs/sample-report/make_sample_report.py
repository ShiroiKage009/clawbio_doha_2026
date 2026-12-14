"""Build the demo output and its printable report that each release of literature-evidence ships.

Usage (from the repository root):
    uv run --extra literature-evidence python skills/literature-evidence/docs/sample-report/make_sample_report.py \
        --output skills/literature-evidence/docs/sample-report

It runs the skill's --demo (the synthetic case DEMO001 on the recorded responses in recorded/ and the
recorded claims in demo/claims.json; no network, no model call), writes the text outputs to
<output>/demo_output/ masked as the demo snapshot masks them (clawbio.common.demo_runner.mask: the
output path and timestamps), and renders <output>/sample-report-v<version>.pdf from those files.
reproducibility/ and files over 50 kB (the retrieval bundle and the larger reading file) are left
out, as in the snapshot. Every value printed is read from the committed files. The PDF is rendered
in reportlab's invariant mode, so the same files and the same reportlab version give the same bytes.

The repository's .gitignore ignores result.json; demo_output/result.json is tracked (added once
with git add -f), so later changes to it are staged like any tracked file.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from clawbio.common.demo_runner import mask

HERE = Path(__file__).resolve().parent
SKILL_DIR = HERE.parents[1]
SCRIPT = SKILL_DIR / "literature_evidence.py"
DEMO_ARGS = ["--demo"]
OUTPUT_DIR = "demo_output"
REPORTLAB_VERSION = "5.1.0"
# The same selection as clawbio.common.demo_runner.demo_outputs: text files up to this size,
# outside reproducibility/, not logs.
MAX_BYTES = 50_000
LEFT_OUT_DIRS = {"reproducibility"}
LEFT_OUT_SUFFIXES = {".log"}
QUERY_CHARS = 150  # a search query longer than this is cut in the PDF; tables/lookups.tsv holds it whole


# ------------------------------------------------------------------ demo output


def demo_outputs(work_dir: Path) -> dict[str, str]:
    """Run the skill's demo under work_dir and return {relative path: masked text} of its outputs."""
    out = Path(work_dir) / OUTPUT_DIR
    proc = subprocess.run([sys.executable, str(SCRIPT), *DEMO_ARGS, "--output", str(out)],
                          capture_output=True, text=True, timeout=300)
    if proc.returncode != 0:
        raise RuntimeError(f"demo failed (exit {proc.returncode}): {proc.stderr[-500:]}")
    texts = {}
    for path in sorted(out.rglob("*")):
        rel = path.relative_to(out)
        if (not path.is_file() or rel.parts[0] in LEFT_OUT_DIRS or path.suffix in LEFT_OUT_SUFFIXES
                or path.stat().st_size > MAX_BYTES):
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        texts[rel.as_posix()] = mask(text, out)
    return texts


def read_committed(folder: Path) -> dict[str, str]:
    return {p.relative_to(folder).as_posix(): p.read_text(encoding="utf-8")
            for p in sorted(Path(folder).rglob("*")) if p.is_file()}


def write_outputs(texts: dict[str, str], folder: Path) -> None:
    if folder.exists():
        shutil.rmtree(folder)
    for rel, text in texts.items():
        path = folder / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")


# ------------------------------------------------------------- report content


def _tsv(path: Path) -> list[dict]:
    return list(csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))


def _section(md: list[str], title: str) -> list[str]:
    """Bullet lines of one '## title' section of report.md, without the bullet."""
    start = md.index(f"## {title}") + 1
    lines = []
    for line in md[start:]:
        if line.startswith("## "):
            break
        if line.startswith("- "):
            lines.append(line[2:])
    return lines


def _result_of(row: dict) -> str:
    """What a row says, in the words of report.md: the three kinds of zero are kept apart."""
    if not row["assessable"]:
        return "not assessable"
    if row["basis"] == ["clinvar_assertion"]:
        return "label, never counted"
    if row["value"] > 0:
        return "for"
    if row["value"] < 0:
        return "against"
    return "scored zero" if row["basis"] else "nothing found"


def _sources_cell(row: dict, reasons: dict[str, str]) -> str:
    lines = []
    for s in row["sources"]:
        check = "quote found in the fetched text" if s["verified"] else "quote NOT found in the fetched text"
        lines.append(f"{s['type']}:{s['id']}, published {s['published'] or 'unknown'}, {s['locator']}; {check}:\n\"{s['quote']}\"")
    if not row["assessable"]:
        lines.append(row.get("not_assessable_reason") or "")
    elif row["value"] == 0:
        why = reasons.get(row["evidence_id"])
        lines.append(f"Not counted: {why}." if why else row["rationale"])
    else:
        lines.append(f"Claim: {row['rationale']}")
    return "\n".join(line for line in lines if line)


def report_content(folder: Path) -> dict:
    """Everything the PDF prints, read from the demo output in folder; tables are lists of rows, header first."""
    result = json.loads((folder / "result.json").read_text(encoding="utf-8"))
    md = (folder / "report.md").read_text(encoding="utf-8").splitlines()
    rows = [json.loads(line) for line in (folder / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    claims, lookups, documents = (_tsv(folder / "tables" / f"{name}.tsv") for name in ("claims", "lookups", "documents"))
    summ, data = result["summary"], result["data"]
    reasons = {c["evidence_id"]: c["reasons"] for c in claims if c["outcome"] == "zero"}
    producer = data.get("claims_producer") or {}

    counts = summ["rows"]
    run = [["Setting", "Value"],
           ["Skill", f"{result['skill']} {result['version']}"],
           ["Case", ", ".join(sorted({r["case_id"] for r in rows}))],
           ["Candidates", ", ".join(dict.fromkeys(f"{r['gene_symbol']} ({r['moi']})" for r in rows))],
           ["Inputs", ", ".join(f"{k}: {v or 'none given'}" for k, v in data["inputs"].items())],
           ["Retrieved", data["retrieved"]],
           ["Literature cutoff", summ["cutoff"] or "none"],
           ["Excluded sources", ", ".join(data["excluded_sources"]) or "none"],
           ["Claims read by", f"{producer.get('model')} at effort {producer.get('effort')}" if summ["claims_read"] else "no claims file was given"],
           ["Claims", ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in summ["claims"].items())],
           ["Rows", f"{summ['n_rows']}: " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in counts.items())],
           ["Documents in the bundle", str(summ["n_documents"])],
           ["Leads found, not fetched, left out", f"{summ['leads']['found']}, {summ['leads']['not_fetched']}, {summ['leads']['left_out']}"],
           ["Searches not asked", str(summ["searches_not_asked"])],
           ["Services that failed", ", ".join(summ["failed_services"]) or "none"],
           ["Excluded HPO terms of the patient (never shown to the reader)", str(summ["n_excluded_terms_not_shown"])],
           ["Settings overridden", ", ".join(f"{k} = {v}" for k, v in data["overridden_settings"].items()) or "none"],
           ["Services read", "; ".join(f"{d['namespace']}/{d['name']} ({d['version']})" for d in result["datasets"])],
           ["Bundle sha256", summ["bundle_sha256"]]]

    evidence = [["Gene", "Line", "Result", "Tier", "Value", "Basis", "Sources and quotes, or the reason", "Read by", "Evidence ID"]]
    for r in rows:
        who = f"{r['producer']['model']}, {r['producer']['effort']}" if r["producer"]["model"] else "code"
        evidence.append([f"{r['gene_symbol']} ({r['moi']})", r["line"], _result_of(r), r["tier"] or "", f"{r['value']:g}", "\n".join(r["basis"]),
                         _sources_cell(r, reasons), who, r["evidence_id"].rsplit(".", 1)[-1]])

    claim_table = [["Claim", "Gene", "Line", "Item", "Outcome", "Proposed", "Tier", "Value", "Row", "Why not counted"]]
    claim_table += [[c["claim_id"], c["gene_symbol"], c["line"], c["item"], c["outcome"] + (f" of {c['duplicate_of']}" if c["duplicate_of"] else ""), c["proposed_tier"], c["tier"],
                     c["value"], c["evidence_id"].rsplit(".", 1)[-1], c["reasons"]] for c in claims]

    searches = [["Gene", "Service", "Purpose", "Status", "Hits", f"Query (cut at {QUERY_CHARS} characters) or the reason"]]
    for l in lookups:
        query = l["query"] if len(l["query"]) <= QUERY_CHARS else l["query"][:QUERY_CHARS] + " [...]"
        searches.append([l["gene_symbol"], l["service"], l["purpose"], l["status"], l["n_hits"], l["detail"] or query])

    cited = {f"{s['type']}:{s['id']}" for r in rows for s in r["sources"] if s["verified"]}
    docs = [["Document", "Published", "Date from", "Text", "Licence", "Passages", "Found by", "Quoted", "Title"]]
    docs += [[d["document"], d["published"], d["published_basis"], d["text"], d["licence"], d["n_passages"], d["found_by"].replace(";", "\n"),
              "yes" if d["document"] in cited else "", d["title"]] for d in documents]

    similar = [["Similar variant", "ClinVar status", "Variation IDs"]]
    similar += [[key.replace("|", " ").strip(), v["status"], ", ".join(v["variation_ids"])] for key, v in sorted(data["similar_variants"].items())]

    disclaimer = next(l for l in md if l.startswith("*ClawBio")).strip("*")
    files = [["File", "sha256"]] + [[p.relative_to(folder).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest()]
                                    for p in sorted(folder.rglob("*")) if p.is_file()]
    return {"skill": result["skill"], "version": result["version"], "summary": summ, "run": run, "evidence": evidence, "claims": claim_table,
            "searches": searches, "documents": docs, "similar": similar, "limits": _section(md, "Limits of this run"), "files": files, "disclaimer": disclaimer}


# ------------------------------------------------------------------- the PDF


def render(folder: Path, pdf_path: Path) -> None:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4, landscape
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    c = report_content(folder)
    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=15, spaceBefore=0, spaceAfter=3)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=12, spaceBefore=6, spaceAfter=3)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
    cell = ParagraphStyle("C", parent=body, fontSize=7.5, leading=9)
    mono = ParagraphStyle("M", parent=cell, fontName="Courier", fontSize=7, leading=8.5)
    item = ParagraphStyle("I", parent=body, spaceBefore=0, spaceAfter=1)
    banner = ParagraphStyle("Ban", parent=body, textColor=colors.HexColor("#8a1c1c"), fontSize=9.5, leading=12.5)

    def esc(x) -> str:
        text = ("" if x is None else str(x)).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        return text.replace("\n", "<br/>")

    def table(rows, widths, mono_cols=()):
        data = [[Paragraph(f"<b>{esc(v)}</b>", cell) for v in rows[0]]]
        data += [[Paragraph(esc(v), mono if j in mono_cols else cell) for j, v in enumerate(r)] for r in rows[1:]]
        t = Table(data, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#b0b7c3")),
                               ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8ecf2")),
                               ("VALIGN", (0, 0), (-1, -1), "TOP"),
                               ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                               ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]))
        return t

    s = c["summary"]
    story = [
        Paragraph(f"Literature evidence: sample report of {esc(c['skill'])} {esc(c['version'])}", h1),
        Paragraph(f"The skill's <font face='Courier'>--demo</font>: the case DEMO001 on the recorded responses in "
                  f"<font face='Courier'>recorded/</font> and the recorded claims in <font face='Courier'>demo/claims.json</font>; "
                  f"no network and no model call. Made by <font face='Courier'>docs/sample-report/make_sample_report.py</font> from the files in "
                  f"<font face='Courier'>docs/sample-report/{OUTPUT_DIR}/</font>, which are beside this report.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic case.</b> The patient does not exist. FGFR2 c.755C&gt;G is a published variant, used so that the public services "
                  "answer; FAKE5 is a reserved test symbol that resolves to nothing. The publications and ClinVar records are public records as "
                  "recorded (text only of CC BY articles; every other Europe PMC record is a synthetic row, see "
                  "<font face='Courier'>recorded/NOTICE.md</font>). Four of the nine claims are wrong or incomplete on purpose, to show what the "
                  "checks do. Nothing here is a diagnosis.", banner),
        Paragraph("Run", h2),
        table(c["run"], [72, 195]),
        PageBreak(),
        Paragraph(f"Evidence rows: evidence.jsonl ({s['n_rows']} rows)", h2),
        Paragraph("One row per independent item, or per line and candidate where nothing counts. A value is the share of the line's full support "
                  "the reader stated for the item; the tier is the lower of the proposed tier and the cap of PLAN.md 7.2. \"Nothing found\", "
                  "\"scored zero\" and \"not assessable\" are three different results, and none of them is evidence against a candidate. "
                  "Quotes are printed in full.", body),
        Spacer(1, 3),
        table(c["evidence"], [20, 27, 20, 16, 10, 30, 110, 20, 14], mono_cols=(8,)),
        PageBreak(),
        Paragraph(f"Claims and what the checks decided: tables/claims.tsv ({len(c['claims']) - 1} claims)", h2),
        table(c["claims"], [10, 13, 27, 42, 20, 16, 16, 10, 14, 99], mono_cols=(8,)),
        Paragraph("ClinVar status of the similar variants the claims name", h2),
        table(c["similar"], [60, 30, 40]),
        Paragraph(f"Documents in the bundle: tables/documents.tsv ({s['n_documents']})", h2),
        table(c["documents"], [26, 18, 34, 14, 13, 17, 29, 14, 102], mono_cols=(0,)),
        PageBreak(),
        Paragraph("Searches: tables/lookups.tsv", h2),
        table(c["searches"], [14, 18, 30, 18, 11, 176]),
        Paragraph("Limits of this run", h2),
    ]
    story += [Paragraph(esc(k), item) for k in c["limits"]]
    story += [Paragraph("Files of this report", h2), table(c["files"], [60, 130], mono_cols=(0, 1)),
              Paragraph("&lt;TIMESTAMP&gt; marks a time masked as the demo snapshot masks it.", cell),
              Spacer(1, 8), Paragraph(esc(c["disclaimer"]), body)]

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawString(15 * mm, 8 * mm, f"{c['skill']} {c['version']} - synthetic demo - {c['disclaimer'][:70]}...")
        canvas.drawRightString(282 * mm, 8 * mm, f"page {doc.page}")
        canvas.restoreState()

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(pdf_path), pagesize=landscape(A4), leftMargin=15 * mm, rightMargin=15 * mm,
                      topMargin=10 * mm, bottomMargin=13 * mm, invariant=1,
                      title=f"Sample report of {c['skill']} {c['version']}",
                      author=f"ClawBio {c['skill']} {c['version']}").build(story, onFirstPage=footer, onLaterPages=footer)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", required=True, type=Path, help="folder for demo_output/ and the PDF")
    args = ap.parse_args(argv)
    out = args.output.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        texts = demo_outputs(Path(tmp))
    target = out / OUTPUT_DIR
    write_outputs(texts, target)
    version = json.loads(texts["result.json"])["version"]
    pdf = out / f"sample-report-v{version}.pdf"
    render(target, pdf)
    print(f"wrote {target} and {pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
