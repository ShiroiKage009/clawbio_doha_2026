"""Build the demo output and the printable sample report that each release of wgs-input-checker ships.

Usage (from the repository root):
    uv run --extra wgs-input-checker python skills/wgs-input-checker/docs/sample-report/make_sample_report.py \
        --output skills/wgs-input-checker/docs/sample-report

It runs the skill's --demo (bundled synthetic trio only) into a temporary folder, keeps the text
outputs the demo snapshot keeps (no reproducibility/, no logs, nothing binary or over the snapshot
size limit), masks the output path and timestamps as the demo snapshot does
(clawbio.common.demo_runner.mask), writes them to <output>/demo_output/ and renders
<output>/sample-report-v<version>.pdf from them. Every value printed is read from those files or
from the skill's own contract schema copies. The PDF is rendered in reportlab's invariant mode, so
the same files and the same reportlab version give the same bytes.

Rule of the user, 7 December 2026 (PLAN.md 11.3, gate 2 item 10).
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from clawbio.common.demo_runner import MAX_SNAPSHOT_BYTES, mask
from clawbio.common.report import DISCLAIMER, skill_version

HERE = Path(__file__).resolve().parent
SKILL_DIR = HERE.parents[1]
SCRIPT = SKILL_DIR / "wgs_input_checker.py"
SCHEMAS = SKILL_DIR / "schemas"
# The folder name demo_runner.demo_outputs gives every demo, so outputs that echo it read the same.
OUTPUT_NAME = "demo_output"
COMMITTED = HERE / OUTPUT_NAME
# Left out as demo_runner.demo_outputs leaves them out.
SKIPPED_DIRS = {"reproducibility"}
SKIPPED_SUFFIXES = {".log"}
REPORTLAB_VERSION = "5.1.0"
# PED columns 5 and 6, as the PLINK/PED format defines them
SEX = {"1": "male", "2": "female", "0": "unknown"}
STATUS = {"1": "unaffected", "2": "affected", "0": "unknown", "-9": "unknown"}


def read_outputs(folder: Path, mask_dir: Path | None = None) -> dict[str, str]:
    """{relative path: text} of the demo's text outputs under folder, masked against mask_dir when given."""
    texts = {}
    for path in sorted(folder.rglob("*")):
        rel = path.relative_to(folder)
        if (not path.is_file() or rel.parts[0] in SKIPPED_DIRS or path.suffix in SKIPPED_SUFFIXES
                or path.stat().st_size > MAX_SNAPSHOT_BYTES):
            continue
        try:
            text = path.read_bytes().decode("utf-8")
        except UnicodeDecodeError:
            continue
        texts[rel.as_posix()] = mask(text, mask_dir) if mask_dir is not None else text
    return texts


def demo_outputs(work_dir: Path) -> dict[str, str]:
    """Run the skill's --demo into work_dir/demo_output and return its masked text outputs."""
    out = Path(work_dir) / OUTPUT_NAME
    subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)],
                   check=True, capture_output=True, text=True)
    return read_outputs(out, mask_dir=out)


def write_outputs(texts: dict[str, str], dest: Path) -> None:
    if dest.exists():
        shutil.rmtree(dest)
    for rel, text in texts.items():
        path = dest / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(text.encode("utf-8"))


def _tsv(path: Path) -> list[dict]:
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


def status_counts(rows: list[dict]) -> list[list]:
    """One row per check, in order of first appearance: check, number of rows, statuses with counts."""
    order: dict[str, Counter] = {}
    for r in rows:
        order.setdefault(r["check"], Counter())[r["status"]] += 1
    return [[check, sum(c.values()), ", ".join(f"{s} {n}" for s, n in c.items())] for check, c in order.items()]


def not_assessable(input_checks: list[dict], qc: dict | None, must_review: list[dict],
                   absent_classes: list[str]) -> list[list[str]]:
    """Every row any output marks not_assessed, plus the variant classes not given: source, what, subject, reason."""
    rows = [["input check", r["check"], r["subject"], r.get("detail") or ""]
            for r in input_checks if r["status"] == "not_assessed"]
    rows += [["qc.json", c["check"], ", ".join(c["sample_ids"]), c.get("detail") or ""]
             for c in (qc or {}).get("checks", []) if c["status"] == "not_assessed"]
    rows += [["must_review.tsv", " ".join(x for x in (r["call_type"], r.get("locus") or "") if x), r["sample_id"],
              r.get("detail") or ""] for r in must_review if r["status"] == "not_assessed"]
    rows += [["variant class", c, "case", "not given"] for c in absent_classes]
    return rows


def _schema(name: str) -> dict:
    return json.loads((SCHEMAS / name).read_text())


def _qc_overall_rule() -> str:
    return next(x for x in _schema("qc.schema.json")["x-not-in-schema"] if x.startswith("overall_status pass"))


def _must_review_status_meaning() -> str:
    return _schema("must-review.schema.json")["properties"]["status"]["description"]


def _num(x) -> str:
    return "-" if x is None or x == "" else str(x)


def render(folder: Path, pdf_path: Path) -> None:
    """Render the sample report of the demo output in folder (as written by write_outputs) to pdf_path."""
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=17, spaceAfter=4)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=13, spaceBefore=10, spaceAfter=4, keepWithNext=1)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
    cell = ParagraphStyle("C", parent=body, fontSize=7.5, leading=9)
    path_cell = ParagraphStyle("P", parent=cell, wordWrap="CJK")
    small = ParagraphStyle("S", parent=cell, fontSize=7, leading=8.5)
    small_path = ParagraphStyle("SP", parent=small, wordWrap="CJK")
    note = ParagraphStyle("N", parent=cell, textColor=colors.HexColor("#3c4452"))
    banner = ParagraphStyle("Ban", parent=body, textColor=colors.HexColor("#8a1c1c"), fontSize=9.5, leading=12.5)
    status_colour = {"pass": "#1d6b34", "fail": "#8a1c1c", "warn": "#8a5a00", "not_assessed": "#5b3a8a",
                     "incomplete": "#5b3a8a"}

    def esc(x) -> str:
        return ("" if x is None else str(x)).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def status(s) -> str:
        colour = status_colour.get(str(s))
        return f"<font color='{colour}'><b>{esc(s)}</b></font>" if colour else esc(s)

    def table(rows, widths, path_cols=(), status_cols=(), details=None, compact=False):
        """rows[0] is the header. details[i], when given and not empty, is a full-width row under data row i."""
        text, path_text = (small, small_path) if compact else (cell, path_cell)
        data = [[Paragraph(f"<b>{esc(c)}</b>", text) for c in rows[0]]]
        style = [("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#b0b7c3")),
                 ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8ecf2")),
                 ("VALIGN", (0, 0), (-1, -1), "TOP"),
                 ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]
        for i, r in enumerate(rows[1:]):
            data.append([Paragraph(status(c) if j in status_cols else esc(c), path_text if j in path_cols else text)
                         for j, c in enumerate(r)])
            if details and details[i]:
                data.append([Paragraph(f"<i>Detail:</i> {esc(details[i])}", note)] + [""] * (len(r) - 1))
                n = len(data) - 1
                style += [("SPAN", (0, n), (-1, n)), ("BACKGROUND", (0, n), (-1, n), colors.HexColor("#f6f7f9"))]
        t = Table(data, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle(style))
        return t

    result = json.loads((folder / "result.json").read_text())
    summary, data = result["summary"], result["data"]
    version = result["version"]
    input_checks = _tsv(folder / "input_checks.tsv")
    qc = json.loads((folder / "qc.json").read_text()) if (folder / "qc.json").is_file() else None
    vc = json.loads((folder / "variant_calls.json").read_text()) if (folder / "variant_calls.json").is_file() else None
    mr = _tsv(folder / "must_review.tsv") if (folder / "must_review.tsv").is_file() else []
    ped = [l.split("\t") for l in (folder / "family.ped").read_text().splitlines() if l.strip()] \
        if (folder / "family.ped").is_file() else []

    story = [
        Paragraph(f"WGS input check of the demo trio {esc(summary['case_id'])}", h1),
        Paragraph(f"Sample report of <b>{esc(result['skill'])} {esc(version)}</b>. Made by "
                  "<font face='Courier'>docs/sample-report/make_sample_report.py</font> from the skill's "
                  "<font face='Courier'>--demo</font> output, which is beside this report in "
                  f"<font face='Courier'>{OUTPUT_NAME}/</font> with paths and timestamps masked. "
                  "Every value below is read from those files.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic data.</b> The trio, its files and every gene, HGNC and PubMed identifier in them are "
                  "synthetic test values made for the demo. Nothing here describes a person, and nothing here is "
                  "a diagnosis.", banner),
        Spacer(1, 6),
    ]
    rows = [["Field", "Value"],
            ["Case", summary["case_id"]],
            ["Proband", summary["proband"]],
            ["Input checks", summary["input_status"]],
            ["QC overall status (qc.json)", summary["qc_overall_status"]],
            ["Must-review rows (must_review.tsv)", summary["must_review_rows"]],
            ["VCFs in the call manifest (variant_calls.json)", len(vc["files"]) if vc else "not written"],
            ["Contract files written", "yes" if summary["contract_files_written"] else "no"],
            ["Run mode", f"{data['mode']} ({' '.join(data['options'])})"]]
    story += [table(rows, [70, 110], status_cols=(1,)), Spacer(1, 6)]
    if ped:
        rows = [["Sample", "Father", "Mother", "Sex", "Status"]]
        rows += [[f[1], f[2] if f[2] != "0" else "-", f[3] if f[3] != "0" else "-", SEX.get(f[4], f[4]),
                  STATUS.get(f[5], f[5])] for f in ped]
        story += [Paragraph("<b>Family</b> (family.ped). Sex and status as the PED codes them.", body),
                  table(rows, [30, 30, 30, 25, 25]), Spacer(1, 4)]

    story.append(Paragraph("1. Input checks and their verdicts (input_checks.tsv)", h2))
    story.append(Paragraph(f"Overall: {status(summary['input_status'])}. Any fail stops the run before the "
                           "contract files are written. Summary by check:", body))
    story += [table([["Check", "Rows", "Verdicts"]] + status_counts(input_checks), [50, 15, 115]), Spacer(1, 6)]
    story.append(Paragraph("Every check:", body))
    story += [table([["Check", "Subject", "Verdict", "Detail"]] +
                    [[r["check"], r["subject"], r["status"], r["detail"]] for r in input_checks],
                    [26, 60, 16, 78], path_cols=(1,), status_cols=(2,))]
    if vc:
        rows = [["File", "Class", "Selection", "Callers", "Samples"]]
        rows += [[f["path"], f["variant_class"], f.get("selection") or "-", ", ".join(f.get("callers") or []) or "-",
                  ", ".join(f["samples"])] for f in vc["files"]]
        story += [Spacer(1, 6),
                  Paragraph(f"<b>Files handed on</b> (variant_calls.json, {esc(vc['contract'])}; genome build "
                            f"{esc(vc['genome_build'])}, reference {esc(vc['reference']['name'])}).", body),
                  table(rows, [62, 26, 18, 30, 44], path_cols=(0,))]

    story.append(Paragraph("2. Quality control (qc.json)", h2))
    if qc is None:
        story.append(Paragraph("qc.json was not written: an input check failed.", body))
    else:
        story.append(Paragraph(f"Overall status ({esc(qc['contract'])}): {status(qc['overall_status'])}. "
                               f"Samples: {esc(', '.join(qc['samples']))}. The contract's rule: "
                               f"<i>{esc(_qc_overall_rule())}</i>", body))
        story += [Spacer(1, 3), table([["Check", "Rows", "Verdicts"]] + status_counts(qc["checks"]), [50, 15, 115]),
                  Spacer(1, 6)]
        rows = [["Check", "Samples", "Verdict", "Metric", "Value", "Expected", "Tool", "Source file"]]
        rows += [[c["check"], ", ".join(c["sample_ids"]), c["status"], c["metric"], _num(c["value"]),
                  _num(c["expected"]), f"{c['tool']} {c.get('tool_version') or ''}".strip(), c.get("source_file") or "-"]
                 for c in qc["checks"]]
        story.append(Paragraph("Each check, with its reason where the writer gave one. Rows whose tool is "
                               "'wgs-input-checker VCF estimate' are estimates from the small-variant VCF's "
                               "genotypes, not outputs of a QC tool.", body))
        story.append(table(rows, [21, 26, 14, 26, 17, 16, 30, 30], path_cols=(3, 7), status_cols=(2,),
                           details=[c.get("detail") for c in qc["checks"]], compact=True))

    story.append(Paragraph("3. Calls a reviewer must see (must_review.tsv)", h2))
    if not mr:
        story.append(Paragraph("must_review.tsv was not written: an input check failed.", body))
    else:
        story.append(Paragraph(f"{len(mr)} rows: facts only, no score. What the status column means "
                               f"(must-review contract): <i>{esc(_must_review_status_meaning())}</i>", note))
        story.append(Spacer(1, 3))
        rows = [["Sample (role)", "Call type", "Status", "Locus and position", "Measure and values",
                 "Catalogue and annotator class", "Tool"]]
        for r in mr:
            locus = ", ".join(x for x in (r["locus"], r["gene_id"], r["inheritance_mode"], r["disease_label"]) if x)
            where = f"{r['contig']}:{r['start']}-{r['end']}" if r["start"] else r["contig"]
            locus = "; ".join(x for x in (locus, where) if x) or "-"
            measure = f"{r['measure']}: {r['values']}" if r["values"] else (r["measure"] or "-")
            if r["locus_coverage"]:
                measure += f" (locus coverage {r['locus_coverage']})"
            catalogue = "; ".join(x for x in (
                f"normal max {r['catalogue_normal_max']}" if r["catalogue_normal_max"] else "",
                f"pathologic min {r['catalogue_pathologic_min']}" if r["catalogue_pathologic_min"] else "",
                f"class {r['tool_calls']}" if r["tool_calls"] else "") if x) or "-"
            rows.append([f"{r['sample_id']} ({r['sample_role']})", r["call_type"], r["status"], locus, measure,
                         catalogue, f"{r['tool']} {r['tool_version']}".strip()])
        story.append(table(rows, [18, 30, 23, 31, 26, 25, 27], status_cols=(2,),
                           details=[r.get("detail") for r in mr], compact=True))

    na = not_assessable(input_checks, qc, mr, data.get("absent_classes") or [])
    section = [Paragraph("4. What was not assessable", h2),
               Paragraph("Every row any output marks <b>not_assessed</b>, and every variant class the inputs did "
                         "not give. Not assessed is never a pass and never a negative finding.", body)]
    if na:
        section.append(table([["Source", "Check or call", "Subject", "Reason"]] + na, [26, 40, 24, 90]))
    else:
        section.append(Paragraph("Nothing was left not assessed.", body))
    if not data.get("absent_classes"):
        section.append(Paragraph("Variant classes not given: none.", note))
    story.append(KeepTogether(section))

    story += [Spacer(1, 10), KeepTogether([Paragraph("Disclaimer", h2), Paragraph(esc(DISCLAIMER), body)])]

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawString(15 * mm, 9 * mm, f"{result['skill']} {version} sample report - synthetic demo data, "
                                           "not a real patient - research use only, not a medical device")
        canvas.drawRightString(195 * mm, 9 * mm, f"page {doc.page}")
        canvas.restoreState()

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(pdf_path), pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm,
                      bottomMargin=16 * mm, title=f"{result['skill']} {version} sample report", invariant=1,
                      author=f"ClawBio {result['skill']} {version}").build(story, onFirstPage=footer,
                                                                           onLaterPages=footer)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", required=True, type=Path, help="folder for demo_output/ and the PDF")
    args = ap.parse_args(argv)
    out = args.output.resolve()
    version = skill_version(SCRIPT)
    with tempfile.TemporaryDirectory() as tmp:
        texts = demo_outputs(Path(tmp))
    write_outputs(texts, out / OUTPUT_NAME)
    pdf = out / f"sample-report-v{version}.pdf"
    render(out / OUTPUT_NAME, pdf)
    print(f"wrote {out / OUTPUT_NAME} and {pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
