"""Build the demo output and its printable report that each release of phenotype-expression-matcher ships.

Usage (from the repository root):
    uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/docs/sample-report/make_sample_report.py \
        --output skills/phenotype-expression-matcher/docs/sample-report

It runs the skill's --demo (one synthetic case, a synthetic atlas slice and a synthetic reference
bundle; no network, no real data), writes the text outputs to <output>/demo_output/ masked as the
demo snapshot masks them (clawbio.common.demo_runner.mask: the output path and timestamps), and
renders <output>/sample-report-v<version>.pdf from those files. reproducibility/ is left out, as in
the snapshot. Every value printed is read from the committed files. The PDF is rendered in
reportlab's invariant mode, so the same files and the same reportlab version give the same bytes.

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
SCRIPT = SKILL_DIR / "phenotype_expression_matcher.py"
DEMO_ARGS = ["--demo"]
OUTPUT_DIR = "demo_output"
REPORTLAB_VERSION = "5.1.0"
# The same selection as clawbio.common.demo_runner.demo_outputs: text files up to this size,
# outside reproducibility/, not logs.
MAX_BYTES = 50_000
LEFT_OUT_DIRS = {"reproducibility"}
LEFT_OUT_SUFFIXES = {".log"}
OUTCOME_ROWS = (("celltype_enriched", "cell type, enriched"), ("celltype_enhanced", "cell type, enhanced"), ("anatomy_enriched", "anatomy fallback, enriched"),
                ("anatomy_enhanced", "anatomy fallback, enhanced"), ("assessed_nothing", "assessed, nothing"), ("not_assessable", "not assessable"))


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
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


def _list(cell: str) -> str:
    """A ;-separated list cell, one item per line."""
    return "\n".join(cell.split(";")) if cell else ""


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


def _number(cell: str, percent: bool = False) -> str:
    """A measure of the table as the table holds it; a share of cells also as a percentage."""
    if cell == "":
        return ""
    return f"{cell} ({100 * float(cell):.1f}%)" if percent else cell


def _route(row: dict, prefix: str, best: str, measure: str, percent: bool) -> str:
    """One route of one row, from tables/expression_matches.tsv: its state, and where it was
    measured the best linked unit with the values it was compared with."""
    lines = [row[f"{prefix}_state"]]
    if row[best]:
        lines += [f"best linked: {row[best]} = {_number(row[measure], percent)}",
                  f"unlinked ({row[f'{prefix}_n_unlinked']}): highest {_number(row[f'{prefix}_max_unlinked'], percent)}, average {_number(row[f'{prefix}_mean_unlinked'], percent)}",
                  f"linked units measured: {row[f'{prefix}_n_linked']}"]
        if row.get(f"{prefix}_set_aside"):
            lines.append(f"set aside, linked to a phenotype the cell-type route answered: {row[f'{prefix}_set_aside'].replace(';', ', ')}")
    return "\n".join(lines)


def report_content(folder: Path) -> dict:
    """Everything the PDF prints, read from the demo output in folder; tables are lists of rows, header first."""
    result = json.loads((folder / "result.json").read_text(encoding="utf-8"))
    md = (folder / "report.md").read_text(encoding="utf-8").splitlines()
    evidence = [json.loads(line) for line in (folder / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line]
    matches = {row["evidence_id"]: row for row in _tsv(folder / "tables" / "expression_matches.tsv")}
    links = _tsv(folder / "tables" / "phenotype_links.tsv")
    blood = _tsv(folder / "blood_expression.tsv")
    summ, data = result["summary"], result["data"]
    defaults, contracts = data["defaults"], summ["contracts"]
    values = defaults["values"]

    slices = "; ".join(f"{s['manifest']} ({s['source']['name']}, release {s['source']['release']}, {s['n_cells']} cells, sha256 {s['sha256'][:12]})" for s in data["slices"]) or "none"
    run = [["Setting", "Value"],
           ["Skill", f"{result['skill']} {result['version']}"],
           ["Mode", "demo (--demo)"],
           ["Case", ", ".join(sorted({row["case_id"] or "(no case)" for row in evidence}))],
           ["Candidates", f"{data['inputs']['candidates']} ({contracts['candidates']}), {summ['n_candidate_lines']} lines"],
           ["Phenotypes", f"{data['inputs']['phenotypes']} ({contracts[data['inputs']['phenotype_contract']]})"],
           ["Atlas slices", slices],
           ["Reference bundle", data["inputs"]["refs"] + (" (synthetic)" if data["reference_table"]["synthetic"] else "")],
           ["Cell-type table", f"{data['reference_table']['n_link_rows']} rows, {data['reference_table']['n_significant']} with q below {defaults['link_q_max']}, "
                               f"{data['reference_table']['n_links']} of them links (estimate above {defaults['link_estimate_above']}), "
                               f"{data['reference_table']['n_tested_phenotypes']} phenotypes tested"],
           ["Tissues with an anatomy term", str(data["reference_table"]["n_tissues_with_anatomy"])],
           ["Date on the case-file sources", data["retrieved"]],
           ["Rows written", f"{summ['n_rows']} in evidence.jsonl ({contracts['evidence']}); {len(blood)} lines in blood_expression.tsv ({contracts['blood']})"],
           ["Query for an atlas fetcher", "atlas_query.json written" if summ["atlas_query_written"] else "not written (no cell type is linked)"]]

    route_values = {"celltype_enriched": values["celltype_expression"]["enriched"], "celltype_enhanced": values["celltype_expression"]["enhanced"],
                    "anatomy_enriched": values["anatomy_expression"]["enriched"], "anatomy_enhanced": values["anatomy_expression"]["enhanced"],
                    "assessed_nothing": 0, "not_assessable": 0}
    outcomes = [["Outcome", "Rows", "Value of such a row"]] + [[label, str(summ["outcomes"][key]), f"{route_values[key]:g}"] for key, label in OUTCOME_ROWS]

    rows = [["Gene", "Gene ID", "Mode", "Outcome", "Value", "Tier", "Assessable", "Cell-type route (share of cells with a count)", "Anatomy route (median TPM)", "Blood"]]
    details = []
    for row in evidence:
        match = matches[row["evidence_id"]]
        rows.append([row["gene_symbol"], row["gene_id"], row["moi"], match["outcome"].replace("_", " "), f"{row['value']:g}", row["tier"] or "",
                     "yes" if row["assessable"] else "no",
                     _route(match, "celltype", "celltype_best_label", "celltype_fraction", True), _route(match, "anatomy", "anatomy_best", "anatomy_tpm", False),
                     match["blood_status"].replace("_", " ")])
        details.append({"evidence_id": row["evidence_id"], "gene": f"{row['gene_symbol']} ({row['gene_id']}), {row['moi']}", "value": f"{row['value']:g}",
                        "basis": ", ".join(row["basis"]) or "none", "assessable": row["assessable"], "rationale": row["rationale"],
                        "reason": row.get("not_assessable_reason"),
                        "sources": [[source["type"], source["id"], source.get("database") or source.get("contract") or "", source.get("release") or "", source["locator"],
                                     "yes" if source["verified"] else "no"] for source in row["sources"]]})

    link_rows = [["Case", "Phenotype", "In the cell-type table", "Linked cell types", "Of these in a slice", "Anatomy link", "Level", "Through", "Tissues"]]
    link_rows += [[r["case_id"], f"{r['hpo_label']} ({r['hpo_id']})", r["table_state"].replace("_", " "), _list(r["cell_types"]), _list(r["cell_types_in_slices"]),
                   r["anatomy_status"].replace("_", " "), r["anatomy_level"], _list(r["anatomy_via"]), _list(r["tissues"])] for r in links]

    blood_rows = [["Gene", "Gene ID", "Ensembl gene", "Blood status", "Median TPM", "Source", "Release"]]
    blood_rows += [[r["gene_symbol"], r["gene_id"], r["ensembl_gene_id"], r["blood_status"].replace("_", " "), r["tpm"], r["source"], r["source_release"]] for r in blood]

    references = [["Role", "File", "Source", "Release", "Fetched", "sha256"]]
    references += [[r["role"].replace("_", " "), r["file"], r["database"], r["release"], r["retrieved"], r["sha256"]] for r in data["references"]]

    left_out = next(line for line in md if line.startswith("A star marks"))
    blood_line = next(line for line in md[md.index("## Blood expression"):] if line.startswith("`blood_expression.tsv`"))
    disclaimer = next(line for line in reversed(md) if line.startswith("*") and line.endswith("*")).strip("*")
    files = [["File", "sha256"]] + [[p.relative_to(folder).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest()]
                                    for p in sorted(folder.rglob("*")) if p.is_file()]
    return {"skill": result["skill"], "version": result["version"], "summary": summ, "run": run, "outcomes": outcomes, "rows": rows, "evidence": details,
            "links": link_rows, "left_out": left_out.split(". ", 1)[1], "blood": blood_rows, "blood_line": blood_line.replace("`", ""),
            "warnings": summ["warnings"], "cut_offs": _section(md, "Cut-offs applied"), "limits": _section(md, "Limits"), "references": references,
            "files": files, "disclaimer": disclaimer}


# ------------------------------------------------------------------- the PDF


def render(folder: Path, pdf_path: Path) -> None:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4, landscape
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    c = report_content(folder)
    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=15, spaceBefore=0, spaceAfter=3)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=12, spaceBefore=6, spaceAfter=3)
    h3 = ParagraphStyle("H3", parent=ss["Heading3"], fontSize=9.5, spaceBefore=5, spaceAfter=1)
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
        Paragraph(f"Expression where the phenotypes point: sample report of {esc(c['skill'])} {esc(c['version'])}", h1),
        Paragraph(f"The skill's <font face='Courier'>--demo</font>: one synthetic case with a synthetic atlas slice and a synthetic reference "
                  f"bundle (<font face='Courier'>demo/</font>). Made by <font face='Courier'>docs/sample-report/make_sample_report.py</font> "
                  f"from the files in <font face='Courier'>docs/sample-report/{OUTPUT_DIR}/</font>, which are beside this report.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic data.</b> The case does not exist. Genes FAKE1 to FAKE6, the cell types, the tissues and every reference "
                  "row are invented test values that resolve to nothing, and nothing here is a diagnosis. A value of 0 and a row that "
                  "is not assessable say nothing against a gene: this evidence line can only add.", banner),
        Paragraph("Run", h2),
        table(c["run"], [62, 205]),
        Spacer(1, 4),
        Paragraph("Outcomes", h2),
        table(c["outcomes"], [62, 20, 40]),
        Paragraph("Every value above 0 has tier supporting. One gene and inheritance mode has one row: the better of the two routes, never both.", cell),
        PageBreak(),
        Paragraph(f"Rows: evidence.jsonl ({s['n_rows']} rows on the expression line) with the measurements of tables/expression_matches.tsv", h2),
        Paragraph("Value, tier and assessable are those of the evidence row. The two route columns show what the row was decided from: the "
                  "best phenotype-linked unit and the unlinked units it was compared with. The measurements are this skill's own table, "
                  "not a contract file.", body),
        Spacer(1, 3),
        table(c["rows"], [22, 28, 11, 24, 11, 17, 17, 62, 59, 16], mono_cols=(1,)),
        PageBreak(),
        Paragraph("Rationale and sources of each row", h2),
    ]
    for entry in c["evidence"]:
        block = [Paragraph(f"{esc(entry['gene'])}: value {esc(entry['value'])}, basis {esc(entry['basis'])}, "
                           f"{'assessable' if entry['assessable'] else 'not assessable'}", h3),
                 Paragraph(esc(entry["rationale"]), item)]
        if entry["reason"]:
            block.append(Paragraph(f"<b>Why not assessable:</b> {esc(entry['reason'])}", item))
        if entry["sources"]:
            block.append(table([["Type", "Identifier", "Database or contract", "Release", "Locator", "Verified"]] + entry["sources"], [20, 62, 55, 22, 95, 13], mono_cols=(1,)))
        else:
            block.append(Paragraph("No source: a row of value 0 cites none.", cell))
        story.append(KeepTogether(block))
    story += [
        PageBreak(),
        Paragraph("Phenotypes and what they are linked to: tables/phenotype_links.tsv", h2),
        table(c["links"], [18, 48, 28, 28, 28, 24, 11, 48, 34], mono_cols=(3, 4, 7)),
        Paragraph(esc(c["left_out"]), cell),
        Paragraph(f"Blood expression: blood_expression.tsv ({s['blood']['expressed']} expressed, {s['blood']['not_expressed']} not expressed, {s['blood']['unknown']} unknown)", h2),
        Paragraph(esc(c["blood_line"]) + " An empty TPM cell means the table has no line or no number for the gene (unknown), never 0.", body),
        Spacer(1, 3),
        table(c["blood"], [26, 32, 34, 24, 20, 110, 21], mono_cols=(1, 2)),
        Paragraph("Warnings", h2),
    ]
    story += [Paragraph(esc(w), item) for w in c["warnings"]] or [Paragraph("None.", item)]
    story.append(Paragraph("Cut-offs applied", h2))
    story += [Paragraph(esc(line.replace("`", "")), item) for line in c["cut_offs"]]
    story.append(Paragraph("Limits", h2))
    story += [Paragraph(esc(line.replace("`", "")), item) for line in c["limits"]]
    story.append(KeepTogether([Paragraph("Reference files (all synthetic)", h2), table(c["references"], [28, 40, 50, 22, 20, 107], mono_cols=(1, 5))]))
    story += [KeepTogether([Paragraph("Files of this report", h2), table(c["files"], [60, 130], mono_cols=(0, 1)),
                            Paragraph("&lt;TIMESTAMP&gt; in a file marks a time masked as the demo snapshot masks it.", cell)]),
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
