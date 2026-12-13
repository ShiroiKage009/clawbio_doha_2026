"""Build the demo output and the printable sample report that each release of rna-expression-outliers ships.

Usage (from the repository root):
    uv run --extra rna-expression-outliers python skills/rna-expression-outliers/docs/sample-report/make_sample_report.py \
        --output skills/rna-expression-outliers/docs/sample-report

It runs the skill's own --demo (the bundled synthetic matrix, metadata and synthetic results table;
no OUTRIDER fit, no container, no real data), keeps outliers.tsv, report.md and result.json with the
output folder and timestamps masked as the demo snapshot masks them, copies them to
<output>/demo-output/ and renders <output>/sample-report-v<version>.pdf from those files alone.
Every value printed is read from them. The PDF is rendered in reportlab's invariant mode, so the
same files and the same reportlab version give the same bytes.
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
SCRIPT = SKILL_DIR / "rna_expression_outliers.py"
OUTPUT_FOLDER = "demo-output"
REPORTLAB_VERSION = "5.1.0"
# Left out, as clawbio.common.demo_runner.demo_outputs leaves them out of the demo snapshot:
# replay paths and checksums of a timestamped file, and logs.
SKIPPED_DIRS = {"reproducibility", "logs"}
SKIPPED_SUFFIXES = {".log"}


def run_demo(work_dir: Path) -> dict[str, str]:
    """Run the skill's --demo under work_dir, from work_dir, and return {relative path: masked text}."""
    work_dir.mkdir(parents=True, exist_ok=True)
    out = work_dir / "demo_output"
    proc = subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)],
                          cwd=work_dir, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"demo failed (exit {proc.returncode}): {proc.stderr[-500:]}")
    texts = {}
    for path in sorted(out.rglob("*")):
        rel = path.relative_to(out)
        if not path.is_file() or rel.parts[0] in SKIPPED_DIRS or path.suffix in SKIPPED_SUFFIXES:
            continue
        texts[rel.as_posix()] = mask(path.read_text(encoding="utf-8"), out)
    return texts


def _tsv(text: str) -> list[dict]:
    return list(csv.DictReader([l for l in text.splitlines() if not l.startswith("#contract")], delimiter="\t"))


def _p(value: str) -> str:
    """A p-value to 3 significant digits, as report.md prints it; '-' when empty."""
    return f"{float(value):.3g}" if value else "-"


def _as_written(value: str) -> str:
    return value if value else "-"


def gene_rows(outliers_tsv: str, role: str, sample_id: str | None = None) -> list[list[str]]:
    """Rows of one sample role (and sample) for the gene tables, in padj then gene order:
    gene symbol, Ensembl, called, zScore, p-value, padj, padj cut-off, effect cut-off, raw, normalised.
    'called' is the skill's is_outlier, never re-derived here; z-scores and counts are shown as written."""
    rows = [r for r in _tsv(outliers_tsv) if r["sample_role"] == role and (sample_id is None or r["sample_id"] == sample_id)]
    rows.sort(key=lambda r: (float(r["padj"]) if r["padj"] else float("inf"), r["gene_symbol"] or r["gene_id"]))
    return [[r["gene_symbol"], r["gene_id"], "yes" if r["is_outlier"] == "true" else "no", _as_written(r["effect_size"]),
             _p(r["p_value"]), _p(r["padj"]), r["padj_cutoff"], r["effect_cutoff"] or "none",
             _as_written(r["raw_counts"]), _as_written(r["norm_counts"])] for r in rows]


def disclaimer(report_md: str) -> str:
    lines = [l.strip() for l in report_md.splitlines()]
    found = [l.strip("*") for l in lines if l.startswith("*ClawBio is a research")]
    if not found:
        raise ValueError("report.md carries no ClawBio disclaimer")
    return found[-1]


def render(output_dir: Path, pdf_path: Path) -> None:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=17, spaceAfter=4)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=13, spaceBefore=10, spaceAfter=4)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
    cell = ParagraphStyle("C", parent=body, fontSize=7.5, leading=9)
    mono = ParagraphStyle("M", parent=cell, fontName="Courier", fontSize=7, leading=8.5)
    banner = ParagraphStyle("Ban", parent=body, textColor=colors.HexColor("#8a1c1c"), fontSize=9.5, leading=12.5)
    called_bg = colors.HexColor("#fde8e8")

    def esc(x) -> str:
        return ("" if x is None else str(x)).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def table(rows, widths, mono_cols=(), highlight=()):
        data = [[Paragraph(f"<b>{esc(c)}</b>", cell) for c in rows[0]]]
        data += [[Paragraph(esc(c), mono if j in mono_cols else cell) for j, c in enumerate(r)] for r in rows[1:]]
        t = Table(data, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
        style = [("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#b0b7c3")),
                 ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8ecf2")),
                 ("VALIGN", (0, 0), (-1, -1), "TOP"),
                 ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]
        style += [("BACKGROUND", (0, i), (-1, i), called_bg) for i in highlight]
        t.setStyle(TableStyle(style))
        return t

    outliers_tsv = (output_dir / "outliers.tsv").read_text(encoding="utf-8")
    result = json.loads((output_dir / "result.json").read_text(encoding="utf-8"))
    note = disclaimer((output_dir / "report.md").read_text(encoding="utf-8"))
    skill, version, data = result["skill"], result["version"], result["data"]
    gate, fit, cut, settings, inputs = data["cohort"], data["fit"] or {}, data["cut"], data["settings"], data["inputs"]
    contract = data["contract"]
    gene_head = ["Gene", "Ensembl", "Outlier called", "zScore", "p-value", "padj", "padj cut-off", "|z| cut-off",
                 "Raw counts", "Normalised"]
    gene_widths = [19, 24, 14, 13, 16, 16, 14, 13, 15, 20]

    story = [
        Paragraph(f"RNA expression outliers, case {esc(data['case_id'])}", h1),
        Paragraph(f"Sample report of <b>{esc(skill)} {esc(version)}</b> on its synthetic demo "
                  f"(<font face='Courier'>--demo</font>). Made by "
                  f"<font face='Courier'>docs/sample-report/make_sample_report.py</font>; the output files it reads "
                  f"are beside this report in <font face='Courier'>{OUTPUT_FOLDER}/</font>.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic data, no OUTRIDER fit.</b> The samples, genes and counts are invented. The demo reads "
                  f"a {esc(fit.get('outrider_version'))} made by <font face='Courier'>demo/make_demo.py</font>, so its "
                  "numbers are not OUTRIDER's, and nothing here is a diagnosis.", banner),
        Paragraph("Case and cohort", h2),
    ]
    meta = ", ".join(f"{k} ({v['n_distinct']} values)" for k, v in sorted(data["metadata"].items())) or "none"
    rows = [["Field", "Value"],
            ["Case ID", data["case_id"]],
            ["Proband", data["proband"]],
            ["Relatives", ", ".join(data["relatives"]) or "none"],
            ["Genome build", data["genome_build"]],
            ["Count matrix", f"{inputs['counts']}: {data['n_genes_input']} genes x {gate['n_samples']} samples, "
                             f"gene identifiers: {data['gene_id_type']}"],
            ["Sample metadata", f"{inputs['metadata']}; columns recorded, not used as covariates: {meta}"],
            ["Genes to report", f"{inputs['genes']}: {data['genes_requested']} genes" if inputs["genes"] else "all tested genes"],
            ["Cohort gate", f"{gate['status']}: {gate['n_samples']} samples; minimum {gate['minimum']}, "
                            f"recommended {gate['recommended']}"]]
    if gate.get("warning"):
        rows.append(["Cohort warning", gate["warning"]])
    rows.append(["Genes tested", f"{fit.get('n_genes_passed_filter', '-')} of {data['n_genes_input']} passed the filter"])
    story.append(table(rows, [35, 135]))

    effect = (f"|zScore| at least {cut['effect_cutoff']}" if cut["effect_cutoff"]
              else "no z-score cut-off (DROP's default 0 excludes nothing)")
    story += [Paragraph(f"Proband {esc(data['proband'])}: tested genes", h2),
              Paragraph(f"A gene is called an expression outlier when padj (Benjamini-Yekutieli, per sample) is at most "
                        f"{esc(cut['padj_cutoff'])}; {esc(effect)}. The z-score is the effect size, not the evidence. "
                        "A gene not called was tested and not called at this cut-off; it is not shown to be normal."
                        + (" The Ensembl column is empty because the matrix names genes by symbol (gene_mapped false)."
                           if data["gene_id_type"] == "symbol" else ""), body),
              Spacer(1, 3)]
    prow = gene_rows(outliers_tsv, "proband", data["proband"])
    called = [i + 1 for i, r in enumerate(prow) if r[2] == "yes"]
    if prow:
        story.append(table([gene_head] + prow, gene_widths, mono_cols=(1,), highlight=called))
    else:
        story.append(Paragraph("No row: no gene of the proband was tested.", cell))
    story.append(Paragraph(f"{len(prow)} genes tested for the proband, {len(called)} called"
                           + (f": {', '.join(r[0] or r[1] for r in prow if r[2] == 'yes')}." if called else "."), cell))

    for rel in data["relatives"]:
        rrow = gene_rows(outliers_tsv, "relative", rel)
        story += [Paragraph(f"Relative {esc(rel)}: the same genes", h2),
                  table([gene_head] + rrow, gene_widths, mono_cols=(1,),
                        highlight=[i + 1 for i, r in enumerate(rrow) if r[2] == "yes"]) if rrow
                  else Paragraph("No row.", cell)]

    if data["genes_not_tested"]:
        story += [Paragraph("Genes of the list with no row", h2),
                  table([["Gene", "Reason"]] + [[g["gene"], g["reason"]] for g in data["genes_not_tested"]], [30, 140])]

    story.append(Paragraph("What this input can and cannot test", h2))
    rows = [["Kind", "Status", "Reason"]] + [[k, v["status"].replace("_", " "), v["reason"] or "-"]
                                            for k, v in data["kinds"].items()]
    story += [table(rows, [22, 25, 123]),
              Paragraph("No splicing or allelic row is written. Their absence is never evidence that the proband has "
                        "no splicing or mono-allelic expression outlier.", cell)]

    filter_ran = {"fpkm": f"FPKM above {settings['fpkm_cutoff']} at percentile {settings['fpkm_percentile']} (GTF given)",
                  "min_counts": "OUTRIDER minimum-count filter (no GTF, so DROP's FPKM filter cannot run)"}.get(fit.get("filter"), fit.get("filter"))
    rows = [["Setting", "Value"],
            ["Tool", f"{settings['tool']} {settings['outrider_version']}, implementation {settings['implementation']}, "
                     f"encoding dimension by {settings['q_method']}"],
            ["Results read in this run", fit.get("outrider_version")],
            ["padj cut-off", settings["padj_cutoff"]],
            ["z-score cut-off", settings["z_score_cutoff"]],
            ["Effect metric", settings["effect_metric"]],
            ["Filter that ran", filter_ran],
            ["FPKM filter (with --gtf)", f"FPKM above {settings['fpkm_cutoff']} at percentile {settings['fpkm_percentile']}"],
            ["Minimum / recommended cohort", f"{settings['min_cohort']} / {settings['recommended_cohort']}"],
            ["Random seed", settings["random_seed"]],
            ["Rounding (digits)", settings["round_digits"]],
            ["Engine", f"{settings['engine']} (not used by the demo)"],
            ["Container image", settings["image"]]]
    story += [KeepTogether([Paragraph("Settings", h2),
                            Paragraph("As recorded in result.json; the source of each value is in "
                                      "<font face='Courier'>reo_defaults.json</font> (<font face='Courier'>_sources</font>).", body),
                            table(rows, [45, 125])]), Spacer(1, 4)]

    story += [Paragraph("Contract and files", h2),
              Paragraph(f"outliers.tsv follows <b>{esc(contract)}</b>, expression rows only. Columns a count matrix "
                        f"cannot fill (always empty): {esc(', '.join(data['fields_not_filled']))}.", body)]
    if data["warnings"]:
        story.append(Paragraph("Warnings: " + esc("; ".join(data["warnings"])) + ".", body))
    rows = [["File", "sha256"]] + [[p.name, hashlib.sha256(p.read_bytes()).hexdigest()]
                                   for p in sorted(output_dir.iterdir()) if p.is_file()]
    story += [Spacer(1, 3), table(rows, [30, 140], mono_cols=(0, 1)), Spacer(1, 8),
              KeepTogether([Paragraph(f"<b>Disclaimer.</b> {esc(note)}", body)])]

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawString(15 * mm, 9 * mm, f"{skill} {version} - synthetic demo, not a real patient - research use only")
        canvas.drawRightString(195 * mm, 9 * mm, f"page {doc.page}")
        canvas.restoreState()

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(pdf_path), pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm,
                      bottomMargin=16 * mm, title=f"RNA expression outliers, sample report {version}", invariant=1,
                      author=f"ClawBio {skill} {version}").build(story, onFirstPage=footer, onLaterPages=footer)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", required=True, type=Path, help="folder for demo-output/ and the PDF")
    args = ap.parse_args(argv)
    out = args.output.resolve()
    with tempfile.TemporaryDirectory(prefix="reo_sample_") as tmp:
        texts = run_demo(Path(tmp) / "work")
    target = out / OUTPUT_FOLDER
    if target.exists():
        shutil.rmtree(target)
    for name, text in texts.items():
        (target / name).parent.mkdir(parents=True, exist_ok=True)
        (target / name).write_text(text, encoding="utf-8")
    version = json.loads(texts["result.json"])["version"]
    pdf = out / f"sample-report-v{version}.pdf"
    render(target, pdf)
    print(f"wrote {target} and {pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
