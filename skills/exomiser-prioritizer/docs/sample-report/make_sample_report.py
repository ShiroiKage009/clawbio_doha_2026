"""Build the demo output and its printable report that each release of exomiser-prioritizer ships.

Usage (from the repository root):
    uv run --extra exomiser-prioritizer python skills/exomiser-prioritizer/docs/sample-report/make_sample_report.py \
        --output skills/exomiser-prioritizer/docs/sample-report

It runs the skill's --demo (it parses the bundled synthetic Exomiser 15.1.0 output; no Java, no
Exomiser data, no real data), writes the text outputs to <output>/demo_output/ masked as the demo
snapshot masks them (clawbio.common.demo_runner.mask: the output path and timestamps), and renders
<output>/sample-report-v<version>.pdf from those files. reproducibility/ is left out, as in the
snapshot. Every value printed is read from the committed files. The PDF is rendered in reportlab's
invariant mode, so the same files and the same reportlab version give the same bytes.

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
SCRIPT = SKILL_DIR / "exomiser_prioritizer.py"
DEMO_ARGS = ["--demo"]
OUTPUT_DIR = "demo_output"
REPORTLAB_VERSION = "5.1.0"
# The same selection as clawbio.common.demo_runner.demo_outputs: text files up to this size,
# outside reproducibility/, not logs.
MAX_BYTES = 50_000
LEFT_OUT_DIRS = {"reproducibility"}
LEFT_OUT_SUFFIXES = {".log"}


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
    lines = [l for l in path.read_text(encoding="utf-8").splitlines() if not l.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


def _list(cell: str) -> str:
    """A ;-separated contract list cell, one item per line, so that the items of one variant line up."""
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


def report_content(folder: Path) -> dict:
    """Everything the PDF prints, read from the demo output in folder; tables are lists of rows, header first."""
    result = json.loads((folder / "result.json").read_text(encoding="utf-8"))
    md = (folder / "report.md").read_text(encoding="utf-8").splitlines()
    base = _tsv(folder / "base_scores.tsv")
    cand = _tsv(folder / "candidates.tsv")
    summ, data = result["summary"], result["data"]
    rel, log, st = data["releases"], data["log"], data["settings"]
    ana = st["analysis"]
    onoff = {True: "on", False: "off"}

    sources = ", ".join(summ["hiphive_sources"]) + (" (default)" if summ["hiphive_default"] else " (not the default)")
    # inheritanceModes values are "the maximum minor allele frequency in percent (%)" (comment in
    # examples/test-analysis-exome.yml of exomiser-cli-15.1.0); no unit is given there for maxFrequency.
    settings = [["Setting", "Value"],
                ["Skill", f"{result['skill']} {result['version']}"],
                ["Mode", summ["mode"]],
                ["Case", ", ".join(sorted({r["case_id"] for r in base}))],
                ["Proband", f"{log['proband']} (sample {log['proband_index']} of {log['n_samples']} in the VCF)"],
                ["Exomiser version", rel["exomiser_version"]],
                ["Genome build", f"{rel['genome_build']} (Exomiser assembly {log['assembly']})"],
                ["Analysis mode", ana["analysisMode"]],
                ["Inheritance filter", onoff[log["inheritance_filter"]]],
                ["Inheritance modes (maximum minor allele frequency, %)", ", ".join(f"{k} {v}" for k, v in ana["inheritanceModes"].items())],
                ["OMIM prioritiser", onoff[log["omim_prioritiser"]]],
                ["hiPHIVE sources", sources],
                ["Frequency sources", ", ".join(ana["frequencySources"])],
                ["Frequency filter maxFrequency", str(ana["maxFrequency"])],
                ["Pathogenicity sources", ", ".join(ana["pathogenicitySources"])],
                ["Variant effects removed", ", ".join(ana["variantEffectFilterRemove"])],
                ["Keep non-pathogenic", str(ana["keepNonPathogenic"]).lower()],
                ["Analysed by Exomiser", f"{log['analysed_variants']} filtered variants in {log['analysed_genes']} genes"],
                ["Shortlist", f"first {st['shortlist_top_genes']} genes by best rank, ties kept"],
                ["TSV and JSON score tolerance", str(st["tsv_json_tolerance"])],
                ["Exomiser output read", ", ".join(data["exomiser_output"]["files"])]]

    clinvar_src = st["release_dates"]["clinvar"].get(log["assembly"], {}).get(rel["clinvar_data_release"], {})
    releases = [["Data", "Release", "Date", "Source of the date"],
                ["genome", rel["genome_data_release"], "not recorded", ""],
                ["ClinVar", rel["clinvar_data_release"], rel["clinvar_data_date"] or "", clinvar_src.get("source", "")],
                ["phenotype", rel["phenotype_data_release"], rel["phenotype_data_date"] or "", rel["phenotype_data_date_source"] or ""]]

    ranking = [["Rank", "Gene", "Gene ID", "Mode", "Combined", "Phenotype", "Variant", "p", "Human", "Mouse",
                "Fish", "PPI", "hiPHIVE", "OMIM"]]
    ranking += [[r["rank"], r["gene_symbol"], r["gene_id"], r["moi"], r["combined_score"], r["pheno_score"],
                 r["variant_score"], r["p_value"], r["human_pheno_score"], r["mouse_pheno_score"],
                 r["fish_pheno_score"], r["ppi_score"], r["hiphive_score"], r["omim_score"]] for r in base]
    diseases_variants = [["Rank", "Gene", "Mode", "Disease IDs", "Disease types", "Contributing variants",
                          "Exomiser ACMG", "ACMG evidence", "ClinVar", "Stars"]]
    diseases_variants += [[r["rank"], r["gene_symbol"], r["moi"], _list(r["disease_ids"]), _list(r["disease_types"]),
                           _list(r["variant_keys"]), _list(r["acmg_classification"]),
                           _list(r["acmg_evidence"]).replace(",", ", "), _list(r["clinvar_interpretation"]),
                           _list(r["clinvar_star_rating"])] for r in base]
    candidates = [["Gene", "Gene ID", "Mode", "Variant key", "Proband GT", "Consequence", "Transcript",
                   "HGVS c.", "HGVS p.", "rs ID", "SpliceAI"]]
    candidates += [[r["gene_symbol"], r["gene_id"], r["moi"], r["variant_key"], r["proband_genotype"],
                    r["consequence"], r["transcript_id"], r["hgvs_c"], r["hgvs_p"], r["rs_id"], r["spliceai_score"]]
                   for r in cand]

    rs_line = next(l for l in md if l.startswith("- RS_ID:"))
    disclaimer = next(l for l in md if l.startswith("> ")).removeprefix("> ")
    files = [["File", "sha256"]] + [[p.name, hashlib.sha256(p.read_bytes()).hexdigest()]
                                    for p in sorted(folder.iterdir()) if p.is_file()]
    return {"skill": result["skill"], "version": result["version"], "summary": summ, "settings": settings,
            "releases": releases, "ranking": ranking, "diseases_variants": diseases_variants,
            "candidates": candidates, "rs_id_line": rs_line.removeprefix("- "),
            "shortlist": _shortlist_line(md), "warnings": _section(md, "Warnings"),
            "known_limits": _section(md, "Known limits"), "files": files, "disclaimer": disclaimer}


def _shortlist_line(md: list[str]) -> str:
    start = md.index("## Shortlist") + 1
    return next(l for l in md[start:] if l.strip())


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
        Paragraph(f"Exomiser base ranking: sample report of {esc(c['skill'])} {esc(c['version'])}", h1),
        Paragraph(f"The skill's <font face='Courier'>--demo</font>: it parses the bundled synthetic Exomiser "
                  f"{esc(s['exomiser_version'])} output in <font face='Courier'>demo/exomiser_output/</font>. Made by "
                  f"<font face='Courier'>docs/sample-report/make_sample_report.py</font> from the files in "
                  f"<font face='Courier'>docs/sample-report/{OUTPUT_DIR}/</font>, which are beside this report.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic data.</b> The family does not exist. Genes FAKE1 to FAKE8 and their identifiers are "
                  "reserved test values that resolve to nothing, and nothing here is a diagnosis. Exomiser's ACMG "
                  "labels are its own and are not a classification.", banner),
        Paragraph("Run", h2),
        table(c["settings"], [62, 205]),
        Spacer(1, 3),
        Paragraph(f"<b>{esc(c['rs_id_line'])}</b>", body),
        PageBreak(),
        Paragraph(f"Ranking: base_scores.tsv ({s['n_base_rows']} gene and mode rows, {s['n_genes']} genes)", h2),
        Paragraph("Scores as base_scores.tsv holds them: unrounded, from Exomiser's JSON (genes.tsv rounds to four "
                  "decimals). Ranks are Exomiser's, with ties; a gene with two compatible modes takes two rows. "
                  "A score of 0 for a hiPHIVE source means no evidence only when the source was run.", body),
        Spacer(1, 3),
        table(c["ranking"], [11, 24, 30, 12, 24, 20, 20, 14, 20, 20, 20, 20, 20, 12], mono_cols=(2,)),
        Spacer(1, 6),
        Paragraph("<b>Diseases and contributing variants of each row</b> (one line per disease and per variant, in the order of the variants)", body),
        table(c["diseases_variants"], [9, 22, 10, 22, 25, 34, 39, 26, 71, 9], mono_cols=(3, 5)),
        PageBreak(),
        Paragraph(f"Shortlist: candidates.tsv ({s['n_candidate_rows']} rows, {s['n_shortlisted_genes']} genes)", h2),
        Paragraph(esc(c["shortlist"]) + " An empty SpliceAI cell means Exomiser gave no score (unknown), never 0. "
                  "An empty rs ID means no dbSNP identifier was given, not that none exists.", body),
        Spacer(1, 3),
        table(c["candidates"], [25, 30, 12, 38, 15, 33, 30, 22, 25, 18, 16], mono_cols=(1, 3, 6, 7, 8)),
        Paragraph("Warnings", h2),
    ]
    story += [Paragraph(esc(w), item) for w in c["warnings"]] or [Paragraph("None.", item)]
    story.append(Paragraph("Known limits", h2))
    story += [Paragraph(esc(k), item) for k in c["known_limits"]]
    story.append(KeepTogether([Paragraph("Data releases", h2), table(c["releases"], [22, 18, 22, 205]),
                               Paragraph("&lt;TIMESTAMP&gt; marks a time masked as the demo snapshot masks it.", cell)]))
    story += [Paragraph("Files of this report", h2), table(c["files"], [40, 130], mono_cols=(0, 1)),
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
