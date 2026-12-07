"""Build the sample case and its printable report that each release of synthetic-case-builder ships.

Usage (from the repository root):
    uv run --extra synthetic-case-builder python skills/synthetic-case-builder/docs/sample-report/make_sample_report.py \
        --output skills/synthetic-case-builder/docs/sample-report

It runs the skill on sample_plan.json (bundled synthetic demo files only), copies the case folder to
<output>/SAMPLE-ARHOM/ and renders <output>/sample-case-report-v<version>.pdf. Part 1 of the report is
what a tool under test receives; part 2, on its own page, is the answer key (truth.json). Every value
printed is read from the case files. The PDF is rendered in reportlab's invariant mode, so the same
case and the same reportlab version give the same bytes.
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

HERE = Path(__file__).resolve().parent
SKILL_DIR = HERE.parents[1]
BUILDER = SKILL_DIR / "synthetic_case_builder.py"
PLAN = HERE / "sample_plan.json"
CASE_ID = "SAMPLE-ARHOM"
REPORTLAB_VERSION = "5.1.0"
DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")
# PED columns 5 and 6, as the PLINK/PED format defines them
SEX = {"1": "male", "2": "female", "0": "unknown"}
STATUS = {"1": "unaffected", "2": "affected", "0": "unknown", "-9": "unknown"}


def read_plan() -> dict:
    return json.loads(PLAN.read_text())


def build_case(work_dir: Path) -> Path:
    """Run the skill on the sample plan into work_dir and return the case folder."""
    subprocess.run([sys.executable, str(BUILDER), "--input", str(PLAN), "--output", str(work_dir)],
                   check=True, capture_output=True, text=True)
    return work_dir / "cases" / CASE_ID


def _tsv(path: Path) -> list[dict]:
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


def family_rows(ped_text: str, proband_id: str) -> list[list[str]]:
    """One row per person: role, sample ID, sex, status. Roles come from the proband's PED parent
    columns, never from the sample names. Order: proband, father, mother, then anyone else."""
    people = {}
    for line in ped_text.splitlines():
        if line.strip():
            f = line.split("\t")
            people[f[1]] = f
    prob = people[proband_id]
    roles = {proband_id: "proband"}
    if prob[2] != "0":
        roles[prob[2]] = "father"
    if prob[3] != "0":
        roles[prob[3]] = "mother"
    order = [proband_id] + [s for s in (prob[2], prob[3]) if s in people] + [s for s in people if s not in roles]
    return [[roles.get(s, "relative"), s, SEX.get(people[s][4], people[s][4]), STATUS.get(people[s][5], people[s][5])]
            for s in order]


def render(case_dir: Path, pdf_path: Path) -> None:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=17, spaceAfter=4)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=13, spaceBefore=10, spaceAfter=4)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
    cell = ParagraphStyle("C", parent=body, fontSize=7.5, leading=9)
    mono = ParagraphStyle("M", parent=cell, fontName="Courier", fontSize=7, leading=8.5)
    banner = ParagraphStyle("Ban", parent=body, textColor=colors.HexColor("#8a1c1c"), fontSize=9.5, leading=12.5)

    def esc(x) -> str:
        return ("" if x is None else str(x)).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def table(rows, widths, mono_cols=()):
        data = [[Paragraph(f"<b>{esc(c)}</b>", cell) for c in rows[0]]]
        data += [[Paragraph(esc(c), mono if j in mono_cols else cell) for j, c in enumerate(r)] for r in rows[1:]]
        t = Table(data, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#b0b7c3")),
                               ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8ecf2")),
                               ("VALIGN", (0, 0), (-1, -1), "TOP"),
                               ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]))
        return t

    truth = json.loads((case_dir / "truth.json").read_text())
    pp = json.loads((case_dir / "phenopacket.json").read_text())
    qc = json.loads((case_dir / "qc.json").read_text())
    vc = json.loads((case_dir / "variant_calls.json").read_text())
    terms = _tsv(case_dir / "hpo_terms.tsv")
    mr = _tsv(case_dir / "must_review.tsv")
    vcf_lines = (case_dir / "calls.snv_indel.vcf").read_text().splitlines()
    header = next(l for l in vcf_lines if l.startswith("#CHROM")).split("\t")
    records = [l.split("\t") for l in vcf_lines if l and not l.startswith("#")]
    samples = header[9:]
    cid = truth["case_id"]
    prod = truth["producer"]
    vcf_widths = [16, 17, 10, 10, 12, 14] + [33] * len(samples)
    vcf_mono = tuple(range(6 + len(samples)))

    story = [
        Paragraph(f"Synthetic test case {esc(cid)}", h1),
        Paragraph(f"Sample report of <b>{esc(prod['skill'])} {esc(prod['version'])}</b>: seed {esc(truth['seed'])}, "
                  f"genome build {esc(truth['genome_build'])}. Made by "
                  f"<font face='Courier'>docs/sample-report/make_sample_report.py</font> from "
                  f"<font face='Courier'>sample_plan.json</font>; the case files are beside this report.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic data.</b> This family does not exist. The gene, identifiers and variant position are "
                  "reserved test values, there are no sequencing reads, and nothing here is a diagnosis. "
                  "Part 2 holds the answer: remove it before giving this report to a tool or person under test.", banner),
        Paragraph("Part 1. What a tool under test receives", h2),
    ]

    fam = family_rows((case_dir / "family.ped").read_text(), vc["proband_id"])
    story += [Paragraph(f"<b>Family</b> (family.ped): {len(fam)} people. Sample IDs are the VCF column names; "
                        "roles follow the proband's father and mother columns in the PED.", body),
              table([["Role", "Sample ID", "Sex", "Status"]] + fam, [30, 35, 25, 30], mono_cols=(1,)), Spacer(1, 6)]

    subj = pp["subject"]
    hpo_rel = next((r.get("version") for r in pp["metaData"].get("resources", []) if r.get("id") == "hp"), None)
    story.append(Paragraph(f"<b>Phenotype of the proband</b> (phenopacket.json, hpo_terms.tsv), "
                           f"HPO release {esc(hpo_rel)}. Sex in the phenopacket: {esc(subj.get('sex', 'not stated')).lower()}.", body))
    story.append(table([["HPO ID", "Label", "Status"]] + [[t["hpo_id"], t["hpo_label"], t["status"]] for t in terms],
                       [30, 90, 30], mono_cols=(0,)))
    if not any(t["status"] == "excluded" for t in terms):
        story.append(Paragraph("No phenotype is recorded as absent.", cell))
    story.append(Spacer(1, 6))

    f0 = vc["files"][0]
    contigs = sorted({r[0] for r in records}, key=lambda c: (0, int(c[3:])) if c[3:].isdigit() else (1, c))
    story.append(Paragraph(
        f"<b>Variant calls</b> ({esc(f0['path'])}): {len(records)} records on {', '.join(map(esc, contigs))}; "
        f"selection '{esc(f0['selection'])}', callers {esc(', '.join(f0['callers']))}, "
        f"reference {esc(vc['reference']['name'])}. Each sample column shows genotype, depth and REF,ALT read counts.", body))
    rows = [["CHROM", "POS", "REF", "ALT", "QUAL", "FILTER"] + samples]
    for r in records:
        keys = r[8].split(":")
        cells = []
        for s in r[9:]:
            v = dict(zip(keys, s.split(":")))
            cells.append(f"{v.get('GT', '')}  DP {v.get('DP', '.')}  AD {v.get('AD', '.')}")
        rows.append([r[0], r[1], r[3], r[4], r[5], r[6]] + cells)
    story += [table(rows, vcf_widths, mono_cols=vcf_mono), Spacer(1, 6)]

    story.append(Paragraph(f"<b>Quality control</b> (qc.json): overall status <b>{esc(qc['overall_status'])}</b>.", body))
    rows = [["Check", "Samples", "Status", "Value", "Expected"]]
    rows += [[c["check"], ", ".join(c["sample_ids"]), c["status"], c["value"], c["expected"] if c["expected"] is not None else "-"]
             for c in qc["checks"]]
    story.append(table(rows, [28, 50, 18, 25, 25], mono_cols=(1,)))
    story += [Paragraph(esc(d), cell) for d in sorted({c.get("detail", "") for c in qc["checks"]} - {""})]
    story.append(Spacer(1, 6))

    story.append(Paragraph("<b>Calls a reviewer must see</b> (must_review.tsv)", body))
    story.append(table([["Sample ID", "Role", "Call type", "Status"]] +
                       [[r["sample_id"], r["sample_role"], r["call_type"], r["status"]] for r in mr],
                       [30, 25, 45, 30], mono_cols=(0,)))
    story += [Paragraph(esc(d), cell) for d in sorted({r.get("detail", "") for r in mr} - {""})]

    story += [PageBreak(), Paragraph("Part 2. Answer key (truth.json)", h2),
              Paragraph("Keep this page away from any tool or person being tested.", banner), Spacer(1, 4)]
    rows = [["Field", "Value"],
            ["Planted", "yes" if truth["planted"] else "no (negative case)"],
            ["Gene", f"{truth['gene_symbol']} ({truth['gene_id']})"],
            ["Mode of inheritance", truth["moi"]],
            ["Observed terms", "; ".join(f"{t['id']} {t['label']}" for t in truth["hpo_terms"]["observed"])],
            ["Excluded terms", "; ".join(f"{t['id']} {t['label']}" for t in truth["hpo_terms"]["excluded"]) or "none"],
            ["RNA signal", truth["rna_signal"] if truth["rna_signal"] is not None else "none planted"]]
    story += [table(rows, [45, 125]), Spacer(1, 6)]

    rows = [["Variant key", "Genotypes", "ClinVar"]]
    rows += [[v["variant_key"], ", ".join(f"{k} {g}" for k, g in v["genotypes"].items()), v["clinvar"]["status"]]
             for v in truth["variants"]]
    story += [Paragraph("<b>Planted variant(s)</b>", body), table(rows, [40, 90, 40], mono_cols=(0, 1)), Spacer(1, 4)]

    keyset = {v["variant_key"] for v in truth["variants"]}
    rows = [[header[0].lstrip("#"), header[1]] + header[3:7] + samples]
    rows += [r[:2] + r[3:7] + r[9:] for r in records if f"{r[0].removeprefix('chr')}-{r[1]}-{r[3]}-{r[4]}" in keyset]
    story += [Paragraph("<b>The same record(s) read back from calls.snv_indel.vcf</b>", body),
              table(rows, vcf_widths, mono_cols=vcf_mono), Spacer(1, 6)]

    src = truth["source"]
    rows = [["Field", "Value"], ["Phenopacket used", src.get("phenopacket_id")], ["Template VCF", src.get("template_vcf")],
            ["Source paper", src.get("source_paper") or "none (synthetic)"],
            ["Gene's first disease report", src.get("gene_first_disease_report") or "not recorded"],
            ["Note", src.get("note")]]
    story += [Paragraph("<b>Source</b>", body), table(rows, [45, 125]), Spacer(1, 8)]

    rows = [["File", "sha256"]] + [[p.name, hashlib.sha256(p.read_bytes()).hexdigest()]
                                   for p in sorted(case_dir.iterdir()) if p.is_file()]
    story += [Paragraph("<b>Files of the case</b>", body), table(rows, [40, 130], mono_cols=(0, 1)),
              Spacer(1, 8), Paragraph(DISCLAIMER, cell)]

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawString(15 * mm, 9 * mm, f"Synthetic test case {cid} - not a real patient - {DISCLAIMER[:70]}...")
        canvas.drawRightString(195 * mm, 9 * mm, f"page {doc.page}")
        canvas.restoreState()

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(pdf_path), pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm,
                      bottomMargin=16 * mm, title=f"Synthetic test case {cid}", invariant=1,
                      author=f"ClawBio {prod['skill']} {prod['version']}").build(story, onFirstPage=footer, onLaterPages=footer)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", required=True, type=Path, help="folder for the case folder and the PDF")
    args = ap.parse_args(argv)
    out = args.output.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        built = build_case(Path(tmp) / "build")
        version = json.loads((built / "truth.json").read_text())["producer"]["version"]
        target = out / CASE_ID
        if target.exists():
            shutil.rmtree(target)
        shutil.copytree(built, target)
    pdf = out / f"sample-case-report-v{version}.pdf"
    render(target, pdf)
    print(f"wrote {target} and {pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
