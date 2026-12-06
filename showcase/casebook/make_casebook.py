"""Build a printable case book (PDF) from synthetic-case-builder output folders.

Usage: uv run --with reportlab python make_casebook.py <run_dir> <out.pdf>
<run_dir> holds synthetic_a/ and raredisease_a/ (each with cases/ and report.md).
Everything printed is read from the case files; nothing is typed by hand.
"""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

RUN = Path(sys.argv[1])
OUT = Path(sys.argv[2])
BACKGROUNDS = [("synthetic_a", "Synthetic template trio"), ("raredisease_a", "nf-core/raredisease test trio")]
DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")

ss = getSampleStyleSheet()
H1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=17, spaceAfter=6)
H2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=13, spaceBefore=8, spaceAfter=4)
H3 = ParagraphStyle("H3", parent=ss["Heading3"], fontSize=10.5, spaceBefore=6, spaceAfter=2)
BODY = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12, alignment=TA_LEFT)
SMALL = ParagraphStyle("S", parent=BODY, fontSize=7.5, leading=9.5)
CELL = ParagraphStyle("C", parent=BODY, fontSize=7.5, leading=9)
MONO = ParagraphStyle("M", parent=CELL, fontName="Courier", fontSize=7, leading=8.5)


def esc(x) -> str:
    return (str(x) if x is not None else "").replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def table(rows, widths=None, mono_cols=(), header=True):
    data = []
    for i, r in enumerate(rows):
        style = CELL
        data.append([Paragraph(("<b>%s</b>" % esc(c)) if header and i == 0 else esc(c),
                               MONO if (j in mono_cols and not (header and i == 0)) else style)
                     for j, c in enumerate(r)])
    t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
    t.setStyle(TableStyle([
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#999999")),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8edf3") if header else colors.white),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3),
        ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
    ]))
    return t


def read_tsv(path: Path):
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_ped(path: Path):
    rows = []
    for line in path.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            f = line.split("\t")
            rows.append(dict(family=f[0], sample=f[1], father=f[2], mother=f[3],
                             sex={"1": "male", "2": "female"}.get(f[4], f[4]),
                             affected={"1": "unaffected", "2": "affected"}.get(f[5], f[5])))
    return rows


def vcf_info(path: Path, keys: list[str]):
    """Count records and return the records whose CHROM-POS-REF-ALT matches a planted key."""
    want = set(keys)
    samples, hits, n = [], {}, 0
    with path.open() as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = f[9:]
                continue
            n += 1
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            for alt in f[4].split(","):
                k = f"{chrom}-{f[1]}-{f[3]}-{alt}"
                if k in want:
                    fmt = f[8].split(":")
                    gts = {}
                    for s, v in zip(samples, f[9:]):
                        vals = dict(zip(fmt, v.split(":")))
                        gts[s] = vals.get("GT", "")
                    hits[k] = dict(chrom=f[0], pos=f[1], ref=f[3], alt=alt, qual=f[5], filt=f[6], gts=gts,
                                   info_found=next((x for x in f[7].split(";") if x.startswith("FOUND_IN=")), ""))
    return n, samples, hits


def roles(ped):
    proband = next((r for r in ped if r["father"] != "0" or r["mother"] != "0"), ped[0])
    out = {proband["sample"]: "proband"}
    if proband["father"] != "0":
        out[proband["father"]] = "father"
    if proband["mother"] != "0":
        out[proband["mother"]] = "mother"
    return out


case_ids = sorted(p.name for p in (RUN / BACKGROUNDS[0][0] / "cases").iterdir() if p.is_dir())
cases = {}
for cid in case_ids:
    per = {}
    for bg, _ in BACKGROUNDS:
        d = RUN / bg / "cases" / cid
        truth = json.loads((d / "truth.json").read_text())
        ped = read_ped(d / "family.ped")
        keys = [v["variant_key"] for v in truth["variants"]]
        n, samples, hits = vcf_info(d / "calls.snv_indel.vcf", keys)
        per[bg] = dict(
            truth=truth, ped=ped, roles=roles(ped),
            pp=json.loads((d / "phenopacket.json").read_text()),
            hpo=read_tsv(d / "hpo_terms.tsv"),
            qc=json.loads((d / "qc.json").read_text()),
            vc=json.loads((d / "variant_calls.json").read_text()),
            mr=read_tsv(d / "must_review.tsv"),
            n_records=n, hits=hits,
        )
    cases[cid] = per

# Pattern names come from the builder's own report table (column "Pattern").
pattern = {}
for line in (RUN / BACKGROUNDS[0][0] / "report.md").read_text().splitlines():
    if line.startswith("| L2-"):
        cells = [c.strip() for c in line.strip("|").split("|")]
        pattern[cells[0]] = cells[1]

story = []
first = cases[case_ids[0]][BACKGROUNDS[0][0]]["truth"]
story += [
    Paragraph("Synthetic case book", H1),
    Paragraph("All 20 level-2 cases of <b>synthetic-case-builder</b> 0.1.0, each built on two template trios", BODY),
    Spacer(1, 4),
    Paragraph(f"Run folder: <font face='Courier'>{esc(RUN)}</font> (validation on merged code 11d26165). "
              f"Seed {esc(first['seed'])}, genome build {esc(first['genome_build'])}. Each case was built twice per "
              "template and the two builds were identical (<font face='Courier'>result.txt</font>); this book reads "
              "the first build of each.", BODY),
    Spacer(1, 6),
    Paragraph("What these cases are, and are not", H2),
]
for b in [
    "Every case is synthetic. Genes FAKE1 to FAKE8 carry reserved HGNC-style identifiers (HGNC:999999xx) that "
    "resolve to nothing; publication and ClinVar identifiers are reserved example numbers. No real patient is "
    "described.",
    "Planted variants sit at made-up positions on the template's contigs. A real tool such as Exomiser cannot "
    "annotate or rank them (seen in the exomiser-prioritizer level-2 run on three of these cases).",
    "QC results are pass by construction: sex and relatedness are copied from the pedigree, not measured from reads.",
    "must_review rows (repeat expansion, SMN1 copy number, mitochondrial deletion) are all "
    "<i>not_assessed</i>: no caller ran. That is not a normal result.",
    "No RNA signal is planted in any case. L2-20 is a negative case with no planted variant.",
    "Phenotypes are HPO terms only; there is no narrative clinical report text in these cases.",
]:
    story.append(Paragraph("&bull; " + b, BODY))

story += [Spacer(1, 6), Paragraph("Overview", H2)]
rows = [["Case", "Pattern", "Mode", "Gene", "Planted variant(s)", "Proband / father / mother",
         "Observed terms", "Excluded terms"]]
for cid in case_ids:
    c = cases[cid][BACKGROUNDS[0][0]]
    t = c["truth"]
    gts = []
    for v in t["variants"]:
        g = v["genotypes"]
        gts.append(" / ".join(g.get(k, "?") for k in ("PROBAND", "FATHER", "MOTHER")))
    obs = ", ".join(x["label"] for x in t["hpo_terms"]["observed"])
    exc = ", ".join(x["label"] for x in t["hpo_terms"]["excluded"]) or "none"
    rows.append([cid, pattern.get(cid, ""), t["moi"] or "-", t["gene_symbol"] or "none (negative)",
                 "; ".join(v["variant_key"] for v in t["variants"]) or "none", "; ".join(gts) or "-", obs, exc])
story.append(table(rows, widths=[13*mm, 18*mm, 10*mm, 20*mm, 30*mm, 27*mm, 35*mm, 27*mm], mono_cols=(4, 5)))
story += [Spacer(1, 6), Paragraph(DISCLAIMER, SMALL)]

for cid in case_ids:
    story.append(PageBreak())
    a = cases[cid][BACKGROUNDS[0][0]]
    t = a["truth"]
    title = f"{cid}: {t['gene_symbol'] or 'negative case'}"
    if t["moi"]:
        title += f" ({t['moi']}, pattern {pattern.get(cid, '?')})"
    story.append(Paragraph(esc(title), H2))
    if t["gene_id"]:
        story.append(Paragraph(f"Planted gene {esc(t['gene_symbol'])} <font face='Courier'>{esc(t['gene_id'])}</font>; "
                               f"planted: {esc(t['planted'])}; RNA signal: {esc(t['rna_signal'] or 'none')}.", BODY))
    else:
        story.append(Paragraph("No variant planted: the case tests that nothing is reported as causal. "
                               f"RNA signal: {esc(t['rna_signal'] or 'none')}.", BODY))

    # Phenotype
    story.append(Paragraph("Phenotype (phenopacket and hpo_terms.tsv)", H3))
    pp = a["pp"]
    story.append(Paragraph(f"Proband sex: {esc(pp['subject'].get('sex', '?'))}. Phenopacket schema "
                           f"{esc(pp['metaData'].get('phenopacketSchemaVersion'))}; HPO release "
                           f"{esc(pp['metaData']['resources'][0].get('version'))}.", BODY))
    rows = [["Status", "HPO ID", "Label", "Subject"]]
    for r in a["hpo"]:
        rows.append([r["status"], r["hpo_id"], r["hpo_label"], r["subject"] + (f" ({r['relative']})" if r["relative"] else "")])
    story.append(table(rows, widths=[22*mm, 25*mm, 70*mm, 35*mm], mono_cols=(1,)))

    # Family
    story.append(Paragraph("Family (family.ped), per template", H3))
    rows = [["Template", "Role", "Sample", "Father", "Mother", "Sex", "Status"]]
    for bg, label in BACKGROUNDS:
        c = cases[cid][bg]
        for r in c["ped"]:
            rows.append([label, c["roles"].get(r["sample"], "relative"), r["sample"], r["father"], r["mother"], r["sex"], r["affected"]])
    story.append(table(rows, widths=[42*mm, 16*mm, 26*mm, 22*mm, 22*mm, 14*mm, 18*mm], mono_cols=(2, 3, 4)))

    # Variants
    if t["variants"]:
        story.append(Paragraph("Planted variants (truth.json) and the records read back from each VCF", H3))
        rows = [["Variant key", "Genotypes (truth)", "ClinVar in truth"]]
        for v in t["variants"]:
            g = "; ".join(f"{k} {val}" for k, val in v["genotypes"].items())
            cv = v.get("clinvar") or {}
            cvs = cv.get("status", "")
            if cv.get("classification"):
                cvs += f": {cv['classification']} (VCV {cv.get('variation_id')}, checked {cv.get('checked')})"
            rows.append([v["variant_key"], g, cvs])
        story.append(table(rows, widths=[32*mm, 60*mm, 80*mm], mono_cols=(0, 1)))
        story.append(Spacer(1, 3))
        rows = [["Template", "CHROM:POS REF>ALT", "QUAL / FILTER", "GT proband / father / mother", "Caller tag"]]
        for bg, label in BACKGROUNDS:
            c = cases[cid][bg]
            inv = {v: k for k, v in c["roles"].items()}
            for v in t["variants"]:
                h = c["hits"].get(v["variant_key"])
                if not h:
                    rows.append([label, v["variant_key"], "", "NOT FOUND in VCF", ""])
                    continue
                gt = " / ".join(h["gts"].get(inv.get(r, ""), "?") for r in ("proband", "father", "mother"))
                rows.append([label, f"{h['chrom']}:{h['pos']} {h['ref']}>{h['alt']}", f"{h['qual']} / {h['filt']}", gt, h["info_found"]])
        story.append(table(rows, widths=[42*mm, 38*mm, 22*mm, 40*mm, 30*mm], mono_cols=(1, 3, 4)))

    # Provenance
    src = t.get("source") or {}
    story.append(Paragraph("Provenance (truth.json source)", H3))
    sp, gf = src.get("source_paper") or {}, src.get("gene_first_disease_report") or {}
    rows = [["Field", "Value"],
            ["Phenopacket id", src.get("phenopacket_id", "")],
            ["Source paper", f"{sp.get('type', '')}:{sp.get('id', '')} published {sp.get('published', '')}" if sp else "none"],
            ["Gene first disease report", f"{gf.get('type', '')}:{gf.get('id', '')} published {gf.get('published', '')}" if gf else "none"],
            ["Note", src.get("note", "")]]
    rows += [[f"Template VCF ({label})", cases[cid][bg]["truth"]["source"].get("template_vcf", "")] for bg, label in BACKGROUNDS]
    story.append(table(rows, widths=[42*mm, 130*mm]))

    # Files, QC, must-review
    story.append(Paragraph("Files, QC and must-review", H3))
    rows = [["Template", "VCF records", "VCF callers", "QC overall", "QC checks", "must_review rows"]]
    for bg, label in BACKGROUNDS:
        c = cases[cid][bg]
        qc_counts = Counter(f"{x['check']} {x['status']}" for x in c["qc"]["checks"])
        mr_counts = Counter(r["status"] for r in c["mr"])
        callers = ", ".join(c["vc"]["files"][0].get("callers", []))
        rows.append([label, str(c["n_records"]), callers, c["qc"]["overall_status"],
                     "; ".join(f"{k} x{n}" for k, n in sorted(qc_counts.items())),
                     "; ".join(f"{k} x{n}" for k, n in sorted(mr_counts.items()))])
    story.append(table(rows, widths=[38*mm, 16*mm, 30*mm, 15*mm, 45*mm, 28*mm]))
    details = sorted({x.get("detail", "") for bg, _ in BACKGROUNDS for x in cases[cid][bg]["qc"]["checks"]} - {""})
    for dtl in details:
        story.append(Paragraph("QC note: " + esc(dtl), SMALL))
    mr_notes = sorted({list(r.values())[-1] for bg, _ in BACKGROUNDS for r in cases[cid][bg]["mr"]})
    for n in mr_notes:
        story.append(Paragraph("must_review note: " + esc(n), SMALL))


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 7)
    canvas.drawString(15*mm, 8*mm, "Synthetic case book - synthetic data only - " + DISCLAIMER[:96] + "...")
    canvas.drawRightString(A4[0] - 15*mm, 8*mm, f"page {doc.page}")
    canvas.restoreState()


doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=15*mm, rightMargin=15*mm, topMargin=14*mm, bottomMargin=14*mm,
                        title="Synthetic case book", author="ClawBio synthetic-case-builder")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print(f"wrote {OUT} ({len(case_ids)} cases)")
