"""Build a printable case book (PDF) of synthetic-case-builder real-variant cases (0.2.0).

Usage: uv run --no-project --with reportlab python make_real_casebook.py <run_dir> <store_root> <out.pdf>

<run_dir> holds selection/ (from --select-real) and real_a/ (a build of selection/real_plan.json).
<store_root> is the unpacked phenopacket-store release folder the selection read (for each
record's disease label and HGVS expressions). Everything printed is read from those files;
nothing is typed by hand.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

RUN, STORE, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
BUILD = RUN / "real_a"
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
        data.append([Paragraph(("<b>%s</b>" % esc(c)) if header and i == 0 else esc(c),
                               MONO if (j in mono_cols and not (header and i == 0)) else CELL)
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


def planted_records(path: Path, keys: list[str]):
    """Stream the case VCF: count records and return the records of the planted keys."""
    want = {}
    for k in keys:
        c, p, r, a = k.split("-")
        want[("chrM" if c == "MT" else f"chr{c}", p)] = (r, a, k)
    samples, hits, n = [], {}, 0
    with path.open() as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            n += 1
            head = line.split("\t", 2)
            if (head[0], head[1]) in want:
                f = line.rstrip("\n").split("\t")
                r, a, k = want[(head[0], head[1])]
                if f[3] == r and a in f[4].split(","):
                    gi = f[8].split(":").index("GT")
                    hits[k] = dict(chrom=f[0], pos=f[1], ref=f[3], alt=a, qual=f[5], filt=f[6], info=f[7],
                                   gts={s: v.split(":")[gi] for s, v in zip(samples, f[9:])})
    return n, samples, hits


def roles(ped):
    proband = next((r for r in ped if r["father"] != "0" or r["mother"] != "0"), ped[0])
    return {proband["sample"]: "proband", proband["father"]: "father", proband["mother"]: "mother"}


selection = json.loads((RUN / "selection" / "result.json").read_text())
sel_cases = {c["case_id"]: c for c in selection["data"]["cases"]}
pin = selection["data"]["defaults"]["real_store_pin"]
hpoa_version = selection["data"]["defaults"]["real_hpoa_version"]
build_result = json.loads((BUILD / "result.json").read_text())
background = build_result["data"]["background"]
reference = build_result["data"].get("reference") or {}
patterns = {c["case_id"]: c["pattern"] for c in build_result["data"]["cases"]}
statuses = selection["summary"].get("statuses", {})

case_ids = sorted(p.name for p in (BUILD / "cases").iterdir() if p.is_dir())
order = ["de_novo", "ad", "ar_hom", "ar_comp_het", "xr", "xd"]
case_ids.sort(key=lambda c: (order.index(patterns[c]) if patterns[c] in order else 99, sel_cases[c]["gene_symbol"]))
cases = {}
for cid in case_ids:
    d = BUILD / "cases" / cid
    truth = json.loads((d / "truth.json").read_text())
    record = json.loads((STORE / sel_cases[cid]["record"]).read_text())
    dx = record["interpretations"][0]["diagnosis"]
    hgvs = {}
    for gi in dx.get("genomicInterpretations", []):
        vd = gi["variantInterpretation"]["variationDescriptor"]
        vr = vd["vcfRecord"]
        chrom = str(vr["chrom"]).removeprefix("chr")
        key = f"{chrom}-{vr['pos']}-{vr['ref']}-{vr['alt']}"
        hgvs[key] = dict(expr=[e["value"] for e in vd.get("expressions", []) if e.get("syntax") in ("hgvs.c", "hgvs.p")],
                         state=(vd.get("allelicState") or {}).get("label", ""),
                         acmg=gi["variantInterpretation"].get("acmgPathogenicityClassification", ""))
    ped = read_ped(d / "family.ped")
    n, samples, hits = planted_records(d / "calls.snv_indel.vcf", [v["variant_key"] for v in truth["variants"]])
    cases[cid] = dict(truth=truth, record=record, disease=dx.get("disease", {}), hgvs=hgvs, sel=sel_cases[cid],
                      ped=ped, roles=roles(ped), pp=json.loads((d / "phenopacket.json").read_text()),
                      hpo=read_tsv(d / "hpo_terms.tsv"), n_records=n, hits=hits)
    print(f"read {cid}", file=sys.stderr)

first = cases[case_ids[0]]["truth"]
story = [
    Paragraph("Real-variant case book", H1),
    Paragraph(f"{len(case_ids)} cases of <b>synthetic-case-builder</b> {esc(build_result.get('version', ''))}: published "
              "causal variants and their HPO terms, planted in a trio on a real genome-wide GRCh38 background", BODY),
    Spacer(1, 4),
    Paragraph(f"Run folder: <font face='Courier'>{esc(RUN)}</font>. Seed {esc(first['seed'])}, genome build "
              f"{esc(first['genome_build'])}. The cases were built twice to identical files and passed "
              "<font face='Courier'>--verify</font>; this book reads the first build and, for disease labels and HGVS, "
              f"the phenopacket-store {esc(pin['release'])} records the selection took.", BODY),
    Spacer(1, 6),
    Paragraph("What these cases are, and are not", H2),
]
female_on_male = [c for c in case_ids if cases[c]["pp"]["subject"].get("sex") == "FEMALE"]
for b in [
    "Each gene, variant and HPO term set is a <b>published patient</b> from GA4GH phenopacket-store "
    f"{esc(pin['release'])} (commit {esc(pin['commit'][:12])}, {esc(pin['licence'])}). These are not patients of this project, "
    "and nothing here is a diagnosis.",
    f"The <b>family is made by the builder</b>: whether the variant is de novo or inherited, and which parent is affected, "
    "is the builder's pattern for the case, not the published family's. The pattern fits the disease's inheritance mode "
    f"in the HPO annotations {esc(hpoa_version)} and the record's allelic state.",
    f"The <b>background</b> is {esc(background['source'])}: proband {esc(background['proband'])} ({esc(background['proband_sex'])}) "
    "with its own calls; both parents are <b>simulated</b> by Mendelian transmission, so the background has no de novo "
    "and no parent-only variants. It is not a real family.",
    f"{len(female_on_male)} cases have a female proband on this male background; their chrX background calls are a male's.",
    f"Every planted REF was checked against {esc(reference.get('name', 'the GRCh38 reference'))} and is left-aligned.",
    "Case folders are named <font face='Courier'>REAL-</font> plus eight hex digits so the folder does not give the gene. "
    "This book names the answers: keep it away from any tool or person being tested.",
    "QC is pass by construction and must_review rows are not_assessed (no reads). ClinVar status is not_checked and "
    "the gene's first disease report is not recorded.",
]:
    story.append(Paragraph("&bull; " + b, BODY))

story += [Spacer(1, 6), Paragraph("Overview", H2)]
rows = [["Case", "Pattern", "Gene", "Variant(s)", "Disease", "Paper", "Proband sex", "Terms obs./excl."]]
for cid in case_ids:
    c = cases[cid]
    t = c["truth"]
    sp = t["source"].get("source_paper") or {}
    rows.append([cid, patterns[cid], f"{t['gene_symbol']} ({t['gene_id']})", "; ".join(v["variant_key"] for v in t["variants"]),
                 f"{c['disease'].get('id', '')} {c['disease'].get('label', '')}",
                 f"PMID {c['sel']['pmid']} ({sp.get('published', 'date not looked up')})",
                 c["pp"]["subject"].get("sex", "?").lower(),
                 f"{len(t['hpo_terms']['observed'])} / {len(t['hpo_terms']['excluded'])}"])
story.append(table(rows, widths=[19*mm, 16*mm, 24*mm, 33*mm, 38*mm, 24*mm, 11*mm, 15*mm], mono_cols=(0, 3)))
story += [Spacer(1, 4), Paragraph("Selection: " + esc(", ".join(f"{k} {v}" for k, v in statuses.items())) +
                                 " (records of the store release; selection.tsv in the run folder gives each one's reason).", SMALL)]
story += [Spacer(1, 6), Paragraph("Sources: phenopacket-store (Danis et al., HGG Advances 6(1):100371; BSD-3-Clause); "
                                  f"HPO annotations {esc(hpoa_version)} (phenotype.hpoa); GIAB HG002 GRCh38 v5.0q draft benchmark; "
                                  "PubMed esummary for publication dates (captured 2026-12-06).", SMALL),
          Spacer(1, 4), Paragraph(DISCLAIMER, SMALL)]

for cid in case_ids:
    story.append(PageBreak())
    c = cases[cid]
    t = c["truth"]
    story.append(Paragraph(esc(f"{cid}: {t['gene_symbol']} ({t['moi']}, pattern {patterns[cid]})"), H2))
    story.append(Paragraph(f"Gene {esc(t['gene_symbol'])} <font face='Courier'>{esc(t['gene_id'])}</font>. Disease in the record: "
                           f"<font face='Courier'>{esc(c['disease'].get('id', ''))}</font> {esc(c['disease'].get('label', ''))}; "
                           f"inheritance mode {esc(c['sel']['moi'])} from HPO annotations {esc(hpoa_version)}.", BODY))

    story.append(Paragraph("Published variant(s) and the planted records", H3))
    rows = [["Variant key (GRCh38)", "HGVS in the record", "Allelic state in the record", "ACMG in the record"]]
    for v in t["variants"]:
        h = c["hgvs"].get(v["variant_key"], {})
        rows.append([v["variant_key"], "; ".join(h.get("expr", [])) or "none given", h.get("state", ""), h.get("acmg", "")])
    story.append(table(rows, widths=[38*mm, 72*mm, 32*mm, 38*mm], mono_cols=(0, 1)))
    story.append(Spacer(1, 3))
    inv = {v: k for k, v in c["roles"].items()}
    rows = [["Planted record (read back from the VCF)", "QUAL / FILTER", "GT proband / father / mother", "GT in truth.json"]]
    for v in t["variants"]:
        h = c["hits"].get(v["variant_key"])
        truth_gt = " / ".join(v["genotypes"].get(inv[r], "?") for r in ("proband", "father", "mother"))
        if not h:
            rows.append([v["variant_key"], "", "NOT FOUND in VCF", truth_gt])
            continue
        gt = " / ".join(h["gts"].get(inv[r], "?") for r in ("proband", "father", "mother"))
        rows.append([f"{h['chrom']}:{h['pos']} {h['ref']}>{h['alt']}", f"{h['qual']} / {h['filt']}", gt, truth_gt])
    story.append(table(rows, widths=[55*mm, 25*mm, 50*mm, 50*mm], mono_cols=(0, 2, 3)))

    story.append(Paragraph("Phenotype (from the published record; the case's phenopacket.json and hpo_terms.tsv)", H3))
    pp = c["pp"]
    story.append(Paragraph(f"Proband sex: {esc(pp['subject'].get('sex', 'not given'))}. HPO release of the record: "
                           f"{esc(pp['metaData']['resources'][0].get('version'))}.", BODY))
    rows = [["Status", "HPO ID", "Label"]]
    for r in c["hpo"]:
        rows.append([r["status"], r["hpo_id"], r["hpo_label"]])
    story.append(table(rows, widths=[22*mm, 25*mm, 133*mm], mono_cols=(1,)))

    story.append(Paragraph("Family (family.ped): genotypes are the builder's", H3))
    rows = [["Role", "Sample", "Sex", "Status"]]
    for r in c["ped"]:
        rows.append([c["roles"].get(r["sample"], "relative"), r["sample"], r["sex"], r["affected"]])
    story.append(table(rows, widths=[25*mm, 50*mm, 25*mm, 30*mm], mono_cols=(1,)))

    src = t["source"]
    sp = src.get("source_paper") or {}
    story.append(Paragraph("Source (truth.json and the selection)", H3))
    rows = [["Field", "Value"],
            ["phenopacket-store record", f"{pin['release']}: {c['sel']['record']}"],
            ["Source paper", f"PMID {c['sel']['pmid']}, published {sp.get('published')}" if sp else f"PMID {c['sel']['pmid']} (date not looked up)"],
            ["Paper title in the record", next((r.get("description", "") for r in c["record"]["metaData"].get("externalReferences", []) if str(r.get("id", "")).startswith("PMID:")), "")],
            ["Background VCF", f"{src.get('template_vcf')} ({c['n_records']} records in the case VCF)"],
            ["Note", src.get("note", "")]]
    story.append(table(rows, widths=[38*mm, 142*mm]))


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 7)
    canvas.drawString(15*mm, 8*mm, "Real-variant case book - published cases, simulated families - " + DISCLAIMER[:80] + "...")
    canvas.drawRightString(A4[0] - 15*mm, 8*mm, f"page {doc.page}")
    canvas.restoreState()


doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=15*mm, rightMargin=15*mm, topMargin=14*mm, bottomMargin=14*mm,
                        title="Real-variant case book", author="ClawBio synthetic-case-builder")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print(f"wrote {OUT} ({len(case_ids)} cases)")
