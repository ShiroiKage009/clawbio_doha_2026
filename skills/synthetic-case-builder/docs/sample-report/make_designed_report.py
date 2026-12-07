"""Printable report of the designed cases (origin "designed", real genes) of one synthetic-case-builder run.

Usage (from the repository root):
    uv run --extra synthetic-case-builder python skills/synthetic-case-builder/docs/sample-report/make_designed_report.py \
        --run <output folder of a build with designed cases> --output <report.pdf>

Part 1 is what a tool under test receives, case by case, with the VCF summarised by chromosome (a real
background holds millions of records). Part 2, on pages of its own, is the answer key. Every value is
read from the run's result.json and case files; the family table is make_sample_report.family_rows.
The PDF is rendered in reportlab's invariant mode: the same run gives the same bytes.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


class ReportError(Exception):
    pass


def _sample_report_module():
    name = "scb_make_sample_report"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, HERE / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def scan_vcf(path: Path, keys: set[str]):
    """Records per contig, the sample names, the #CHROM header and the records whose
    CONTIG-POS-REF-ALT key is in keys (exact allele match)."""
    per_contig, found, samples, header = Counter(), [], [], None
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                samples = header[9:]
                continue
            f = line.split("\t", 10)
            per_contig[f[0]] += 1
            if f"{f[0].removeprefix('chr')}-{f[1]}-{f[3]}-{f[4]}" in keys:
                found.append(line.rstrip("\n").split("\t"))
    return per_contig, samples, header, found


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _contig_order(c: str):
    bare = c.removeprefix("chr")
    return (0, int(bare), "") if bare.isdigit() else (1, 0, bare)


def flowable_text(flowables) -> str:
    """The text of Paragraphs and of Paragraphs inside Tables, for tests."""
    out = []
    for f in flowables:
        if hasattr(f, "_cellvalues"):
            out += [getattr(c, "text", str(c)) for row in f._cellvalues for c in row]
        elif hasattr(f, "text"):
            out.append(f.text)
    return "\n".join(out)


def build_story(run: Path):
    """(part 1, part 2) as lists of flowables."""
    run = Path(run)
    result = json.loads((run / "result.json").read_text(encoding="utf-8"))
    data = result["data"]
    designed_cases = [s for s in data.get("cases", []) if s.get("designed")]
    if not data.get("designed") or not designed_cases:
        raise ReportError(f"{run.name} has no designed cases: build a plan with origin 'designed' first")

    from reportlab.lib import colors
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import PageBreak, Paragraph, Spacer, Table, TableStyle

    msr = _sample_report_module()
    ss = getSampleStyleSheet()
    h1 = ParagraphStyle("H1", parent=ss["Heading1"], fontSize=17, spaceAfter=4)
    h2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=13, spaceBefore=10, spaceAfter=4)
    h3 = ParagraphStyle("H3", parent=ss["Heading3"], fontSize=10.5, spaceBefore=8, spaceAfter=3)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
    cell = ParagraphStyle("C", parent=body, fontSize=7.5, leading=9)
    mono = ParagraphStyle("M", parent=cell, fontName="Courier", fontSize=7, leading=8.5)
    banner = ParagraphStyle("Ban", parent=body, textColor=colors.HexColor("#8a1c1c"), fontSize=9.5, leading=12.5)

    def esc(x) -> str:
        return ("" if x is None else str(x)).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def table(rows, widths, mono_cols=()):
        cells = [[Paragraph(f"<b>{esc(c)}</b>", cell) for c in rows[0]]]
        cells += [[Paragraph(esc(c), mono if j in mono_cols else cell) for j, c in enumerate(r)] for r in rows[1:]]
        t = Table(cells, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#b0b7c3")),
                               ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8ecf2")),
                               ("VALIGN", (0, 0), (-1, -1), "TOP"),
                               ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]))
        return t

    bg = data.get("background") or {}
    des = data["designed"]
    ref_name = (data.get("reference") or {}).get("name")
    part1 = [
        Paragraph("Designed cases in real genes", h1),
        Paragraph(f"<b>{esc(result['skill'])} {esc(result['version'])}</b>, run folder "
                  f"<font face='Courier'>{esc(run.parent.name)}/{esc(run.name)}</font>. Seed {esc(result['summary']['seed'])}, genome build GRCh38. "
                  f"Made by <font face='Courier'>docs/sample-report/make_designed_report.py</font>.", body),
        Spacer(1, 4),
        Paragraph("<b>Synthetic test cases.</b> The families do not exist. Each planted variant was chosen by the plan author in a real "
                  "gene: it is not a published variant, and whether it would cause disease is not established. Part 2 holds the "
                  "answers: remove it before giving this report to a tool or person under test.", banner),
        Spacer(1, 4),
        Paragraph("<b>What the builder checked before writing anything.</b>", body),
        table([["Check", "Against"],
               ["Variant lies in the named gene (1-based, inclusive spans)", des["gene_annotation"]["name"]],
               ["REF matches the genome; variant left-aligned", ref_name or "not stated"],
               ["HPO terms current, with their name or an EXACT synonym", f"hp.obo {des['hpo_obo']['version']}"],
               ["Population frequency of the planted allele (reported only)", "gnomAD sites VCFs" if des.get("gnomad") else "not checked"]],
              [85, 95]),
        Spacer(1, 4),
    ]
    if bg:
        part1.append(Paragraph(f"<b>Background.</b> {esc(bg.get('source'))}: proband {esc(bg.get('proband'))} ({esc(bg.get('proband_sex'))}) "
                               f"with its real calls; both parents {esc(bg.get('parents'))}. The background therefore has no de novo and "
                               "no parent-only variants.", body))
    part1.append(Paragraph("Part 1. What a tool under test receives", h2))

    answers = []
    for s in designed_cases:
        cid = s["case_id"]
        case = run / "cases" / cid
        truth = json.loads((case / "truth.json").read_text(encoding="utf-8"))
        pp = json.loads((case / "phenopacket.json").read_text(encoding="utf-8"))
        vc = json.loads((case / "variant_calls.json").read_text(encoding="utf-8"))
        qc = json.loads((case / "qc.json").read_text(encoding="utf-8"))
        terms = msr._tsv(case / "hpo_terms.tsv")
        mr = msr._tsv(case / "must_review.tsv")
        per_contig, samples, header, planted = scan_vcf(case / vc["files"][0]["path"], {v["variant_key"] for v in truth["variants"]})
        answers.append((cid, case, truth, s, header, samples, planted))

        part1.append(Paragraph(f"Case {esc(cid)}", h3))
        fam = msr.family_rows((case / "family.ped").read_text(encoding="utf-8"), vc["proband_id"])
        part1 += [Paragraph(f"<b>Family</b> (family.ped): {len(fam)} people; roles follow the proband's father and mother columns.", body),
                  table([["Role", "Sample ID", "Sex", "Status"]] + fam, [30, 45, 25, 30], mono_cols=(1,)), Spacer(1, 4)]
        n_obs = sum(t["status"] == "observed" for t in terms)
        part1.append(Paragraph(f"<b>Phenotype of the proband</b> (phenopacket.json, hpo_terms.tsv): sex {esc(pp['subject'].get('sex', 'not stated')).lower()}, "
                               f"{n_obs} observed and {len(terms) - n_obs} excluded terms, HPO release {esc(terms[0]['hpo_release'] if terms else '')}.", body))
        part1 += [table([["HPO ID", "Label", "Status"]] + [[t["hpo_id"], t["hpo_label"], t["status"]] for t in terms], [28, 112, 25], mono_cols=(0,)),
                  Spacer(1, 4)]
        part1.append(Paragraph(f"<b>Variant calls</b> ({esc(vc['files'][0]['path'])}): {sum(per_contig.values()):,} records for {', '.join(map(esc, samples))}; "
                               f"reference in variant_calls.json: {esc(vc['reference']['name'])}"
                               + (f" (the builder's REF check used {esc(ref_name)})" if ref_name else "") + ". Records per chromosome:", body))
        cells = [[c, f"{per_contig[c]:,}"] for c in sorted(per_contig, key=_contig_order)]
        rows = [["Chromosome", "Records"] * 3]
        for i in range(0, len(cells), 3):
            row = sum(cells[i:i + 3], [])
            rows.append(row + [""] * (6 - len(row)))
        part1 += [table(rows, [22, 25] * 3, mono_cols=(0, 2, 4)), Spacer(1, 4)]
        failing = sum(c["status"] != "pass" for c in qc["checks"])
        part1.append(Paragraph(f"<b>Quality control</b> (qc.json): overall <b>{esc(qc['overall_status'])}</b>; {len(qc['checks'])} checks "
                               f"({', '.join(sorted({c['check'] for c in qc['checks']}))}), {failing} not passing. Values are set by "
                               "construction, not measured: there are no reads.", body))
        part1.append(Paragraph(f"<b>Calls a reviewer must see</b> (must_review.tsv): {', '.join(sorted({r['call_type'] for r in mr}))} are "
                               f"<b>{esc('/'.join(sorted({r['status'] for r in mr})))}</b> for all {len({r['sample_id'] for r in mr})} people. "
                               "Not a normal result: no caller ran.", body))
    part1 += [Spacer(1, 8), Paragraph(msr.DISCLAIMER, cell)]

    part2 = [PageBreak(), Paragraph("Part 2. Answer key", h2), Paragraph("Keep these pages away from any tool or person being tested.", banner),
             Paragraph(f"Gene annotation {esc(des['gene_annotation']['name'])}, sha256 <font face='Courier'>{esc(des['gene_annotation']['sha256'])}</font>; "
                       f"hp.obo {esc(des['hpo_obo']['version'])}, sha256 <font face='Courier'>{esc(des['hpo_obo']['sha256'])}</font>.", cell)]
    for cid, case, truth, s, header, samples, planted in answers:
        d = s["designed"]
        part2.append(Paragraph(f"{esc(cid)}: {esc(truth['gene_symbol'])} ({esc(truth['moi'])}, pattern {esc(s['pattern'])})", h3))
        freq = "; ".join(f"{f['variant_key']}: " + (f"{f['af']:g}" if f["af"] is not None else f["status"].replace("_", " ")) for f in d["gnomad"])
        rows = [["Field", "Value"],
                ["Gene", f"{truth['gene_symbol']} ({truth['gene_id']}); {d['gene']['gene_id']}, {d['gene']['span']}"],
                ["Mode of inheritance", truth["moi"]],
                ["Planted variant(s)", "; ".join(f"{v['variant_key']} ({', '.join(f'{k} {g}' for k, g in v['genotypes'].items())})" for v in truth["variants"])],
                ["gnomAD AF", freq],
                ["ClinVar", ", ".join(v["clinvar"]["status"] for v in truth["variants"])],
                ["Source paper", truth["source"]["source_paper"] or "none (designed, not published)"],
                ["Note (truth.json)", truth["source"]["note"]]]
        part2 += [table(rows, [35, 145]), Spacer(1, 3)]
        hdr = [header[0].lstrip("#"), header[1], header[3], header[4], header[5], header[6]] + samples
        part2 += [Paragraph("<b>The planted record(s) read back from the VCF</b>", body),
                  table([hdr] + [r[:2] + r[3:7] + r[9:] for r in planted], [16, 20, 10, 10, 12, 14] + [32] * len(samples),
                        mono_cols=tuple(range(6 + len(samples)))), Spacer(1, 3)]
        rows = [["File", "sha256"]] + [[p.name, _sha256(p)] for p in sorted(case.iterdir()) if p.is_file()]
        part2 += [Paragraph("<b>Files of the case</b>", body), table(rows, [40, 140], mono_cols=(0, 1))]
    return part1, part2


def render(run: Path, pdf_path: Path) -> None:
    msr = _sample_report_module()
    try:
        part1, part2 = build_story(run)  # refuses a run without designed cases before reportlab is needed
        from reportlab.lib.pagesizes import A4
        from reportlab.lib.units import mm
        from reportlab.platypus import SimpleDocTemplate
    except ImportError as error:
        raise ReportError(f"needs reportlab ({error}): uv sync --extra synthetic-case-builder") from error
    result = json.loads((Path(run) / "result.json").read_text(encoding="utf-8"))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawString(15 * mm, 9 * mm, f"Designed test cases - not real patients - {msr.DISCLAIMER[:80]}...")
        canvas.drawRightString(195 * mm, 9 * mm, f"page {doc.page}")
        canvas.restoreState()

    pdf_path = Path(pdf_path)
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(pdf_path), pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm, bottomMargin=16 * mm,
                      title="Designed cases in real genes", invariant=1,
                      author=f"ClawBio {result['skill']} {result['version']}").build(part1 + part2, onFirstPage=footer, onLaterPages=footer)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True, type=Path, help="output folder of a build with designed cases")
    ap.add_argument("--output", required=True, type=Path, help="PDF to write")
    args = ap.parse_args(argv)
    try:
        render(args.run, args.output)
    except ReportError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
