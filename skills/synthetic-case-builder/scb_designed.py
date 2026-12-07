"""Checks on a variant the plan author chose in a real gene (synthetic-case-builder, origin "designed").

- read_genes / gene_problems: the variant must overlap the named gene in a GENCODE GTF (gene lines;
  start and end are 1-based and both included, as the GENCODE and Ensembl GTF format pages say), and
  an Ensembl id must carry the GTF's gene name.
- read_obo / hpo_problems: every HPO term must exist in the pinned hp.obo, be current (not an
  alternative id, not obsolete) and carry the ontology's name or one of its EXACT synonyms.
- gnomad_af: the population frequency of the planted allele in a gnomAD sites VCF, read with
  tabix, for the report only (it never refuses a case).

A designed variant is not known to cause disease: these checks say where it is, not what it does.
"""
from __future__ import annotations

import gzip
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

ATTR = re.compile(r'(\w+) "([^"]*)"')
SYNONYM = re.compile(r'^"((?:[^"\\]|\\.)*)" EXACT\b')


class DesignError(Exception):
    pass


@dataclass(frozen=True)
class Gene:
    gene_id: str  # Ensembl id without version or _PAR_Y suffix
    version_id: str  # as written in the GTF
    name: str
    gene_type: str
    contig: str  # without chr; M for chrM
    start: int  # 1-based, inclusive
    end: int  # 1-based, inclusive
    strand: str
    par_y: bool


def _contig(name: str) -> str:
    bare = name[3:] if name.startswith("chr") else name
    return "MT" if bare == "M" else bare


def read_genes(gtf: Path, *, ids: set[str] = frozenset(), symbols: set[str] = frozenset()) -> list[Gene]:
    """Gene lines of a GENCODE GTF whose unversioned gene_id is in ids or gene_name in symbols,
    sorted by gene id, contig and start."""
    gtf = Path(gtf)
    opener = gzip.open if gtf.suffix == ".gz" else open
    found: list[Gene] = []
    seen_data = False
    try:
        with opener(gtf, "rt", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9 or not fields[3].isdigit() or not fields[4].isdigit():
                    raise DesignError(f"{gtf.name} is not a GTF: a data line has {len(fields)} columns or non-numeric positions")
                seen_data = True
                if fields[2] != "gene":
                    continue
                attrs = dict(ATTR.findall(fields[8]))
                version_id = attrs.get("gene_id", "")
                gene_id = version_id.split(".")[0]
                name = attrs.get("gene_name", "")
                if gene_id in ids or name in symbols:
                    found.append(Gene(gene_id=gene_id, version_id=version_id, name=name, gene_type=attrs.get("gene_type", ""),
                                      contig=_contig(fields[0]), start=int(fields[3]), end=int(fields[4]), strand=fields[6],
                                      par_y=version_id.endswith("_PAR_Y")))
    except (OSError, EOFError, UnicodeDecodeError, gzip.BadGzipFile) as error:
        raise DesignError(f"cannot read the gene annotation {gtf.name}: {error}") from error
    if not seen_data:
        raise DesignError(f"{gtf.name} is not a GTF: no data lines")
    return sorted(found, key=lambda g: (g.gene_id, g.contig, g.start, g.par_y))


def _span(key: str) -> tuple[str, int, int]:
    contig, pos, ref, _alt = key.split("-")
    return contig, int(pos), int(pos) + len(ref) - 1


def gene_problems(gene_id: str, gene_symbol: str, keys: list[str], genes: list[Gene]) -> tuple[list[str], Gene | None]:
    """Why the case's variants do not lie in its gene (empty when they do), and the gene matched.
    An Ensembl id picks the gene and its name must be gene_symbol; any other id (HGNC) picks the
    gene by symbol, which must name one gene."""
    if gene_id.startswith("ENSG"):
        rows = [g for g in genes if g.gene_id == gene_id]
        if not rows:
            return [f"{gene_id} is not in the gene annotation"], None
        if rows[0].name != gene_symbol:
            return [f"{gene_id} is {rows[0].name} in the gene annotation, not {gene_symbol}"], None
    else:
        rows = [g for g in genes if g.name == gene_symbol]
        if not rows:
            return [f"symbol {gene_symbol} is not in the gene annotation (an HGNC id cannot be checked offline; give the Ensembl id)"], None
        distinct = sorted({g.gene_id for g in rows})
        if len(distinct) > 1:
            return [f"symbol {gene_symbol} names {len(distinct)} genes in the gene annotation ({', '.join(distinct)}); give the Ensembl id"], None
    gene = next(g for g in rows if not g.par_y)
    problems = []
    for key in keys:
        contig, start, end = _span(key)
        on_contig = [g for g in rows if g.contig == contig]
        if not on_contig:
            where = ", ".join(sorted({f"chr{g.contig}" for g in rows}))
            problems.append(f"{key}: {gene.name} is on {where}, not chr{contig}")
        elif not any(start <= g.end and end >= g.start for g in on_contig):
            spans = "; ".join(f"chr{g.contig}:{g.start}-{g.end}" for g in on_contig)
            problems.append(f"{key}: outside {gene.name} ({spans}, 1-based inclusive)")
    return problems, gene


@dataclass(frozen=True)
class Ontology:
    version: str
    names: dict[str, str]
    alt: dict[str, str]  # alternative id -> primary id
    obsolete: dict[str, str | None]  # id -> replaced_by
    synonyms: dict[str, set[str]]  # id -> EXACT synonyms


def read_obo(path: Path) -> Ontology:
    path = Path(path)
    version = None
    names: dict[str, str] = {}
    alt: dict[str, str] = {}
    obsolete: dict[str, str | None] = {}
    synonyms: dict[str, set[str]] = {}
    stanza, current, is_obsolete, replaced = None, None, False, None

    def close():
        if stanza == "[Term]" and current and is_obsolete:
            obsolete[current] = replaced

    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as error:
        raise DesignError(f"cannot read {path.name}: {error}") from error
    for line in lines:
        if line.startswith("["):
            close()
            stanza, current, is_obsolete, replaced = line.strip(), None, False, None
            continue
        tag, _, value = line.partition(": ")
        if stanza == "[Term]" and tag == "synonym" and current:
            match = SYNONYM.match(value)
            if match:
                synonyms.setdefault(current, set()).add(match.group(1).replace('\\"', '"'))
            continue
        value = value.split(" ! ")[0].strip()
        if stanza is None and tag == "data-version":
            version = value.rsplit("/", 1)[-1]
        if stanza != "[Term]":
            continue
        if tag == "id":
            current = value
        elif tag == "name" and current:
            names[current] = value
        elif tag == "alt_id" and current:
            alt[value] = current
        elif tag == "is_obsolete" and value == "true":
            is_obsolete = True
        elif tag == "replaced_by":
            replaced = value
    close()
    if not version:
        raise DesignError(f"{path.name} has no data-version header: the HPO release cannot be recorded")
    return Ontology(version=version, names=names, alt=alt, obsolete=obsolete, synonyms=synonyms)


def hpo_problems(features: list[tuple[str, str, bool]], onto: Ontology) -> list[str]:
    problems = []
    for term, label, _excluded in features:
        if term in onto.alt:
            problems.append(f"{term} ({label}) is an alternative id of {onto.alt[term]} in hp.obo {onto.version}; use the primary id")
        elif term not in onto.names:
            problems.append(f"{term} ({label}) is not in hp.obo {onto.version}")
        elif term in onto.obsolete:
            repl = onto.obsolete[term]
            problems.append(f"{term} ({label}) is obsolete; replaced by {repl}" if repl else f"{term} ({label}) is obsolete in hp.obo {onto.version}")
        elif label != onto.names[term] and label not in onto.synonyms.get(term, set()):
            problems.append(f"{term} is {onto.names[term]} in hp.obo {onto.version}, not '{label}' (neither its name nor an EXACT synonym)")
    return problems


def gnomad_af(folder: Path, key: str) -> dict:
    """AF of exactly this allele (same POS, REF and ALT) in the gnomAD sites VCF of its contig."""
    contig, pos, ref, alt = key.split("-")
    files = sorted(Path(folder).glob(f"gnomad.*.sites.chr{contig}.vcf.bgz"))
    if not files:
        return {"status": "not_checked", "af": None, "file": None}
    path = files[0]
    out = subprocess.run(["tabix", str(path), f"chr{contig}:{pos}-{pos}"], check=True, capture_output=True, text=True).stdout
    for line in out.splitlines():
        f = line.split("\t")
        if f[1] != pos or f[3] != ref:
            continue
        alts = f[4].split(",")
        if alt not in alts:
            continue
        info = dict(item.split("=", 1) for item in f[7].split(";") if "=" in item)
        afs = info.get("AF", "").split(",")
        i = alts.index(alt)
        af = float(afs[i]) if i < len(afs) and afs[i] not in ("", ".") else None
        return {"status": "found" if af is not None else "absent", "af": af, "file": path.name}
    return {"status": "absent", "af": None, "file": path.name}
