"""Verification and grading of literature-evidence: a retrieval bundle and a claims file
in, evidence rows (evidence-row/1.0) out. No network, no model call, no clock.

A claim is what an agent proposes after reading the bundle. Code decides what it is worth:

1. every source must be a document of the candidate in the bundle, and its quote must be
   found character for character in one passage of that document;
2. the claim must meet the rules of its line (PLAN.md 7.2, contracts/README.md "The basis
   list"); the settings in litev_defaults.json name the source of each rule. A rule about
   what a quote names is asked of the quote where it stands in its passage, never of the
   quote alone: a quote can be cut out of a longer name (same_variant_quote);
3. the tier is the lower of the proposed tier and the cap of the item's kind.

A claim that fails 1 or 2 is written with value 0 and the reason, so the failure is on
record. Every candidate gets a row on every line: "looked and found nothing" only where
the searches answered and the documents were read, "not assessable" otherwise. Such a
row names every search of its line that was not asked and how many leads were not
fetched.

What is one item is the reader's statement: counted claims that give the same ``item``
are one row with the sources of all of them, and claims with different items are
different rows, whatever documents they cite (contracts/README.md, "Evidence rows").
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "literature-evidence"
LINES = ("same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function")
VARIANT_LINES = ("same_variant", "similar_variants")
STATUS_TAGS = {"in_clinvar": "similar_variant_in_clinvar", "not_in_clinvar": "similar_variant_not_in_clinvar"}
ONLY_TAG_OF_ITS_ROW = ("mouse_model", "zebrafish_model")  # contracts/README.md, "The basis list"
_DOCUMENT_KEY = re.compile(r"^(pmid|clinvar):([1-9][0-9]*)$")


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


clients = _load_sibling("litev_clients")
cio = _load_sibling("litev_contract_io")


class ClaimsError(ValueError):
    """The claims file cannot be graded: wrong layout, another bundle, or a claim that no
    evidence row could hold. Nothing is written; the agent corrects the file."""

    def __init__(self, problems: list[str]):
        self.problems = problems
        super().__init__("; ".join(problems))


def similar_key(similar: dict) -> str:
    return "|".join([similar["gene_symbol"], similar.get("hgvs_p") or "", similar.get("hgvs_c") or ""])


def similar_variants_of(claims: dict | None) -> list[dict]:
    """The similar variants whose ClinVar status the claims need, each once, in a fixed order."""
    found = {}
    for claim in (claims or {}).get("claims", []):
        if claim.get("line") == "similar_variants" and isinstance(claim.get("similar_variant"), dict):
            found.setdefault(similar_key(claim["similar_variant"]), claim["similar_variant"])
    return [found[key] for key in sorted(found)]


# --------------------------------------------------------------- claims file


def claims_problems(bundle: dict, claims: dict, cfg: dict, bundle_sha256: str) -> list[str]:
    import jsonschema

    schema = json.loads((SKILL_DIR / "litev_claims.schema.json").read_text(encoding="utf-8"))
    errors = sorted(jsonschema.Draft202012Validator(schema).iter_errors(claims), key=lambda e: list(e.absolute_path))
    if errors:
        return [f"claims file, {'/'.join(str(p) for p in e.absolute_path) or 'top level'}: {e.message[:200]}" for e in errors[:20]]
    problems = []
    if claims["bundle_sha256"] != bundle_sha256:
        problems.append(f"the claims were made for another bundle (bundle_sha256 {claims['bundle_sha256'][:12]}, this bundle is {bundle_sha256[:12]})")
    candidates = {c["key"]: c for c in bundle["candidates"]}
    for entry in claims["reviewed"]:
        if _key(entry) not in candidates:
            problems.append(f"reviewed: {entry['gene_id']} ({entry['moi']}) is not a candidate of the bundle")
    seen = set()
    for claim in claims["claims"]:
        cid = claim["claim_id"]
        if cid in seen:
            problems.append(f"claim_id {cid} is used twice")
        seen.add(cid)
        cand = candidates.get(_key(claim))
        if cand is None:
            problems.append(f"claim {cid}: {claim['gene_id']} ({claim['moi']}) is not a candidate of the bundle")
            continue
        line, tags = claim["line"], claim["basis"]
        allowed = cfg["row_caps_for"][line]
        for tag in tags:
            if tag not in allowed:
                problems.append(f"claim {cid}: the tag {tag} does not belong to the line {line}")
        if line == "same_variant" and len(tags) != 1:
            problems.append(f"claim {cid}: a same_variant row has exactly one tag")
        for tag in ONLY_TAG_OF_ITS_ROW:
            if tag in tags and len(tags) > 1:
                problems.append(f"claim {cid}: {tag} is the only tag of its row")
        own = {v["variant_key"] for v in cand["variants"]}
        keys = claim["variant_keys"]
        if line in VARIANT_LINES:
            if not keys or not set(keys) <= own:
                problems.append(f"claim {cid}: variant_keys must name variants of the candidate ({', '.join(sorted(own)) or 'it has none'})")
            elif line == "same_variant" and len(keys) != 1:
                problems.append(f"claim {cid}: a same_variant claim is about one variant")
        elif keys:
            problems.append(f"claim {cid}: the line {line} is about the gene; variant_keys must be empty")
        if claim.get("is_case_patient") and not set(tags) & set(cfg["publication_only_tags"]):
            problems.append(f"claim {cid}: is_case_patient is for a published patient ({', '.join(cfg['publication_only_tags'])}), not for {', '.join(tags)}")
        if not item_key(claim["item"]):
            problems.append(f"claim {cid}: item is empty; name the family, patient, model or experiment the claim is about")
        for source in claim["sources"]:
            key = source["document"]
            if key not in cand["documents"] and not _DOCUMENT_KEY.match(key):
                problems.append(f"claim {cid}: {key!r} is not a document of this candidate and is no PubMed or ClinVar identifier (pmid:<n>, clinvar:<n>); "
                                f"use a document key of the candidate's reading file")
    return problems


def item_key(item: str) -> str:
    """The reader's item identity as it is compared: case and spacing do not matter."""
    return " ".join(item.split()).casefold()


def _key(entry: dict) -> str:
    return f"{cio.case_key(entry.get('case_id')) or ''}|{entry['gene_id']}|{entry['moi']}"


# ------------------------------------------------------------------- sources


def _source(source: dict, kinds: list[str], cand: dict, bundle: dict, cfg: dict) -> tuple[dict, str | None, list[str]]:
    """The evidence-row source of one claimed source, why it fails or None, and the text
    of every passage of the document that holds the quote (the locator names the first)."""
    key, quote = source["document"], source["quote"]
    doc = bundle["documents"].get(key) if key in cand["documents"] else None
    if doc is None:
        kind, ident = _DOCUMENT_KEY.match(key).groups()  # claims_problems refused every other key
        row = {"type": kind, "id": ident, "published": None, "quote": quote, "locator": "not located: the document is not in the bundle", "retrieved": bundle["retrieved"], "verified": False}
        return row, f"{key} is not a document of this candidate in the bundle, so its text was never fetched", []
    row = {"type": doc["type"], "id": doc["id"], "published": doc.get("published"), "quote": quote, "locator": "not located", "retrieved": doc.get("retrieved") or bundle["retrieved"], "verified": False}
    if doc["type"] == "database":
        row["database"] = doc["database"]
        if doc.get("release"):
            row["release"] = doc["release"]
    if doc.get("url"):
        row["url"] = doc["url"]
    holding = [p for p in sorted(doc["passages"], key=lambda p: p["n"]) if quote in p["text"]]
    if not holding:
        return row, f"the quote is not in the fetched text of {key}", []
    passage = holding[0]
    row["verified"] = True
    row["locator"] = passage["section"] if passage.get("type") == "field" else f"{passage['section']}, passage {passage['n']}"
    failure = None
    # contracts/README.md, 'published': a source that restates an earlier report takes that report's date
    reviews = {t.casefold() for t in cfg["review_pub_types"]}
    review_types = [t for t in doc.get("pub_types") or [] if t.casefold() in reviews]
    restating = bool(review_types) and bool(set(kinds) & set(cfg["review_restates_tags"]))
    if "restates_published" in source:
        earlier = source["restates_published"]
        if earlier is None:
            if restating:
                row["published"] = None  # the review gives no date for the report: unknown, never the review's own date
        elif doc.get("published") and cio.certainly_before(doc["published"], earlier):
            failure = f"restates_published {earlier} is later than the date of {key} itself ({doc['published']}); a source cannot restate a later report"
        else:
            row["published"] = earlier
    elif restating:
        failure = (f"{key} is a review (publication type {', '.join(review_types)}) and the claim gives no restates_published for it: a review that restates a report "
                   f"takes the date of that report, or null when the review gives none")
    if len(quote) < int(cfg["quote_min_chars"]) and quote != passage["text"]:
        failure = f"the quote from {key} has fewer than {cfg['quote_min_chars']} characters and is not a whole field: it verifies nothing"
    return row, failure, [p["text"] for p in holding]


# -------------------------------------------------------------------- claims


def _splice_site(hgvs_c: str | None) -> str | None:
    """The exon boundary an intronic position is counted from: ``200+`` of c.200+5C>T."""
    match = re.match(r"^c\.(\*?-?[0-9]+)([+-])[0-9]+", hgvs_c or "")
    return match.group(1) + match.group(2) if match else None


def _kind_holds(kind: str, variant: dict, similar: dict, same_gene: bool) -> bool:
    """Whether the names bear out the kind claimed for a similar variant. The kinds PLAN.md
    7.2 caps at moderate are checked against the names; the other kinds only need the
    similar variant to be another variant than the candidate's."""
    mine, other = clients.protein_change(variant.get("hgvs_p")), clients.protein_change(similar.get("hgvs_p"))
    c_mine, c_other = variant.get("hgvs_c"), similar.get("hgvs_c")
    if kind == "paralogue_equivalent_variant":
        return not same_gene
    if not same_gene:
        return False
    if kind == "same_amino_acid_change":
        return bool(mine and other and mine == other and c_mine and c_other and c_mine != c_other)
    if kind == "same_residue_variant":
        return bool(mine and other and (mine["ref"], mine["pos"]) == (other["ref"], other["pos"]) and mine["alt"] != other["alt"])
    if kind == "same_splice_site_variant":
        return bool(_splice_site(c_mine) and _splice_site(c_mine) == _splice_site(c_other) and c_mine != c_other)
    same_protein = bool(mine and other and mine == other)
    same_coding = bool(c_mine and c_other and c_mine == c_other)
    return not (same_protein or same_coding)


def _names_gene(text: str, symbol: str) -> bool:
    return bool(re.search(r"(?<![A-Za-z0-9])" + re.escape(symbol) + r"(?![A-Za-z0-9])", text, re.IGNORECASE))


# How a quote stands to the candidate's allele, best first (same_variant_quote).
SAME_VARIANT_QUOTE = ("shows_the_allele", "gene_not_named", "inside_a_longer_name", "not_spelled")


def same_variant_quote(quote: str, passages: list[str], coding_names: list[str], symbol: str) -> tuple[str, list[str]]:
    """The same-variant rule for one quote (PLAN.md 7.2 line 1; litev_defaults.json,
    variant_named_tags), asked where the quote stands and never of the quote alone.
    ``passages`` are texts of the cited document; one that does not hold the quote is
    passed over. The answer is one of SAME_VARIANT_QUOTE, the best over the passages:

    - ``shows_the_allele``: in a passage that holds the quote, the coding change stands
      whole inside the quote (litev_clients.quote_holds_coding_change: not part of a longer
      position or allele, not on another reference sequence type), and that passage names
      the gene. The symbol is looked for in the passage, which holds the quote: a symbol
      that only the cut quote shows is part of a longer word there.
    - ``gene_not_named``: the change stands whole inside the quote, in no passage that
      names the gene.
    - ``inside_a_longer_name``: the quote holds the characters of the change only where its
      passage writes a longer name; the second value lists those names.
    - ``not_spelled``: the quote does not hold the coding change, or stands in no passage.

    This is the one place the rule is written. The grader and line_1_quoted of
    validation/litev_level2.py both ask it, so that what counts and what the validation
    calls quoted cannot differ in the rule."""
    best, longer = len(SAME_VARIANT_QUOTE) - 1, set()
    for passage in passages:
        if not (isinstance(quote, str) and quote and quote in passage):
            continue
        holds, names = clients.quote_holds_coding_change(quote, passage, coding_names)
        if holds:
            best = min(best, 0 if _names_gene(passage, symbol) else 1)
        elif names:
            best = min(best, 2)
            longer.update(names)
    return SAME_VARIANT_QUOTE[best], sorted(longer) if best == 2 else []


def _evaluate(claim: dict, cand: dict, bundle: dict, cfg: dict, observed: set[str], similar_status: dict) -> dict:
    order = cfg["tier_order"]
    line, direction = claim["line"], claim["direction"]
    kinds = sorted(claim["basis"])
    reasons: list[str] = []
    not_assessable = None
    if direction == "against" and not (line in cfg["row_cap_against"] and all(k in cfg["row_cap_against"][line] for k in kinds)):
        reasons.append("only a functional assay of the same variant can count against (PLAN.md 7.2, cap against)")

    if "share" not in claim:
        reasons.append("the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it")
    if claim.get("is_case_patient") and set(kinds) & set(cfg["publication_only_tags"]):
        reasons.append("the reader marks the published patient as the patient of this case: the patient's own report is not an unrelated or another patient (PLAN.md 7.2, lines 1 and 3)")

    sources, quotes, passages = [], [], []
    for source in sorted(claim["sources"], key=lambda s: (s["document"], s["quote"], json.dumps(s.get("restates_published", "")))):
        row, failure, holding = _source(source, kinds, cand, bundle, cfg)
        if row not in sources:
            sources.append(row)
        if failure:
            reasons.append(failure)
        elif row["verified"]:
            quotes.append(row["quote"])
            passages.append((row["quote"], holding))
    if not claim["sources"]:
        reasons.append("no source is cited")
    types = {s["type"] for s in sources}
    if "clinvar" in types:
        reasons.append("a ClinVar record is the label under another name and is never counted; cite the publication or the assay record")
    if set(kinds) & set(cfg["publication_only_tags"]) and "pmid" not in types:
        reasons.append("a patient report needs a publication as its source")

    matched = sorted(set(claim["matched_hpo_ids"]) & observed)
    if direction == "for" and set(kinds) & set(cfg["phenotype_bound_tags"]):
        if not observed:
            not_assessable = NO_PHENOTYPE
        elif len(matched) < int(cfg["phenotype_min_features"]):
            reasons.append("no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has")

    variants = [v for v in cand["variants"] if v["variant_key"] in claim["variant_keys"]]
    if set(kinds) & set(cfg["variant_named_tags"]):
        # line 1 is the same allele: the coding change itself, tied to the gene (PLAN.md 7.2)
        coding = sorted({n for v in variants for n in v.get("coding_names") or []})
        shown = ", ".join(n for n in coding if n.startswith("c.")) or "none"
        symbol = cand["gene_symbol"]
        stands = [same_variant_quote(q, holding, coding, symbol) for q, holding in passages]
        best = min((verdict for verdict, _ in stands), key=SAME_VARIANT_QUOTE.index, default=None)
        if not coding:
            reasons.append("the candidate's variant carries no coding change (c. notation) to recognise the allele by in a text, so no quote can be shown to be about it")
        elif best == "not_spelled":
            reasons.append(f"no verified quote spells the coding change of the candidate's allele ({shown}). A protein name is shared by every nucleotide change that gives it, an rsID by every "
                           f"allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant")
        elif best == "inside_a_longer_name":
            longer = ", ".join(sorted({name for verdict, names in stands if verdict == best for name in names}))
            reasons.append(f"a quote holds the characters of the coding change of the candidate's allele ({shown}) only inside a longer name of the passage it stands in ({longer}): "
                           f"part of a longer position or allele, or a name on another reference sequence type, is another variant, wherever the quote begins and ends")
        elif best == "gene_not_named":
            reasons.append(f"a quote spells the coding change ({shown}) but no passage it stands in names {symbol} (a symbol inside a longer word is another name): "
                           f"the same coding change exists in other genes")

    basis = list(kinds)
    if line == "similar_variants":
        similar = claim.get("similar_variant")
        if similar is None:
            not_assessable = not_assessable or "The claim names no similar variant, so whether ClinVar holds it could not be looked up."
        else:
            names = clients.variant_spellings(similar.get("hgvs_c"), similar.get("hgvs_p"), None)
            if not names:
                reasons.append("the similar variant has no usable HGVS name")
            elif quotes and not any(clients.mentions(q, names) for q in quotes):
                reasons.append("no verified quote spells the similar variant")
            same_gene = similar["gene_symbol"] == cand["gene_symbol"]
            for kind in kinds:
                if not any(_kind_holds(kind, v, similar, same_gene) for v in variants):
                    reasons.append(f"the names do not bear out {kind}: candidate {', '.join(v.get('hgvs_p') or v.get('hgvs_c') or v['variant_key'] for v in variants)}, similar variant {similar['gene_symbol']} {similar.get('hgvs_p') or similar.get('hgvs_c') or 'unnamed'}")
            status = (similar_status.get(similar_key(similar)) or {}).get("status")
            if status in STATUS_TAGS:
                basis = sorted([*kinds, STATUS_TAGS[status]])
            else:
                not_assessable = not_assessable or "Whether ClinVar holds the similar variant as pathogenic could not be determined, so the row cannot be told apart from what the base already counts."

    if direction == "against":
        cap = min((cfg["row_cap_against"][line][k] for k in kinds if k in cfg["row_cap_against"].get(line, {})), key=order.index, default=order[0])
    else:
        cap = max((cfg["row_caps_for"][line][k] for k in kinds), key=order.index)
        if line == "model_organism" and not set(kinds) & set(cfg["model_full_without_feature_count"]) and len(matched) < int(cfg["model_full_match_min_features"]):
            cap = min(cap, cfg["model_partial_cap"], key=order.index)
    tier = min(claim["proposed_tier"], cap, key=order.index)
    value = float(claim.get("share", 0)) * (-1 if direction == "against" else 1)

    if reasons:
        outcome = "zero"
    elif not_assessable:
        outcome = "not_assessable"
    else:
        outcome = "counted"
    return {"claim": claim, "outcome": outcome, "reasons": reasons or ([not_assessable] if not_assessable else []), "not_assessable": not_assessable if outcome == "not_assessable" else None,
            "kinds": kinds, "basis": basis if outcome == "counted" else kinds, "tier": tier if outcome == "counted" else None, "value": value if outcome == "counted" else 0,
            "sources": sources, "matched": matched, "direction": direction, "duplicate_of": None, "merged": []}


def _spread_case_patient(evaluated: list[dict], cfg: dict) -> None:
    """An item is one family. Where the reader marks it as the patient of this case on one
    claim, every patient claim of the candidate filed under that item is the case's own
    report and is recorded with value 0, whichever claim carries the mark."""
    tags = set(cfg["publication_only_tags"])
    marked: dict[str, str] = {}
    for e in evaluated:  # in the order of the claim ids
        if e["claim"].get("is_case_patient") and set(e["kinds"]) & tags:
            marked.setdefault(item_key(e["claim"]["item"]), e["claim"]["claim_id"])
    for e in evaluated:
        first = marked.get(item_key(e["claim"]["item"]))
        if first is None or e["claim"].get("is_case_patient") or not set(e["kinds"]) & tags:
            continue
        reason = (f"claim {first} marks this item ('{' '.join(e['claim']['item'].split())}') as the patient of this case: no claim about that patient is an unrelated or "
                  f"another patient (PLAN.md 7.2, lines 1 and 3)")
        e.update(outcome="zero", reasons=[*(e["reasons"] if e["outcome"] == "zero" else []), reason], not_assessable=None, basis=e["kinds"], tier=None, value=0)


def _mark_duplicates(evaluated: list[dict], cfg: dict) -> None:
    """Counted claims of one candidate that the reader files under one ``item`` and that
    share a line, a direction and a kind (and, on the variant lines, a variant) are one
    item: one row. The best graded gives the tier, the value and the rationale: the claim
    whose row would add most by the plan's measure, ln(tier odds) x value (PLAN.md 7.1;
    tier_odds), and of two that add the same the one of the higher tier. Taking the
    highest tier first, as until 0.2.1, let a moderate claim at a quarter replace a
    supporting claim in full, and a further claim about an item lowered its row; the row
    carries the verified sources of all of them, so that two papers on one family are one
    row with two sources. Documents decide nothing here: several families of one paper are
    several rows, and a source added to a claim never merges it with another."""
    order = cfg["tier_order"]
    ln_odds = {tier: math.log(odds) for tier, odds in cfg["tier_odds"].items()}
    counted = [e for e in evaluated if e["outcome"] == "counted"]
    parent = {id(e): id(e) for e in counted}
    by_id = {id(e): e for e in counted}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(counted):
        for b in counted[i + 1:]:
            ca, cb = a["claim"], b["claim"]
            same = (ca["line"] == cb["line"] and a["direction"] == b["direction"] and item_key(ca["item"]) == item_key(cb["item"]) and set(a["kinds"]) & set(b["kinds"])
                    and (ca["line"] not in VARIANT_LINES or set(ca["variant_keys"]) & set(cb["variant_keys"])))
            if same:
                parent[find(id(a))] = find(id(b))
    groups: dict[int, list[dict]] = {}
    for e in counted:
        groups.setdefault(find(id(e)), []).append(by_id[id(e)])
    for members in groups.values():
        members.sort(key=lambda e: (-round(ln_odds[e["tier"]] * abs(e["value"]), 9), -order.index(e["tier"]), -abs(e["value"]), -len(e["matched"]), e["claim"]["claim_id"]))
        best = members[0]
        item = " ".join(best["claim"]["item"].split())
        for other in members[1:]:
            other.update(outcome="duplicate", duplicate_of=best["claim"]["claim_id"],
                         reasons=[f"the same item as claim {best['claim']['claim_id']}: the reader gives both the item '{item}'; its sources are in that claim's row"])
            best["merged"].append(other["claim"]["claim_id"])
            best["sources"].extend(s for s in other["sources"] if s not in best["sources"])
        best["sources"].sort(key=lambda s: (s["type"], s["id"], s["quote"], s["published"] or ""))


# ---------------------------------------------------------------------- rows


def _row(cand: dict, line: str, basis: list[str], variant_keys: list[str], value: float, tier: str | None, rationale: str, sources: list[dict], producer: dict,
         not_assessable: str | None = None, salt: str = "") -> dict:
    row = {"contract": "evidence-row/1.0", "evidence_id": "", "case_id": cand["case_id"], "gene_id": cand["gene_id"], "gene_symbol": cand["gene_symbol"], "moi": cand["moi"],
           "genome_build": cand["genome_build"], "variant_keys": sorted(variant_keys), "modality": "literature", "line": line, "basis": basis, "value": value if value else 0, "tier": tier,
           "assessable": not_assessable is None, "rationale": rationale, "sources": sources, "producer": producer}
    if not_assessable is not None:
        row["not_assessable_reason"] = not_assessable
    digest = hashlib.sha256((json.dumps(row, sort_keys=True, ensure_ascii=False) + "|" + salt).encode("utf-8")).hexdigest()[:12]
    row["evidence_id"] = f"{cand['case_id'] or 'nocase'}.{SKILL_NAME}.{digest}"
    return row


def _claim_row(e: dict, cand: dict, producer: dict) -> dict:
    claim = e["claim"]
    rationale = claim["rationale"].strip()
    if e["outcome"] == "zero":
        rationale = f"Not counted: {'; '.join(e['reasons'])}. The claim was: {rationale}"
    elif e["merged"]:
        rationale += f" The sources of claim{'s' if len(e['merged']) > 1 else ''} {', '.join(sorted(e['merged']))} are in this row: the reader gave the same item, '{' '.join(claim['item'].split())}'."
    return _row(cand, claim["line"], e["basis"], claim["variant_keys"], e["value"], e["tier"], rationale, e["sources"], producer, e["not_assessable"], salt=claim["claim_id"])


def _clinvar_rows(cand: dict, bundle: dict, producer: dict) -> list[dict]:
    """The ClinVar label of each variant, written by code: recorded, never counted."""
    rows = []
    for variant in cand["variants"]:
        for key in variant.get("clinvar_documents") or []:
            doc = bundle["documents"][key]
            passages = {p["section"]: p["text"] for p in doc["passages"]}
            section = "germline_classification.description" if "germline_classification.description" in passages else "title"
            label = passages[section]
            source = {"type": "clinvar", "id": doc["id"], "published": doc.get("published"), "quote": label, "locator": section, "retrieved": doc["retrieved"], "verified": True}
            if doc.get("url"):
                source["url"] = doc["url"]
            said = f"its germline classification reads '{label}'" if section != "title" else "the record gives no germline classification"
            rows.append(_row(cand, "same_variant", ["clinvar_assertion"], [variant["variant_key"]], 0, None,
                             f"ClinVar Variation {doc['id']} is this allele; {said}. Recorded for the report; the label is never counted.", [source], producer))
    return rows


NO_PHENOTYPE = ("The case gives no observed HPO term, so whether a published finding matches this patient could not be judged; "
                "the line is not assessable, which is not a negative result.")


def _phenotype_lines(cfg: dict) -> set[str]:
    """The lines on which every kind of row that counts for a candidate must match a
    feature of the patient (phenotype_bound_tags). Without an observed term such a line
    cannot be assessed."""
    bound = set(cfg["phenotype_bound_tags"])
    return {line for line in LINES if set(cfg["row_caps_for"][line]) <= bound}


def _fillers(cand: dict, bundle: dict, covered: dict, reviewed: set[str], code: dict, agent: dict | None, cfg: dict, has_observed: bool) -> list[dict]:
    """The rows that say what was looked at where no claim made a row. Each names the
    searches of its line that were not asked and the leads that were not fetched; "every
    search was asked and answered" is written only where that is so."""
    n_docs = sum(1 for key in cand["documents"] if bundle["documents"][key]["type"] != "clinvar")
    under = f" published before {bundle['cutoff']}" if bundle.get("cutoff") else ""
    not_fetched = int(cand.get("leads_not_fetched") or 0)
    no_phenotype = set() if has_observed else _phenotype_lines(cfg)
    rows = []

    def not_asked(line: str, keys: list[str] | None) -> list[dict]:
        return [a for a in cand["line_status"][line].get("not_asked", []) if keys is None or a.get("variant_key") is None or a["variant_key"] in keys]

    def notes(line: str, keys: list[str] | None) -> str:
        parts = []
        asked = not_asked(line, keys)
        if asked:
            parts.append("Not asked: " + "; ".join(f"{a['service']} {a['purpose']} ({a['detail']})" for a in asked) + ".")
        if not_fetched:
            cap = bundle.get("max_documents_per_candidate")
            limit = f" (at most {cap} publications are fetched for a candidate)" if cap else ""
            parts.append(f"{not_fetched} further lead{' was' if not_fetched == 1 else 's were'} not fetched{limit}; nothing is said about {'it' if not_fetched == 1 else 'them'}.")
        return (" " + " ".join(parts)) if parts else ""

    def state(line: str, keys: list[str] | None = None) -> tuple[str | None, str, dict]:
        failed = cand["line_status"][line]["failed_services"]
        note = notes(line, keys)
        reasons = []
        if failed:
            reasons.append(f"Could not look: {', '.join(failed)} did not answer for this candidate.")
        if line in no_phenotype:
            reasons.append(NO_PHENOTYPE)
        if reasons:
            return " ".join(reasons), " ".join(reasons) + note, code
        if n_docs == 0:
            searched = "Every search was asked and answered" if not not_asked(line, keys) else "The searches that were asked answered"
            return None, f"{searched} and no document{under} was retrieved for this candidate.{note}", code
        if agent is None or line not in reviewed:
            reason = f"{n_docs} retrieved documents were not read: no claims file covers this line."
            return reason, reason + note, code
        return None, f"{n_docs} retrieved documents{under} were read; none was claimed as evidence on this line.{note}", agent

    def without_phenotype(line: str, reason: str) -> str:
        return f"{reason} {NO_PHENOTYPE}" if line in no_phenotype else reason

    for line in LINES:
        if line not in VARIANT_LINES:
            if not covered[line]["any"]:
                reason, rationale, producer = state(line)
                rows.append(_row(cand, line, [], [], 0, None, rationale, [], producer, reason))
            continue
        if not cand["variants"]:
            if not covered[line]["any"]:
                reason = without_phenotype(line, "The candidate names no variant.")
                rows.append(_row(cand, line, [], [], 0, None, "The candidate names a gene and no variant, so there is no variant to search for.", [], code, reason))
            continue
        open_keys = [v for v in cand["variants"] if v["variant_key"] not in covered[line]["variants"]]
        unnamed = [v["variant_key"] for v in open_keys if not v["searchable"]]
        named = [v["variant_key"] for v in open_keys if v["searchable"]]
        if unnamed:
            reason = without_phenotype(line, "Neither the candidate nor an exact ClinVar record gives an HGVS name or rsID for the variant, so the literature could not be searched for it.")
            rows.append(_row(cand, line, [], unnamed, 0, None, reason, [], code, reason))
        if named:
            reason, rationale, producer = state(line, named)
            rows.append(_row(cand, line, [], named, 0, None, rationale, [], producer, reason))
    return rows


def grade(bundle: dict, claims: dict | None, cfg: dict, *, bundle_sha256: str, similar_status: dict, skill_version: str, schema_dir: Path) -> dict:
    """Evidence rows for every candidate of the bundle, and what became of every claim."""
    if claims is not None:
        problems = claims_problems(bundle, claims, cfg, bundle_sha256)
        if problems:
            raise ClaimsError(problems)
    code = {"skill": SKILL_NAME, "version": skill_version, "model": None, "effort": None}
    agent = {"skill": SKILL_NAME, "version": skill_version, "model": claims["producer"]["model"], "effort": claims["producer"]["effort"]} if claims is not None else None
    observed = {t["hpo_id"] for t in bundle["hpo_terms"]["observed"]}
    reviewed_by: dict[str, set[str]] = {}
    for entry in (claims or {}).get("reviewed", []):
        reviewed_by.setdefault(_key(entry), set()).update(entry["lines"])
    claims_by: dict[str, list[dict]] = {}
    for claim in (claims or {}).get("claims", []):
        claims_by.setdefault(_key(claim), []).append(claim)

    rows, decisions = [], []
    for cand in sorted(bundle["candidates"], key=lambda c: c["key"]):
        evaluated = [_evaluate(c, cand, bundle, cfg, observed, similar_status) for c in sorted(claims_by.get(cand["key"], []), key=lambda c: c["claim_id"])]
        _spread_case_patient(evaluated, cfg)
        _mark_duplicates(evaluated, cfg)
        covered = {line: {"any": False, "variants": set()} for line in LINES}
        row_of: dict[str, str] = {}
        for e in evaluated:
            if e["outcome"] != "duplicate":
                row = _claim_row(e, cand, agent)
                rows.append(row)
                row_of[e["claim"]["claim_id"]] = row["evidence_id"]
                covered[row["line"]]["any"] = True
                covered[row["line"]]["variants"].update(row["variant_keys"])
        for e in evaluated:
            # a merged claim points at the row that holds its item
            evidence_id = row_of[e["duplicate_of"] if e["outcome"] == "duplicate" else e["claim"]["claim_id"]]
            decisions.append({"claim_id": e["claim"]["claim_id"], "gene_symbol": cand["gene_symbol"], "line": e["claim"]["line"], "item": " ".join(e["claim"]["item"].split()),
                              "outcome": e["outcome"], "proposed_tier": e["claim"]["proposed_tier"],
                              "tier": e["tier"] if e["outcome"] == "counted" else None, "value": e["value"] if e["outcome"] == "counted" else 0, "reasons": e["reasons"],
                              "duplicate_of": e["duplicate_of"], "evidence_id": evidence_id})
        rows.extend(_clinvar_rows(cand, bundle, code))
        rows.extend(_fillers(cand, bundle, covered, reviewed_by.get(cand["key"], set()), code, agent, cfg, bool(observed)))

    rows.sort(key=lambda r: (r["case_id"] or "", r["gene_id"], r["moi"], LINES.index(r["line"]), r["variant_keys"], r["evidence_id"]))
    schema = cio.load_schema("evidence-row", schema_dir)
    problems = cio.validate_rows(rows, schema) + cio.check_file_sources(rows, {}, schema_dir)
    minimal = [{"case_id": c["case_id"], "gene_id": c["gene_id"], "gene_symbol": c["gene_symbol"], "moi": c["moi"], "variant_key": v} for c in bundle["candidates"]
               for v in ([x["variant_key"] for x in c["variants"]] or [None])]
    problems += [f"no row for {gap['gene_symbol']} ({gap['moi']}) on {gap['line']}, variant {gap['variant_key']}" for gap in cio.missing_evidence(minimal, rows, list(LINES), schema_dir)]
    if problems:
        raise RuntimeError("literature-evidence built rows the evidence-row contract refuses: " + "; ".join(problems[:10]))
    decisions.sort(key=lambda d: d["claim_id"])
    return {"rows": rows, "decisions": decisions}
