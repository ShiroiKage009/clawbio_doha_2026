"""hpo_ontology: one HPO release in OBO format, as hpo-extractor needs it.

Reads the ``[Term]`` stanzas of an ``hp.obo`` file (identifier, name, ``is_a`` parents,
``alt_id``, ``synonym`` with its scope, ``is_obsolete``, ``replaced_by``, ``consider``)
and the release from the ``data-version`` header. Resolves an identifier to its
primary term, walks the ``is_a`` hierarchy, cuts verbatim slices for tests, and fetches
and caches the pinned release under a references root, checked against its sha256.

Imports nothing from ClawBio or from another skill.
"""

from __future__ import annotations

import datetime
import hashlib
import os
import re
import stat
import urllib.request
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

SLICE_REMARK_PREFIX = "hpo-extractor slice:"
_SYNONYM = re.compile(r'^"((?:[^"\\]|\\.)*)"\s+(EXACT|BROAD|NARROW|RELATED)\b')
_DATE = re.compile(r"(\d{4}-\d{2}-\d{2})")
_HPO_ID = re.compile(r"^HP:\d{7}$")


class OntologyError(Exception):
    """The ontology file cannot be read, fetched or trusted."""


@dataclass
class Term:
    id: str
    name: str = ""
    parents: list[str] = field(default_factory=list)
    alt_ids: list[str] = field(default_factory=list)
    synonyms: list[tuple[str, str]] = field(default_factory=list)
    obsolete: bool = False
    replaced_by: list[str] = field(default_factory=list)
    consider: list[str] = field(default_factory=list)


def normalise_label(text: str) -> str:
    """A label compared ignoring case and runs of white space."""
    return " ".join(text.split()).casefold()


def release_from_data_version(value: str) -> str | None:
    """The release date in a ``data-version`` value (``hp/releases/2025-05-06``), or None."""
    match = _DATE.search(value or "")
    if not match:
        return None
    try:
        return datetime.date.fromisoformat(match.group(1)).isoformat()
    except ValueError:
        return None


def _unescape(text: str) -> str:
    return re.sub(r"\\(.)", r"\1", text)


def _blocks(text: str) -> tuple[list[str], list[tuple[str, list[str]]]]:
    """Header lines, and (kind, lines) for each stanza, lines without their line ends."""
    header: list[str] = []
    stanzas: list[tuple[str, list[str]]] = []
    current: list[str] | None = None
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current = [line]
            stanzas.append((stripped[1:-1], current))
        elif current is None:
            header.append(line)
        else:
            current.append(line)
    return header, stanzas


def _trim(lines: list[str]) -> list[str]:
    while lines and not lines[-1].strip():
        lines = lines[:-1]
    return lines


def stanzas(text: str) -> dict[str, str]:
    """Each ``[Term]`` stanza's text (its lines joined by line feeds), by identifier."""
    out = {}
    for kind, lines in _blocks(text)[1]:
        if kind != "Term":
            continue
        lines = _trim(lines)
        term_id = next((line.partition(": ")[2].strip() for line in lines if line.startswith("id: ")), None)
        if term_id:
            out[term_id] = "\n".join(lines)
    return out


class Ontology:
    """The terms of one release, with an index of alternative identifiers."""

    def __init__(self, terms: dict[str, Term], header: list[str], name: str = "", sha256: str | None = None):
        self.terms = terms
        self.header = header
        self.name = name
        self.sha256 = sha256
        tags = {}
        for line in header:
            tag, _, value = line.partition(":")
            tags.setdefault(tag.strip(), value.strip())
        self.data_version = tags.get("data-version")
        self.release = release_from_data_version(self.data_version or "")
        self.is_slice = any(line.startswith(f"remark: {SLICE_REMARK_PREFIX}") for line in header)
        self.alt_index: dict[str, str] = {}
        for term in terms.values():
            if term.obsolete:
                continue
            for alt in term.alt_ids:
                self.alt_index.setdefault(alt, term.id)
        self._ancestors = lru_cache(maxsize=None)(self._compute_ancestors)

    def resolve(self, term_id: str) -> tuple[str | None, str]:
        """(primary identifier or None, how): ``primary``, ``alt_id``, ``obsolete`` or ``unknown``.

        A term with a stanza of its own is judged by that stanza, so an obsolete stanza
        stays obsolete even when the identifier is also listed as another term's alt_id.
        """
        term = self.terms.get(term_id)
        if term is not None:
            return (None, "obsolete") if term.obsolete else (term_id, "primary")
        if term_id in self.alt_index:
            return self.alt_index[term_id], "alt_id"
        return None, "unknown"

    def _compute_ancestors(self, term_id: str) -> frozenset[str]:
        seen: set[str] = set()
        stack = list(self.terms[term_id].parents) if term_id in self.terms else []
        while stack:
            parent = stack.pop()
            if parent in seen:
                continue
            seen.add(parent)
            if parent in self.terms:
                stack.extend(self.terms[parent].parents)
        seen.discard(term_id)
        return frozenset(seen)

    def ancestors(self, term_id: str) -> frozenset[str]:
        """Every term above ``term_id`` by ``is_a``, itself excluded."""
        return self._ancestors(term_id)

    def is_descendant_of(self, term_id: str, root: str) -> bool:
        return term_id == root or root in self.ancestors(term_id)

    def labels(self, term_id: str, scopes: list[str]) -> set[str]:
        term = self.terms.get(term_id)
        if term is None:
            return set()
        return {normalise_label(term.name)} | {normalise_label(text) for text, scope in term.synonyms if scope in scopes}

    def label_matches(self, term_id: str, label: str, scopes: list[str]) -> bool:
        return normalise_label(label) in self.labels(term_id, scopes)

    def ids_with_label(self, label: str, scopes: list[str]) -> list[str]:
        """Live terms whose name or synonym (of the given scopes) is this label, sorted."""
        wanted = normalise_label(label)
        return sorted(t.id for t in self.terms.values() if not t.obsolete and wanted in self.labels(t.id, scopes))


def parse_obo(text: str, name: str = "", sha256: str | None = None) -> Ontology:
    header, blocks = _blocks(text)
    terms: dict[str, Term] = {}
    for kind, lines in blocks:
        if kind != "Term":
            continue
        term: Term | None = None
        for line in lines[1:]:
            tag, sep, value = line.partition(": ")
            if not sep:
                continue
            value = value.strip()
            if tag == "id":
                term = Term(id=value)
            elif term is None:
                continue
            elif tag == "name":
                term.name = _unescape(value)
            elif tag == "is_a":
                term.parents.append(value.split()[0])
            elif tag == "alt_id":
                term.alt_ids.append(value.split()[0])
            elif tag == "synonym":
                match = _SYNONYM.match(value)
                if match:
                    term.synonyms.append((_unescape(match.group(1)), match.group(2)))
            elif tag == "is_obsolete":
                term.obsolete = value == "true"
            elif tag == "replaced_by":
                term.replaced_by.append(value.split()[0])
            elif tag == "consider":
                term.consider.append(value.split()[0])
        if term is not None:
            terms[term.id] = term
    if not terms:
        raise OntologyError(f"{name or 'the ontology'} holds no [Term] stanza")
    return Ontology(terms, header, name=name, sha256=sha256)


def load_obo(path: Path) -> Ontology:
    path = Path(path)
    try:
        data = path.read_bytes()
    except OSError as error:
        raise OntologyError(f"cannot read {path.name}: {error}") from error
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise OntologyError(f"{path.name} is not UTF-8: {error}") from error
    return parse_obo(text, name=path.name, sha256=hashlib.sha256(data).hexdigest())


def write_slice(text: str, ids: list[str], remark: str) -> str:
    """A slice of an OBO text: its header, a remark naming the slice, and the stanzas of
    ``ids`` with every ``is_a`` ancestor and every ``replaced_by`` target, copied
    verbatim and in the source's order. The result does not depend on the order of ``ids``."""
    source = parse_obo(text)
    wanted: set[str] = set()
    stack = list(ids)
    while stack:
        term_id = stack.pop()
        if term_id in wanted or term_id not in source.terms:
            continue
        wanted.add(term_id)
        term = source.terms[term_id]
        stack.extend(term.parents)
        stack.extend(term.replaced_by)
    missing = sorted(set(ids) - set(source.terms))
    if missing:
        raise OntologyError(f"not in the source: {missing}")
    header, blocks = _blocks(text)
    header = _trim(header)
    total = sum(1 for kind, _ in blocks if kind == "Term")
    out = header + [f"remark: {SLICE_REMARK_PREFIX} {len(wanted)} of {total} [Term] stanzas of this release, copied verbatim with their is_a ancestors and replaced_by targets. {remark}".rstrip(), ""]
    for term_id, stanza in stanzas(text).items():
        if term_id in wanted:
            out += [stanza, ""]
    return "\n".join(out)


def _download(url: str, dest: Path, timeout: float) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "clawbio-hpo-extractor"})
    with urllib.request.urlopen(request, timeout=timeout) as response, open(dest, "wb") as handle:  # noqa: S310 (pinned https URL)
        while chunk := response.read(1 << 20):
            handle.write(chunk)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def release_path(refs_dir: Path, release: str) -> Path:
    return Path(refs_dir).expanduser() / "hpo" / f"v{release}" / "hp.obo"


def ensure_release(refs_dir: Path, *, release: str, url: str, sha256: str, size: int | None, timeout: float, downloader=None) -> Path:
    """The pinned ``hp.obo`` under ``<refs_dir>/hpo/v<release>/``, fetched once.

    A cached file is used only when its sha256 is the pinned one; a changed file is
    refused, not replaced. A download goes to a ``.part`` file, is checked against the
    size and sha256, then renamed and made read-only.
    """
    target = release_path(refs_dir, release)
    if target.exists():
        found = _sha256(target)
        if found != sha256:
            raise OntologyError(f"{target.name} under the references root has sha256 {found}, not the pinned {sha256}; remove it or point --hpo-obo at the file you mean")
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    part = target.with_name(target.name + ".part")
    try:
        (downloader or _download)(url, part, timeout)
    except OSError as error:
        part.unlink(missing_ok=True)
        raise OntologyError(f"cannot fetch HPO release {release} from {url}: {error}") from error
    if size is not None and part.stat().st_size != size:
        found_size = part.stat().st_size
        part.unlink(missing_ok=True)
        raise OntologyError(f"fetched {found_size} bytes from {url}, the release metadata says {size}")
    found = _sha256(part)
    if found != sha256:
        part.unlink(missing_ok=True)
        raise OntologyError(f"fetched file has sha256 {found}, not the pinned {sha256}")
    os.replace(part, target)
    target.chmod(stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    return target


def valid_id_format(term_id: str) -> bool:
    return bool(_HPO_ID.match(term_id))
