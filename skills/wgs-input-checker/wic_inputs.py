"""Find the case's files: in a folder laid out as nf-core/raredisease 4.0.0 writes its results
(file name patterns in wic_defaults.json), from explicit paths, or both.

The inventory:
  pedigree      Path or None
  vcfs          [{variant_class, selection, path}]
  alignments    [Path] (BAM or CRAM)
  tool_outputs  {kind: [{path, sample} or {path, case}]}
"""

from __future__ import annotations

import re
from pathlib import Path

INDEX_SUFFIXES = (".tbi", ".csi", ".bai", ".crai", ".md5")


class InputsError(ValueError):
    pass


def _existing(path: Path, what: str) -> Path:
    path = Path(path)
    if not path.is_file():
        raise InputsError(f"{what} {path.name}: not found")
    return path.resolve()


def _match_tool(name: str, patterns: dict) -> tuple[str, dict] | None:
    for kind, pattern in patterns.items():
        match = re.match(pattern, name)
        if match:
            return kind, match.groupdict()
    return None


def _match_vcf(name: str, patterns: dict) -> tuple[str, str | None] | None:
    for variant_class, pattern in patterns.items():
        match = re.match(pattern, name)
        if match:
            return variant_class, match.groupdict().get("selection")
    return None


def _tool_entry(path: Path, groups: dict) -> dict:
    entry = {"path": path}
    if "sample" in groups:
        entry["sample"] = groups["sample"]
    if "case" in groups:
        entry["case"] = groups["case"]
    return entry


def collect(defaults: dict, *, input_dir: Path | None = None, ped: Path | None = None, vcfs: dict | None = None,
            alignments: list | None = None, tool_outputs: list | None = None) -> dict:
    """The inventory of the case. ``vcfs`` maps a variant class to its paths. A folder is
    scanned recursively; explicit paths are added, and an explicit PED replaces the folder's."""
    vcf_patterns = defaults["variant_vcf_patterns"]
    tool_patterns = dict(defaults["tool_output_patterns"])
    alignment_pattern = tool_patterns.pop("alignment")
    pedigree_pattern = tool_patterns.pop("pedigree")
    inv = {"pedigree": None, "vcfs": [], "alignments": [], "tool_outputs": {}}
    seen: set = set()

    def add_tool(path: Path, kind: str, groups: dict) -> None:
        if path in seen:
            return
        seen.add(path)
        inv["tool_outputs"].setdefault(kind, []).append(_tool_entry(path, groups))

    def add_vcf(path: Path, variant_class: str, selection: str | None) -> None:
        if path in seen:
            return
        seen.add(path)
        inv["vcfs"].append({"variant_class": variant_class, "selection": selection, "path": path})

    def add_alignment(path: Path) -> None:
        if path not in seen:
            seen.add(path)
            inv["alignments"].append(path)

    if input_dir is not None:
        folder = Path(input_dir)
        if not folder.is_dir():
            raise InputsError(f"--input {folder.name}: not a folder")
        peds = []
        for path in sorted(p.resolve() for p in folder.rglob("*") if p.is_file()):
            name = path.name
            if name.endswith(INDEX_SUFFIXES):
                continue
            if re.match(pedigree_pattern, name):
                peds.append(path)
                continue
            found = _match_vcf(name, vcf_patterns)
            if found:
                add_vcf(path, *found)
                continue
            if re.match(alignment_pattern, name) and not name.endswith(tuple(defaults["ignored_alignment_suffixes"])):
                add_alignment(path)
                continue
            tool = _match_tool(name, tool_patterns)
            if tool:
                add_tool(path, *tool)
        if len(peds) > 1:
            raise InputsError(f"more than one pedigree file in the folder: {[p.name for p in peds]}; name one with --ped")
        if peds:
            inv["pedigree"] = peds[0]

    if ped is not None:
        inv["pedigree"] = _existing(ped, "--ped")
    for variant_class, paths in (vcfs or {}).items():
        for raw in paths:
            path = _existing(raw, f"the {variant_class} VCF")
            found = _match_vcf(path.name, vcf_patterns)
            add_vcf(path, variant_class, found[1] if found and found[0] == variant_class else None)
    for raw in alignments or []:
        path = _existing(raw, "--alignment")
        if path.suffix.lower() not in (".bam", ".cram"):
            raise InputsError(f"--alignment {path.name}: give a .bam or .cram file")
        add_alignment(path)
    for raw in tool_outputs or []:
        path = _existing(raw, "--tool-output")
        tool = _match_tool(path.name, tool_patterns)
        if tool is None:
            raise InputsError(f"--tool-output {path.name}: not a file name this skill recognises (wic_defaults.json tool_output_patterns)")
        add_tool(path, *tool)
    for entries in inv["tool_outputs"].values():
        entries.sort(key=lambda e: str(e["path"]))
    inv["vcfs"].sort(key=lambda v: (v["variant_class"], v["selection"] or "", str(v["path"])))
    inv["alignments"].sort(key=str)
    return inv
