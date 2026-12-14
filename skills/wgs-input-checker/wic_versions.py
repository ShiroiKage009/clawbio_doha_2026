"""Tool versions stated by the user in a table (--versions), for QC files that came without a
pipeline's software-versions file.

The table is tab-separated with a header row; the columns named 'tool' and 'version' are read
and any other column is ignored. A row states the version of the tool whose name qc.json (or
must_review.tsv) writes in its 'tool' field, spelled exactly so (STATED_TOOLS). This is the
layout of the versions table kept beside the QC files of the 1000 Genomes CEU trio run
(/data/runs/trio-qc/versions/tool_versions.tsv, 2026-12-14). Nothing is guessed: a tool that no
row names keeps the version its pipeline file gives, or 'unknown'.
"""

from __future__ import annotations

import csv
from pathlib import Path

# The 'tool' each check of this skill writes, and the key of nf-core/raredisease's
# software-versions file that 0.1.0 already read for it. The three must-review tools whose
# version also says whether the pipeline ran them (MitoSAlt, mt_deletion_script,
# SMNCopyNumberCaller) are left out: a stated version must not stand for a run.
STATED_TOOLS = {
    "peddy": "peddy",
    "ngs-bits SampleGender": "ngs-bits",
    "GATK CalculateContamination": "gatk4",
    "VerifyBamID2": "verifybamid2",
    "mosdepth": "mosdepth",
    "ExpansionHunter": "expansionhunter",
    "Stranger": "stranger",
}


class VersionsError(ValueError):
    pass


def read_versions_table(path: Path) -> dict[str, list[str]]:
    """{tool: [versions, in row order]}; a row with an empty version cell states nothing."""
    path = Path(path)
    with open(path, newline="", encoding="utf-8") as handle:
        rows = [r for r in csv.reader(handle, delimiter="\t") if any(c.strip() for c in r)]
    header = [c.strip().lstrip("#") for c in rows[0]] if rows else []
    if "tool" not in header or "version" not in header:
        raise VersionsError(f"{path.name}: needs a tab-separated header row with the columns 'tool' and 'version' (found {header})")
    t, v = header.index("tool"), header.index("version")
    table: dict[str, list[str]] = {}
    for row in rows[1:]:
        tool = row[t].strip() if len(row) > t else ""
        version = row[v].strip() if len(row) > v else ""
        if tool and version:
            table.setdefault(tool, []).append(version)
    return table


def _item(status: str, detail: str) -> dict:
    return {"check": "tool versions", "subject": "--versions", "status": status, "detail": detail}


def merge(nfcore: dict, table: dict[str, list[str]] | None, *, source_name: str | None) -> tuple[dict, list[dict]]:
    """(versions keyed as the pipeline's file keys them, input-check items). A stated version
    fills a tool the pipeline file does not name; one that disagrees with it, or two rows of one
    tool with different versions, fail and fill nothing."""
    versions = dict(nfcore)
    if table is None:
        return versions, []
    items, used = [], []
    for tool in sorted(table):
        if tool not in STATED_TOOLS:
            continue
        stated = sorted(set(table[tool]))
        key = STATED_TOOLS[tool]
        if len(stated) > 1:
            items.append(_item("fail", f"{source_name} gives {tool} more than one version: {', '.join(stated)}"))
            continue
        if key in nfcore and nfcore[key] != stated[0]:
            items.append(_item("fail", f"{source_name} gives {tool} {stated[0]}; the pipeline's software-versions file gives {nfcore[key]}"))
            continue
        versions[key] = stated[0]
        used.append(f"{tool} {stated[0]}")
    unused = sorted(t for t in table if t not in STATED_TOOLS)
    if not any(i["status"] == "fail" for i in items):
        detail = f"{source_name}: versions stated for {', '.join(used) or 'no tool this skill writes'}"
        if unused:
            detail += f"; rows not used (no check of this skill names that tool): {', '.join(unused)}"
        items.append(_item("pass", detail))
    return versions, items
