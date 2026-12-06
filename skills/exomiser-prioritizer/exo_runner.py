"""What exomiser-prioritizer hands Exomiser 15.1.0: the analysis file, a version 1 Phenopacket,
the Java command line, and the check of the installation and its data.

The analysis steps and their values are those of examples/preset-exome-analysis.yml in
exomiser-cli-15.1.0; the command-line options are those of its README, CHANGELOG ('--sample
--output, --vcf, --batch, --preset --assembly --ped') and examples/test-analysis-batch-commands.txt;
the system properties are the names of its application.properties.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import yaml

SOURCES = ("human", "mouse", "fish", "ppi")
# examples/*.yml of exomiser-cli-15.1.0: 'hg19 or hg38 - ensure that the application has been
# configured to run the specified assembly otherwise it will halt.'
ASSEMBLIES = {"GRCh38": "hg38", "GRCh37": "hg19", "hg38": "hg38", "hg19": "hg19"}
BUILD_OF = {"hg38": "GRCh38", "hg19": "GRCh37"}
OUTPUT_FORMAT = "JSON,TSV_GENE,TSV_VARIANT"


class RunnerError(ValueError):
    """A setting or an input the runner refuses; the message says which."""


# ---------------------------------------------------------------- analysis


def check_hiphive_run_params(value) -> list[str]:
    """The hiPHIVE sources named by runParams: '' is all four (Exomiser's default); otherwise a
    comma-separated subset of human, mouse, fish and ppi, each at most once."""
    if not isinstance(value, str):
        raise RunnerError(f"hiPHIVE runParams must be a text, not {value!r}")
    if value == "":
        return list(SOURCES)
    parts = value.split(",")
    if any(p not in SOURCES for p in parts) or len(set(parts)) != len(parts):
        raise RunnerError(f"hiPHIVE runParams {value!r} is not a comma-separated subset of {', '.join(SOURCES)}")
    return parts


def analysis_document(analysis: dict, run_params: str) -> dict:
    """The analysis file: the bundled exome preset, step for step, with runParams set only for
    a source subset."""
    check_hiphive_run_params(run_params)
    hiphive = {"runParams": run_params} if run_params else {}
    return {
        "analysisMode": analysis["analysisMode"],
        "inheritanceModes": dict(analysis["inheritanceModes"]),
        "frequencySources": list(analysis["frequencySources"]),
        "pathogenicitySources": list(analysis["pathogenicitySources"]),
        "steps": [
            {"geneBlacklistFilter": {}},
            {"failedVariantFilter": {}},
            {"alleleBalanceFilter": {}},
            {"variantEffectFilter": {"remove": list(analysis["variantEffectFilterRemove"])}},
            {"frequencyFilter": {"maxFrequency": analysis["maxFrequency"]}},
            {"pathogenicityFilter": {"keepNonPathogenic": analysis["keepNonPathogenic"]}},
            {"inheritanceFilter": {}},
            {"omimPrioritiser": {}},
            {"hiPhivePrioritiser": hiphive},
        ],
    }


def analysis_text(doc: dict) -> str:
    head = "# Written by exomiser-prioritizer from examples/preset-exome-analysis.yml of exomiser-cli-15.1.0.\n---\n"
    return head + yaml.safe_dump(doc, sort_keys=False, default_flow_style=None, width=120)


# ------------------------------------------------------------ phenopackets


def phenopacket_version(doc: dict) -> str | None:
    version = (doc.get("metaData") or {}).get("phenopacketSchemaVersion")
    return None if version is None else str(version)


def phenopacket_v1(doc: dict) -> dict:
    """A version 1 copy of a version 2 Phenopacket (contracts/README.md, 'phenopacket/1.0'):
    'excluded' becomes 'negated'; files, ages and onsets are dropped, since Exomiser reads the
    VCF from the command line and scores terms only."""
    subject = {"id": doc["subject"]["id"]}
    if doc["subject"].get("sex"):
        subject["sex"] = doc["subject"]["sex"]
    features = []
    for f in doc["phenotypicFeatures"]:
        entry = {"type": {"id": f["type"]["id"], "label": f["type"].get("label", "")}}
        if f.get("excluded"):
            entry["negated"] = True
        features.append(entry)
    meta = doc.get("metaData") or {}
    return {"id": doc.get("id", subject["id"]), "subject": subject, "phenotypicFeatures": features,
            "metaData": {"created": meta.get("created"), "createdBy": meta.get("createdBy", "exomiser-prioritizer"),
                         "resources": list(meta.get("resources") or []), "phenopacketSchemaVersion": "1.0"}}


def phenopacket_v1_from_terms(rows: list[dict], subject_id: str, sex: str | None, created: str) -> dict:
    """A version 1 Phenopacket from the proband's rows of hpo_terms.tsv (hpo-terms/1.0)."""
    proband = [r for r in rows if r["subject"] == "proband"]
    if not proband:
        raise RunnerError("hpo_terms.tsv holds no proband term")
    features = []
    for r in proband:
        entry = {"type": {"id": r["hpo_id"], "label": r["hpo_label"]}}
        if r["status"] == "excluded":
            entry["negated"] = True
        features.append(entry)
    subject = {"id": subject_id, **({"sex": sex} if sex else {})}
    return {"id": proband[0].get("case_id") or subject_id, "subject": subject, "phenotypicFeatures": features,
            "metaData": {"created": created, "createdBy": "exomiser-prioritizer", "resources": [], "phenopacketSchemaVersion": "1.0"}}


def read_obo(path: Path) -> dict:
    """The terms, alternative identifiers and obsolete terms of an hp.obo, and its data-version."""
    release, terms, alt, obsolete = None, set(), set(), set()
    current = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("data-version:") and release is None:
            release = line.split(":", 1)[1].strip()
        elif line == "[Term]":
            current = "term"
        elif line.startswith("[") and line.endswith("]"):
            current = None
        elif current == "term" and line.startswith("id: "):
            ident = line[4:].strip()
            terms.add(ident)
        elif current == "term" and line.startswith("alt_id: "):
            alt.add(line[8:].strip())
        elif current == "term" and line.strip() == "is_obsolete: true":
            obsolete.add(ident)
    return {"release": release, "terms": terms - obsolete, "alt": alt, "obsolete": obsolete}


def unknown_terms(ids: list[str], hpo: dict) -> dict[str, str]:
    """Terms that Exomiser's HPO does not hold as a current term or an alternative identifier."""
    out = {}
    for ident in ids:
        if ident in hpo["obsolete"]:
            out[ident] = "obsolete"
        elif ident not in hpo["terms"] and ident not in hpo["alt"]:
            out[ident] = "not in Exomiser's HPO"
    return out


# ------------------------------------------------------------------ command


def java_command(*, java: str, xmx: str, jar: Path, data_dir: Path, data_version: str, assembly: str, analysis: Path, vcf: Path,
                 ped: Path | None, sample: Path, out_dir: Path, prefix: str) -> list[str]:
    """The Java command of one analysis. Data settings go in as -D system properties before
    -jar (the step 0.5 smoke run failed with them as Spring options); only the run's assembly
    is configured."""
    if assembly not in BUILD_OF:
        raise RunnerError(f"assembly {assembly!r} is not hg19 or hg38")
    cmd = [java, f"-Xmx{xmx}", f"-Dexomiser.data-directory={data_dir}", f"-Dexomiser.{assembly}.data-version={data_version}",
           f"-Dexomiser.phenotype.data-version={data_version}", "-jar", str(jar), "analyse",
           "--analysis", str(analysis), "--sample", str(sample), "--vcf", str(vcf), "--assembly", assembly]
    if ped is not None:
        cmd += ["--ped", str(ped)]
    cmd += ["--output-directory", str(out_dir), "--output-filename", prefix, "--output-format", OUTPUT_FORMAT]
    return cmd


def java_major(text: str) -> int | None:
    """The major version in the output of 'java -version' ('1.8' counts as 8)."""
    m = re.search(r'version "(\d+)(?:\.(\d+))?', text)
    if not m:
        return None
    major = int(m[1])
    return int(m[2]) if major == 1 and m[2] else major


def check_install(*, home: Path | None, data_dir: Path | None, java: str, defaults: dict) -> list[dict]:
    """One item per thing a run needs: Java, the jar, and the data files of the phenotype
    release and of each assembly."""
    items = []
    version, dv = defaults["exomiser_version"], defaults["data_version"]
    try:
        proc = subprocess.run([java, "-version"], capture_output=True, text=True, timeout=60)
        major = java_major(proc.stderr + proc.stdout)
        ok = major is not None and major >= defaults["java_min_major"]
        items.append({"item": "java", "ok": ok, "detail": f"{java}: major version {major}; Exomiser {version} needs {defaults['java_min_major']} or above"})
    except (OSError, subprocess.SubprocessError) as error:
        items.append({"item": "java", "ok": False, "detail": f"{java}: cannot run ({error}); give --java or put Java {defaults['java_min_major']}+ on PATH"})
    if home is None:
        items.append({"item": "jar", "ok": False, "detail": "no Exomiser home: give --exomiser-home or set EXOMISER_HOME"})
    else:
        jar = Path(home) / f"exomiser-cli-{version}.jar"
        items.append({"item": "jar", "ok": jar.is_file(), "detail": f"{jar.name} {'found' if jar.is_file() else 'missing'} in {Path(home).name}"})
    files = defaults["required_data_files"]
    groups = [("phenotype", [rel.format(v=dv) for rel in files["phenotype"]])]
    groups += [(a, [rel.format(v=dv, a=a) for rel in files["assembly"]]) for a in ("hg38", "hg19")]
    for name, rels in groups:
        label = f"data {name} {dv}"
        if data_dir is None:
            items.append({"item": label, "ok": False, "detail": "no data folder: give --exomiser-data or set EXOMISER_DATA_DIRECTORY"})
            continue
        missing = [rel for rel in rels if not (Path(data_dir) / rel).is_file() or (Path(data_dir) / rel).stat().st_size == 0]
        items.append({"item": label, "ok": not missing, "detail": f"missing or empty: {', '.join(missing)}" if missing else f"{len(rels)} files present"})
    return items
