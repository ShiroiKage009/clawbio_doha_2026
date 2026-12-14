# Monogenic variant prioritisation for ClawBio

Skills that rank candidate genes for a monogenic disease from trio whole-genome sequencing,
blood RNA-seq and a medical report, built as add-ons to [ClawBio](https://github.com/ClawBio/ClawBio). Each skill works on
its own; a workflow that chains them comes later.

This repository holds only this project's work. ClawBio itself is the `ClawBio/` submodule,
pinned at upstream commit [`43addedb3ef85242b0b0026cfb83314d0c076c85`](https://github.com/ClawBio/ClawBio/commit/43addedb3ef85242b0b0026cfb83314d0c076c85) of `https://github.com/ClawBio/ClawBio.git`. Our skills use ClawBio's runner,
reporting and reproducibility code, so they run inside a ClawBio tree that `setup.sh` builds.

## Skills

| # | Skill | State | Version |
|---|---|---|---|
| 10 | [`monogenic-evidence-integrator`](skills/monogenic-evidence-integrator/) | released 2026-12-06 | 0.1.0 |
| 12 | [`synthetic-case-builder`](skills/synthetic-case-builder/) | released 2026-12-07 | 0.3.1 |
| 9 | [`rna-evidence-linker`](skills/rna-evidence-linker/) | built 2026-12-06 | 0.1.1 |
| 1 | [`hpo-extractor`](skills/hpo-extractor/) | released 2026-12-06 | 0.3.0 |
| 5 | [`gene-knowledge-lookup`](skills/gene-knowledge-lookup/) | released 2026-12-06 | 0.1.1 |
| 4 | [`literature-evidence`](skills/literature-evidence/) | 0.2.0 merged 2026-12-14 | 0.2.0 |
| 6 | [`cellxgene-census-fetch`](skills/cellxgene-census-fetch/) | released 2026-12-06 | 0.1.0 (0.1.1 merged) |
| 7 | [`phenotype-expression-matcher`](skills/phenotype-expression-matcher/) | 0.1.1 merged 2026-12-14 | 0.1.1 |
| 3 | [`exomiser-prioritizer`](skills/exomiser-prioritizer/) | built 2026-12-07 | 0.1.1 |
| 11 | `monogenic-case-orchestrator` | waits for the user's go-ahead |  |

States: *built* means merged after gate 1; *released* means gate 2 passed and the version is
tagged `<skill>-v<version>`. The full board, with known limits and next steps, is
[docs/BUILD_STATUS.md](docs/BUILD_STATUS.md); the design is [docs/PLAN.md](docs/PLAN.md).

## Where things are

| Path | What |
|---|---|
| `skills/` | Our skills, one folder each: `SKILL.md` (method), code, `tests/`, `VALIDATION.md` |
| `contracts/` | The file formats the skills exchange: schemas, examples, `README.md` with the rules |
| `tools/` | Project tooling: contract checks, standalone check, repository check, download queue, this export |
| `tests/` | Tests for `tools/` and the contracts |
| `docs/` | Plan, build board, machine set-up report, agent instructions |
| `conf/` | Download list, container images, machine config, test baseline |
| `.claude/` | Subagent definitions and model settings used to build the skills |
| `showcase/` | Presentation: slide deck sources, pitch script and a demo runner |
| `integration/` | `clawbio.patch` (our edits to upstream files: skill registration, dependencies) and `layout.tsv` |
| `ClawBio/` | Upstream ClawBio, pinned |

## Run it

```bash
git clone --recursive <this repository>
cd <this repository>
./setup.sh                      # needs git and uv; builds workspace/
cd workspace
uv run python clawbio.py list
uv run python clawbio.py run <skill> --demo --output /tmp/demo-<skill>
uv run pytest skills/<skill>/tests -q
```

`workspace/` is a git worktree of the submodule with our files copied in and the patch applied,
so `git -C workspace status` shows exactly what this project adds to ClawBio. It is not
tracked here; edit the files in this repository, not in `workspace/`.

## Data

Demo and test data are synthetic, with reserved fake identifiers. No patient data is in this
repository. Reports are written by the skills and carry this disclaimer:

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

---

Generated from branch `monogenic` at `6672bba2872b7609f14e61493797529248f83876` of the project's working fork by `tools/export_clean_repo.py`.
