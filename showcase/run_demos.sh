#!/usr/bin/env bash
# Rerun the demos behind showcase/funders-5min.md and the slide deck. Synthetic data only.
# Run from the repository root. Outputs go to /data/scratch/showcase/ (override with SHOWCASE_OUT).
# Skills not on this checkout are exported from their branches into $OUT/src and run from there,
# so nothing under skills/ in the checkout is touched.
set -euo pipefail

OUT="${SHOWCASE_OUT:-/data/scratch/showcase}"
SRC="$OUT/src"
mkdir -p "$OUT"
rm -rf "$SRC"
mkdir -p "$SRC"

export_skill() {  # export_skill <branch> <skill folder name>
  git archive "$1" "skills/$2" | tar -x -C "$SRC"
}

# Skill 12, synthetic-case-builder 0.1.0 (released; on this checkout)
uv run python clawbio.py run synthetic-cases --demo --output "$OUT/synthetic-cases"

# Skill 1, hpo-extractor 0.1.2 (release candidate on its branch; 0.1.0 is merged)
export_skill skill/hpo-extractor hpo-extractor
uv run python "$SRC/skills/hpo-extractor/hpo_extractor.py" --demo --output "$OUT/hpo"

# Skill 9, rna-evidence-linker 0.1.1 (merged into monogenic)
export_skill monogenic rna-evidence-linker
uv run python "$SRC/skills/rna-evidence-linker/rna_evidence_linker.py" --demo --output "$OUT/rna"

# Skill 5, gene-knowledge-lookup (built on its branch; replays recorded public responses)
export_skill skill/gene-knowledge-lookup gene-knowledge-lookup
uv run python "$SRC/skills/gene-knowledge-lookup/gene_knowledge_lookup.py" --demo --output "$OUT/gene-lookup"

# Skill 10, monogenic-evidence-integrator 0.1.0 (released; on monogenic)
export_skill monogenic monogenic-evidence-integrator
uv run python "$SRC/skills/monogenic-evidence-integrator/monogenic_evidence_integrator.py" \
  --demo --output "$OUT/integrator"

echo "Reports:"
for d in synthetic-cases hpo rna gene-lookup integrator; do echo "  $OUT/$d/report.md"; done
