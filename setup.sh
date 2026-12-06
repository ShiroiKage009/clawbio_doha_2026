#!/usr/bin/env bash
# Build workspace/: upstream ClawBio at the pinned commit, plus this project's files and patch.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
if [ -e workspace ]; then
  echo "workspace/ already exists. To rebuild: git -C ClawBio worktree remove --force \"$ROOT/workspace\"" >&2
  exit 1
fi
git submodule update --init ClawBio
git -C ClawBio worktree add --detach "$ROOT/workspace" HEAD
while IFS=$'\t' read -r src dst; do
  case "$src" in ''|'#'*) continue ;; esac
  mkdir -p "workspace/$(dirname "$dst")"
  cp -p "$src" "workspace/$dst"
done < integration/layout.tsv
if [ -s integration/clawbio.patch ]; then
  git -C workspace apply "$ROOT/integration/clawbio.patch"
fi
cd workspace
uv sync
uv run python scripts/generate_catalog.py
echo "workspace ready: cd workspace && uv run python clawbio.py list"
