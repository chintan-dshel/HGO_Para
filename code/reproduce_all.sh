#!/usr/bin/env bash
# reproduce_all.sh — Bash wrapper for the master reproduction script.
#
# Usage:
#   bash code/reproduce_all.sh [--skip-sobol] [--skip-recovery] [--skip-profile]
#
# Requirements: Python 3.11+ with dependencies from requirements.txt or environment.yml
# Runtime:      ~30 minutes on a modern 4-core machine.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON="${PYTHON:-python}"

echo "HGO Identifiability — reproduction script"
echo "Repo root: ${REPO_ROOT}"
echo ""

cd "${REPO_ROOT}"
"${PYTHON}" code/reproduce_all.py "$@"
