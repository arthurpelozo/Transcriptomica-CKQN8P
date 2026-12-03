#!/usr/bin/env bash
# Inputs: sample manifest and vendor BAMs; outputs include literal BAM headers.
# No samtools installation required for this bounded header/prefix inspection.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
exec python3 "$root/scripts/01_reference_audit.py" "$@"
