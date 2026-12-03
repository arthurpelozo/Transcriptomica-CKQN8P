#!/usr/bin/env bash
# Inputs: config/samples.tsv, Raw_Data; outputs/logs/provenance carry a run ID.
# Python version, arguments and SHA256 are recorded by the Python entrypoint.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
exec python3 "$root/scripts/00_inventory.py" "$@"
