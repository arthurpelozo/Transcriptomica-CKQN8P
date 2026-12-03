#!/usr/bin/env bash
# FINALIDADE: instalar ferramentas de RNA-seq em um ambiente isolado no Linux/WSL.
# ENTRADA: env/processing.yml. SAIDAS: ambiente Linux, log e lista de pacotes.
# Execute na raiz: bash scripts/setup_processing.sh
# Nao altera o R do Windows nem instala pacotes no Python global.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
runtime_dir="${CKQN8P_RUNTIME:-${XDG_DATA_HOME:-$HOME/.local/share}/ckqn8p}"
run_id="setup_processing_$(date -u +%Y%m%dT%H%M%SZ)_$$"
mkdir -p "$project_root/logs/$run_id" "$project_root/provenance/$run_id" "$runtime_dir/bootstrap"
exec > >(tee "$project_root/logs/$run_id/setup_processing.log") 2>&1
trap 'echo "ERRO: instalacao interrompida na linha $LINENO." >&2' ERR

# Binarios e milhares de arquivos pequenos funcionam melhor no disco Linux do WSL.
# Os dados brutos continuam no projeto em C:, acessados pelo caminho /mnt/c/...
if [[ ! -x "$runtime_dir/bootstrap/bin/micromamba" ]]; then
  archive="$runtime_dir/bootstrap/micromamba.tar.bz2"
  curl --fail --location --retry 3 'https://micro.mamba.pm/api/micromamba/linux-64/latest' -o "$archive"
  sha256sum "$archive" > "$project_root/provenance/$run_id/micromamba_download.sha256"
  tar -xjf "$archive" -C "$runtime_dir/bootstrap" bin/micromamba
fi
manager="$runtime_dir/bootstrap/bin/micromamba"
export MAMBA_ROOT_PREFIX="$runtime_dir/mamba"
env_prefix="$runtime_dir/processing"
"$manager" --version

# Um ambiente existente e preservado: nao fazemos atualizacoes silenciosas.
if [[ ! -d "$env_prefix/conda-meta" ]]; then
  "$manager" create -y --strict-channel-priority -p "$env_prefix" -f "$project_root/env/processing.yml"
else
  echo "Ambiente existente: $env_prefix"
fi
"$manager" list -p "$env_prefix" --explicit > "$project_root/provenance/$run_id/processing-explicit.txt"
"$manager" list -p "$env_prefix" --json > "$project_root/provenance/$run_id/processing-packages.json"
"$env_prefix/bin/python" -c 'import pysam,yaml; print("Python e bibliotecas carregados.")'
echo "CONCLUIDO. Ambiente: $env_prefix"
