"""Extrai informações já existentes e prepara as pequenas entradas do Galaxy.

Uso: python scripts/galaxy/prepare_inputs.py
Não reprocessa FASTQ/BAM nem faz expressão diferencial. As frações da matriz
vendor são preservadas. A associação sempre usa sample_id, nunca a posição
em que uma amostra aparece no relatório HTML ou no nome ordenado dos arquivos.
"""

from pathlib import Path
from datetime import datetime, timezone
import base64
import csv
import gzip
import hashlib
import json
import math
import re
import shutil

ROOT = Path(__file__).resolve().parents[2]
GALAXY = ROOT / "galaxy"
VENDOR = ROOT / "Raw_Data/CKQN8P_results"


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def plot_by_sample(data, key):
    """Converte samples + vetores por categoria em dicionário por ID exato."""
    dataset = data[key]["datasets"][0]
    names = dataset["samples"]
    if len(set(names)) != len(names):
        raise ValueError(f"Series duplicadas no grafico {key}")
    result = {name: {} for name in names}
    for category in dataset["cats"]:
        if len(category["data"]) != len(names):
            raise ValueError(f"Vetor inconsistente no grafico {key}")
        for name, value in zip(names, category["data"]):
            result[name][category["name"]] = float(value)
    return result


def main():
    meta = GALAXY / "metadata"
    benchmark = GALAXY / "vendor_benchmark"
    for path in [meta, benchmark]:
        path.mkdir(parents=True, exist_ok=True)
    manifest = ROOT / "config/samples.tsv"
    samples = read_tsv(manifest)
    ids = [row["sample_id"] for row in samples]
    if ids != [f"CKQN8P_{n}" for n in range(1, 17)]:
        raise ValueError("Manifesto deve listar as 16 amostras na ordem numerica")
    for row in samples:
        if not (ROOT / row["fastq_path"]).is_file():
            raise FileNotFoundError(row["fastq_path"])
    frozen = meta / "samples_frozen_v1.tsv"
    if frozen.exists() and sha256(frozen) != sha256(manifest):
        raise ValueError("Manifesto mudou: manter v1 e criar uma nova versao revisada")
    if not frozen.exists():
        shutil.copyfile(manifest, frozen)
    # Congelar bytes não equivale a confirmar informações experimentais pendentes.
    freeze = {"file": frozen.relative_to(ROOT).as_posix(), "sha256": sha256(frozen),
              "source": "config/samples.tsv", "sample_count": len(samples),
              "experimental_review": "PENDING", "independence_pairing_batch": "TO_CONFIRM"}
    (meta / "manifest_freeze.json").write_text(json.dumps(freeze, indent=2)+"\n", encoding="utf-8")
    write_tsv(meta / "samples_galaxy.tsv", ["sample_id", "group"],
              ({"sample_id": r["sample_id"], "group": r["group"]} for r in samples))
    contrasts = read_tsv(ROOT / "config/contrasts.tsv")
    if len(contrasts) != 5:
        raise ValueError("Esperados quatro contrastes e uma interacao")
    # O wrapper IUC edgeR lê apenas a primeira coluna com header=TRUE.
    # Portanto o arquivo técnico abaixo contém expressões, não nomes/coeficientes.
    write_tsv(meta / "contrasts_galaxy.tsv", ["contrast"],
              ({"contrast": r["contrast_formula"].replace(" ", "")} for r in contrasts))
    shutil.copyfile(ROOT / "config/contrasts.tsv", meta / "contrasts_named.tsv")

    html = VENDOR / "CKQN8P-multiqc-report.html"
    match = re.search(r'<script[^>]+id="mqc_compressed_plotdata"[^>]*>(.*?)</script>',
                      html.read_text(encoding="utf-8"), re.S)
    if match is None:
        raise ValueError("Bloco MultiQC comprimido nao encontrado")
    data = json.loads(gzip.decompress(base64.b64decode(match[1])))
    stranded = plot_by_sample(data, "rseqc_infer_experiment_plot")
    assignments = plot_by_sample(data, "featureCounts_assignment_plot")
    if set(stranded) != set(ids) or set(assignments) != {s+"_dedup" for s in ids}:
        raise ValueError("Amostras MultiQC nao correspondem ao manifesto")
    strand_rows = []
    for row in samples:
        values = stranded[row["sample_id"]]
        if set(values) != {"Sense", "Antisense", "Undetermined"}:
            raise ValueError("Categorias de strandedness inesperadas")
        if not all(0 <= v <= 100 for v in values.values()) or not math.isclose(sum(values.values()), 100, abs_tol=0.05):
            raise ValueError("Percentuais de strandedness invalidos")
        strand_rows.append({"sample_id": row["sample_id"], "group": row["group"],
                            "sense_pct": round(values["Sense"], 6),
                            "antisense_pct": round(values["Antisense"], 6),
                            "undetermined_pct": round(values["Undetermined"], 6),
                            "vendor_dominant_label": max(["Sense", "Antisense"], key=values.get),
                            "independent_confirmation": "PENDING"})
    write_tsv(benchmark / "vendor_strandedness.tsv", list(strand_rows[0]), strand_rows)

    inventory_path = ROOT / "audit/inventory/fastq_metrics.tsv"
    if not inventory_path.exists():
        inventory_path = ROOT / "results/00_inventory/initial_validated/fastq_metrics.tsv"
    inventory = {r["sample_id"]: r for r in read_tsv(inventory_path)}
    # Métricas em formato longo preservam o denominador original de cada fonte.
    long_rows, baseline = [], []
    for row in samples:
        sid = row["sample_id"]
        stem = Path(row["fastq_path"]).name.removesuffix(".fastq.gz")
        mapping_file = VENDOR / "CKQN8P_mapping-stats" / (stem+".tsv")
        mapping = {r["Metric"]: float(r["Value"]) for r in read_tsv(mapping_file)}
        for metric, value in mapping.items():
            long_rows.append({"sample_id": sid, "metric": metric, "value": value,
                              "unit": "percent" if metric.endswith("Rate") else "reads",
                              "source_path": mapping_file.relative_to(ROOT).as_posix()})
        baseline.append({"sample_id": sid, "group": row["group"],
                         "raw_fastq_reads": int(inventory[sid]["total_reads"]),
                         "vendor_input_reads_tsv": int(mapping["Input Reads"]),
                         "vendor_mapped_reads_tsv": int(mapping["Mapped Reads"]),
                         "vendor_mapping_rate_pct_tsv": mapping["Mapping Rate"],
                         "vendor_dedup_mapped_reads_tsv": int(mapping["Dedup Mapped Reads"]),
                         "vendor_featurecounts_assigned": int(assignments[sid+"_dedup"]["Assigned"])})
    write_tsv(benchmark / "vendor_mapping_per_sample.tsv", list(long_rows[0]), long_rows)
    write_tsv(benchmark / "vendor_pilot_baseline.tsv", list(baseline[0]), baseline)
    assignment_rows = [{"sample_id": sid, "series": sid+"_dedup", "category": cat, "records": value}
                       for sid in ids for cat, value in assignments[sid+"_dedup"].items()]
    write_tsv(benchmark / "vendor_featurecounts_assignment.tsv", list(assignment_rows[0]), assignment_rows)
    for name in ["CKQN8P-expression-matrix.tsv", "CKQN8P-mapping-stats-reads.csv",
                 "CKQN8P-gene-biotype-5plus_reads-summary.csv"]:
        shutil.copyfile(VENDOR / name, benchmark / name)

    uploads = []
    def upload(history, name, path, datatype, purpose):
        uploads.append({"history": history, "dataset_name": name, "local_path": path,
                        "datatype": datatype, "purpose": purpose})
    for row in samples:
        upload("CKQN8P_01_RAW", row["sample_id"], row["fastq_path"], "fastqsanger.gz", "raw_reads")
    upload("CKQN8P_01_RAW", "samples_frozen_v1.tsv", "galaxy/metadata/samples_frozen_v1.tsv", "tabular", "manifest")
    for name, kind in [("GRCr8_Ensembl114_ERCC.fa", "fasta"), ("GRCr8_Ensembl114_ERCC.gtf", "gtf"),
                       ("GRCr8_Ensembl114_ERCC.transcripts.bed", "bed12"), ("gene_annotation.tsv", "tabular")]:
        upload("CKQN8P_02_REFERENCE", name, "reference/"+name, kind, "reference")
    for path in sorted(benchmark.glob("*")):
        if path.suffix in [".csv", ".tsv"]:
            upload("CKQN8P_03_VENDOR_BENCHMARK", path.name, path.relative_to(ROOT).as_posix(),
                   "csv" if path.suffix == ".csv" else "tabular", "vendor_benchmark")
    for name in ["samples_galaxy.tsv", "contrasts_galaxy.tsv", "contrasts_named.tsv"]:
        upload("CKQN8P_04_ANALYSIS", name, "galaxy/metadata/"+name, "tabular", "statistical_metadata")
    write_tsv(GALAXY / "upload_manifest.tsv", list(uploads[0]), uploads)
    files = sorted(meta.glob("*.tsv")) + sorted(benchmark.glob("*.tsv")) + sorted(benchmark.glob("*.csv"))
    write_tsv(GALAXY / "input_checksums.tsv", ["path", "size_bytes", "sha256"],
              ({"path": p.relative_to(ROOT).as_posix(), "size_bytes": p.stat().st_size, "sha256": sha256(p)} for p in files))
    extraction = {"extracted_at_utc": datetime.now(timezone.utc).isoformat(),
                  "script_sha256": sha256(Path(__file__)), "multiqc_path": html.relative_to(ROOT).as_posix(),
                  "multiqc_sha256": sha256(html), "sample_manifest_sha256": sha256(manifest),
                  "strandedness_sample_count": len(strand_rows),
                  "source_plot": "rseqc_infer_experiment_plot", "unit": "percent",
                  "vendor_only": True, "independent_analysis_performed": False}
    (GALAXY / "preparation.json").write_text(json.dumps(extraction, indent=2)+"\n", encoding="utf-8")
    print("COMPLETE: manifesto, 16 strandedness, benchmark e lista de upload preparados.")
    print("Sense range:", min(r["sense_pct"] for r in strand_rows), max(r["sense_pct"] for r in strand_rows))
    print("Antisense range:", min(r["antisense_pct"] for r in strand_rows), max(r["antisense_pct"] for r in strand_rows))


if __name__ == "__main__":
    main()
