"""Prepara somente os arquivos de referência para upload no Galaxy.

Uso, na raiz do projeto: python scripts/galaxy/prepare_reference.py
Não alinha reads nem constrói um índice STAR. Usa apenas a biblioteca padrão.
Os downloads originais ficam preservados; resultados só recebem o nome final
depois de completos. O relatório JSON descreve o que foi de fato validado.
"""

from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reference"
SOURCES = OUT / "sources"
DNA_URL = "https://ftp.ensembl.org/pub/release-114/fasta/rattus_norvegicus/dna/"
GTF_URL = "https://ftp.ensembl.org/pub/release-114/gtf/rattus_norvegicus/"
DNA_NAME = "Rattus_norvegicus.GRCr8.dna.toplevel.fa.gz"
GTF_NAME = "Rattus_norvegicus.GRCr8.114.gtf.gz"
ERCC_URL = "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/ERCC92.zip"


def say(message):
    print(message, flush=True)


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def download(url, filename):
    """Um .part não é confundido com download concluído numa reexecução."""
    target = SOURCES / filename
    if target.exists():
        say(f"Reutilizando {filename}; sera validado novamente.")
        return target
    temporary = target.with_name(target.name + ".part")
    say(f"Baixando {url}")
    with urllib.request.urlopen(url, timeout=90) as response, temporary.open("wb") as out:
        expected = int(response.headers.get("Content-Length", "0"))
        received = 0
        last_report = 0
        while block := response.read(4 * 1024 * 1024):
            out.write(block)
            received += len(block)
            if received - last_report >= 64 * 1024 * 1024:
                say(f"  {filename}: {received / 2**20:.0f} MiB")
                last_report = received
    if expected and received != expected:
        raise ValueError(f"Download incompleto: {filename}")
    temporary.replace(target)
    return target


def validate_ensembl_checksum(path, checksum_file):
    """CHECKSUMS do Ensembl contém BSD sum, não MD5 nem SHA-256.

    Usa coreutils quando disponível (inclusive WSL); o fallback Python calcula
    exatamente a mesma soma de 16 bits. SHA-256 também é registrado ao final.
    """
    expected = next(line.split() for line in checksum_file.read_text().splitlines()
                    if line.split()[-1] == path.name)
    command = None
    if shutil.which("sum"):
        command = ["sum", "-r", str(path)]
    elif sys.platform == "win32" and shutil.which("wsl"):
        linux_path = "/mnt/" + path.drive[0].lower() + path.as_posix()[2:]
        command = ["wsl", "--", "sum", "-r", linux_path]
    if command:
        actual = subprocess.check_output(command, text=True, encoding="utf-8").split()[:2]
        value, blocks = map(int, actual)
    else:
        value = 0
        with path.open("rb") as handle:
            while chunk := handle.read(4 * 1024 * 1024):
                for byte in chunk:
                    value = (((value >> 1) | ((value & 1) << 15)) + byte) & 65535
        blocks = math.ceil(path.stat().st_size / 1024)
    if (value, blocks) != (int(expected[0]), int(expected[1])):
        raise ValueError(f"CHECKSUMS diverge: {path.name}")
    return {"bsd_sum": value, "blocks_1024": blocks, "status": "PASS"}


def build_fasta(inputs, target):
    """Copia em streaming, valida IDs/bases e mede cada sequência sem carregá-la inteira."""
    lengths = {}
    current = None
    temporary = target.with_suffix(target.suffix + ".part")
    with temporary.open("wb") as out:
        for source in inputs:
            say(f"Lendo FASTA completo: {source.name}")
            opener = gzip.open if source.suffix == ".gz" else open
            with opener(source, "rb") as handle:
                for line in handle:
                    line = line.rstrip(b"\r\n")
                    if not line:
                        continue
                    if line.startswith(b">"):
                        current = line[1:].split()[0].decode("ascii")
                        if current in lengths:
                            raise ValueError(f"ID FASTA duplicado: {current}")
                        lengths[current] = 0
                    else:
                        if current is None or re.search(b"[^ACGTRYSWKMBDHVNacgtryswkmbdhvn]", line):
                            raise ValueError("FASTA sem header ou com bases invalidas")
                        lengths[current] += len(line)
                    out.write(line + b"\n")
    if any(n == 0 for n in lengths.values()):
        raise ValueError("Sequencia FASTA vazia")
    temporary.replace(target)
    return lengths


def build_gtf(inputs, target, lengths):
    """Valida nove campos/coordenadas, guarda anotação gênica e produz BED12.

    O BED12 usa exons agrupados por transcript_id; seu início é base 0 e o fim
    é exclusivo. Ele permite rodar RSeQC Infer Experiment no Galaxy sem outro
    download de anotação. O GTF combinado mantém coordenadas de base 1.
    """
    features = Counter()
    genes = {}
    transcripts = {}
    utr_intervals = defaultdict(list)
    gtf_refs = set()
    ercc_genes = set()
    temporary = target.with_suffix(target.suffix + ".part")
    with temporary.open("w", encoding="utf-8", newline="\n") as out:
        for source in inputs:
            say(f"Validando GTF completo: {source.name}")
            opener = gzip.open if source.suffix == ".gz" else open
            with opener(source, "rt", encoding="utf-8") as handle:
                for number, line in enumerate(handle, 1):
                    if not line.strip() or line.startswith("#"):
                        out.write(line)
                        continue
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != 9:
                        raise ValueError(f"GTF invalido: {source.name}:{number}")
                    chrom, _, feature, start, end, _, strand, _, attributes = fields
                    start, end = int(start), int(end)
                    if chrom not in lengths or not (1 <= start <= end <= lengths[chrom]):
                        raise ValueError(f"Coordenada/referencia invalida: {source.name}:{number}")
                    if strand not in ["+", "-", "."]:
                        raise ValueError("Strand GTF invalida")
                    attrs = dict(re.findall(r'(\S+)\s+"([^"]*)"', attributes))
                    gene = attrs.get("gene_id")
                    if not gene:
                        raise ValueError("Feature sem gene_id")
                    biotype = attrs.get("gene_biotype", attrs.get("gene_type", ""))
                    if chrom.startswith("ERCC-"):
                        ercc_genes.add(gene)
                        # A anotação original permanece intocada em sources/.
                        # Só a tabela auxiliar recebe a classe transgene.
                        biotype = "transgene"
                    record = {"gene_id": gene, "gene_symbol": attrs.get("gene_name", ""),
                              "gene_biotype": biotype}
                    old = genes.setdefault(gene, record)
                    for key in ["gene_symbol", "gene_biotype"]:
                        if old[key] and record[key] and old[key] != record[key]:
                            raise ValueError(f"Anotacao inconsistente: {gene}")
                        old[key] = old[key] or record[key]
                    if feature == "exon":
                        transcript = attrs.get("transcript_id")
                        if not transcript or strand not in ["+", "-"]:
                            raise ValueError("Exon sem transcript_id/strand para BED12")
                        item = transcripts.setdefault(transcript, [chrom, strand, set()])
                        if item[:2] != [chrom, strand]:
                            raise ValueError(f"Transcript_id inconsistente: {transcript}")
                        item[2].add((start - 1, end))
                    elif feature == "three_prime_utr":
                        transcript = attrs.get("transcript_id")
                        if not transcript:
                            raise ValueError("UTR sem transcript_id")
                        utr_intervals[transcript].append((chrom, strand, start - 1, end))
                    features[feature] += 1
                    gtf_refs.add(chrom)
                    out.write(line.rstrip("\r\n") + "\n")
    # Comprovar a inclusão das UTRs nos exons antes de usar somente exon em -t.
    for transcript, intervals in utr_intervals.items():
        if transcript not in transcripts:
            raise ValueError(f"UTR de transcrito sem exons: {transcript}")
        chrom, strand, exons = transcripts[transcript]
        for u_chrom, u_strand, start, end in intervals:
            if (u_chrom, u_strand) != (chrom, strand) or not any(a <= start <= end <= b for a, b in exons):
                raise ValueError(f"UTR nao contida em exon: {transcript}")
    temporary.replace(target)
    write_tsv(OUT / "gene_annotation.tsv", ["gene_id", "gene_symbol", "gene_biotype"], genes.values())
    with (OUT / "GRCr8_Ensembl114_ERCC.transcripts.bed").open("w", encoding="utf-8", newline="\n") as out:
        for transcript, (chrom, strand, intervals) in sorted(transcripts.items()):
            exons = sorted(intervals)
            if any(b[0] < a[1] for a, b in zip(exons, exons[1:])):
                raise ValueError(f"Exons sobrepostos dentro do transcrito: {transcript}")
            start, end = exons[0][0], exons[-1][1]
            values = [chrom, start, end, transcript, 0, strand, start, start, 0,
                      len(exons), ",".join(str(b-a) for a,b in exons),
                      ",".join(str(a-start) for a,b in exons)]
            out.write("\t".join(map(str, values)) + "\n")
    return {"feature_counts": dict(features), "gene_ids": len(genes),
            "ercc_gene_ids": len(ercc_genes), "annotated_sequences": len(gtf_refs),
            "transcripts_bed12": len(transcripts),
            "three_prime_utr_records_contained_in_exons": sum(map(len, utr_intervals.values())),
            "bclaf_name_matches": [g for g in genes.values() if "bclaf" in g["gene_symbol"].lower()]}


def main():
    SOURCES.mkdir(parents=True, exist_ok=True)
    status_path = OUT / "STATUS.txt"
    status_path.write_text("RUNNING\n", encoding="utf-8")
    downloads = []
    for url, name in [(DNA_URL+DNA_NAME, DNA_NAME), (GTF_URL+GTF_NAME, GTF_NAME),
                      (ERCC_URL, "ERCC92.zip"), (DNA_URL+"CHECKSUMS", "ENSEMBL_DNA_CHECKSUMS"),
                      (GTF_URL+"CHECKSUMS", "ENSEMBL_GTF_CHECKSUMS")]:
        path = download(url, name)
        downloads.append({"path": path.relative_to(ROOT).as_posix(), "url": url,
                          "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    checksum_results = {
        DNA_NAME: validate_ensembl_checksum(SOURCES / DNA_NAME, SOURCES / "ENSEMBL_DNA_CHECKSUMS"),
        GTF_NAME: validate_ensembl_checksum(SOURCES / GTF_NAME, SOURCES / "ENSEMBL_GTF_CHECKSUMS")}
    # Extrair somente os dois membros esperados; não usar extractall em arquivo externo.
    with zipfile.ZipFile(SOURCES / "ERCC92.zip") as archive:
        if archive.testzip() is not None:
            raise ValueError("CRC invalido no ZIP ERCC")
        for name in ["ERCC92.fa", "ERCC92.gtf"]:
            (SOURCES / name).write_bytes(archive.read(name))
    fasta = OUT / "GRCr8_Ensembl114_ERCC.fa"
    gtf = OUT / "GRCr8_Ensembl114_ERCC.gtf"
    lengths = build_fasta([SOURCES / DNA_NAME, SOURCES / "ERCC92.fa"], fasta)
    audit = ROOT / "audit/vendor_reference/reference_dictionary.tsv"
    if not audit.exists():
        audit = ROOT / "results/01_reference/reference_verified/reference_dictionary.tsv"
    with audit.open(encoding="utf-8", newline="") as handle:
        vendor = list(csv.DictReader(handle, delimiter="\t"))
    samples = sorted({r["sample_id"] for r in vendor})
    for sample in samples:
        expected = {r["reference_sequence"]: int(r["length"]) for r in vendor if r["sample_id"] == sample}
        if expected != lengths:
            raise ValueError(f"Dicionario FASTA difere do BAM de {sample}")
    if len(samples) != 16 or len(lengths) != 169 or sum(k.startswith("ERCC-") for k in lengths) != 92:
        raise ValueError("Numero inesperado de amostras/referencias/ERCC")
    write_tsv(OUT / "reference_sequences.tsv", ["sequence_id", "length", "class"],
              ({"sequence_id": k, "length": n, "class": "ERCC" if k.startswith("ERCC-") else "rat"}
               for k,n in lengths.items()))
    annotation = build_gtf([SOURCES / GTF_NAME, SOURCES / "ERCC92.gtf"], gtf, lengths)
    if annotation["ercc_gene_ids"] != 92:
        raise ValueError("GTF nao cobre os 92 ERCC")
    outputs = [fasta, gtf, OUT / "gene_annotation.tsv", OUT / "GRCr8_Ensembl114_ERCC.transcripts.bed",
               OUT / "reference_sequences.tsv", SOURCES / "ERCC92.fa", SOURCES / "ERCC92.gtf"]
    checksums = [{"path": p.relative_to(ROOT).as_posix(), "size_bytes": p.stat().st_size,
                  "sha256": sha256(p)} for p in outputs]
    write_tsv(OUT / "checksums.tsv", ["path", "size_bytes", "sha256"], checksums)
    report = {"status": "PASS", "validated_at_utc": datetime.now(timezone.utc).isoformat(),
              "preparation_script_sha256": sha256(Path(__file__)),
              "assembly": "GRCr8", "ensembl_release": 114, "downloads": downloads,
              "ensembl_checksums": checksum_results, "fasta_sequences": len(lengths),
              "fasta_total_bases": sum(lengths.values()), "vendor_bam_dictionaries_matched": samples,
              "gtf": annotation, "outputs": checksums,
              "limits": "Matching names and lengths does not establish nucleotide identity with the unavailable vendor FASTA. No STAR index or read processing was run."}
    (OUT / "validation.json").write_text(json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    status_path.write_text("COMPLETE\n", encoding="utf-8")
    say("COMPLETE: referencia e anotacao validadas; veja reference/validation.json")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "STATUS.txt").write_text(f"FAILED\n{type(error).__name__}: {error}\n", encoding="utf-8")
        raise
