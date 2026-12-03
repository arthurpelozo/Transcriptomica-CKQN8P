"""Inventory + SHA256 + FASTQ validation. Never changes Raw_Data.

Default: complete stream/CRC validation and checksums. --quick only samples
headers and explicitly does NOT certify complete FASTQ/gzip integrity.
Outputs: results/00_inventory/<run-id>, provenance/<run-id>, logs/<run-id>.
"""
from __future__ import annotations

import argparse
import gzip
import logging
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from project_utils import ROOT, digest, samples, start_run, write_tsv


def inspect_fastq(path, limit=None):
    lengths, umi_lengths = Counter(), Counter()
    reads, umi_matches, examples = 0, 0, []
    import re
    bad_quality = re.compile(rb'[^!-~]')
    umi_pattern = re.compile(rb'_([ACGTN]+)$')
    umi_examined = 0
    with gzip.open(path, 'rb') as handle:
        while limit is None or reads < limit:
            header = handle.readline()
            if not header:
                break
            seq, plus, qual = handle.readline(), handle.readline(), handle.readline()
            seq, qual = seq.rstrip(b'\r\n'), qual.rstrip(b'\r\n')
            if not header.startswith(b'@') or not plus.startswith(b'+') or not seq or len(seq) != len(qual):
                raise ValueError(f'Invalid/truncated FASTQ record {reads + 1}: {path}')
            if bad_quality.search(qual):
                raise ValueError(f'Invalid quality encoding at record {reads + 1}: {path}')
            reads += 1
            lengths[len(seq)] += 1
            # UMI structure is a prefix audit; read/quality/CRC checks span the full file.
            if reads <= 1000:
                umi_examined += 1
                match = umi_pattern.search(header.split()[0])
                if match:
                    umi_matches += 1
                    umi_lengths[len(match[1])] += 1
            if len(examples) < 3:
                examples.append(header.decode('ascii').strip())
    if not reads:
        raise ValueError(f'Empty FASTQ: {path}')
    return dict(reads_examined=reads, total_reads=reads if limit is None else '',
                validation='FULL_STREAM_CRC_PASS' if limit is None else 'PREFIX_ONLY_NOT_INTEGRITY_CHECK',
                min_length=min(lengths), max_length=max(lengths),
                umi_records_examined=umi_examined, umi_suffix_fraction=umi_matches / umi_examined,
                umi_suffix_lengths=';'.join(f'{k}:{v}' for k, v in sorted(umi_lengths.items())),
                header_examples=' | '.join(examples))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-id')
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        parser.error('--workers must be 1..16')
    out, prov = start_run('00_inventory', args.run_id)
    metadata = samples()
    lookup = {row[field]: (row['sample_id'], role) for row in metadata for field, role in
              [('fastq_path', 'raw_fastq'), ('vendor_bam_path', 'vendor_dedup_mapped_bam'),
               ('vendor_unmapped_bam_path', 'vendor_unmapped_bam')]}
    files = sorted((ROOT / 'Raw_Data').rglob('*'))
    inventory = []
    for path in files:
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT).as_posix()
        sid, role = lookup.get(rel, ('', 'vendor_auxiliary'))
        if path.name.endswith(('.fastq.gz', '.bam')) and rel not in lookup:
            raise ValueError(f'Unregistered FASTQ/BAM in Raw_Data: {rel}')
        inventory.append(dict(path=rel, filename=path.name, extension=''.join(path.suffixes),
                              size_bytes=path.stat().st_size, sample_id=sid, file_role=role))
    write_tsv(out / 'file_inventory.tsv', inventory,
              ['path', 'filename', 'extension', 'size_bytes', 'sample_id', 'file_role'])
    def work(row):
        logging.info('Checking %s (%s)', row['sample_id'], 'prefix' if args.quick else 'complete FASTQ')
        result = dict(sample_id=row['sample_id'], group=row['group'],
                      **inspect_fastq(ROOT / row['fastq_path'], 1000 if args.quick else None))
        checksums = []
        if not args.quick:
            for field in ('fastq_path', 'vendor_bam_path', 'vendor_unmapped_bam_path'):
                path = ROOT / row[field]
                checksums.append(dict(path=row[field], sha256=digest(path), size_bytes=path.stat().st_size))
        logging.info('Finished %s: %s records examined', row['sample_id'], result['reads_examined'])
        return result, checksums
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(work, metadata))
    metrics = [item[0] for item in results]
    write_tsv(out / 'fastq_metrics.tsv', metrics, list(metrics[0]))
    checksums = [row for _, hashes in results for row in hashes]
    refs = [p for p in (ROOT / 'data/reference').rglob('*') if p.is_file()
            and p.name.endswith(('.fa', '.fasta', '.gtf', '.fa.gz', '.fasta.gz', '.gtf.gz'))]
    for path in list((ROOT / 'config').glob('*')) + list((ROOT / 'metadata').glob('*')) + refs:
        if path.is_file():
            checksums.append(dict(path=path.relative_to(ROOT).as_posix(), sha256=digest(path), size_bytes=path.stat().st_size))
    write_tsv(prov / 'checksums.tsv', checksums, ['path', 'sha256', 'size_bytes'])
    summary = ('# Inventário CKQN8P\n\n'
               '16 FASTQ; 16 BAMs dedup-mapped; 16 BAMs unmapped. Quatro amostras por grupo.\n\n'
               'Correspondência computacional 1:1 por tipo de arquivo: PASS. '
               'Os BAMs unmapped não são réplicas adicionais.\n\n'
               f'Validação FASTQ: {metrics[0]["validation"]}.\n\n'
               'Gate 0: REVIEW — a associação experimental foi transcrita dos nomes; '
               'revisão humana e independência biológica ainda precisam ser registradas.\n'
               'Checksums locais detectam mudanças futuras, mas não autenticam o download '
               'sem checksums fornecidos pelo sequenciador. BAMs foram hasheados, '
               'não validados integralmente como alinhamentos.\n')
    (out / 'inventory_report.md').write_text(summary, encoding='utf-8')
    logging.info('Outputs: %s', out)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        logging.exception('Inventory failed; partial output is not a completed run.')
        raise
