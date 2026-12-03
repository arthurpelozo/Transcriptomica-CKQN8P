"""Read BAM headers and a limited alignment prefix, without samtools dependencies.

This is forensic inspection, not a full BAM integrity/alignment QC replacement.
No inferred reference or UMI parameter is automatically approved for production.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import re
import struct
from collections import Counter

from project_utils import ROOT, read_tsv, samples, start_run, write_tsv


def exact(handle, n):
    if n < 0 or n > 100_000_000:
        raise ValueError('Invalid BAM field length')
    data = handle.read(n)
    if len(data) != n:
        raise ValueError('Truncated BAM')
    return data


def integer(handle):
    return struct.unpack('<i', exact(handle, 4))[0]


def parse_tags(data):
    tags, i = {}, 0
    formats = {'c': 'b', 'C': 'B', 's': 'h', 'S': 'H', 'i': 'i', 'I': 'I', 'f': 'f', 'd': 'd'}
    while i < len(data):
        tag, typ = data[i:i+2].decode('ascii'), chr(data[i+2])
        i += 3
        if typ in ('Z', 'H'):
            end = data.index(0, i)
            tags[tag] = data[i:end].decode('ascii')
            i = end + 1
        elif typ == 'A':
            tags[tag] = chr(data[i]); i += 1
        elif typ in formats:
            fmt = '<' + formats[typ]
            tags[tag] = struct.unpack_from(fmt, data, i)[0]
            i += struct.calcsize(fmt)
        elif typ == 'B':
            subtype = chr(data[i])
            n = struct.unpack_from('<i', data, i+1)[0]
            if n < 0 or subtype not in formats:
                raise ValueError('Invalid BAM array')
            tags[tag] = f'array:{subtype}:{n}'
            i += 5 + n * struct.calcsize('<' + formats[subtype])
        else:
            raise ValueError(f'Unsupported BAM tag type: {typ}')
        if i > len(data):
            raise ValueError('Truncated BAM tags')
    return tags


def inspect_bam(path, limit=1000):
    with gzip.open(path, 'rb') as handle:
        if exact(handle, 4) != b'BAM\x01':
            raise ValueError(f'Not BAM: {path}')
        header = exact(handle, integer(handle)).decode('utf-8')
        refs = []
        for _ in range(integer(handle)):
            name = exact(handle, integer(handle)).rstrip(b'\0').decode('ascii')
            refs.append(dict(reference_sequence=name, length=integer(handle)))
        records = []
        for _ in range(limit):
            size = handle.read(4)
            if not size:
                break
            block = exact(handle, struct.unpack('<i', size)[0])
            ref_id, pos, bin_mq_nl, flag_nc, seq_len, _, _, _ = struct.unpack_from('<iiIIiiii', block)
            name_length, cigar_count = bin_mq_nl & 255, flag_nc & 65535
            qname = block[32:32+name_length-1].decode('ascii')
            tag_start = 32 + name_length + 4*cigar_count + (seq_len+1)//2 + seq_len
            tags = parse_tags(block[tag_start:])
            match = re.search(r'_([ACGTN]+)$', qname)
            records.append(dict(qname=qname, flag=flag_nc >> 16,
                                reference=refs[ref_id]['reference_sequence'] if ref_id >= 0 else '*',
                                pos_1based=pos+1, length=seq_len,
                                umi_suffix=match[1] if match else '',
                                umi_tags=json.dumps({k: v for k, v in tags.items() if k in ('RX', 'UR', 'UB', 'MI')}, sort_keys=True),
                                tags_present=','.join(sorted(tags))))
    sq = [dict(field.split(':', 1) for field in line.split('\t')[1:])
          for line in header.splitlines() if line.startswith('@SQ\t')]
    if [(row['SN'], int(row['LN'])) for row in sq] != [(r['reference_sequence'], r['length']) for r in refs]:
        raise ValueError(f'BAM textual and binary reference dictionaries disagree: {path}')
    return header, refs, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-id')
    parser.add_argument('--records', type=int, default=1000)
    args = parser.parse_args()
    if args.records < 1:
        parser.error('--records must be positive')
    out, _ = start_run('01_reference', args.run_id)
    headers = out / 'headers'; headers.mkdir()
    programs, dictionaries, examples, summaries, candidate_checks = [], [], [], [], []
    candidate = read_tsv(ROOT / 'config/reference_candidate_GRCr8.tsv')
    for row in samples():
        for field, role in [('vendor_bam_path', 'dedup_mapped'), ('vendor_unmapped_bam_path', 'unmapped')]:
            header, refs, records = inspect_bam(ROOT / row[field], args.records)
            (headers / f'{row["sample_id"]}_{role}.sam').write_text(header, encoding='utf-8')
            dictionary_hash = hashlib.sha256(json.dumps(refs, sort_keys=True).encode()).hexdigest()
            for ref in refs:
                dictionaries.append(dict(sample_id=row['sample_id'], role=role, **ref))
            if role == 'dedup_mapped':
                observed = {ref['reference_sequence']: ref['length'] for ref in refs}
                for chromosome in candidate:
                    name = chromosome['reference_sequence']
                    candidate_checks.append(dict(sample_id=row['sample_id'], reference_sequence=name,
                        expected_length=chromosome['length'], observed_length=observed.get(name, ''),
                        status='MATCH' if observed.get(name) == int(chromosome['length']) else 'MISMATCH_OR_MISSING',
                        source=chromosome['source']))
            for line in header.splitlines():
                if line.startswith('@PG\t'):
                    fields = dict(item.split(':', 1) for item in line.split('\t')[1:])
                    programs.append(dict(sample_id=row['sample_id'], role=role, **fields))
            for record in records[:5]:
                examples.append(dict(sample_id=row['sample_id'], role=role, **record))
            suffix_lengths = Counter(len(r['umi_suffix']) for r in records if r['umi_suffix'])
            genome_dirs = sorted(set(re.findall(r'--genomeDir\s+(\S+)', header)))
            summaries.append(dict(sample_id=row['sample_id'], role=role,
                                  reference_count=len(refs), dictionary_sha256=dictionary_hash,
                                  ercc_references=sum(r['reference_sequence'].startswith('ERCC-') for r in refs),
                                  genome_dir=';'.join(genome_dirs), records_examined=len(records),
                                  suffix_lengths=json.dumps(suffix_lengths, sort_keys=True),
                                  umi_tag_records=sum(r['umi_tags'] != '{}' for r in records)))
            logging.info('Inspected %s %s', row['sample_id'], role)
    write_tsv(out / 'reference_dictionary.tsv', dictionaries, ['sample_id', 'role', 'reference_sequence', 'length'])
    write_tsv(out / 'vendor_programs.tsv', programs, ['sample_id', 'role', 'ID', 'PN', 'VN', 'PP', 'CL'])
    (out / 'vendor_program_commands.txt').write_text('\n'.join(
        f'{p["sample_id"]}\t{p["role"]}\t{p.get("CL", "")}' for p in programs), encoding='utf-8')
    write_tsv(out / 'bam_read_examples.tsv', examples, list(examples[0]))
    write_tsv(out / 'bam_audit_summary.tsv', summaries, list(summaries[0]))
    write_tsv(out / 'assembly_candidate_comparison.tsv', candidate_checks, list(candidate_checks[0]))
    dirs = sorted(set(s['genome_dir'] for s in summaries if s['genome_dir']))
    identities = len(set(s['dictionary_sha256'] for s in summaries if s['role'] == 'dedup_mapped'))
    report = ('# Auditoria de referência e UMI\n\n'
              f'BAMs inspecionados: {len(summaries)}; dicionários distintos nos BAMs mapeados: {identities}.\n\n'
              f'Índices registrados em @PG: {", ".join(dirs)}.\n\n'
              f'Cromossomos compatíveis com GRCr8 (GRC/NCBI): {sum(c["status"] == "MATCH" for c in candidate_checks)}/{len(candidate_checks)}. '
              'Comparação de nomes/comprimentos, não de sequência; não identifica o GTF exato.\n\n'
              'Os headers, comandos literais, dicionários e exemplos estão nos TSV/SAM desta pasta. '
              'A inspeção lê apenas um prefixo dos alinhamentos; não substitui samtools quickcheck/stats.\n\n'
              'Gate 1: REVIEW. O nome do índice é evidência de assembly/release, '
              'mas não fornece o FASTA/GTF original nem seus checksums. Referências ERCC '
              'devem ser preservadas na reprodução técnica; sua presença não comprova spike-in experimental.\n\n'
              'O sufixo nucleotídico do QNAME é candidato a UMI. Confirmar o comando de UMIcollapse, '
              'regra de agrupamento e distância antes da deduplicação. Ausência de tags em um prefixo '
              'não comprova ausência no BAM inteiro. Nenhum parâmetro foi aprovado automaticamente.\n')
    (out / 'reference_audit_report.md').write_text(report, encoding='utf-8')
    logging.info('Outputs: %s', out)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        logging.exception('Reference audit failed')
        raise
