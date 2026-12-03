"""Shared, standard-library-only I/O for the CKQN8P audit (Python >=3.10)."""
from __future__ import annotations

import csv
import hashlib
import json
import logging
import platform
import re
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ('shCT_CT', 'shCT_DOX', 'shBclaf1_CT', 'shBclaf1_DOX')


def read_tsv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, rows, fields):
    with Path(path).open('x', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def digest(path, algorithm='sha256'):
    checksum = hashlib.new(algorithm)
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def samples(root=ROOT):
    rows = read_tsv(root / 'config/samples.tsv')
    required = {'sample_id', 'vendor_sample_id', 'construct', 'dox', 'group',
                'replicate', 'fastq_path', 'vendor_bam_path', 'vendor_unmapped_bam_path', 'batch'}
    if len(rows) != 16 or not required.issubset(rows[0]):
        raise ValueError('samples.tsv must contain 16 samples and all required columns.')
    for field in ('sample_id', 'vendor_sample_id', 'fastq_path', 'vendor_bam_path', 'vendor_unmapped_bam_path'):
        if len({row[field] for row in rows}) != 16 or any(not row[field] for row in rows):
            raise ValueError(f'Missing/duplicate {field}.')
    if Counter(row['group'] for row in rows) != Counter(dict.fromkeys(GROUPS, 4)):
        raise ValueError('Expected four samples per group.')
    for group in GROUPS:
        if sorted(row['replicate'] for row in rows if row['group'] == group) != ['1', '2', '3', '4']:
            raise ValueError(f'Invalid replicate identifiers: {group}')
    for row in rows:
        if row['construct'] + '_' + row['dox'] != row['group']:
            raise ValueError(f'Inconsistent factors: {row["sample_id"]}')
        for field in ('fastq_path', 'vendor_bam_path', 'vendor_unmapped_bam_path'):
            path = (root / row[field]).resolve()
            if not path.is_relative_to(root.resolve()) or not path.is_file():
                raise ValueError(f'Missing file or path outside project: {row[field]}')
    return rows


def start_run(stage, run_id=None):
    run_id = run_id or datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', run_id):
        raise ValueError('run-id may contain only letters, numbers, underscores and hyphens.')
    out = ROOT / 'results' / stage / run_id
    out.mkdir(parents=True, exist_ok=False)
    log_dir = ROOT / 'logs' / run_id
    log_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s',
                        handlers=[logging.FileHandler(log_dir / f'{stage}.log', mode='x', encoding='utf-8'),
                                  logging.StreamHandler(sys.stdout)])
    prov = ROOT / 'provenance' / run_id
    prov.mkdir(parents=True, exist_ok=True)
    try:
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT,
                                         stderr=subprocess.DEVNULL, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = 'NOT_A_GIT_REPOSITORY_OR_NO_COMMIT'
    files = list((ROOT / 'config').glob('*')) + list((ROOT / 'metadata').glob('*'))
    files += list((ROOT / 'scripts').rglob('*.py')) + list((ROOT / 'scripts').rglob('*.R'))
    files += list((ROOT / 'scripts').glob('*.sh'))
    manifest = dict(stage=stage, run_id=run_id, command=sys.argv, python=sys.version,
                    platform=platform.platform(), git_commit=commit,
                    started_utc=datetime.now(timezone.utc).isoformat(),
                    inputs={p.relative_to(ROOT).as_posix(): digest(p) for p in files if p.is_file()})
    (prov / f'{stage}.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    return out, prov
