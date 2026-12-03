"""Meaningful failure/format checks; all fixtures are temporary, never Raw_Data."""
import gzip
import importlib.util
import struct
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, Path(sys.path[0]) / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


inventory = load_script('00_inventory')
audit = load_script('01_reference_audit')


class AuditTests(unittest.TestCase):
    def test_fastq_full_and_prefix(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'sample.fastq.gz'
            with gzip.open(path, 'wb') as stream:
                stream.write(b'@read_ACGT\nACGT\n+\nIIII\n@read2_TGCA\nAAAA\n+\nIIII\n')
            full = inventory.inspect_fastq(path)
            self.assertEqual(full['total_reads'], 2)
            self.assertEqual(full['umi_suffix_fraction'], 1)
            self.assertEqual(inventory.inspect_fastq(path, 1)['total_reads'], '')
            # An intact first record is insufficient to certify a corrupt later record.
            with gzip.open(path, 'ab') as stream:
                stream.write(b'@bad\nACGT\n+\nII\n')
            self.assertEqual(inventory.inspect_fastq(path, 1)['reads_examined'], 1)
            with self.assertRaises(ValueError):
                inventory.inspect_fastq(path)

    def test_gzip_crc_corruption_is_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'sample.fastq.gz'
            data = bytearray(gzip.compress(b'@r\nACGT\n+\nIIII\n'))
            data[-8] ^= 255
            path.write_bytes(data)
            with self.assertRaises((OSError, EOFError)):
                inventory.inspect_fastq(path)

    def test_bam_header_dictionary_and_qname(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'sample.bam'
            header = b'@HD\tVN:1.6\n@SQ\tSN:1\tLN:1000\n'
            qname = b'read_ACGT\0'
            core = struct.pack('<iiIIiiii', 0, 10, len(qname), 0, 4, -1, -1, 0)
            record = core + qname + b'\x12\x48' + bytes([30]*4) + b'RXZACGT\0' + b'NHi' + struct.pack('<i', 1)
            data = b'BAM\x01' + struct.pack('<i',len(header)) + header + struct.pack('<i',1)
            data += struct.pack('<i',2) + b'1\0' + struct.pack('<i',1000)
            data += struct.pack('<i',len(record)) + record
            path.write_bytes(gzip.compress(data))
            _, refs, records = audit.inspect_bam(path)
            self.assertEqual(refs[0]['length'], 1000)
            self.assertEqual(records[0]['umi_suffix'], 'ACGT')
            self.assertEqual(records[0]['pos_1based'], 11)
            self.assertIn('RX', records[0]['umi_tags'])


if __name__ == '__main__':
    unittest.main()
