"""Check parsing orientation, chunked output, metadata selection, and downloads."""

import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from lincs import download_file, parse_gctx_by_cell


class LincsTests(unittest.TestCase):
    def test_download_and_checksum(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            source = root / "input.txt"
            source.write_bytes(b"fixture data")
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            output = root / "download.txt"
            self.assertEqual(download_file(source.as_uri(), output, digest).read_bytes(), source.read_bytes())
            self.assertEqual(download_file(source.as_uri(), output, digest), output)
            with self.assertRaises(ValueError):
                download_file(source.as_uri(), output, "0" * 64)
            failed = root / "failed.txt"
            with self.assertRaises(ValueError):
                download_file(source.as_uri(), failed, "0" * 64)
            self.assertFalse(failed.exists())
            self.assertFalse(failed.with_name("failed.txt.part").exists())

    def test_both_matrix_orientations(self):
        for transposed in (False, True):
            with self.subTest(transposed=transposed), tempfile.TemporaryDirectory() as folder:
                root = Path(folder)
                values = np.arange(12).reshape(4, 3)
                source = root / "input.gctx"
                with h5py.File(source, "w") as f:
                    f.create_dataset("0/META/ROW/id", data=np.array([b"g1", b"g2", b"g3", b"g4"]))
                    f.create_dataset("0/META/COL/id", data=np.array([b"p1", b"p2", b"p3"]))
                    f.create_dataset("0/DATA/0/matrix", data=values.T if transposed else values)
                metadata = root / "metadata.tsv"
                pd.DataFrame({"Column_name": ["p3", "p1", "p2", "p1"],
                              "cell_mfc_name": ["A", "A", "B", "A"]}).to_csv(metadata, sep="\t", index=False)
                outputs = parse_gctx_by_cell(source, metadata, root / "out", gene_chunk_size=2)
                self.assertEqual(len(outputs), 2)
                a = pd.read_csv(root / "out/Zscore_A.tsv", sep="\t", index_col=0)
                self.assertEqual(list(a.columns), ["p1", "p3"])
                self.assertEqual(list(a.index), ["g1", "g2", "g3", "g4"])
                np.testing.assert_array_equal(a.values, values[:, [0, 2]])
                with self.assertRaises(FileExistsError):
                    parse_gctx_by_cell(source, metadata, root / "out")


if __name__ == "__main__":
    unittest.main()
