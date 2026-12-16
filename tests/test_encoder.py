"""Exercise the transferred train/predict entry points on a small local fixture."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1] / "python"


class EncoderPipelineTests(unittest.TestCase):
    def command(self, script, *args, success=True):
        result = subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)],
                                capture_output=True, text=True)
        if success:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def test_training_scoring_and_in_memory_direction(self):
        with tempfile.TemporaryDirectory(prefix="encoder paths ") as folder:
            root = Path(folder)
            genes = [f"ENSG{i:011d}" for i in range(1, 5)]
            samples = [f"sample{i}" for i in range(8)]
            values = np.array([[1, 1.2, .8, 1.1, -1, -.8, -1.2, -1.1],
                               [2, 1.9, 2.1, 2.2, -2, -1.9, -2.1, -2.2],
                               [-1, -.9, -1.2, -.8, 1, .9, 1.2, .8],
                               [.3, .2, .4, .1, -.3, -.2, -.4, -.1]])
            expression = pd.DataFrame(values, columns=samples)
            expression.insert(0, "ensembl_id", genes)
            expression.to_csv(root / "expression.tsv", sep="\t", index=False)
            pd.DataFrame({"Column_name": samples, "cmap_name": ["A"] * 4 + ["B"] * 4,
                          "cell_mfc_name": ["cell"] * 8}).to_csv(root / "metadata.tsv", sep="\t", index=False)
            model = root / "model"
            args = ("--expr", root / "expression.tsv", "--meta", root / "metadata.tsv",
                    "--outdir", model, "--epochs", "1", "--batch", "4", "--hidden", "8", "4",
                    "--emb", "3", "--p_drop", "0", "--noise_std", "0")
            self.command("encoder.py", *args)
            self.assertEqual(pd.read_csv(model / "sample_embeddings.tsv", sep="\t").shape[0], 8)
            self.assertEqual(len(pd.read_csv(model / "drug_centroids.tsv", sep="\t")), 2)
            protected = (model / "encoder.pt").read_bytes()
            self.command("encoder.py", *args, success=False)
            self.assertEqual((model / "encoder.pt").read_bytes(), protected)

            query = expression.loc[:, ["ensembl_id", "sample0", "sample4"]]
            query.to_csv(root / "query.tsv", sep="\t", index=False)
            inverse = query.copy()
            inverse.iloc[:, 1:] = -inverse.iloc[:, 1:]
            inverse.to_csv(root / "inverse.tsv", sep="\t", index=False)
            for name, source, direction in [("antagonistic", "query.tsv", "antagonistic"),
                                             ("explicit_inverse", "inverse.tsv", "mimetic")]:
                self.command("predict_encoder.py", "--controls", root / source,
                             "--direction", direction, "--model_dir", model, "--outdir", root / name,
                             "--score_mode", "centroid", "--winsor", "0")
            a = pd.read_csv(root / "antagonistic/control_scores_wide__global.tsv", sep="\t", index_col=0)
            b = pd.read_csv(root / "explicit_inverse/control_scores_wide__global.tsv", sep="\t", index_col=0)
            np.testing.assert_array_equal(a, b)
            self.assertEqual(a.shape, (2, 2))
            self.command("predict_encoder.py", "--controls", root / "query.tsv", "--model_dir", model,
                         "--outdir", root / "nearest", "--score_mode", "nearest", "--nearest_agg", "max")
            scores = pd.read_csv(root / "nearest/control_scores_long__global.tsv", sep="\t")
            self.assertEqual(len(scores), 4)
            self.assertTrue(np.isfinite(scores.Score).all())
            self.command("predict_encoder.py", "--controls", root / "query.tsv", "--model_dir", model,
                         "--outdir", root / "nearest", success=False)


if __name__ == "__main__":
    unittest.main()
