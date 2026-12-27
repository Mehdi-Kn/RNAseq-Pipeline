"""Regenerate results in a temporary worktree and compare to the published run."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import matplotlib.image as image
import pandas as pd
import numpy as np
from charts import ROOT, verify


def check(expected, actual):
    if expected.suffix == ".svg":
        assert ET.parse(actual).getroot().tag.endswith("svg")
    elif expected.suffix == ".png":
        pixels = image.imread(actual)
        assert min(pixels.shape[:2]) > 400 and pixels[:, :, :3].std() > 0.03
    elif expected.suffix == ".tsv":
        a, b = [
            pd.read_csv(p, sep="\t", keep_default_na=False) for p in (expected, actual)
        ]
        if expected.name == "all_genes.tsv":
            # Numerical ties can swap neighboring ranks across BLAS builds.
            # Validate the entire gene universe by exact ID, retaining strict
            # ordering for the separate DEG, top ten and top hundred tables.
            assert a.GeneID.is_unique and b.GeneID.is_unique
            a, b = [x.set_index("GeneID").sort_index() for x in (a, b)]
            pd.testing.assert_index_equal(a.index, b.index, exact=True)
        if expected.name == "pca.tsv":
            # Principal axes can flip sign on different LAPACK implementations.
            for col in ["PC1", "PC2", "PC3"]:
                if np.dot(a[col], b[col]) < 0:
                    b[col] *= -1
        pd.testing.assert_index_equal(a.columns, b.columns)
        for col in a:
            # BLAS differences near zero can overwhelm a relative tolerance.
            # Preserve precision for tail probabilities and exact discrete data.
            probability = col in {"PValue", "FDR", "TREAT_FDR"}
            pd.testing.assert_series_equal(
                a[col],
                b[col],
                check_exact=not pd.api.types.is_float_dtype(a[col]),
                rtol=1e-5,
                atol=1e-10 if probability else 1e-7,
                obj=f"{expected.name} / {col}",
            )
    else:
        raise ValueError(expected)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable assertions")
    verify()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copytree(ROOT / "data", work / "data")
        for name in ["inputs.json", "charts.py", "run.py"]:
            shutil.copy2(ROOT / name, work)
        if (ROOT / "model.R").exists():
            shutil.copy2(ROOT / "model.R", work)
            subprocess.run(
                [os.getenv("RSCRIPT", "Rscript"), "--vanilla", "model.R"],
                cwd=work,
                check=True,
            )
        subprocess.run([sys.executable, "run.py"], cwd=work, check=True)

        def files(base):
            return {
                p.relative_to(base)
                for p in (base / "results").glob("*/*")
                if p.suffix in {".tsv", ".svg", ".png"}
            }

        ref = files(ROOT)
        assert ref and files(work) == ref, ref.symmetric_difference(files(work))
        for path in sorted(ref):
            check(ROOT / path, work / path)
        print(f"Verified {len(ref)} outputs from frozen inputs.")


if __name__ == "__main__":
    main()
