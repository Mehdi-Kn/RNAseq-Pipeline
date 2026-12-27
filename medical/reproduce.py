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
            a, b = [x.set_index("GeneID", verify_integrity=True).sort_index() for x in (a, b)]
            pd.testing.assert_index_equal(a.index, b.index, exact=True)
        if expected.name == "pca.tsv":
            # Principal axes can flip sign on different LAPACK implementations.
            for col in ["PC1", "PC2", "PC3"]:
                if np.dot(a[col], b[col]) < 0:
                    b[col] *= -1
        pd.testing.assert_frame_equal(
            a, b, check_exact=False, rtol=1e-5, atol=1e-10, obj=expected.name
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
