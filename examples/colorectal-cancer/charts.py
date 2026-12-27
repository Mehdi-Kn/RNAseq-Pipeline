"""Common rendering and output conventions for the medical case study."""

from pathlib import Path
import hashlib, json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
TABLE = ROOT / "results/tables"
FIG = ROOT / "results/figures"
for folder in [TABLE, FIG]:
    folder.mkdir(parents=True, exist_ok=True)
INK = "#142e47"
TEAL = "#007b78"
RUST = "#bc4928"
GRAY = "#90a4b3"
GOLD = "#d99528"
PALE = "#e4edef"
BLUE = "#32629b"
DIV = LinearSegmentedColormap.from_list("change", [BLUE, "#faf8f2", RUST])
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bdcbd2",
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.titlesize": 12,
        "svg.fonttype": "none",
        "svg.hashsalt": "medical-studies",
        "pdf.fonttype": 42,
    }
)


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def save(df, name):
    df.to_csv(TABLE / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")


def figure(title, subtitle, w=10, h=6):
    fig = plt.figure(figsize=(w, h), facecolor="white")
    fig.text(0.06, 1 - 0.38 / h, title, fontsize=16, weight="bold", va="center")
    fig.text(0.06, 1 - 0.72 / h, subtitle, fontsize=10, color="#465e72", va="center")
    return fig


def finish(fig, name, source):
    fig.text(
        0.06,
        0.15 / fig.get_figheight(),
        source,
        fontsize=8.3,
        color="#476479",
        va="bottom",
    )
    for ext in ["png", "svg"]:
        fig.savefig(
            FIG / (name + "." + ext),
            dpi=190,
            bbox_inches="tight",
            pad_inches=0.16,
            metadata={"Date": None} if ext == "svg" else {},
        )
    plt.close(fig)


def verify():
    for path, digest in json.loads((ROOT / "inputs.json").read_text()).items():
        if hashlib.sha256((ROOT / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed input: {path}")
