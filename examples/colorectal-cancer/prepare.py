"""Recreate the paired study inputs from downloaded GEO and NCBI tables."""

import csv, gzip, re, sys
from pathlib import Path


def prepare(cache, dest):
    dest.mkdir(exist_ok=True, parents=True)
    with gzip.open(cache / "meta.gz", "rt") as f:
        meta = {
            r[0]: r[1:]
            for r in csv.reader(f, delimiter="\t")
            if r and r[0] in ("!Sample_title", "!Sample_geo_accession")
        }
    pairs = {}
    for gsm, label in zip(
        meta["!Sample_geo_accession"], meta["!Sample_title"], strict=True
    ):
        m = re.fullmatch(
            r"(normal colon|primary colorectal cancer|metastasized cancer) AMC_(\d+)-(\d)",
            label,
        )
        if not m:
            raise ValueError(label)
        tissue, subject, code = m.groups()
        if (
            code
            != {
                "primary colorectal cancer": "1",
                "normal colon": "2",
                "metastasized cancer": "3",
            }[tissue]
        ):
            raise ValueError("Unexpected sample type")
        if (subject, code) in pairs:
            raise ValueError("Repeated specimen")
        pairs[subject, code] = gsm
    subjects = sorted({s for s, c in pairs}, key=int)
    if len(subjects) != 18 or len(pairs) != 54:
        raise ValueError("Unexpected design")
    ids = [
        (f"P{i:02}", t, pairs[s, code])
        for i, s in enumerate(subjects, 1)
        for t, code in [("Normal", "2"), ("Tumor", "1")]
    ]
    with (dest / "samples.tsv").open("w") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["pair", "tissue", "accession"])
        w.writerows(ids)
    with gzip.open(cache / "info.gz", "rt") as f:
        genes = {
            r["GeneID"]: r["Symbol"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["#tax_id"] == "9606"
        }
    with gzip.open(cache / "counts.gz", "rt") as f, (dest / "symbols.tsv").open(
        "w"
    ) as syms:
        source = csv.reader(f, delimiter="\t")
        header = next(source)
        if set(header[1:]) != set(pairs.values()) or len(header) != 55:
            raise ValueError("GSM mismatch")
        ix = [header.index(g) for _, _, g in ids]
        syms.write("GeneID\tsymbol\n")
        with gzip.GzipFile(
            filename=str(dest / "counts.tsv.gz"), mode="wb", mtime=0
        ) as out:
            out.write(("GeneID\t" + "\t".join(header[i] for i in ix) + "\n").encode())
            for row in source:
                syms.write(row[0] + "\t" + genes.get(row[0], "ID" + row[0]) + "\n")
                out.write(("\t".join([row[0]] + [row[i] for i in ix]) + "\n").encode())


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
