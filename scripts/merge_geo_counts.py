#!/usr/bin/env python3
"""Merge per-sample GEO count files (GSE280271_RAW.tar) into one genes x samples matrix.

Each file in the archive holds one sample: a gene ID column and a count column.
The script reads the files directly from the .tar (nothing is extracted to disk), checks that they
are consistent, and writes counts.csv. It can also write a samplesheet (sample,condition) using the
words "tumor"/"tumour" and "non-diseased"/"normal"/"control" in the file names.

Usage:
    python scripts/merge_geo_counts.py --tar GSE280271_RAW.tar --out data/counts.csv \
        --samplesheet data/samplesheet.csv
"""
import argparse
import re
import tarfile

import numpy as np
import pandas as pd

NORMAL_WORDS = ("non-diseased", "nondiseased", "normal", "control", "healthy")
TUMOUR_WORDS = ("tumor", "tumour")


def condition_from_name(name):
    low = name.lower()
    if any(w in low for w in NORMAL_WORDS):   # checked first: "non-diseased" must not be read as tumour
        return "normal"
    if any(w in low for w in TUMOUR_WORDS):
        return "tumour"
    raise SystemExit(f"Cannot tell tumour from normal for file: {name}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tar", required=True, help="GEO RAW archive, e.g. GSE280271_RAW.tar")
    p.add_argument("--out", default="counts.csv", help="output count matrix (default: counts.csv)")
    p.add_argument("--samplesheet", help="optional output samplesheet (sample,condition)")
    a = p.parse_args()

    columns, conditions = {}, {}
    with tarfile.open(a.tar) as tar:
        members = [m for m in tar.getmembers() if m.isfile() and m.name.endswith((".txt.gz", ".tsv.gz", ".csv.gz"))]
        if not members:
            raise SystemExit("No per-sample .txt.gz files found in the archive.")
        for m in sorted(members, key=lambda m: m.name):
            match = re.search(r"(GSM\d+)", m.name)
            if not match:
                raise SystemExit(f"No GSM sample ID in file name: {m.name}")
            gsm = match.group(1)
            df = pd.read_csv(tar.extractfile(m), sep="\t", index_col=0, compression="gzip")
            if df.shape[1] != 1:
                raise SystemExit(f"{m.name}: expected one count column, found {df.shape[1]}")
            columns[gsm] = df.iloc[:, 0]
            conditions[gsm] = condition_from_name(m.name)

    counts = pd.DataFrame(columns)
    if counts.isna().any().any():
        raise SystemExit("Files do not contain the same genes, so they cannot be merged safely.")
    if counts.index.duplicated().any():
        raise SystemExit("Duplicate gene IDs found.")
    if not np.allclose(counts.values, np.round(counts.values)):
        raise SystemExit("Counts are not whole numbers. DESeq2 needs raw counts.")
    counts = counts.astype(int)
    counts.index.name = "gene"
    counts.to_csv(a.out)
    print(f"Wrote {a.out}: {counts.shape[0]} genes x {counts.shape[1]} samples")

    if a.samplesheet:
        sheet = pd.DataFrame({"condition": pd.Series(conditions)})
        sheet.index.name = "sample"
        sheet.to_csv(a.samplesheet)
        print(f"Wrote {a.samplesheet}: {sheet['condition'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
