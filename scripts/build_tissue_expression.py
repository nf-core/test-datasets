#!/usr/bin/env python3
"""Build per-tissue gene x sample TPM matrices from GTEx v8 per-sample data.

Matches the nMAGMA original input format:
  - rows = genes (gene SYMBOLS, as used in the original signifgenepairs output)
  - columns = per-sample TPM of the requested tissue
Gene symbol / ENSG rows with duplicate symbols are collapsed by taking the
highest TPM (Ensembl symbol-level median would be ambiguous; this keeps one row per symbol).

Used on the command line (one tissue -> one file) and imported by make_test_data.py
(build_tissue_matrix()).
"""
import argparse
import gzip
import sys

import numpy as np
import pandas as pd

TISSUE_SMTSD = {
    "Cortex": "Brain - Cortex",
    "Hippocampus": "Brain - Hippocampus",
    "Liver": "Liver",
    "Small_Bowel": "Small Intestine - Terminal Ileum",
    "Heart_Atrial_Appendage": "Heart - Atrial Appendage",
}


def build_tissue_matrix(tpm, attrs, tissue, log=print):
    """genes (symbol index, 'Description') x samples TPM DataFrame of one tissue

    tpm:    GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz
    attrs:  GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
    tissue: a key of TISSUE_SMTSD
    """
    smtsd = TISSUE_SMTSD[tissue]

    attrs = pd.read_csv(attrs, sep="\t", usecols=["SAMPID", "SMTSD"])
    samples = attrs.loc[attrs["SMTSD"] == smtsd, "SAMPID"].tolist()
    log(f"[{tissue}] samples annotated as '{smtsd}': {len(samples)}")

    # memory-efficient read: the matrix has ~17k sample columns, of which only the tissue's
    # are kept, line by line (pandas' usecols still needs > 7 GB here)
    opener = gzip.open if str(tpm).endswith(".gz") else open
    with opener(tpm, "rt") as f:
        f.readline()
        f.readline()                                   # GCT: version, dimensions
        cols = f.readline().rstrip("\n").split("\t")
        index = {c: i for i, c in enumerate(cols)}
        avail = [s for s in cols if s in set(samples)]  # file order
        missing = set(samples) - set(cols)
        if missing:
            log(f"  WARNING: {len(missing)} annotated samples not present in TPM matrix")
        log(f"[{tissue}] usable sample columns: {len(avail)}")
        keep = [index["Name"], index["Description"]] + [index[s] for s in avail]
        names, descs, values = [], [], []
        for line in f:
            x = line.rstrip("\n").split("\t")
            names.append(x[keep[0]])
            descs.append(x[keep[1]])
            values.append(np.array([x[i] for i in keep[2:]], dtype=float))
    df = pd.DataFrame(np.vstack(values), columns=avail)
    df.insert(0, "Description", descs)
    df.insert(0, "Name", names)
    df["Description"] = df["Description"].fillna("").astype(str)
    df = df[df["Description"].str.len() > 0]
    log(f"[{tissue}] raw gene rows: {len(df)} (unique ENSG)")

    # collapse duplicate symbols by keeping the highest TPM per symbol
    df["_max"] = df[avail].max(axis=1, numeric_only=True)
    df = df.sort_values("_max", ascending=False).drop_duplicates(subset="Description", keep="first")
    df = df.drop(columns=["_max", "Name"]).set_index("Description")
    log(f"[{tissue}] genes after symbol dedup: {len(df)}")
    return df


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpm", required=True, help="path to GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz")
    parser.add_argument("--attrs", required=True, help="path to GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
    parser.add_argument("--tissue", required=True, choices=sorted(TISSUE_SMTSD))
    parser.add_argument("--out", required=True, help="output .txt path (genes x samples)")
    args = parser.parse_args()

    df = build_tissue_matrix(args.tpm, args.attrs, args.tissue)
    df.to_csv(args.out, sep="\t")
    print(f"[{args.tissue}] wrote {len(df)} x {df.shape[1]} to {args.out}")


if __name__ == "__main__":
    sys.exit(main())
