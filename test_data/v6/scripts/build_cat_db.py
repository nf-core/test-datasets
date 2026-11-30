#!/usr/bin/env python
"""Build a small CAT_pack database from the proteins of the genomes in genomes.tsv, plus an
archaeon and a phage that are not in the community."""

import argparse
import csv
import io
import json
import shutil
import subprocess
import tarfile
import urllib.request
import zipfile
from pathlib import Path

NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
# Nanoarchaeum equitans and phage phiX174 give root and "cellular organisms" several children,
# as in a full database; CAT_pack 6.0.1 crashes on lineages with no such ancestor.
EXTRA = ["GCF_000008085.1", "GCF_000819615.1"]


def main(work: Path, out: Path, genomes_tsv: Path) -> None:
    (work / "input").mkdir(parents=True, exist_ok=True)
    if not (work / "nodes.dmp").exists():
        with tarfile.open(fileobj=io.BytesIO(fetch(TAXDUMP_URL))) as tar:
            tar.extractall(
                work, members=[tar.getmember("nodes.dmp"), tar.getmember("names.dmp")], filter="data"
            )

    # Proteins of each genome; every protein is assigned to its genome's taxid
    with open(genomes_tsv) as f:
        accessions = [row["accession"] for row in csv.DictReader(f, delimiter="\t")] + EXTRA
    proteins, acc2taxid, taxids = [], [("accession", "accession.version", "taxid", "gi")], set()
    for accession in accessions:
        taxid = str(
            json.loads(fetch(f"{NCBI}/{accession}/dataset_report"))["reports"][0]["organism"]["tax_id"]
        )
        taxids.add(taxid)
        archive = zipfile.ZipFile(
            io.BytesIO(fetch(f"{NCBI}/{accession}/download?include_annotation_type=PROT_FASTA"))
        )
        faa = archive.read(f"ncbi_dataset/data/{accession}/protein.faa").decode()
        for line in faa.splitlines(keepends=True):
            if line.startswith(">"):
                protein = line[1:].split()[0]
                line = f">{protein}\n"
                acc2taxid.append((protein.split(".")[0], protein, taxid, "0"))
            proteins.append(line)
    (work / "input/proteins.faa").write_text("".join(proteins))
    with open(work / "input/prot.accession2taxid", "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(acc2taxid)

    # Keep only the taxonomy nodes on the lineages of the genomes
    parent, rows = {}, {}
    with open(work / "nodes.dmp") as f:
        for line in f:
            taxid, parent_id = line.split("\t|\t")[:2]
            parent[taxid] = parent_id
            rows[taxid] = line
    keep = set()
    for taxid in taxids:
        while taxid not in keep:  # ends at the root, which is its own parent
            keep.add(taxid)
            taxid = parent[taxid]
    (work / "input/nodes.dmp").write_text("".join(rows[t] for t in sorted(keep, key=int)))
    with open(work / "names.dmp") as f:
        (work / "input/names.dmp").write_text(
            "".join(line for line in f if line.split("\t|\t")[0] in keep and "scientific name" in line)
        )

    # CAT_pack writes synthetic_cat/{db,tax}, the layout mag expects inside the tarball
    shutil.rmtree(work / "synthetic_cat", ignore_errors=True)
    subprocess.run(
        [
            "CAT_pack",
            "prepare",
            "--db_fasta=input/proteins.faa",
            "--acc2tax=input/prot.accession2taxid",
            "--names=input/names.dmp",
            "--nodes=input/nodes.dmp",
            "--db_dir=synthetic_cat",
            "--common_prefix=synthetic_cat",
        ],
        check=True,
        cwd=work,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(out, "w:gz") as tar:
        tar.add(work / "synthetic_cat", arcname="synthetic_cat")


def fetch(url: str) -> bytes:
    with urllib.request.urlopen(url) as response:
        return response.read()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--genomes", type=Path, required=True, help="TSV of genomes and their RefSeq accessions"
    )
    parser.add_argument(
        "--workdir", type=Path, required=True, help="working directory; keeps the NCBI taxonomy between runs"
    )
    parser.add_argument("--out", type=Path, required=True, help="output tarball (.tar.gz)")
    args = parser.parse_args()
    main(args.workdir, args.out, args.genomes)
