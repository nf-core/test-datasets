#!/usr/bin/env python
# /// script
# requires-python = ">=3.15"
# dependencies = [
#     "biopython>=1.88",
# ]
# ///
"""Generate the synthetic nf-core/mag test dataset. See README.md for details."""

import argparse
import csv
import gzip
import hashlib
import io
import re
import shutil
import subprocess
import urllib.request
import zipfile
from collections.abc import Iterable
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

SEED = 1
# Mean coverage of each read type = coverage.tsv x this factor
SCALE = {"paired": 0.25, "single": 0.5, "ont": 0.5, "ancient": 1.0}
# Genome whose single-end reads are simulated as ancient DNA (short, deaminated fragments)
ANCIENT = "rickettsia"
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
HOST_URL = "https://raw.githubusercontent.com/nf-core/test-datasets/mag/host_reference/genome.hg38.chr21_10000bp_region.fa"


def main(outdir: Path, genomes_tsv: Path, coverage_tsv: Path, model: Path) -> None:
    refs, reads_dir, tmp = outdir / "refs", outdir / "reads", outdir / "tmp"
    for d in (refs, reads_dir, tmp):
        d.mkdir(parents=True, exist_ok=True)

    with open(coverage_tsv) as f:
        reader = csv.DictReader(f, delimiter="\t")
        coverage = {row.pop("genome"): row for row in reader}
    samples = [c for c in reader.fieldnames or [] if c != "genome"]

    download_references(genomes_tsv, refs)

    # Keep the ground truth and every record's length
    record_genome = {}
    record_length = {}
    community = []
    for ref in sorted(refs.glob("*.fa")):
        for record in SeqIO.parse(ref, "fasta"):
            record_genome[record.id] = ref.stem
            record_length[record.id] = len(record)
            community.append(record)
    community_fa = tmp / "community.fa"
    SeqIO.write(community, community_fa, "fasta")
    write_tsv(outdir / "record_to_genome.tsv", record_genome.items())

    model_reads = read_fastq(model)
    mean_length = round(sum(map(len, model_reads)) / len(model_reads), 1)  # as seqkit stats reports it

    for sample in samples:
        # Illumina reads. Single-end tests read only R1, so they get their own set at a higher coverage.
        # ISS writes reads grouped by record, so shuffle both mates with the same seed.
        paired_cov, _ = record_coverage(record_genome, coverage, sample, "paired", tmp)
        modern = {r: g for r, g in record_genome.items() if g != ANCIENT}
        single_cov, _ = record_coverage(modern, coverage, sample, "single", tmp)
        iss(community_fa, paired_cov, tmp / sample)
        iss(community_fa, single_cov, tmp / f"{sample}_single")
        for r in (1, 2):
            shuffle_to_gz(tmp / f"{sample}_R{r}.fastq", reads_dir / f"{sample}_R{r}.fastq.gz")
        ancient_length = sum(length for r, length in record_length.items() if record_genome[r] == ANCIENT)
        n = int(
            float(coverage[ANCIENT][sample]) * SCALE["ancient"] * ancient_length / 57
        )  # mean fragment length
        with open(tmp / f"{sample}_single_R1.fastq", "a") as f:
            f.write(ancient_reads(refs / f"{ANCIENT}.fa", n, tmp))
        shuffle_to_gz(tmp / f"{sample}_single_R1.fastq", reads_dir / f"{sample}_se.fastq.gz")

        # Nanopore reads.
        # readfaker takes a read count, so derive it from the bases needed
        ont_cov, cov = record_coverage(record_genome, coverage, sample, "ont", tmp)
        n = int(sum(record_length[r] * c for r, c in cov.items()) / mean_length)
        readfaker(community_fa, model, ont_cov, n, tmp / f"{sample}_ont.fastq")
        write_gz(reads_dir / f"{sample}_ont.fastq.gz", (tmp / f"{sample}_ont.fastq").read_text())

    # Two sequencing runs of the first sample (its two halves) for multi-run tests. Listing the
    # same files twice duplicates every read, which makes SPAdes error correction stall.
    first = samples[0]
    for r in (1, 2):
        reads = read_fastq(reads_dir / f"{first}_R{r}.fastq.gz")
        half = len(reads) // 2
        write_gz(reads_dir / f"{first}_run1_R{r}.fastq.gz", "".join(x.format("fastq") for x in reads[:half]))
        write_gz(reads_dir / f"{first}_run2_R{r}.fastq.gz", "".join(x.format("fastq") for x in reads[half:]))

    (outdir / "md5sums.txt").write_text(
        "".join(
            f"{hashlib.md5(p.read_bytes()).hexdigest()}  ./{p.name}\n"
            for p in sorted(reads_dir.glob("*.fastq.gz"))
        )
    )
    shutil.rmtree(tmp)


def download_references(genomes_tsv: Path, refs: Path) -> None:
    """Download the reference genomes and host genome, renaming their records to <genome>_<accession>"""
    with open(genomes_tsv) as f:
        genomes = {row["genome"]: row["accession"] for row in csv.DictReader(f, delimiter="\t")}

    for genome, accession in genomes.items():
        archive = zipfile.ZipFile(
            io.BytesIO(fetch(f"{NCBI}/{accession}/download?include_annotation_type=GENOME_FASTA"))
        )
        [member] = [
            n
            for n in archive.namelist()
            if n.startswith(f"ncbi_dataset/data/{accession}/") and n.endswith("_genomic.fna")
        ]
        write_reference(archive.read(member), genome, refs / f"{genome}.fa")
    write_reference(fetch(HOST_URL), "host", refs / "host.fa")


def record_coverage(
    record_genome: dict[str, str], coverage: dict[str, dict[str, str]], sample: str, kind: str, tmp: Path
) -> tuple[Path, dict[str, float]]:
    """Per-record coverage table: every record gets its genome's coverage x the read type's factor"""
    path = tmp / f"{sample}.{kind}.cov"
    cov = {r: float(coverage[g][sample]) * SCALE[kind] for r, g in record_genome.items()}
    write_tsv(path, ((r, f"{c:g}") for r, c in cov.items()))
    return path, cov


def iss(genomes: Path, coverage_file: Path, output: Path) -> None:
    """Execute ISS to generate Illumina reads with the given coverage table."""
    # HiSeq error model: SPAdes 4.1.0 hangs in error correction on NovaSeq-model reads from ISS 2.0.1.
    # --cpus 1: ISS 2.0.1 crashes with --coverage_file and several cpus.
    subprocess.run(
        [
            "iss",
            "generate",
            f"--genomes={genomes}",
            f"--coverage_file={coverage_file}",
            "--model=hiseq",
            f"--seed={SEED}",
            "--cpus=1",
            f"--output={output}",
            "--quiet",
        ],
        check=True,
    )


def readfaker(reference: Path, model: Path, abundance_file: Path, num_reads: int, output: Path) -> None:
    """Execute readfaker to generate Nanopore reads with the given abundance table."""
    subprocess.run(
        [
            "readfaker",
            f"--reference={reference}",
            f"--input={model}",
            f"--abundance={abundance_file}",
            f"--num-reads={num_reads}",
            f"--seed={SEED}",
            "--circular",
            f"--output={output}",
        ],
        check=True,
    )


def ancient_reads(reference: Path, n: int, tmp: Path) -> str:
    """n deaminated aDNA fragments (gargammel, log-normal lengths with median 55 bp) as FASTQ"""
    # fragSim needs a .fai index; make it on a copy so refs/ stays clean
    reference = Path(shutil.copy(reference, tmp / "ancient.fa"))
    subprocess.run(["samtools", "faidx", reference], check=True)
    frags = subprocess.run(
        [
            "fragSim",
            "-n",
            str(n),
            "--loc",
            "4.0",
            "--scale",
            "0.3",
            "-m",
            "30",
            "--seed",
            str(SEED),
            reference,
        ],
        check=True,
        capture_output=True,
    ).stdout
    deam = subprocess.run(
        ["deamSim", "-damage", "0.03,0.4,0.01,0.3", "--seed", str(SEED), "/dev/stdin"],
        input=frags,
        check=True,
        capture_output=True,
    ).stdout.decode()
    records = list(SeqIO.parse(io.StringIO(deam), "fasta"))
    for i, r in enumerate(records):
        r.id, r.description = f"{ANCIENT}_ancient_{i}", ""
        r.letter_annotations["phred_quality"] = [37] * len(r)
    return "".join(r.format("fastq") for r in records)


def fetch(url: str) -> bytes:
    """Fetch a URL and return its bytes"""
    with urllib.request.urlopen(url) as response:
        return response.read()


def write_reference(fasta: bytes, prefix: str, path: Path) -> None:
    """Write FASTA with each header reduced to its ID and prefixed (>ID desc -> >prefix_ID).
    Uppercase soft-masked bases and turn IUPAC codes into N: ISS copies them into reads, and
    read trimmers only accept ACGTN."""
    records = [
        SeqRecord(Seq(re.sub("[^ACGTN]", "N", str(r.seq).upper())), id=f"{prefix}_{r.id}", description="")
        for r in SeqIO.parse(io.StringIO(fasta.decode()), "fasta")
    ]
    SeqIO.write(records, path, "fasta")


def read_fastq(path: Path) -> list[SeqRecord]:
    """Records of a gzipped FASTQ file"""
    with gzip.open(path, "rt") as f:
        return list(SeqIO.parse(f, "fastq"))


def write_tsv(path: Path, rows: Iterable[Iterable[str]]) -> None:
    with open(path, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def write_gz(path: Path, text: str) -> None:
    with gzip.GzipFile(path, "wb", compresslevel=9, mtime=0) as f:
        f.write(text.encode())


def shuffle_to_gz(fastq: Path, out: Path) -> None:
    """Shuffle reads with seqkit (fixed seed) and gzip them reproducibly"""
    shuffled = subprocess.run(
        ["seqkit", "shuffle", f"--rand-seed={SEED}", fastq], check=True, capture_output=True, text=True
    ).stdout
    write_gz(out, shuffled)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--genomes", type=Path, required=True, help="TSV of genomes and their RefSeq accessions"
    )
    parser.add_argument(
        "--coverage", type=Path, required=True, help="TSV of relative coverage of each genome per sample"
    )
    parser.add_argument(
        "--ont-model", type=Path, required=True, help="real Nanopore reads for readfaker's model"
    )
    parser.add_argument("--outdir", type=Path, required=True, help="output directory")
    args = parser.parse_args()
    main(args.outdir, args.genomes, args.coverage, args.ont_model)
