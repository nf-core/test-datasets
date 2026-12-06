#!/usr/bin/env python3
"""Make the paired-end UMI test data for nf-core/methylseq.

Two read sets, each with known PCR copies and same-sequence twins:

- bisulfite: directional bisulfite read pairs simulated from reference/genome.fa (lambda).
- taps: a random subset of the TAPS read pairs in testdata/taps (mouse chr19, lambda and a 2 kb control).

Every source pair gets a random 8 bp UMI on each read. A PCR copy repeats a source pair with
the same UMIs; in a quarter of the copied families, one copy has one UMI base changed. A twin
repeats a source pair with new UMIs, so it is a separate molecule that only looks like a
duplicate by position. UMI-aware duplicate marking should flag every copy and no twin.

Outputs, for each read set:
- <prefix>_R1/R2.fastq.gz: inline UMIs, the first 8 bases of each read (read structure "8M+T 8M+T").
- <prefix>_names_R1/R2.fastq.gz (with --read-names): the same pairs without the inline UMI, with
  the UMIs as the last colon-separated field of the read name ("UMI1+UMI2", as written by BCL Convert).

Only the Python standard library is used. The output is the same for the same inputs and seed.
"""

import argparse
import gzip
import random
import sys

UMI_LENGTH = 8
BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    contigs = {}
    name = None
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                contigs[name] = []
            elif name is not None:
                contigs[name].append(line.upper())
    return {name: "".join(seq) for name, seq in contigs.items()}


def read_fastq_pairs(path_r1, path_r2):
    def records(path):
        with gzip.open(path, "rt") as handle:
            while True:
                header = handle.readline()
                if not header:
                    return
                seq = handle.readline().rstrip("\n")
                handle.readline()
                qual = handle.readline().rstrip("\n")
                yield header[1:].split()[0], seq, qual

    pairs = []
    for (name1, seq1, qual1), (name2, seq2, qual2) in zip(records(path_r1), records(path_r2)):
        if name1.removesuffix("/1") != name2.removesuffix("/2"):
            sys.exit(f"Read names differ between {path_r1} and {path_r2}: {name1} and {name2}")
        pairs.append((seq1, qual1, seq2, qual2))
    return pairs


def bisulfite_convert(top, start, end, strand, cpg_methylation, rng):
    """One converted molecule. 'OT' converts the top strand, 'OB' the bottom strand; returns the molecule 5' to 3'."""
    bases = list(top[start:end])
    for i in range(start, end):
        base = top[i]
        if strand == "OT" and base == "C":
            methylated = i + 1 < len(top) and top[i + 1] == "G" and rng.random() < cpg_methylation
            if not methylated:
                bases[i - start] = "T"
        elif strand == "OB" and base == "G":
            # A G on the top strand is a C on the bottom strand, in a CpG if the top-strand base before it is a C
            methylated = i > 0 and top[i - 1] == "C" and rng.random() < cpg_methylation
            if not methylated:
                bases[i - start] = "A"
    molecule = "".join(bases)
    return molecule if strand == "OT" else revcomp(molecule)


def simulate_bisulfite(genome, n_pairs, read_length, rng, cpg_methylation=0.75, mean_fragment=250, sd_fragment=50):
    contigs = sorted(genome)
    weights = [len(genome[name]) for name in contigs]
    min_fragment = read_length + 20
    qual = "I" * read_length
    pairs = []
    for _ in range(n_pairs):
        top = genome[rng.choices(contigs, weights=weights)[0]]
        fragment = max(min_fragment, min(int(rng.gauss(mean_fragment, sd_fragment)), 400, len(top)))
        start = rng.randrange(len(top) - fragment + 1)
        molecule = bisulfite_convert(top, start, start + fragment, rng.choice(["OT", "OB"]), cpg_methylation, rng)
        pairs.append((molecule[:read_length], qual, revcomp(molecule)[:read_length], qual))
    return pairs


def random_umi(rng):
    return "".join(rng.choice(BASES) for _ in range(UMI_LENGTH))


def mutate_one_base(umi, rng):
    pos = rng.randrange(len(umi))
    return umi[:pos] + rng.choice([b for b in BASES if b != umi[pos]]) + umi[pos + 1 :]


def distance(a, b):
    return sum(x != y for x, y in zip(a, b))


def add_umis(pairs, n_copies, n_twins, rng):
    """Returns molecules (pair index, UMI 1, UMI 2, role, family) in a random order."""
    sources = [(i, random_umi(rng), random_umi(rng), "source", i) for i in range(len(pairs))]

    copied = [rng.randrange(len(pairs)) for _ in range(n_copies)]
    families = sorted(set(copied))
    # At most one copy per family carries a UMI error, so every member is within one mismatch of every other
    with_error = set(rng.sample(families, len(families) // 4))
    copies = []
    for i in copied:
        umi1, umi2 = sources[i][1], sources[i][2]
        if i in with_error:
            with_error.discard(i)
            if rng.random() < 0.5:
                umi1 = mutate_one_base(umi1, rng)
            else:
                umi2 = mutate_one_base(umi2, rng)
            copies.append((i, umi1, umi2, "copy_umi_error", i))
        else:
            copies.append((i, umi1, umi2, "copy", i))

    twins = []
    for n, i in enumerate(rng.sample(range(len(pairs)), n_twins)):
        while True:
            umi1, umi2 = random_umi(rng), random_umi(rng)
            if distance(umi1 + umi2, sources[i][1] + sources[i][2]) >= 4:
                break
        twins.append((i, umi1, umi2, "twin", len(pairs) + n))

    molecules = sources + copies + twins
    rng.shuffle(molecules)
    return molecules


def open_out(path):
    # No file name and a fixed mtime in the gzip header keep the output byte-identical between runs
    raw = open(path, "wb")
    return raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9)


def write_reads(pairs, molecules, outdir, prefix, flowcell, read_names, umi_qual, truth):
    paths = [f"{outdir}/{prefix}_R1.fastq.gz", f"{outdir}/{prefix}_R2.fastq.gz"]
    if read_names:
        paths += [f"{outdir}/{prefix}_names_R1.fastq.gz", f"{outdir}/{prefix}_names_R2.fastq.gz"]
    files = [open_out(path) for path in paths]
    handles = [gz for _, gz in files]
    for n, (i, umi1, umi2, role, family) in enumerate(molecules):
        seq1, qual1, seq2, qual2 = pairs[i]
        name = f"UMISIM:1:{flowcell}:1:{1101 + n // 10000}:{1000 + n % 10000}:{1000 + n}"
        handles[0].write(f"@{name}\n{umi1}{seq1}\n+\n{umi_qual * UMI_LENGTH}{qual1}\n".encode())
        handles[1].write(f"@{name}\n{umi2}{seq2}\n+\n{umi_qual * UMI_LENGTH}{qual2}\n".encode())
        if read_names:
            handles[2].write(f"@{name}:{umi1}+{umi2}\n{seq1}\n+\n{qual1}\n".encode())
            handles[3].write(f"@{name}:{umi1}+{umi2}\n{seq2}\n+\n{qual2}\n".encode())
        if truth:
            truth.write(f"{prefix}\t{name}\t{role}\t{family}\t{umi1}\t{umi2}\n")
    # GzipFile.close() leaves a file object it was given open
    for raw, gz in files:
        gz.close()
        raw.close()
    return paths


def summary(prefix, pairs, molecules):
    roles = [m[3] for m in molecules]
    copies = roles.count("copy") + roles.count("copy_umi_error")
    print(
        f"{prefix}: {len(molecules)} read pairs = {len(pairs)} sources + {copies} PCR copies "
        f"({roles.count('copy_umi_error')} with one UMI error) + {roles.count('twin')} twins; "
        f"expected duplicates: {copies}",
        file=sys.stderr,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome", required=True, help="Bisulfite reference, e.g. reference/genome.fa")
    parser.add_argument("--taps-r1", required=True, help="testdata/taps/taps_mm10_chr19_R1.fastq.gz")
    parser.add_argument("--taps-r2", required=True, help="testdata/taps/taps_mm10_chr19_R2.fastq.gz")
    parser.add_argument("--outdir", default=".")
    parser.add_argument("--seed", type=int, default=671)
    parser.add_argument("--bisulfite-pairs", type=int, default=2000)
    parser.add_argument("--bisulfite-copies", type=int, default=500)
    parser.add_argument("--bisulfite-twins", type=int, default=150)
    parser.add_argument("--bisulfite-read-length", type=int, default=92, help="Genomic bases per read, after the UMI")
    parser.add_argument("--taps-pairs", type=int, default=4000)
    parser.add_argument("--taps-copies", type=int, default=1000)
    parser.add_argument("--taps-twins", type=int, default=200)
    parser.add_argument("--truth", help="Optional TSV: read set, read name, role, family, UMI 1, UMI 2")
    args = parser.parse_args()

    truth = open(args.truth, "w") if args.truth else None
    if truth:
        truth.write("read_set\tread_name\trole\tfamily\tumi1\tumi2\n")

    rng = random.Random(args.seed)
    pairs = simulate_bisulfite(read_fasta(args.genome), args.bisulfite_pairs, args.bisulfite_read_length, rng)
    molecules = add_umis(pairs, args.bisulfite_copies, args.bisulfite_twins, rng)
    write_reads(pairs, molecules, args.outdir, "bisulfite_umi", "UMIBS01", True, "I", truth)
    summary("bisulfite_umi", pairs, molecules)

    rng = random.Random(args.seed)
    taps = read_fastq_pairs(args.taps_r1, args.taps_r2)
    pairs = [taps[i] for i in sorted(rng.sample(range(len(taps)), args.taps_pairs))]
    molecules = add_umis(pairs, args.taps_copies, args.taps_twins, rng)
    write_reads(pairs, molecules, args.outdir, "taps_umi", "UMITAPS1", False, "E", truth)
    summary("taps_umi", pairs, molecules)

    if truth:
        truth.close()


if __name__ == "__main__":
    main()
