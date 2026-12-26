#!/usr/bin/env python3
"""Create the test data of the pipeline by sampling genes.

Samples N protein-coding autosomal genes at random from the whole genome (seeded, so
the result is reproducible) and subsets every input of the test samplesheet to what
those genes need: the GWAS, the gene annotation and the reference panel to the genes
+- a window, plus a few eQTL, Hi-C and co-expression (TOM) links per gene, so that every
mapping of the pipeline has something to map. The script lives in scripts/; the full
inputs are read from --input-dir (default original_data/ in the folder above it, the test
data folder), each under its original name (--gwas, --gtf, ... override single files):

  original_data/nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl
  original_data/gencode.v19.annotation.gtf
  original_data/EUR/EUR.bed/.bim/.fam
  original_data/Heart_Atrial_Appendage.v8.signif_variant_gene_pairs.txt.gz      (eQTL)
  original_data/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz
  original_data/heart_HiC.bedpe            (Hi-C; prepare_heart_pcHiC_bedpe.sh from GEO GSE86189)
  original_data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz       (TOM)
  original_data/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt            (TOM)

and the outputs are written to folders of the test data folder:

  gwas/afib_genes<N>.tbl         header + the GWAS rows inside the N sampled genes +- window
                                 and at the extra eQTL / Hi-C SNPs of those genes; lines
                                 and their order are unchanged (one file per N)
  gene_list/genes<N>.txt         the N sampled genes (Ensembl IDs without version, one
                                 per line), for the samplesheet column score_genes
  gene_annotation/gencode.v19.annotation_subset.gtf
                                 header + the gene / transcript / exon lines (the only
                                 features the pipeline reads) of the sampled genes and
                                 their TOM partner genes
  reference_panel/EUR_subset.bed/.bim/.fam
                                 the PLINK panel restricted to the SNPs of the GWAS
                                 subset (windows + extra SNPs); all samples are kept
  eqtl/<tissue>.v8.signif_variant_gene_pairs_subset.txt.gz
                                 the eQTL pairs kept for the sampled and partner genes
  eqtl/<lookup>_subset.txt.gz    the GTEx lookup table rows of those eQTL variants
  hic/heart_HiC_subset.bedpe     the Hi-C contacts kept for the sampled genes (each once;
                                 heart_HiC.bedpe lists every pair once per tissue)
  expression/GTEx_v8_<tissue>_Expression_subset.txt
                                 TPM matrix (gene symbols x samples) of the network genes:
                                 sampled genes, their partners and background genes

The tissue matrix built from the GTEx TPM file (build_tissue_expression.py) is cached as
<input dir>/GTEx_v8_<tissue>_Expression.txt.gz and reused on later runs.

What is kept per sampled gene (the "extra" SNPs and genes):
  eQTL  the --eqtl-per-gene most significant eQTLs (pval_nominal) whose variant lifts to
        hg19 (lookup table) and is in the GWAS with the same alleles
  Hi-C  the --hic-per-gene highest-scoring contacts with one anchor on a promoter of the
        gene (2 kb upstream of a TSS, as SNP2GENE_HIC), and --hic-snps-per-anchor GWAS
        SNPs (evenly spaced) of each other anchor
  TOM   the network is the top --tom-variance-quantile most variable genes of the tissue
        (as SNP2GENE_TOM_NETWORK). For each sampled gene in it: the --tom-partners genes
        with the highest |Pearson r| that have eQTLs and a GENCODE v19 symbol; their
        eQTLs are kept like those of the sampled genes. --tom-background random network
        genes are added to the matrix, so the scale-free fit has a network to fit.
        The matrix is already variance-filtered: run the test with tom_variance_quantile = 0.

The gene sets are nested: one seeded shuffle of all genes, of which the first N are
taken, so the 100-gene set is part of the 1000-gene set. The GTF, the reference panel
and the mapping files are written once, for the largest N, so they cover every GWAS
subset (the pipeline's --bfile_prefix names one panel).

Steps (each one is labelled FROM -> TO in the code):
  1  full GTF                           -> genes, gene names, transcript TSSs (in memory)
  2  genes + seed                       -> nested gene samples as merged intervals
  3  TPM + sample attributes            -> tissue matrix -> TOM partners, expression subset
  4  eQTL file + lookup table           -> candidate eQTLs of sampled + partner genes
  5  Hi-C file + sampled genes          -> kept contacts, their far anchors
  6  GWAS (pass 1)                      -> which candidates / anchor SNPs are in the GWAS
                                           -> eQTL subset, lookup subset, Hi-C subset
  7  GWAS (pass 2)                      -> gwas/afib_genes<N>.tbl, one per N
  8  gene samples                       -> gene_list/genes<N>.txt
  9  full GTF + sampled + partner genes -> gene_annotation/gencode.v19.annotation_subset.gtf
 10  full EUR panel + GWAS subset SNPs  -> reference_panel/EUR_subset.bed/.bim/.fam

Usage:
  scripts/make_test_data.py [--input-dir original_data] [--n-genes 100] [--gene-window 10000] [--seed 42]
                            [--eqtl-per-gene 5] [--hic-per-gene 3] [--hic-snps-per-anchor 10]
                            [--tom-partners 3] [--tom-background 300] [--no-mappings] [--genes-only]

All text outputs are written with LF line ends, also on Windows.

Needs Python >= 3.9. Standard library only, except for the TOM step (pandas, numpy and
build_tissue_expression.py next to this script). Reads the 2.4 GB GWAS twice, the 1.2 GB
GTF twice, the 0.8 GB lookup table, the 1.6 GB Hi-C file and the .bim once, the 1.6 GB TPM
file once (then the cached matrix), and only the kept SNPs of the .bed.
"""
import argparse
import bisect
import gzip
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
DIR = SCRIPTS.parent                  # the test data folder: inputs and outputs
DEFAULT_INPUT_DIR = DIR / "original_data"
# Default input of each file option: this name inside --input-dir
INPUT_NAMES = {
    "gwas": "nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl",
    "gtf": "gencode.v19.annotation.gtf",
    "bfile": "EUR/EUR",
    "eqtl": "Heart_Atrial_Appendage.v8.signif_variant_gene_pairs.txt.gz",
    "lookup": "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz",
    "hic": "heart_HiC.bedpe",
    "tpm": "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz",
    "attrs": "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
}
DEFAULT_TISSUE = "Heart_Atrial_Appendage"
GTF_OUT_DIR = DIR / "gene_annotation"
PANEL_OUT_DIR = DIR / "reference_panel"
EQTL_OUT_DIR = DIR / "eqtl"
HIC_OUT_DIR = DIR / "hic"
EXPR_OUT_DIR = DIR / "expression"

AUTOSOMES = {str(c) for c in range(1, 23)}
GENE_ID = re.compile(r'gene_id "([^"]+)"')
GENE_TYPE = re.compile(r'gene_type "([^"]+)"')
GENE_NAME = re.compile(r'gene_name "([^"]+)"')
GTF_FEATURES = {"gene", "transcript", "exon"}   # the only ones the pipeline reads
BED_MAGIC = b"\x6c\x1b\x01"   # PLINK 1 .bed, SNP-major
CHUNK = 64 * 1024 * 1024      # bytes read from the .bed at a time
PROMOTER_UP = 2000            # SNP2GENE_HIC defaults: 2 kb upstream of the TSS, 0 downstream
PROMOTER_DOWN = 0


def die(msg):
    sys.exit(f"ERROR: {msg}")


def rel(path):
    """path relative to the test data folder when it is inside it"""
    path = Path(path).resolve()
    return path.relative_to(DIR) if path.is_relative_to(DIR) else path


def xopen(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def base_id(gene_id):
    """ENSG00000123.4 -> ENSG00000123"""
    return gene_id.split(".", 1)[0]


# =============================================================================
# STEP 1  GTF -> genes, names and transcript TSSs
#   FROM  original_data/gencode.v19.annotation.gtf   (GENCODE v19, GRCh37)
#   TO    protein-coding autosomal genes (gene_id, chr, start, end), sorted by gene_id
#         so the order does not depend on the GTF line order; every gene's name;
#         the transcript TSSs (chr, tss, strand) of every protein-coding gene
# =============================================================================
def read_gtf(gtf):
    genes, names, tss = [], {}, defaultdict(list)
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.split("\t", 8)
            if x[2] not in ("gene", "transcript"):
                continue
            t = GENE_TYPE.search(x[8])
            coding = bool(t) and t.group(1) == "protein_coding"
            gid = GENE_ID.search(x[8]).group(1)
            if x[2] == "gene":
                n = GENE_NAME.search(x[8])
                if n:
                    names[base_id(gid)] = n.group(1)
                chrom = x[0].removeprefix("chr")
                if coding and chrom in AUTOSOMES:
                    genes.append((gid, chrom, int(x[3]), int(x[4])))
            elif coding:
                pos = int(x[3]) if x[6] == "+" else int(x[4])
                tss[base_id(gid)].append((x[0].removeprefix("chr"), pos, x[6]))
    genes.sort()
    return genes, names, tss


# =============================================================================
# STEP 2  genes + seed -> nested samples as merged intervals
#   FROM  gene list, seed, sizes N
#   TO    per N: {chr: (starts, ends)} of the merged gene +- window intervals
# =============================================================================
def merge(intervals):
    """Sorted, non-overlapping intervals as two lists (starts, ends) for bisect."""
    starts, ends = [], []
    for lo, hi in sorted(intervals):
        if ends and lo <= ends[-1]:
            ends[-1] = max(ends[-1], hi)
        else:
            starts.append(lo)
            ends.append(hi)
    return starts, ends


def sample_regions(genes, sizes, seed, window):
    """Per N: merged intervals and the sampled gene IDs"""
    order = genes[:]
    random.Random(seed).shuffle(order)
    regions, sampled = {}, {}
    for n in sizes:
        sampled[n] = [gid for gid, _chrom, _start, _end in order[:n]]
        by_chr = {}
        for _gid, chrom, start, end in order[:n]:
            by_chr.setdefault(chrom, []).append((max(1, start - window), end + window))
        regions[n] = {c: merge(iv) for c, iv in by_chr.items()}
    return regions, sampled


def inside(region, chrom, pos):
    iv = region.get(chrom)
    if not iv:
        return False
    i = bisect.bisect_right(iv[0], pos) - 1
    return i >= 0 and pos <= iv[1][i]


# =============================================================================
# STEP 3  TPM + sample attributes -> TOM partners and the expression subset
#   FROM  original_data/GTEx_..._gene_tpm.gct.gz + ..._SampleAttributesDS.txt
#         (build_tissue_expression.py; the tissue matrix is cached in the input dir)
#   TO    per sampled gene: its partner genes (base Ensembl IDs);
#         expression/GTEx_v8_<tissue>_Expression_subset.txt
# =============================================================================
def tissue_matrix(tpm, attrs, tissue, cache_dir):
    import pandas as pd
    cached = Path(cache_dir) / f"GTEx_v8_{tissue}_Expression.txt.gz"
    if cached.exists():
        print(f"TOM:   tissue matrix {rel(cached)} (cached)")
        return pd.read_csv(cached, sep="\t", index_col=0)
    sys.path.insert(0, str(SCRIPTS))
    from build_tissue_expression import build_tissue_matrix
    for p in (tpm, attrs):
        if not Path(p).exists():
            die(f"TOM input missing: {p}")
    df = build_tissue_matrix(tpm, attrs, tissue, log=lambda m: print(f"TOM:   {m}"))
    df.to_csv(cached, sep="\t", lineterminator="\n")
    print(f"TOM:   tissue matrix cached as {rel(cached)}")
    return df


def tom_partners(expr, sampled_ids, names, eqtl_genes, n_partners, n_background,
                 variance_quantile, seed):
    """{sampled gene: [partner gene ids]} and the rows (symbols) of the expression subset"""
    import numpy as np
    variances = expr.var(axis=1)
    network = expr[variances > variances.quantile(variance_quantile)]
    # GENCODE v19 symbol -> gene id; symbols used by several genes are skipped, as are
    # symbols GENCODE v19 does not know (GTEx v8 uses GENCODE v26)
    by_symbol = defaultdict(list)
    for gid, name in names.items():
        by_symbol[name].append(gid)
    symbol_id = {s: ids[0] for s, ids in by_symbol.items() if len(ids) == 1}

    sampled = set(sampled_ids)
    in_network = {g: names[g] for g in sampled_ids if names.get(g) in network.index}
    candidates = [s for s in network.index
                  if s in symbol_id and symbol_id[s] in eqtl_genes and symbol_id[s] not in sampled]
    print(f"TOM:   network: {len(network):,} of {len(expr):,} genes (variance > "
          f"{variance_quantile} quantile); {len(in_network)} of {len(sampled_ids)} sampled "
          f"genes in it; {len(candidates):,} partner candidates (with eQTLs)")

    values = network.to_numpy(dtype=float)
    values = values - values.mean(axis=1, keepdims=True)
    values /= np.linalg.norm(values, axis=1, keepdims=True)
    row = {s: i for i, s in enumerate(network.index)}
    cand_rows = values[[row[s] for s in candidates]]

    partners = {}
    for g, s in in_network.items():
        r = np.abs(cand_rows @ values[row[s]])
        top = np.argsort(-r, kind="stable")[:n_partners]
        partners[g] = [symbol_id[candidates[i]] for i in top]

    keep = set(in_network.values()) | {names[p] for ps in partners.values() for p in ps}
    rest = sorted(set(network.index) - keep)
    keep |= set(random.Random(seed).sample(rest, min(n_background, len(rest))))
    rows = [s for s in network.index if s in keep]          # matrix order
    return partners, network.loc[rows]


# =============================================================================
# STEP 4  eQTL file + lookup table -> candidate eQTLs
#   FROM  original_data/<tissue>.v8.signif_variant_gene_pairs.txt.gz + lookup table
#   TO    per gene: eQTL lines sorted by pval_nominal, with the hg19 variant of each
# =============================================================================
def eqtl_genes(eqtl):
    with xopen(eqtl) as f:
        cols = f.readline().rstrip("\n").split("\t")
        gi = cols.index("gene_id")
        return {base_id(line.split("\t", gi + 1)[gi]) for line in f}


def eqtl_candidates(eqtl, lookup, genes):
    """header, {gene: [(pval, b38 id, b37 id, line)]} for the given base gene IDs"""
    rows = defaultdict(list)
    with xopen(eqtl) as f:
        header = f.readline()
        cols = header.rstrip("\n").split("\t")
        gi, vi, pi = cols.index("gene_id"), cols.index("variant_id"), cols.index("pval_nominal")
        for line in f:
            x = line.rstrip("\n").split("\t")
            g = base_id(x[gi])
            if g in genes:
                rows[g].append((float(x[pi]), x[vi], line))
    needed = {v for r in rows.values() for _p, v, _l in r}

    b37 = {}
    with xopen(lookup) as f:
        lookup_header = f.readline()
        cols = lookup_header.rstrip("\n").split("\t")
        vi, bi = cols.index("variant_id"), cols.index("variant_id_b37")
        for line in f:
            v = line[:line.index("\t")]
            if v in needed:
                x = line.rstrip("\n").split("\t")
                if x[bi].count("_") >= 3:          # not lifted: '.', 'NA' or empty
                    b37[v] = (x[bi], line)
    cands = {g: sorted((p, v, b37[v][0], line) for p, v, line in r if v in b37)
             for g, r in rows.items()}
    n = sum(len(r) for r in rows.values())
    print(f"eQTL:  {n:,} pairs of {len(rows)} genes, {sum(map(len, cands.values())):,} "
          f"of them lift to hg19")
    return header, cands, lookup_header, {v: line for v, (_b, line) in b37.items()}


def parse_b37(b37_id):
    """1_123_A_G_b37 -> ('1', 123, {'A', 'G'})"""
    x = b37_id.split("_")
    return x[0], int(x[1]), {x[2].upper(), x[3].upper()}


# =============================================================================
# STEP 5  Hi-C file -> contacts of the sampled genes' promoters
#   FROM  original_data/heart_HiC.bedpe (header, whitespace-separated; every pair once per
#         tissue, so each contact occurs several times: kept once below)
#   TO    per sampled gene: its --hic-per-gene highest-scoring contacts (line, far anchor)
# =============================================================================
def hic_contacts(hic, gene_ids, tss, per_gene):
    by_chr = defaultdict(list)         # chr -> [(start0, end, gene)] like gtf_to_promoters
    for g in gene_ids:
        for chrom, pos, strand in tss.get(base_id(g), []):
            if strand == "+":
                lo, hi = max(1, pos - PROMOTER_UP), pos + PROMOTER_DOWN
            else:
                lo, hi = max(1, pos - PROMOTER_DOWN), pos + PROMOTER_UP
            by_chr[chrom].append((lo - 1, hi, base_id(g)))
    # chr -> (sorted promoter starts, promoters, longest promoter): with 30 M Hi-C lines a scan
    # of all promoters per line is too slow, so the overlapping ones are found by bisect
    proms = {}
    for chrom, ps_ in by_chr.items():
        ps_.sort()
        proms[chrom] = ([p[0] for p in ps_], ps_, max(hi - lo for lo, hi, _g in ps_))

    def overlapping(chrom, start, end):
        """genes whose promoter [lo, hi) overlaps the anchor [start, end) (IntervalTree overlap)"""
        idx = proms.get(chrom)
        if not idx:
            return
        starts, ps_, longest = idx
        i = bisect.bisect_left(starts, end) - 1            # promoters with lo < end
        while i >= 0 and starts[i] > start - longest:      # hi <= lo + longest
            lo, hi, g = ps_[i]
            if start < hi:
                yield g
            i -= 1

    hits = defaultdict(set)            # set: the same contact of another tissue is dropped here
    with open(hic) as f:
        header = f.readline()
        for line in f:
            x = line.split()
            c1, c2 = x[0].removeprefix("chr"), x[3].removeprefix("chr")
            if c1 not in proms and c2 not in proms:
                continue
            s1, e1, s2, e2 = int(x[1]), int(x[2]), int(x[4]), int(x[5])
            score = float(x[6]) if len(x) > 6 else 0.0
            for (pc, ps, pe), far in (((c1, s1, e1), (c2, s2, e2)), ((c2, s2, e2), (c1, s1, e1))):
                for g in overlapping(pc, ps, pe):
                    hits[g].add((-score, line, far))
    contacts = {}
    for g, h in hits.items():
        seen, keep = set(), []
        for _s, line, far in sorted(h):
            if line not in seen:
                seen.add(line)
                keep.append((line, far))
            if len(keep) == per_gene:
                break
        contacts[g] = keep
    print(f"Hi-C:  contacts on the promoters of {len(contacts)} of {len(gene_ids)} sampled genes")
    return header, contacts


# =============================================================================
# STEP 6  GWAS pass 1 -> which candidate SNPs are in the GWAS
#   FROM  original_data/nielsen-...-AFib-gwas-summary-statistics.tbl
#   TO    alleles of the GWAS SNPs at the eQTL candidate positions;
#         GWAS positions inside each far Hi-C anchor
# =============================================================================
def gwas_columns(header, gwas):
    cols = header.rstrip("\n").split("\t")
    for c in ("CHR", "POS_GRCh37", "A1", "A2"):
        if c not in cols:
            die(f"GWAS column {c} missing in {gwas} (header: {cols})")
    # first CHR: the file has it twice
    return cols.index("CHR"), cols.index("POS_GRCh37"), cols.index("A1"), cols.index("A2")


def scan_gwas(gwas, positions, anchors):
    """positions: {(chr, pos)}; anchors: {chr: [(start, end)]} -> (alleles, anchor SNPs)"""
    alleles = defaultdict(set)
    anchor_index = {}
    for chrom, ivs in anchors.items():
        ivs = sorted(set(ivs))
        anchor_index[chrom] = ([s for s, _e in ivs], ivs, max(e - s for s, e in ivs))
    in_anchor = defaultdict(list)       # (chr, start, end) -> [pos]
    with open(gwas) as f:
        ci, pi, ai, bi = gwas_columns(f.readline(), gwas)
        last = max(ci, pi, ai, bi) + 1
        for line in f:
            x = line.split("\t", last)
            chrom, pos = x[ci], int(x[pi])
            if (chrom, pos) in positions:
                alleles[(chrom, pos)].add(frozenset((x[ai].upper(), x[bi].upper())))
            idx = anchor_index.get(chrom)
            if idx:
                starts, ivs, longest = idx
                i = bisect.bisect_left(starts, pos) - 1    # anchors with start < pos
                while i >= 0 and ivs[i][0] >= pos - longest:
                    s, e = ivs[i]
                    if s < pos <= e:                       # [start, end) 0-based vs 1-based
                        in_anchor[(chrom, s, e)].append(pos)
                    i -= 1
    return alleles, in_anchor


def spaced(values, k):
    """k evenly spaced values of a sorted list"""
    values = sorted(set(values))
    if len(values) <= k:
        return values
    return [values[round(i * (len(values) - 1) / (k - 1))] for i in range(k)] if k > 1 else values[:1]


# =============================================================================
# STEP 7  GWAS pass 2 -> one subset per gene count
#   FROM  original_data/nielsen-...-AFib-gwas-summary-statistics.tbl
#   TO    gwas/afib_genes<N>.tbl   (rows in the windows or at an extra SNP position)
# =============================================================================
def subset_gwas(gwas, regions, extra, out_dir):
    outs = {n: open(out_dir / f"afib_genes{n}.tbl", "w", newline="\n") for n in regions}
    counts = dict.fromkeys(regions, 0)
    try:
        with open(gwas) as f:
            header = f.readline()
            ci, pi, _ai, _bi = gwas_columns(header, gwas)
            for o in outs.values():
                o.write(header)
            for line in f:
                x = line.split("\t", max(ci, pi) + 1)
                chrom, pos = x[ci], int(x[pi])
                for n, region in regions.items():
                    if inside(region, chrom, pos) or (chrom, pos) in extra[n]:
                        outs[n].write(line)
                        counts[n] += 1
    finally:
        for o in outs.values():
            o.close()
    return counts


# =============================================================================
# STEP 8  gene samples -> gene lists
#   FROM  sampled gene IDs of step 2
#   TO    gene_list/genes<N>.txt   (Ensembl IDs without version, sorted)
# =============================================================================
def write_gene_lists(sampled, out_dir):
    for n, ids in sampled.items():
        with open(out_dir / f"genes{n}.txt", "w", newline="\n") as f:
            for gid in sorted(base_id(i) for i in ids):
                f.write(f"{gid}\n")


# =============================================================================
# STEP 9  GTF -> GTF of the sampled (and partner) genes
#   FROM  original_data/gencode.v19.annotation.gtf + gene IDs
#   TO    gene_annotation/gencode.v19.annotation_subset.gtf
#         (header comments + the gene / transcript / exon lines of the genes)
# =============================================================================
def subset_gtf(gtf, gene_ids, out_path):
    keep = {base_id(g) for g in gene_ids}
    n_lines = 0
    with open(gtf) as f, open(out_path, "w", newline="\n") as out:
        for line in f:
            if line.startswith("#"):
                out.write(line)
                continue
            if line.split("\t", 3)[2] not in GTF_FEATURES:
                continue
            m = GENE_ID.search(line)
            if m and base_id(m.group(1)) in keep:
                out.write(line)
                n_lines += 1
    return n_lines


# =============================================================================
# STEP 10  PLINK panel -> panel of the SNPs of the GWAS subset
#   FROM  original_data/EUR/EUR.bed/.bim/.fam + intervals + extra positions (largest N)
#   TO    reference_panel/EUR_subset.bed/.bim/.fam
#         .fam copied; .bim lines of the kept SNPs; .bed rows of the kept SNPs
#         (SNP-major, so each SNP is one block of ceil(samples / 4) bytes)
# =============================================================================
def subset_panel(bfile, region, extra, out_dir):
    bfile = Path(bfile)
    bed, bim, fam = (bfile.with_name(bfile.name + s) for s in (".bed", ".bim", ".fam"))
    for p in (bed, bim, fam):
        if not p.exists():
            die(f"reference panel file missing: {p}")
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{bfile.name}_subset"

    # .fam: copied line by line with LF line ends, one line per sample
    with open(fam) as f, open(out.with_name(out.name + ".fam"), "w", newline="\n") as o:
        n_samples = 0
        for line in f:
            o.write(line.rstrip("\r\n") + "\n")
            n_samples += 1
    block = (n_samples + 3) // 4

    # .bim: write the kept lines, remember the kept SNPs as runs of consecutive indices
    runs = []                     # [start index, end index (exclusive)]
    n_snps = 0
    with open(bim) as f, open(out.with_name(out.name + ".bim"), "w", newline="\n") as o:
        for i, line in enumerate(f):
            x = line.split(None, 4)
            chrom, pos = x[0].removeprefix("chr"), int(x[3])
            if inside(region, chrom, pos) or (chrom, pos) in extra:
                o.write(line)
                if runs and runs[-1][1] == i:
                    runs[-1][1] = i + 1
                else:
                    runs.append([i, i + 1])
            n_snps = i + 1

    expected = 3 + n_snps * block
    if bed.stat().st_size != expected:
        die(f"{bed}: {bed.stat().st_size:,} bytes, expected {expected:,} for "
            f"{n_snps:,} SNPs x {n_samples:,} samples (is it SNP-major?)")

    # .bed: copy the blocks of each run
    kept = 0
    with open(bed, "rb") as f, open(out.with_name(out.name + ".bed"), "wb") as o:
        if f.read(3) != BED_MAGIC:
            die(f"{bed}: not a SNP-major PLINK 1 .bed")
        o.write(BED_MAGIC)
        for start, end in runs:
            f.seek(3 + start * block)
            remaining = (end - start) * block
            while remaining:
                data = f.read(min(remaining, CHUNK))
                if not data:
                    die(f"{bed}: ended early")
                o.write(data)
                remaining -= len(data)
            kept += end - start
    return kept, n_snps, n_samples


# =============================================================================
# Extra SNPs and genes of the mappings (steps 3-6)
# =============================================================================
def mapping_subsets(a, sampled, sizes, names, tss):
    """Writes the eQTL, lookup, Hi-C and expression subsets; returns
    {N: {(chr, pos)} extra GWAS / panel positions} and the partner gene IDs"""
    largest = sampled[sizes[-1]]
    largest_base = [base_id(g) for g in largest]
    with_eqtl = eqtl_genes(a.eqtl)

    # 3  TOM partners and expression subset
    expr = tissue_matrix(a.tpm, a.attrs, a.tissue, a.input_dir)
    partners, expr_subset = tom_partners(expr, largest_base, names, with_eqtl, a.tom_partners,
                                         a.tom_background, a.tom_variance_quantile, a.seed)
    del expr
    partner_ids = sorted({p for ps in partners.values() for p in ps})

    # 4  eQTL candidates of sampled + partner genes
    eqtl_header, cands, lookup_header, lookup_lines = eqtl_candidates(
        a.eqtl, a.lookup, set(largest_base) | set(partner_ids))
    positions = {parse_b37(b37)[:2] for c in cands.values() for _p, _v, b37, _l in c}

    # 5  Hi-C contacts
    hic_header, contacts = hic_contacts(a.hic, largest, tss, a.hic_per_gene)
    anchors = defaultdict(list)
    for cs in contacts.values():
        for _line, (c, s, e) in cs:
            anchors[c].append((s, e))

    # 6  GWAS pass 1
    alleles, in_anchor = scan_gwas(a.gwas, positions, anchors)

    # eQTLs per gene: most significant ones in the GWAS with the same alleles
    kept_eqtl = {}
    for g, c in cands.items():
        keep = []
        for _p, v, b37, line in c:
            chrom, pos, al = parse_b37(b37)
            if frozenset(al) in alleles.get((chrom, pos), ()):
                keep.append((v, (chrom, pos), line))
            if len(keep) == a.eqtl_per_gene:
                break
        if keep:
            kept_eqtl[g] = keep
    # Hi-C SNPs per far anchor
    anchor_snps = {k: spaced(v, a.hic_snps_per_anchor) for k, v in in_anchor.items()}

    # extra positions of each gene and of each N
    def gene_extra(g):
        pos = {p for _v, p, _l in kept_eqtl.get(g, ())}
        for pg in partners.get(g, ()):
            pos |= {p for _v, p, _l in kept_eqtl.get(pg, ())}
        for _line, (c, s, e) in contacts.get(g, ()):
            pos |= {(c, p) for p in anchor_snps.get((c, s, e), ())}
        return pos
    per_gene = {g: gene_extra(g) for g in largest_base}
    extra = {n: set().union(*(per_gene[base_id(g)] for g in sampled[n])) for n in sizes}

    # write the subsets (largest N)
    EQTL_OUT_DIR.mkdir(exist_ok=True)
    eqtl_out = EQTL_OUT_DIR / Path(a.eqtl).name.replace(".txt.gz", "_subset.txt.gz")
    lookup_out = EQTL_OUT_DIR / Path(a.lookup).name.replace(".txt.gz", "_subset.txt.gz")
    eqtl_lines = sorted((line for k in kept_eqtl.values() for _v, _p, line in k))
    variants = sorted({v for k in kept_eqtl.values() for v, _p, _l in k})
    with gzip.open(eqtl_out, "wt", newline="\n") as o:
        o.write(eqtl_header)
        o.writelines(eqtl_lines)
    with gzip.open(lookup_out, "wt", newline="\n") as o:
        o.write(lookup_header)
        o.writelines(lookup_lines[v] for v in variants)
    n_scored = sum(1 for g in largest_base if g in kept_eqtl)
    print(f"eQTL:  {len(eqtl_lines)} pairs ({n_scored} sampled + "
          f"{sum(1 for g in partner_ids if g in kept_eqtl)} partner genes, <= {a.eqtl_per_gene} "
          f"each) -> {rel(eqtl_out)}; {len(variants)} lookup rows -> {rel(lookup_out)}")

    HIC_OUT_DIR.mkdir(exist_ok=True)
    hic_out = HIC_OUT_DIR / Path(a.hic).name.replace(".bedpe", "_subset.bedpe")
    hic_lines = sorted({line for cs in contacts.values() for line, _far in cs},
                       key=lambda l: (l.split()[0], int(l.split()[1]), l))
    with open(hic_out, "w", newline="\n") as o:
        o.write(hic_header)
        o.writelines(hic_lines)
    print(f"Hi-C:  {len(hic_lines)} contacts (<= {a.hic_per_gene} per gene), "
          f"{sum(map(len, anchor_snps.values()))} GWAS SNPs in their far anchors "
          f"(<= {a.hic_snps_per_anchor} each) -> {rel(hic_out)}")

    EXPR_OUT_DIR.mkdir(exist_ok=True)
    expr_out = EXPR_OUT_DIR / f"GTEx_v8_{a.tissue}_Expression_subset.txt"
    expr_subset.to_csv(expr_out, sep="\t", lineterminator="\n")
    print(f"TOM:   {len(partners)} sampled genes with {len(partner_ids)} partner genes "
          f"(<= {a.tom_partners} each); matrix {expr_subset.shape[0]} genes x "
          f"{expr_subset.shape[1]} samples -> {rel(expr_out)}")
    return extra, partner_ids


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR,
                   help=f"folder of the full inputs, each under its original name "
                        f"(default {DEFAULT_INPUT_DIR})")
    helps = {
        "gwas": "full GWAS",
        "gtf": "full GTF",
        "bfile": "full PLINK reference panel prefix",
        "eqtl": "GTEx v8 signif_variant_gene_pairs file",
        "lookup": "GTEx v8 variant lookup table",
        "hic": "Hi-C BEDPE (header, whitespace-separated)",
        "tpm": "GTEx v8 gene TPM .gct.gz",
        "attrs": "GTEx v8 sample attributes",
    }
    for key, name in INPUT_NAMES.items():
        p.add_argument(f"--{key}", help=f"{helps[key]} (default <input-dir>/{name})")
    p.add_argument("--tissue", default=DEFAULT_TISSUE,
                   help=f"tissue of the expression matrix, a key of build_tissue_expression.py's "
                        f"TISSUE_SMTSD (default {DEFAULT_TISSUE})")
    p.add_argument("--n-genes", type=int, nargs="+", default=[100],
                   help="gene counts, one GWAS / gene list each; the GTF, panel and mapping "
                        "subsets use the largest (default 100)")
    p.add_argument("--gene-window", type=int, default=10000,
                   help="bp added on both sides of each gene (default 10000)")
    p.add_argument("--seed", type=int, default=42, help="random seed (default 42)")
    p.add_argument("--eqtl-per-gene", type=int, default=5,
                   help="eQTLs kept per sampled / partner gene (default 5)")
    p.add_argument("--hic-per-gene", type=int, default=3,
                   help="Hi-C contacts kept per sampled gene (default 3)")
    p.add_argument("--hic-snps-per-anchor", type=int, default=10,
                   help="GWAS SNPs kept in each far Hi-C anchor (default 10)")
    p.add_argument("--tom-partners", type=int, default=3,
                   help="co-expressed partner genes per sampled gene (default 3)")
    p.add_argument("--tom-background", type=int, default=300,
                   help="random network genes added to the expression subset (default 300)")
    p.add_argument("--tom-variance-quantile", type=float, default=0.8,
                   help="network = genes above this variance quantile, the pipeline's "
                        "tom_variance_quantile (default 0.8)")
    p.add_argument("--no-mappings", action="store_true",
                   help="skip the eQTL / Hi-C / TOM subsets (positional test data only)")
    p.add_argument("--genes-only", action="store_true",
                   help="write only the gene lists, without subsetting anything")
    a = p.parse_args()
    # file options not given: their original name inside --input-dir
    for key, name in INPUT_NAMES.items():
        if getattr(a, key) is None:
            setattr(a, key, a.input_dir / name)
    return a


def main():
    a = parse_args()
    genes, names, tss = read_gtf(a.gtf)                                        # 1
    sizes = sorted(set(a.n_genes))
    largest = sizes[-1]
    if largest > len(genes):
        die(f"only {len(genes)} protein-coding autosomal genes, asked for {largest}")
    print(f"Genes: {len(genes)} protein-coding autosomal genes in {a.gtf}")

    regions, sampled = sample_regions(genes, sizes, a.seed, a.gene_window)     # 2

    genes_dir = DIR / "gene_list"
    genes_dir.mkdir(exist_ok=True)
    write_gene_lists(sampled, genes_dir)                                       # 8
    for n in sizes:
        print(f"Genes: {n} sampled genes -> gene_list/genes{n}.txt")
    if a.genes_only:
        return
    if not Path(a.gwas).exists():
        die(f"GWAS {a.gwas} not found")

    extra, partner_ids = {n: set() for n in sizes}, []
    if not a.no_mappings:
        extra, partner_ids = mapping_subsets(a, sampled, sizes, names, tss)    # 3-6

    out_dir = DIR / "gwas"
    out_dir.mkdir(exist_ok=True)
    counts = subset_gwas(a.gwas, regions, extra, out_dir)                      # 7
    for n in sizes:
        print(f"GWAS:  {n} genes (+-{a.gene_window:,} bp, seed {a.seed}) + {len(extra[n]):,} "
              f"extra positions -> {counts[n]:,} SNPs -> gwas/afib_genes{n}.tbl")

    gtf_in = Path(a.gtf)
    GTF_OUT_DIR.mkdir(exist_ok=True)
    gtf_out = GTF_OUT_DIR / f"{gtf_in.stem}_subset{gtf_in.suffix}"
    n_lines = subset_gtf(gtf_in, sampled[largest] + partner_ids, gtf_out)      # 9
    print(f"GTF:   {largest} sampled + {len(partner_ids)} partner genes -> {n_lines:,} "
          f"gene/transcript/exon lines -> {rel(gtf_out)}")

    kept, total, n_samples = subset_panel(a.bfile, regions[largest], extra[largest],
                                          PANEL_OUT_DIR)                       # 10
    print(f"Panel: {largest} genes (+-{a.gene_window:,} bp) + extra SNPs -> {kept:,} of "
          f"{total:,} SNPs, {n_samples:,} samples -> "
          f"{rel(PANEL_OUT_DIR / Path(a.bfile).name)}_subset.bed/.bim/.fam")


if __name__ == "__main__":
    main()
