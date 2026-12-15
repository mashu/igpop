"""Build the gene tables of the IG and TR loci from GENCODE, as UCSC serves it.

Writes, next to this script:

- genes_gencode.tsv: every IG and TR gene of GENCODE on the primary
  chromosomes of GRCh38 (GENCODE 50) and GRCh37 (GENCODE 19), in the columns of a gene list (gene, build, contig, start, end,
  strand) and three more: locus, kind (V, D, J, C) and orphon (yes for a
  gene outside its locus). GRCh37 takes GENCODE 19, which was made on it:
  the later releases lifted to GRCh37 lose part of the TRB locus. A V gene is given by the exon that holds its V
  region (the leader exon is left out); a constant gene by one row per
  exon, named GENE_ex1, GENE_ex2, ... in the order of the transcript.
  Names follow IMGT: TRAV14DV4 becomes TRAV14/DV4 and IGHV1OR15-1
  becomes IGHV1/OR15-1.
- loci.tsv: the span of each locus on each build, from its first to its
  last gene (orphons left out), with 20 kb more on each side. TRD lies
  inside TRA and is one locus with it, TRA/TRD.
- chromosomes.tsv: length and centromere of each chromosome, from the
  UCSC ideogram bands, for the picture of the genome in the web app.

Input (from https://hgdownload.soe.ucsc.edu/goldenPath/), in one folder
given as the only argument:

  hg38_database_wgEncodeGencodeCompV50.txt.gz
  hg38_database_wgEncodeGencodeAttrsV50.txt.gz
  hg19_database_wgEncodeGencodeCompV19.txt.gz
  hg19_database_wgEncodeGencodeAttrsV19.txt.gz
  hg38_database_cytoBandIdeo.txt.gz
  hg19_database_cytoBandIdeo.txt.gz

Run: python3 data/make_presets.py <folder>
"""

import gzip
import os
import re
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PRIMARY = {f"chr{c}" for c in [*range(1, 23), "X", "Y"]}
# Where each locus lies, to tell its genes from its orphons.
HOME = {"IGH": "chr14", "IGK": "chr2", "IGL": "chr22", "TRA": "chr14", "TRD": "chr14", "TRB": "chr7", "TRG": "chr7"}
MARGIN = 20_000
BUILDS = [
    ("GRCh38", "hg38", "V50"),
    ("GRCh37", "hg19", "V19"),
]


def imgt_name(name):
    """GENCODE (HGNC) gene names in the form IMGT and allele files use."""
    m = re.fullmatch(r"(TRAV[\d-]+)(DV\d+)", name)
    if m:
        return f"{m[1]}/{m[2]}"
    m = re.fullmatch(r"([A-Z]+\d*(?:-\d+)?)(OR\d+(?:-\d+)?)([AB])?", name)
    if m and name[:2] in ("IG", "TR"):
        return f"{m[1]}/{m[2]}{(m[3] or '').lower()}"
    return name


def locus_of(name):
    prefix = name[:3]
    return prefix if prefix in HOME else None


def kind_of(gene_type):
    # IG_V_gene, TR_J_pseudogene, IG_C_gene ...; IG_pseudogene has none.
    parts = gene_type.split("_")
    return parts[1] if len(parts) > 2 and parts[1] in "VDJC" else None


def read(folder, ucsc, version):
    attrs = {}
    with gzip.open(os.path.join(folder, f"{ucsc}_database_wgEncodeGencodeAttrs{version}.txt.gz"), "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[2].startswith(("IG_", "TR_")) and kind_of(f[2]):
                attrs[f[4]] = {"gene": f[1], "type": f[2], "rank": int(f[14] or 99) if len(f) > 14 else 99}
    transcripts = defaultdict(list)
    with gzip.open(os.path.join(folder, f"{ucsc}_database_wgEncodeGencodeComp{version}.txt.gz"), "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            a = attrs.get(f[1])
            if a is None or f[2] not in PRIMARY:
                continue
            starts = [int(x) for x in f[9].rstrip(",").split(",")]
            ends = [int(x) for x in f[10].rstrip(",").split(",")]
            exons = list(zip(starts, ends))
            if f[3] == "-":
                exons.reverse()  # in the order of the transcript
            transcripts[a["gene"]].append({"contig": f[2], "strand": f[3], "exons": exons, "rank": a["rank"], "type": a["type"]})
    return transcripts


def rows_of(build, transcripts):
    rows = []
    for gene, options in transcripts.items():
        # The first-ranked transcript; of equal rank, the longest.
        t = min(options, key=lambda t: (t["rank"], -sum(e - s for s, e in t["exons"])))
        name, kind, locus = imgt_name(gene), kind_of(t["type"]), locus_of(gene)
        if locus is None:
            continue
        orphon = "yes" if t["contig"] != HOME[locus] or "OR" in gene[4:] else "no"
        if kind == "V":
            pieces = [(name, t["exons"][-1])]  # the exon of the V region
        elif kind == "C" and len(t["exons"]) > 1:
            pieces = [(f"{name}_ex{k + 1}", e) for k, e in enumerate(t["exons"])]
        else:
            pieces = [(name, (t["exons"][0][0], t["exons"][-1][1]) if len(t["exons"]) > 1 else t["exons"][0])]
        for piece, (start, end) in pieces:
            rows.append([piece, build, t["contig"], start + 1, end, t["strand"], "TRA/TRD" if locus in ("TRA", "TRD") else locus, kind, orphon])
    return rows


def main(folder):
    genes, loci, chromosomes = [], [], []
    for build, ucsc, version in BUILDS:
        rows = rows_of(build, read(folder, ucsc, version))
        genes += rows
        span = {}
        for r in rows:
            if r[8] == "no":
                lo, hi = span.get(r[6], (r[3], r[4]))
                span[r[6]] = (min(lo, r[3]), max(hi, r[4]))
        for locus, (lo, hi) in sorted(span.items()):
            contig = HOME["TRA" if locus == "TRA/TRD" else locus]
            loci.append([locus, build, contig, max(1, lo - MARGIN), hi + MARGIN])
        bands = defaultdict(lambda: [0, None, None])
        with gzip.open(os.path.join(folder, f"{ucsc}_database_cytoBandIdeo.txt.gz"), "rt") as handle:
            for line in handle:
                chrom, start, end, _, stain = line.rstrip("\n").split("\t")
                if chrom not in PRIMARY:
                    continue
                b = bands[chrom]
                b[0] = max(b[0], int(end))
                if stain == "acen":
                    b[1] = int(start) + 1 if b[1] is None else min(b[1], int(start) + 1)
                    b[2] = int(end) if b[2] is None else max(b[2], int(end))
        order = lambda c: (len(c), c) if c[3:].isdigit() else (9, c)
        for chrom in sorted(bands, key=order):
            length, c0, c1 = bands[chrom]
            chromosomes.append([build, chrom, length, c0, c1])
    order = lambda r: (r[1] != "GRCh38", r[6], r[0])
    with open(os.path.join(HERE, "genes_gencode.tsv"), "w") as out:
        out.write("# IG and TR genes of GENCODE 50 (GRCh38) and GENCODE 19 (GRCh37); made by make_presets.py\n")
        out.write("gene\tbuild\tcontig\tstart\tend\tstrand\tlocus\tkind\torphon\n")
        for r in sorted(genes, key=order):
            out.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(HERE, "loci.tsv"), "w") as out:
        out.write("locus\tbuild\tcontig\tstart\tend\n")
        for r in loci:
            out.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(HERE, "chromosomes.tsv"), "w") as out:
        out.write("build\tchromosome\tlength\tcentromere_start\tcentromere_end\n")
        for r in chromosomes:
            out.write("\t".join(map(str, r)) + "\n")
    print(f"{len(genes)} gene rows, {len(loci)} loci, {len(chromosomes)} chromosomes")


if __name__ == "__main__":
    main(sys.argv[1])
