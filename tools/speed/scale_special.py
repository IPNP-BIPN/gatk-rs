#!/usr/bin/env python3
"""The scale benchmark's special inputs, derived from the pinned chr20 files or from nothing.

    samtools view -h in.bam | python3 scale_special.py flow | samtools view -b -o flow.bam
    python3 scale_special.py rna chr20.fasta | samtools view -b -o rna.bam
    python3 scale_special.py genes OUT_DIR            # a step's `prepare`, inside the container

The chain's data is one Illumina germline WGS, and forty tools read something else: Ultima flow
reads, spliced RNA, bisulfite reads, UMIs, GATK-SV calls, a cohort's read counts, a taxonomy. No
public run of each is pinned, so each is made here, from NA12878's own chr20 reads or the reference
where the format allows, at a size that makes the tool's work and memory visible.

Everything is a function of its input: `Rng` is written out, so no Python version changes a byte,
and only text is written, so no zlib does either. The read filters (`FILTERS`) and generators
(`READS`) feed samtools in `scale.json`'s `files`, pinned by sha256 there; the `FILES` ones write
plain text into a step's `/work/prep`.
"""

import re
import sys
import zlib
from pathlib import Path

LENGTH = 64444167  # chr20
MASK = (1 << 64) - 1
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


class Rng:
    """xorshift64*, so the stream is the same under every Python."""

    def __init__(self, seed):
        self.state = seed * 0x9E3779B97F4A7C15 & MASK or 1

    def below(self, n):
        x = self.state
        x ^= x >> 12
        x ^= x << 25 & MASK
        x ^= x >> 27
        self.state = x
        return ((x * 0x2545F4914F6CDD1D & MASK) >> 33) % n

    def choice(self, items):
        return items[self.below(len(items))]

    def size(self, low, high):
        """Log-uniform by powers of two, as SV sizes are nearer to than uniform."""
        while True:
            value = (1 << self.below(high.bit_length() + 1)) + self.below(1 << self.below(high.bit_length() + 1))
            if low <= value <= high:
                return value


def revcomp(bases):
    return bases[::-1].translate(COMPLEMENT)


def chromosome(path):
    return "".join(line.strip() for line in open(path) if line[0] != ">").upper()


# Filters: SAM in, SAM out ------------------------------------------------------------------------

def records(groups=(), order=None, aligned=True):
    """The header copied (its read groups and order replaced, its sequences dropped, if asked), then
    each record's fields."""
    for line in sys.stdin:
        if line[0] != "@":
            sys.stdout.writelines(f"@RG\t{group}\n" for group in groups)
            yield line.rstrip("\n").split("\t")
            break
        if order and line.startswith("@HD"):
            line = f"@HD\tVN:1.6\t{order}\n"
        if groups and line.startswith("@RG") or not aligned and line.startswith("@SQ"):
            continue
        sys.stdout.write(line)
    for line in sys.stdin:
        yield line.rstrip("\n").split("\t")


def emit(fields):
    sys.stdout.write("\t".join(fields) + "\n")


def tags(fields, *kept):
    return [f for f in fields[11:] if f[:2] in kept]


def oq():
    """The original qualities in OQ, as recalibration with --emit-original-quals leaves them."""
    down = {33 + q: 33 + max(q - 3, 2) for q in range(94)}
    for f in records():
        emit([*f[:10], f[10].translate(down), *f[11:], "OQ:Z:" + f[10]])


def phred64():
    up = {33 + q: 64 + q for q in range(62)}
    for f in records():
        emit([*f[:10], f[10].translate(up), *f[11:]])


def methyl():
    """Bisulfite conversion: every C outside a CpG reads T on the strand the fragment came from."""
    forward, reverse = re.compile("C(?!G)"), re.compile("(?<!C)G")
    for f in records():
        flag = int(f[1])
        original = bool(flag & 16) == bool(flag & 128)
        f[9] = forward.sub("T", f[9]) if original else reverse.sub("A", f[9])
        emit(f)


def tumor_normal():
    """The one sample's templates dealt to a tumour and a normal by the hash of their name."""
    for f in records(groups=("ID:t\tSM:tumor\tLB:t\tPL:ILLUMINA\tPU:t", "ID:n\tSM:normal\tLB:n\tPL:ILLUMINA\tPU:n")):
        side = "tn"[zlib.crc32(f[0].encode()) & 1]
        emit([*f[:11], *tags(f, "MC", "NM", "MD"), "RG:Z:" + side])


def flow():
    """Single-ended Ultima reads: a TGCA flow order, and per base the tp tag the flow model reads."""
    runs, made = re.compile(r"A+|C+|G+|T+|N+"), {}
    for f in records(groups=("ID:flow\tSM:NA12878\tPL:ULTIMA\tFO:TGCA\tmc:12\tLB:flow\tPU:flow",)):
        if "N" in f[9]:  # an Ultima read calls every base, and AddFlowSNVQuality has no flow for an N
            continue
        parts = []
        for at, run in enumerate(runs.findall(f[9])):
            key = (len(run), (at * 7 + len(run)) % 16)
            if key not in made:
                # An error of one either way, symmetric inside a homopolymer as the caller writes it.
                edge = -1 if key[1] & 1 else 1
                values = [0] * key[0]
                if key[0] > 1:
                    values[0] = values[-1] = edge
                elif key[1] < 3:
                    values[0] = edge
                made[key] = ",".join(map(str, values))
            parts.append(made[key])
        emit([f[0] + "/" + str(int(f[1]) >> 6 & 3), str(int(f[1]) & 0x410), *f[2:6], "*", "0", "0", *f[9:11],
              "RG:Z:flow", "tp:B:c," + ",".join(parts)])


def molecules():
    """Name-sorted pairs dealt four to a duplex molecule, two on each strand."""
    template, name = -1, None
    for f in records(order="SO:unsorted\tGO:query"):
        if f[0] != name:
            template, name = template + 1, f[0]
        emit([*f[:11], *tags(f, "RG", "MC"), f"MI:Z:{template // 4}/{'AABB'[template % 4]}"])


def umi():
    """The unaligned BAM of name-sorted reads, with the UMI the aligned one lost."""
    for f in records(aligned=False):
        flag, digest = int(f[1]), zlib.crc32(f[0].encode())
        code = "".join("ACGT"[digest >> 2 * i & 3] for i in range(12))
        if flag & 16:
            f[9], f[10] = revcomp(f[9]), f[10][::-1]
        emit([f[0], str(77 if flag & 64 else 141), "*", "0", "0", "*", "*", "0", "0", *f[9:11],
              *tags(f, "RG"), f"RX:Z:{code[:6]}-{code[6:]}"])


# Generators: SAM or FASTA from the reference --------------------------------------------------------

GENES, EXONS, EXON, INTRON = 2400, 9, 150, 2100


def gene_models():
    """2,400 genes over chr20, alternating strands: a nine-exon transcript and one that skips the third."""
    for i in range(GENES):
        start = 100_001 + i * 26_700
        exons = [(start + e * (EXON + INTRON), start + e * (EXON + INTRON) + EXON - 1) for e in range(EXONS)]
        yield i, "+-"[i & 1], [exons, exons[:2] + exons[3:]]


def rna(fasta, pairs=420):
    """Spliced 2x100 pairs, 420 to a gene, with a base miscalled in 200."""
    genome, rng = chromosome(fasta), Rng(1)
    print(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:{LENGTH}\n@RG\tID:rna\tSM:NA12878\tPL:ILLUMINA\tLB:rna\tPU:rna")

    def aligned(exons, offset):
        """Position, cigar and bases of 100 bases from `offset` along the transcript."""
        cigar, bases, left, start, previous = [], [], 100, None, None
        for low, high in exons:
            size = high - low + 1
            if offset >= size:
                offset -= size
                continue
            take = min(left, size - offset)
            here = low + offset
            if start is None:
                start = here
            else:
                cigar.append(f"{here - previous - 1}N")
            cigar.append(f"{take}M")
            bases.append(genome[here - 1:here - 1 + take])
            previous, left, offset = here + take - 1, left - take, 0
            if not left:
                break
        return start, "".join(cigar), "".join(bases)

    for i, strand, transcripts in gene_models():
        out = []
        for pair in range(pairs):
            exons = transcripts[rng.below(4) == 0]
            offset = rng.below(len(exons) * EXON - 260)
            ends = [aligned(exons, offset), aligned(exons, offset + 160)]
            span = ends[1][0] - ends[0][0] + 100
            first = strand == "+"
            for which, (start, cigar, bases) in enumerate(ends):
                if rng.below(2):
                    at = rng.below(100)
                    bases = bases[:at] + rng.choice("ACGT") + bases[at + 1:]
                flag = 3 | (32, 16)[which] | (64 if (which == 0) == first else 128)
                out.append((start, f"g{i}:{pair}\t{flag}\tchr20\t{start}\t60\t{cigar}\t=\t{ends[1 - which][0]}\t"
                            f"{-span if which else span}\t{bases}\t{'F' * 100}\tRG:Z:rna\tMC:Z:{ends[1 - which][1]}\tMQ:i:60\n"))
        out.sort()
        sys.stdout.writelines(line for _, line in out)


ORF_START, CODONS, AMPLICON = 91, 340, 1200


def amplicon():
    rng = Rng(2)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    flank = lambda n: "".join(rng.choice("ACGT") for _ in range(n))  # noqa: E731
    orf = "ATG" + "".join(rng.choice(codons) for _ in range(CODONS - 2)) + "TAA"
    return flank(ORF_START - 1) + orf + flank(AMPLICON - ORF_START + 1 - len(orf))


def amplicon_fasta():
    print(">amp\n" + amplicon())


def saturation(molecules_made=600_000):
    """Read pairs off a saturation-mutagenesis screen: one codon in three molecules replaced."""
    rng, wild = Rng(3), amplicon()
    print(f"@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:amp\tLN:{AMPLICON}\n@RG\tID:asm\tSM:screen\tPL:ILLUMINA")
    for i in range(molecules_made):
        bases = wild
        if rng.below(3):
            at = ORF_START - 1 + 3 * rng.below(CODONS)
            bases = wild[:at] + "".join(rng.choice("ACGT") for _ in range(3)) + wild[at + 3:]
        start = rng.below(AMPLICON - 280)
        mate = start + 130
        tail = "\tRG:Z:asm\tMC:Z:150M\tMQ:i:60\n"
        sys.stdout.write(f"m{i}\t99\tamp\t{start + 1}\t60\t150M\t=\t{mate + 1}\t280\t{bases[start:start + 150]}\t{'F' * 150}{tail}"
                         f"m{i}\t147\tamp\t{mate + 1}\t60\t150M\t=\t{start + 1}\t-280\t{bases[mate:mate + 150]}\t{'F' * 150}{tail}")


def snps(fasta, name="chr20", every="1000"):
    """The reference with one base in `every` substituted: another build of it, or a parental haplotype."""
    bases = bytearray(chromosome(fasta), "ascii")
    swap = bytes.maketrans(b"ACGTN", b"GTACN")
    step = int(every)
    bases[step - 1::step] = bases[step - 1::step].translate(swap)
    text = bases.decode()
    print(f">{name}")
    for at in range(0, len(text), 60):
        print(text[at:at + 60])


def assembly(fasta, sites=6000):
    """Local-assembly contigs over chr20: at each site a deletion, or an inverted segment between
    two that stay, whose three alignments make a complex variant."""
    genome, rng = chromosome(fasta), Rng(4)
    print(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr20\tLN:{LENGTH}\n@RG\tID:asm\tSM:NA12878\tPL:ILLUMINA")
    for i in range(sites):
        at = 100_000 + i * 10_000 + rng.below(1000)
        left, middle, right = genome[at:at + 400], genome[at + 900:at + 1200], genome[at + 1700:at + 2100]
        if "N" in left + middle + right:
            continue
        name = f"asm{i:06d}:tig00000"
        tail = lambda n: f"\tRG:Z:asm\tNM:i:0\tAS:i:{n}\n"  # noqa: E731
        if i % 3 == 0:
            bases = left + right
            sys.stdout.write(f"{name}\t0\tchr20\t{at + 1}\t60\t400M400S\t*\t0\t0\t{bases}\t*{tail(400)}"
                             f"{name}\t2048\tchr20\t{at + 1701}\t60\t400H400M\t*\t0\t0\t{right}\t*{tail(400)}")
            continue
        bases = left + revcomp(middle) + right
        sys.stdout.write(f"{name}\t0\tchr20\t{at + 1}\t60\t400M700S\t*\t0\t0\t{bases}\t*{tail(400)}"
                         f"{name}\t2064\tchr20\t{at + 901}\t60\t400H300M400H\t*\t0\t0\t{middle}\t*{tail(300)}"
                         f"{name}\t2048\tchr20\t{at + 1701}\t60\t700H400M\t*\t0\t0\t{right}\t*{tail(400)}")


def microbes(fasta, contigs=400):
    """A microbial reference NA12878's own reads align to: 400 pieces of 5 kb of its ten megabases."""
    genome = chromosome(fasta)
    for i in range(contigs):
        bases = genome[10_000_000 + i * 25_000:][:5000]
        print(f">ref|NC_{i:06d}.1|\n" + "\n".join(bases[at:at + 60] for at in range(0, 5000, 60)))


# Files: plain text into a step's /work/prep --------------------------------------------------------

def write(directory, name, lines):
    path = Path(directory) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as out:
        out.writelines(line + "\n" for line in lines)


def gtf_lines():
    for i, strand, transcripts in gene_models():
        gene = f'gene_id "ENSG{i:011d}.1"; gene_type "protein_coding"; gene_name "GENE{i}";'
        low, high = transcripts[0][0][0], transcripts[0][-1][1]
        yield f"chr20\tHAVANA\tgene\t{low}\t{high}\t.\t{strand}\t.\t{gene} level 2;"
        for t, exons in enumerate(transcripts):
            name = f"ENST{2 * i + t:011d}.1"
            ids = (f'gene_id "ENSG{i:011d}.1"; transcript_id "{name}"; gene_type "protein_coding"; gene_name "GENE{i}"; '
                   f'transcript_type "protein_coding"; transcript_name "GENE{i}-20{t + 1}";')
            tagged = ' level 2; tag "basic"; tag "appris_principal_1"; tag "CCDS";'
            yield f"chr20\tHAVANA\ttranscript\t{low}\t{high}\t.\t{strand}\t.\t{ids}{tagged}"
            for number, (a, b) in enumerate(exons if strand == "+" else exons[::-1], 1):
                line = f'{ids} exon_number {number}; exon_id "{name}.{number}";{tagged}'
                yield f"chr20\tHAVANA\texon\t{a}\t{b}\t.\t{strand}\t.\t{line}"
                # The first and last exons hold thirty bases of UTR, so the coding sequence keeps its frame.
                utr, last = 30, number == len(exons)
                c, d = a, b
                if number == 1:
                    c, d = (a + utr, b) if strand == "+" else (a, b - utr)
                if last:
                    c, d = (a, b - utr) if strand == "+" else (a + utr, b)
                stop = (d - 2, d) if strand == "+" else (c, c + 2)
                yield (f"chr20\tHAVANA\tCDS\t{c if strand == '+' or not last else c + 3}\t"
                       f"{d if strand == '-' or not last else d - 3}\t.\t{strand}\t0\t{line}")
                if number == 1:
                    start = (c, c + 2) if strand == "+" else (d - 2, d)
                    yield f"chr20\tHAVANA\tstart_codon\t{start[0]}\t{start[1]}\t.\t{strand}\t0\t{line}"
                    five = (a, c - 1) if strand == "+" else (d + 1, b)
                    yield f"chr20\tHAVANA\tUTR\t{five[0]}\t{five[1]}\t.\t{strand}\t.\t{line}"
                if last:
                    yield f"chr20\tHAVANA\tstop_codon\t{stop[0]}\t{stop[1]}\t.\t{strand}\t0\t{line}"
                    three = (d + 1, b) if strand == "+" else (a, c - 1)
                    yield f"chr20\tHAVANA\tUTR\t{three[0]}\t{three[1]}\t.\t{strand}\t.\t{line}"


GENCODE = ("##description: evidence-based annotation of the human genome (GRCh38), version 27 (Ensembl 90)",
           "##provider: GENCODE", "##contact: gencode-help@ebi.ac.uk", "##format: gtf", "##date: 2026-12-21")


def genes(directory):
    """The gene models as a GENCODE GTF and a GFF3, and a noncoding BED."""
    write(directory, "genes.gtf", [*GENCODE, *gtf_lines()])

    def gff():
        for i, strand, transcripts in gene_models():
            for t, exons in enumerate(transcripts):
                low, high = exons[0][0], exons[-1][1]
                if t == 0:
                    yield f"chr20\tscale\tgene\t{low}\t{high}\t.\t{strand}\t.\tID=gene{i};Name=GENE{i}"
                yield f"chr20\tscale\tmRNA\t{low}\t{high}\t.\t{strand}\t.\tID=tx{i}.{t};Parent=gene{i}"
                for e, (a, b) in enumerate(exons):
                    yield f"chr20\tscale\texon\t{a}\t{b}\t.\t{strand}\t.\tID=ex{i}.{t}.{e};Parent=tx{i}.{t}"

    # In the order of their starts, as an index wants them, and each after its parent.
    write(directory, "genes.gff3", ["##gff-version 3", *sorted(gff(), key=lambda line: int(line.split("\t")[3]))])
    write(directory, "noncoding.bed", (f"chr20\t{120_500 + i * 13_350}\t{121_000 + i * 13_350}\tenhancer\t.\t+" for i in range(4800)))


def funcotator(directory, fasta):
    """A Funcotator data source over the gene models: the GTF and its transcripts' sequences."""
    genome, here = chromosome(fasta), Path(directory) / "gencode" / "hg38"
    write(directory, "MANIFEST.txt", ["Version: 1.7.20220101", "Source: ftp://scale", "Alternate Source: gs://scale"])
    write(here, "gencode.gtf", [*GENCODE, *gtf_lines()])
    write(here, "gencode.config", ["name = Gencode", "version = 27", "src_file = gencode.gtf", "origin_location = scale",
                                   "preprocessing_script =", "type = gencode",
                                   "gencode_fasta_path = gencode.transcripts.fasta", "ncbi_build_version = hg38"])

    fasta_lines, index, sequences, offset = [], [], ["@HD\tVN:1.6"], 0
    for i, strand, transcripts in gene_models():
        for t, exons in enumerate(transcripts):
            bases = "".join(genome[a - 1:b] for a, b in exons)
            bases = bases if strand == "+" else revcomp(bases)
            name = (f"ENST{2 * i + t:011d}.1|ENSG{i:011d}.1|-|-|GENE{i}-20{t + 1}|GENE{i}|{len(bases)}|"
                    f"UTR5:1-30|CDS:31-{len(bases) - 30}|UTR3:{len(bases) - 29}-{len(bases)}|")
            offset += len(name) + 2
            index.append(f"{name}\t{len(bases)}\t{offset}\t{len(bases)}\t{len(bases) + 1}")
            offset += len(bases) + 1
            sequences.append(f"@SQ\tSN:{name}\tLN:{len(bases)}")
            fasta_lines += [">" + name, bases]
    write(here, "gencode.transcripts.fasta", fasta_lines)
    write(here, "gencode.transcripts.fasta.fai", index)
    write(here, "gencode.transcripts.dict", sequences)
    rng = Rng(5)
    write(directory, "../segments.seg", ["CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\tCALL"] + [
        f"chr20\t{100_000 + i * 12_800}\t{100_000 + i * 12_800 + 200 + rng.below(12_000)}\t{5 + rng.below(90)}\t"
        f"{rng.below(200) / 100 - 1:.2f}\t{rng.choice('+-0')}" for i in range(5000)])


SV_HEADER = """##fileformat=VCFv4.2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description="Algorithms">
##INFO=<ID=EVIDENCE,Number=.,Type=String,Description="Evidence">
##INFO=<ID=CHR2,Number=1,Type=String,Description="Second contig">
##INFO=<ID=END2,Number=1,Type=Integer,Description="Second end">
##INFO=<ID=STRANDS,Number=1,Type=String,Description="Strands">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=ECN,Number=1,Type=Integer,Description="Expected copy number">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">
##contig=<ID=chr20,length=64444167>""".split("\n")


def sv(directory, sites=20_000, samples=30):
    """GATK-SV calls of 30 samples: each of 20,000 sites reported by up to three callers a few bases
    apart, a second callset of the same sites to compare, and the tables the tools want beside them."""
    names = [f"s{i:02d}" for i in range(samples)]
    header = SV_HEADER + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names)]
    rng, calls, truth = Rng(6), [], []
    for i in range(sites):
        kind = rng.choice(("DEL", "DEL", "DEL", "DUP", "DUP", "INS", "INV"))
        start, size = 100_000 + rng.below(63_000_000), rng.size(50, 60_000)
        carriers = [1 if rng.below(5) == 0 else 0 for _ in names]
        for caller in range(1 + rng.below(3)):
            for into, prefix in ((calls, "c"), (truth, "t")):
                if into is truth and caller:
                    continue
                at = start + rng.below(60)
                end = at if kind == "INS" else at + size + rng.below(40)
                algorithm = "depth" if kind in ("DEL", "DUP") and size > 5000 and caller == 0 else ("manta", "wham", "scramble")[caller]
                info = f"END={end};SVTYPE={kind};SVLEN={-size if kind == 'DEL' else size};ALGORITHMS={algorithm}"
                info += ";EVIDENCE=" + ("RD" if algorithm == "depth" else "PE,SR")
                info += {"INS": ";STRANDS=+-", "INV": ";STRANDS=++"}.get(kind, "")
                genotypes = "\t".join(("0/1" if c else "0/0") + ":2" for c in carriers)
                into.append((at, f"chr20\t{at}\t{prefix}{i}_{caller}\tN\t<{kind}>\t.\tPASS\t{info}\tGT:ECN\t{genotypes}"))
    for name, records_ in (("calls.vcf", calls), ("truth.vcf", truth)):
        write(directory, name, header + [line for _, line in sorted(records_)])
    write(directory, "ploidy.tsv", ["SAMPLE\tchr20"] + [f"{n}\t2" for n in names])
    write(directory, "strata.tsv", ["NAME\tSVTYPE\tMIN_SIZE\tMAX_SIZE\tTRACKS", "DEL_small\tDEL\t50\t5000\tNA",
                                    "DEL_large\tDEL\t5000\tNA\tNA", "DUP_all\tDUP\tNA\tNA\tNA",
                                    "INS_rm\tINS\tNA\tNA\tRM", "INV_all\tINV\t-1\t-1\t-1"])
    write(directory, "clustering.tsv", ["NAME\tRECIPROCAL_OVERLAP\tSIZE_SIMILARITY\tBREAKEND_WINDOW\tSAMPLE_OVERLAP",
                                        "DEL_small\t0.5\t0.0\t500\t0.0", "DEL_large\t0.8\t0.0\t1000\t0.0",
                                        "DUP_all\t0.8\t0.0\t1000\t0.0", "INS_rm\t0.1\t0.0\t100\t0.0", "INV_all\t0.5\t0.0\t500\t0.0"])
    write(directory, "repeats.bed", (f"chr20\t{60_000 + i * 6_400}\t{61_500 + i * 6_400}" for i in range(10_000)))


def segments(directory, samples=30, sites=3000):
    """gCNV's per-sample segment calls, a pedigree and the model's intervals."""
    rng = Rng(7)
    shared = sorted(200_000 + rng.below(60_000) * 1000 for _ in range(sites))
    head = ["##fileformat=VCFv4.2", '##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=DUP,Description="Duplication">',
            '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=NP,Number=1,Type=Integer,Description="Number of points">',
            '##FORMAT=<ID=QS,Number=1,Type=Integer,Description="Quality, some">',
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">', f"##contig=<ID=chr20,length={LENGTH}>"]
    for sample in range(samples):
        lines, free = [], 0
        for at in shared:
            start = at + 1 + 1000 * rng.below(3)
            end = start + 1000 * (1 + rng.below(20)) - 1
            if rng.below(3) or start <= free:
                continue
            free, kind = end, rng.below(2)
            lines.append(f"chr20\t{start}\tCNV_chr20_{start}_{end}\tN\t{('<DEL>', '<DUP>')[kind]}\t{30 + rng.below(900)}\t.\t"
                         f"END={end}\tGT:CN:NP:QS\t0/1:{(1, 3)[kind]}:{(end - start) // 1000 + 1}:{20 + rng.below(200)}")
        write(directory, f"g{sample:02d}.vcf", [*head, f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tg{sample:02d}", *lines])
    write(directory, "cohort.ped", (f"fam{i}\tg{i:02d}\t0\t0\t{1 + i % 2}\t0" for i in range(samples)))
    write(directory, "bins.interval_list", ["@HD\tVN:1.6", f"@SQ\tSN:chr20\tLN:{LENGTH}"] + [
        f"chr20\t{at + 1}\t{at + 1000}\t+\t." for at in range(100_000, 64_000_000, 1000)])


def counts(directory, samples="40", bins="64000"):
    """Read counts of a cohort of normals over 1 kb bins, each with its own depth and shared bin effects."""
    rng, bins = Rng(8), int(bins)
    effect = [70 + rng.below(60) for _ in range(bins)]
    for sample in range(int(samples)):
        depth = 80 + rng.below(40)
        write(directory, f"n{sample:02d}.counts.tsv", ["@HD\tVN:1.6", f"@SQ\tSN:chr20\tLN:{LENGTH}",
              f"@RG\tID:GATKCopyNumber\tSM:n{sample:02d}", "CONTIG\tSTART\tEND\tCOUNT"] + [
              f"chr20\t{b * 1000 + 1}\t{b * 1000 + 1000}\t{depth * effect[b] // 100 + rng.below(20)}" for b in range(bins)])


def normals(directory, sites=150_000, samples=60):
    """Mutect2-like calls of 60 normals."""
    write(directory, "normals.vcf", normal_calls(Rng(9), sites, samples))


def satellite(directory, copies=333_333):
    """A 60 Mb reference of one 180 bp unit: every base is work, and its k-mers fit the tool's table as it starts."""
    rng = Rng(21)
    unit = ["".join(rng.choice("ACGT") for _ in range(60)) for _ in range(3)]
    write(directory, "satellite.fasta", [">satellite"] + unit * copies)
    length = 180 * copies
    write(directory, "satellite.fasta.fai", [f"satellite\t{length}\t11\t60\t61"])
    write(directory, "satellite.dict", ["@HD\tVN:1.6", f"@SQ\tSN:satellite\tLN:{length}"])


def summed(directory):
    """The summed annotations a joint caller leaves."""
    rng = Rng(12)
    contig = f"##contig=<ID=chr20,length={LENGTH}>"
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    write(directory, "summed.vcf", ["##fileformat=VCFv4.2", contig,
          '##INFO=<ID=MQ_SUM,Number=1,Type=Float,Description="Summed mapping quality">',
          '##INFO=<ID=QD_SUM,Number=1,Type=Float,Description="Summed quality by depth">',
          '##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description="Genotype counts">', columns] + [
          f"chr20\t{100_000 + 100 * i}\t.\tA\tC\t{30 + rng.below(900)}\tPASS\tMQ_SUM={rng.below(36000) / 10};QD_SUM="
          f"{rng.below(9000) / 10};RAW_GT_COUNT={rng.below(2500)},{1 + rng.below(90)},{rng.below(9)}" for i in range(600_000)])


def normal_calls(rng, sites, samples):
    yield from ("##fileformat=VCFv4.2", f"##contig=<ID=chr20,length={LENGTH}>",
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    yield "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(f"n{i:02d}" for i in range(samples))
    for i in range(sites):
        rare = 2 + rng.below(30)
        genotypes = "\t".join("./." if draw == 0 else f"0/1:{20 + draw},{1 + draw % 7}" if draw % rare == 0 else f"0/0:{25 + draw},0"
                              for draw in (rng.below(20) for _ in range(samples)))
        yield f"chr20\t{100_000 + 400 * i}\t.\tA\t{rng.choice('CGT')}\t.\t.\t.\tGT:AD\t{genotypes}"


def mc3(directory, calls):
    """MC3's half of a comparison with `calls` (a Mutect2 VCF, gzipped or not): every second site of it, and others."""
    import gzip
    rng, lines = Rng(10), []
    with (gzip.open if calls.endswith(".gz") else open)(calls, "rt") as handle:
        for number, line in enumerate(line for line in handle if line[0] != "#"):
            f = line.split("\t", 5)
            at, allele = int(f[1]), f[4].split(",")[0]
            shared = f"\tCENTERS=MUSE,VARSCAN;NREF={20 + rng.below(40)};NALT={1 + rng.below(20)}"
            if number % 2 == 0:
                lines.append((at, f"{f[0]}\t{at}\tmc3_{number}\t{f[3]}\t{allele}\t.\t{rng.choice(('PASS', '.'))}{shared}"))
            elif number % 5 == 0:
                lines.append((at + 1, f"{f[0]}\t{at + 1}\tmc3_{number}\tA\tT\t.\tPASS{shared}"))
    write(directory, "mc3.vcf", ["##fileformat=VCFv4.2", '##INFO=<ID=CENTERS,Number=.,Type=String,Description="Centers">',
          '##INFO=<ID=NREF,Number=1,Type=Integer,Description="Ref count">', '##INFO=<ID=NALT,Number=1,Type=Integer,Description="Alt count">',
          f"##contig=<ID=chr20,length={LENGTH}>", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"] + [line for _, line in sorted(lines)])


def artifacts(directory, shards=20, rows=50_000):
    """Shards of GetNormalArtifactData's table."""
    rng = Rng(11)
    for shard in range(shards):
        write(directory, f"shard{shard:02d}.table", ["normal_alt\tnormal_dp\ttumor_alt\ttumor_dp\tdownsampling\ttype"] + [
              f"{1 + rng.below(4)}\t{20 + rng.below(60)}\t{rng.below(30)}\t{20 + rng.below(200)}\t0.{rng.below(1000):03d}\t"
              f"{rng.choice(('SNV', 'SMALL_INDEL', 'LARGE_INDEL'))}" for _ in range(rows)])


def taxonomy(directory, contigs=400, taxa=200_000):
    """NCBI's taxdump and RefSeq catalog, sized like the real ones' microbial part, naming `microbes`' contigs."""
    import io
    import tarfile
    nodes = ["1\t|\t1\t|\tno rank\t|", "2\t|\t1\t|\tsuperkingdom\t|", "10239\t|\t1\t|\tsuperkingdom\t|"]
    names = ["1\t|\troot\t|\t\t|\tscientific name\t|", "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
             "10239\t|\tViruses\t|\t\t|\tscientific name\t|"]
    ranks = ("phylum", "class", "order", "family", "genus", "species")
    for i in range(taxa):
        depth = i % 6
        nodes.append(f"{20_000 + i}\t|\t{(10239 if i % 60 == 0 else 2) if depth == 0 else 20_000 + i - 1}\t|\t{ranks[depth]}\t|")
        names.append(f"{20_000 + i}\t|\tTaxon {i}\t|\t\t|\tscientific name\t|")
        names.append(f"{20_000 + i}\t|\tT. {i}\t|\t\t|\tsynonym\t|")
    with tarfile.open(Path(directory) / "taxdump.tar.gz", "w:gz", compresslevel=1) as tar:
        for name, lines in (("names.dmp", names), ("nodes.dmp", nodes)):
            body = ("\n".join(lines) + "\n").encode()
            entry = tarfile.TarInfo(name)
            entry.size = len(body)
            tar.addfile(entry, io.BytesIO(body))
    # Species are every sixth taxon; the first 400 of them own the contigs.
    write(directory, "refseq.catalog", (f"{20_005 + 6 * (i % (taxa // 6))}\tTaxon {i}\tNC_{i:06d}.1\tcomplete\tREVIEWED\t5000"
                                        for i in range(1_000_000)))


def haplotypes(directory, fasta, count=24, size=400):
    """Candidate haplotypes of one 400-base window, the reference's first and each other a base or two off."""
    window, rng = chromosome(fasta)[10_020_000:10_020_000 + size], Rng(13)
    lines = [">ref", window]
    for i in range(1, count):
        bases = window
        for _ in range(1 + rng.below(2)):
            at = 40 + rng.below(size - 80)
            bases = bases[:at] + rng.choice(("", "A", "C", "G", "T", "AA", "GG")) + bases[at + 1:]
        lines += [f">h{i}", bases]
    write(directory, "haplotypes.fasta", lines)


def shard(directory, bam):
    """What Hadoop-BAM leaves in part-r-00000 of a sharded BAM: its record blocks, without the header's
    (which samtools ends a block after) and without the empty block at the end."""
    import shutil

    def header_size(text):
        at = 12 + int.from_bytes(text[4:8], "little")
        for _ in range(int.from_bytes(text[at - 4:at], "little")):
            at += 8 + int.from_bytes(text[at:at + 4], "little")
        return at

    with open(bam, "rb") as source, open(Path(directory) / "shard", "wb") as out:
        text = b""
        while len(text) < header_size(text):
            block = int.from_bytes(source.read(18)[16:], "little") + 1
            text += zlib.decompress(source.read(block - 18), -15)
        assert len(text) == header_size(text), "the header does not end a block"
        shutil.copyfileobj(source, out, 1 << 22)
        out.truncate(out.tell() - 28)


def htsget(directory, bam):
    """An htsget server on this host, for the tool that is its client: one BAM in 64 MB blocks, the
    ticket over TLS as the tool insists, the blocks over http."""
    import http.server
    import json
    import os
    import ssl
    import threading
    size, step = os.path.getsize(bam), 64_000_000

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            given = self.headers.get("Range")
            if given is None:
                urls = [{"url": "http://localhost:8081/data", "headers": {"Range": f"bytes={at}-{min(at + step, size) - 1}"}}
                        for at in range(0, size, step)]
                body = json.dumps({"htsget": {"format": "BAM", "urls": urls}}).encode()
                self.send_response(200)
            else:
                low, high = map(int, given[6:].split("-"))
                with open(bam, "rb") as source:
                    source.seek(low)
                    body = source.read(high + 1 - low)
                self.send_response(206)
            self.send_header("Content-Type", "application/vnd.ga4gh.htsget.v1.2.0+json; charset=utf-8" if given is None
                             else "application/octet-stream")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    tickets, blocks = (http.server.ThreadingHTTPServer(("localhost", port), Handler) for port in (8080, 8081))
    context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    context.load_cert_chain(f"{directory}/cert.pem", f"{directory}/key.pem")
    tickets.socket = context.wrap_socket(tickets.socket, server_side=True)
    threading.Thread(target=blocks.serve_forever, daemon=True).start()
    tickets.serve_forever()


FILTERS = {f.__name__: f for f in (oq, phred64, methyl, tumor_normal, flow, molecules, umi)}
READS = {f.__name__: f for f in (rna, amplicon_fasta, saturation, snps, assembly, microbes)}
FILES = {f.__name__: f for f in (genes, funcotator, sv, segments, counts, normals, satellite, summed, mc3, artifacts, taxonomy,
                                  haplotypes, shard, htsget)}


def main(argv):
    if not argv or argv[0] not in {**FILTERS, **READS, **FILES}:
        raise SystemExit(__doc__ + "\nModes: " + " ".join([*FILTERS, *READS, *FILES]))
    if argv[0] in FILES:
        Path(argv[1]).mkdir(parents=True, exist_ok=True)
    {**FILTERS, **READS, **FILES}[argv[0]](*argv[1:])


if __name__ == "__main__":
    main(sys.argv[1:])
