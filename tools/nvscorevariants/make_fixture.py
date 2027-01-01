#!/usr/bin/env python3
"""The small corpus NVScoreVariants is compared on: a FASTA, a VCF, a BAM and its index.

Runs inside `broadinstitute/gatk:4.6.2.0`, which is what has pysam, so the reference and the
port read the same bytes and nothing here has to be committed. Everything comes from one linear
congruential generator, so the same text comes out every time. The BAM's bytes also carry the
directory it was made in (two directories gave two files), which no record or tensor depends on.

The cases are chosen for what `encoders.py` decides on rather than for realism: windows clipped
by the start and the end of a contig, IUPAC codes and lower case in the reference, reads with
insertions, deletions and clips, every flag `_fill_rows` reads, a pile deeper than the 128 reads
the reservoir keeps, an `artificial` read group, annotations absent, integer, floating and
missing, and every variant type `determine_polymorphic_type` can answer.

    make_fixture.py <output directory>
"""

import gzip
import os
import sys

import pysam


class Rand:
    """A 48-bit linear congruential generator, so no library's generator is in the fixture."""

    def __init__(self, seed):
        """Start from `seed`, scrambled and masked to 48 bits as java.util.Random does."""
        self.state = (seed ^ 0x5DEECE66D) & ((1 << 48) - 1)

    def next(self, bound):
        """Advance the state and return its top 31 bits modulo `bound`."""
        self.state = (self.state * 0x5DEECE66D + 0xB) & ((1 << 48) - 1)
        return (self.state >> 17) % bound

    def choice(self, items):
        """Return one of `items`, picked by the next draw."""
        return items[self.next(len(items))]


def contig_sequence(rand, length, ambiguous):
    """Return `length` random bases.

    With `ambiguous`, every third base of a stretch from the middle becomes an IUPAC code or
    another non-ACGT character, and a stretch from the first quarter is lower case.
    """
    bases = [rand.choice("ACGT") for _ in range(length)]
    if ambiguous:
        for at in range(length // 2, length // 2 + 40, 3):
            bases[at] = rand.choice("NKMRYSWBVHDXU-")
        for at in range(length // 4, length // 4 + 60):
            bases[at] = bases[at].lower()
    return "".join(bases)


def write_fasta(path, contigs):
    """Write `contigs` (name to sequence) to `path` as FASTA, 60 bases to a line."""
    with open(path, "w") as out:
        for name, sequence in contigs.items():
            out.write(f">{name} a fixture contig\n")
            for at in range(0, len(sequence), 60):
                out.write(sequence[at : at + 60] + "\n")


def cigar_of(rand, length):
    """Return a CIGAR string for a read of `length` bases.

    One read in three, on average, is all matches; the rest carry an insertion, a deletion, soft
    or hard clips, a skip, or a mix of these.
    """
    kind = rand.next(12)
    if kind == 0:
        return f"{length // 2}M3I{length - length // 2 - 3}M"
    if kind == 1:
        return f"{length // 3}M2D{length - length // 3}M"
    if kind == 2:
        return f"7S{length - 7}M"
    if kind == 3:
        return f"{length - 5}M5S"
    if kind == 4:
        return f"4H4S{length - 4}M"
    if kind == 5:
        return f"{length // 4}M1I{length // 4}M4D{length - length // 4 - length // 4 - 1}M"
    if kind == 6:
        return f"{length // 2}M40N{length - length // 2}M"
    if kind == 7:
        return f"3S{length // 2 - 3}M6I{length - length // 2 - 6}M"
    return f"{length}M"


def read_line(rand, name, contig, start, sequence, group, length):
    """One SAM line starting at the 0-based `start` of `sequence`."""
    cigar = cigar_of(rand, length)
    flag = 0
    if rand.next(2):
        flag |= 16
    if rand.next(10):
        flag |= 1
        if rand.next(2):
            flag |= 32
        flag |= rand.choice([64, 128, 0])
    if not rand.next(25):
        flag |= 1024
    if not rand.next(40):
        flag |= 256
    seq = []
    for at in range(length):
        base = sequence[(start + at) % len(sequence)].upper()
        if base not in "ACGT":
            base = "N"
        if not rand.next(30):
            base = rand.choice("ACGTN")
        seq.append(base)
    qual = "".join(chr(33 + rand.next(61)) for _ in range(length))
    mapq = rand.choice([0, 1, 20, 37, 59, 60, 60, 60])
    return (
        f"{name}\t{flag}\t{contig}\t{start + 1}\t{mapq}\t{cigar}\t*\t0\t0\t{''.join(seq)}\t{qual}"
        f"\tRG:Z:{group}\n"
    )


def write_bam(path, contigs, rand):
    """Write random reads over `contigs` to a sorted, indexed BAM at `path`.

    The reads are written as SAM next to `path`, converted and sorted with pysam, and the
    intermediate files removed. One site on `c1` gets 180 reads, more than the reservoir keeps.
    """
    sam = path + ".sam"
    with open(sam, "w") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n")
        for name, sequence in contigs.items():
            out.write(f"@SQ\tSN:{name}\tLN:{len(sequence)}\n")
        out.write("@RG\tID:rg1\tSM:S1\n@RG\tID:ArTiFiCiAl_haplotypes\tSM:S1\n")
        number = 0
        for name, sequence in contigs.items():
            for start in range(0, len(sequence) - 40, 23):
                depth = 1 + rand.next(4)
                for _ in range(depth):
                    number += 1
                    group = "ArTiFiCiAl_haplotypes" if not rand.next(30) else "rg1"
                    length = rand.choice([36, 76, 100, 101, 150, 151])
                    if start + length >= len(sequence):
                        length = 36
                    out.write(
                        read_line(rand, f"r{number}", name, start, sequence, group, length)
                    )
        # A pile deeper than the reservoir, on a stretch every read of which covers one site.
        hot = "c1"
        for offset in range(180):
            number += 1
            start = 1500 + offset % 40
            out.write(read_line(rand, f"h{number}", hot, start, contigs[hot], "rg1", 100))
    unsorted_bam = path + ".unsorted.bam"
    pysam.view("-b", "-o", unsorted_bam, sam, catch_stdout=False)
    pysam.sort("-o", path, unsorted_bam, catch_stdout=False)
    pysam.index(path)
    os.remove(sam)
    os.remove(unsorted_bam)


HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">
##FORMAT=<ID=VF,Number=1,Type=Float,Description="A floating point per-sample value">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">
##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##INFO=<ID=FS,Number=1,Type=Float,Description="Fisher strand">
##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS mapping quality">
##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Mapping quality rank sum">
##INFO=<ID=QD,Number=1,Type=Float,Description="Quality by depth">
##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="Read position rank sum">
##INFO=<ID=SOR,Number=1,Type=Float,Description="Strand odds ratio">
##INFO=<ID=NOTE,Number=1,Type=String,Description="Free text">
##INFO=<ID=SMALL,Number=1,Type=Float,Description="A value htslib prints through its exponent path">
##INFO=<ID=LONG,Number=1,Type=Float,Description="A value with more digits than its fast parser">
##contig=<ID=c1,length={c1}>
##contig=<ID=c2,length={c2}>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
"""


def annotations(rand):
    """Every annotation, each sometimes absent, at the precision each comes in from a caller."""
    parts = []
    if rand.next(5):
        parts.append(f"AC={rand.next(4)}")
        parts.append(f"AF={rand.next(1000) / 1000:.3f}")
        parts.append(f"AN={2 + rand.next(4)}")
    if not rand.next(3):
        parts.append("DB")
    if rand.next(8):
        parts.append(f"DP={rand.next(400)}")
    if rand.next(8):
        parts.append(f"FS={rand.next(60000) / 1000:.3f}")
    if rand.next(8):
        parts.append(f"MQ={rand.next(70000) / 1000:.2f}")
    if rand.next(4):
        parts.append(f"MQRankSum={(rand.next(10000) - 5000) / 1000:.3f}")
    if rand.next(8):
        parts.append(f"QD={rand.next(40000) / 1000:.2f}")
    if rand.next(4):
        parts.append(f"ReadPosRankSum={(rand.next(8000) - 4000) / 1000:.3f}")
    if rand.next(8):
        parts.append(f"SOR={rand.next(10000) / 1000:.3f}")
    if not rand.next(6):
        parts.append("NOTE=free_text")
    if not rand.next(4):
        parts.append(f"SMALL={rand.next(900) + 100}e-{rand.next(12)}")
    if not rand.next(4):
        parts.append(f"LONG={rand.next(1 << 30)}.{rand.next(1 << 30)}{rand.next(1 << 30)}")
    return ";".join(parts) if parts else "."


def genotypes(rand, alts):
    """Return a FORMAT layout and the two samples' values for a site with `alts` alternates.

    One time in ten the layout is GT only, with one sample missing.
    """
    if not rand.next(10):
        return "GT", "./.", "0/0"
    alleles = 1 + alts
    ad = lambda: ",".join(str(rand.next(50)) for _ in range(alleles))
    pl = lambda: ",".join(str(rand.next(900)) for _ in range(alleles * (alleles + 1) // 2))
    vf = lambda: f"{rand.next(100000) / 977:.5f}"
    return (
        "GT:AD:DP:GQ:PL:VF",
        f"0/1:{ad()}:{rand.next(90)}:{rand.next(99)}:{pl()}:{vf()}",
        f"0|{alts}:{ad()}:{rand.next(90)}:{rand.next(99)}:{pl()}:{vf()}",
    )


def write_vcf(path, contigs, rand):
    """Site list: (contig, 1-based position, alternate alleles against the reference there)."""
    sites = []

    def add(contig, pos, shape):
        """Record a site of the given shape."""
        sites.append((contig, pos, shape))

    for pos in [1, 2, 3, 10, 40, 63, 64, 65, 66, 100]:
        add("c1", pos, "snp")
    add("c1", 5, "deletion")
    add("c1", 70, "insertion")
    for pos in range(180, 1400, 41):
        add("c1", pos, rand.choice(["snp", "snp", "snp", "deletion", "insertion", "mnp", "mixed",
                                    "multi", "star", "none", "multi_indel"]))
    for pos in range(1505, 1625, 17):
        add("c1", pos, "snp" if pos % 2 else "insertion")
    add("c1", len(contigs["c1"]) - 70, "snp")
    add("c1", len(contigs["c1"]) - 64, "snp")
    add("c1", len(contigs["c1"]) - 63, "deletion")
    add("c1", len(contigs["c1"]) - 10, "snp")
    add("c1", len(contigs["c1"]), "snp")
    for pos in range(90, len(contigs["c2"]) - 100, 67):
        add("c2", pos, rand.choice(["snp", "snp", "insertion", "deletion"]))

    with open(path, "w") as out:
        out.write(HEADER.format(c1=len(contigs["c1"]), c2=len(contigs["c2"])))
        for contig, pos, shape in sorted(sites, key=lambda s: (s[0], s[1])):
            sequence = contigs[contig]
            ref = sequence[pos - 1].upper()
            other = "A" if ref != "A" else "C"
            third = "G" if ref != "G" else "T"
            if shape == "snp":
                ref_field, alt = ref, other
            elif shape == "deletion":
                ref_field, alt = sequence[pos - 1 : pos + 3].upper(), ref
            elif shape == "insertion":
                ref_field, alt = ref, ref + "TTG"
            elif shape == "mnp":
                ref_field = sequence[pos - 1 : pos + 1].upper()
                alt = other + third
            elif shape == "mixed":
                ref_field, alt = ref, f"{other},{ref}TT"
            elif shape == "multi":
                ref_field, alt = ref, f"{other},{third}"
            elif shape == "multi_indel":
                ref_field, alt = sequence[pos - 1 : pos + 2].upper(), f"{ref},{ref}A"
            elif shape == "star":
                ref_field, alt = ref, f"{other},*"
            else:
                ref_field, alt = ref, "."
            alts = 0 if alt == "." else alt.count(",") + 1
            quality = rand.choice(
                [".", "100", f"{rand.next(1000000) / 97:.2f}", "1234567.89", "0.00005"]
            )
            status = rand.choice(["PASS", ".", "LowQual", "PASS"])
            identifier = rand.choice([".", ".", f"rs{pos}"])
            layout, one, two = genotypes(rand, max(alts, 1))
            if alts == 0:
                layout, one, two = "GT", "0/0", "./."
            out.write(
                f"{contig}\t{pos}\t{identifier}\t{ref_field}\t{alt}\t{quality}\t{status}\t"
                f"{annotations(rand)}\t{layout}\t{one}\t{two}\n"
            )


def write_symbolic(path, variants):
    """The same sites with one symbolic allele partway through, which ends the reference early."""
    with open(variants) as lines, open(path, "w") as out:
        record = 0
        for line in lines:
            if not line.startswith("#"):
                record += 1
                if record == 12:
                    fields = line.split("\t")
                    fields[4] = "<NON_REF>"
                    line = "\t".join(fields)
            out.write(line)


def write_edges(out, contigs):
    """Write a VCF for each way the reference's script ends badly, or changes what it reads.

    All come after everything else, so no byte of the files above depends on them.
    """
    lines = open(f"{out}/variants.vcf").read().split("\n")
    meta = [line for line in lines if line.startswith("##")]
    columns = [line for line in lines if line.startswith("#CHROM")][0]
    body = [line for line in lines if line and not line.startswith("#")]

    def site(
        pos, ref, alt, info=".", contig="c1", status="PASS", layout="GT", one="0/1", two="0/1"
    ):
        """Return one record line with the given fields; ID is `.` and QUAL is 50."""
        return f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\t{status}\t{info}\t{layout}\t{one}\t{two}"

    def base(pos, contig="c1"):
        """Return the upper-case reference base at the 1-based `pos` of `contig`."""
        return contigs[contig][pos - 1].upper()

    def write(name, records, extra=(), columns=columns, first=True):
        """Write `<name>.vcf`: the header, `extra` after its first line or in place of it, then `records`."""
        with open(f"{out}/{name}.vcf", "w") as vcf:
            vcf.write("\n".join(meta[:1] * first + list(extra) + meta[1:] + [columns] + records) + "\n")

    def alt(pos):
        """Return a base that differs from the reference at `pos` of `c1`."""
        return "A" if base(pos) != "A" else "C"

    plain = [site(300, base(300), alt(300), "DP=10"), site(400, base(400), alt(400), "DP=11")]
    end_line = '##INFO=<ID=END,Number=1,Type=Integer,Description="End">'
    write("empty", [])
    write(
        "gatk_header",
        plain,
        [
            "##source=HaplotypeCaller",
            '##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --x, y=1",'
            'Version="4.6.2.0">',
        ],
    )
    write("breakend", plain + [site(500, base(500), f"]c1:5]{base(500)}")] + plain[:0])
    write(
        "end_tag",
        [
            site(300, base(300), alt(300), "END=310;DP=3"),
            site(400, base(400), alt(400), "END=400"),
            site(500, base(500), "<DEL>", "END=540"),
            site(600, base(600), "<DEL>", "DP=4"),
        ],
        [end_line],
    )
    write("undefined_info", plain + [site(500, base(500), alt(500), "NOPE=3;DP=4")] + plain[:0])
    write("undefined_filter", plain + [site(500, base(500), alt(500), status="NOPE")])
    write("undefined_contig", plain + [site(90, "A", "C", contig="c9")])
    write(
        "undefined_format",
        plain + [site(500, base(500), alt(500), layout="GT:ZZ", one="0/1:3", two="0/1:4")],
    )
    write("not_a_number", plain + [
        site(500, base(500), alt(500), "MQ=nan"),
        site(510, base(510), alt(510), "FS=inf"),
        site(520, base(520), alt(520), "MQ=."),
    ])
    write("window_too_long", [site(64, contigs["c1"][63:67].upper(), base(64))])
    write("past_the_end", [site(2600, base(2600) + "A", base(2600))])
    write(
        "short_samples",
        [site(300, base(300), alt(300), layout="GT:DP:VF", one="0/1", two="0/1:7:0.12345678")],
    )
    write(
        "float_annotation_tuple",
        [site(300, base(300), alt(300), "AF=0.5")],
        ['##INFO=<ID=SOR2,Number=A,Type=Float,Description="x">'],
    )
    write("multiple_values", [site(300, base(300), alt(300), "MQ=1,2")])
    write("blank_line", plain[:1] + [""] + plain[1:])
    write("blank_end", plain + [""])
    write("odd_lines", plain, [
        "##FILTER=plain", "##contig=plain", "##INFO=plain", "##FORMAT=plain", "##note=x,IDX=3", "##note=x,IDX=3>",
        '##FILTER=<ID=placed,Description="A place",IDX=40>', '##FILTER=<ID=text,Description="A place",IDX=x>',
        '##FILTER=<ID=under,Description="A place",IDX=-1>',
        '##FILTER=<ID=spaced,Description="A place",IDX= 41>', '##FILTER=<ID=tail,Description="A place",IDX=9z>',
        '##INFO=<Number=1,Type=Integer,Description="No ID">', "##contig=<length=5>",
        '##INFO=<ID=wide,Number=1,Type=Integer,Description="A place",IDX=300>',
        '##FILTER=<ID=far,Description="A place",IDX=2147483646>', '##FILTER=<ID=text0,Description="x",IDX="33">',
        '##INFO=<IDX=42,ID=first,Number=1,Type=Float,Description="x">', "##contig=<IDX=7,ID=z>", "##contig=<ID=y,idx=9>",
        '##FILTER=<ID=low,idx=50,Description="x">', '##FILTER=<ID=plus,Description="x",IDX=+43>',
        '##INFO=<ID=low,Number=1,Type=Float,Description="x",IDX=44>', "##ALT=<ID=A,IDX=3>", "##ALT=<IDX=3>",
        "##ALT=<ID=B,IDX=3,D=1>",
        # What htslib takes for the same line, or for none.
        "##note=twice", "##note=twice", '##ALT=<ID=DUP,Description="Twice">', '##ALT=<ID=DUP,Description="Twice">',
        '##ALT=<ID=DUP,Description="Twice, in other words">', '##ALT=<Description="Second",ID=DUP>',
        '##GATKCommandLine=<ID=DUP,CommandLine="a, b">', '##GATKCommandLine=<ID=DUP,CommandLine="c">',
        '##ALT=<ID="DUP",D="Quoted">', "##ALT=<id=DEL>", "##ALT=<ID=DEL>", "##META=<A=1>", "##META=<A=1>",
        '##FILTER=<ID=placed,Description="Again">', '##FILTER=<ID="placed",Description="Quoted">',
        '##FILTER=<ID=one,ID=two,Description="x">', '##FILTER=<ID=one,Description="y">', "##contig=<ID=v,ID=w>",
        '##FILTER=<id=under,Description="x">', "##contig=<id=lower>", "##fileformat=VCFv4.1",
        # How it reads one, and prints it.
        "##META=<ID=list,Values=[a, b, c],D=1>", "##META=<ID=inner,V=<a,b>,D=1>", '##META=<ID = spaces , D = "x y" >',
        '##META=<ID=gap,D="x y" ,E=3>', "##META=<ID=digit,1a=3>", "##META=<ID=dash,a-b=3>", '##META=<ID=lost,D="x"y,E=1>',
        '##META=<ID=taken,D="x"yE=1>', '##META=<ID=accent,D="x"éE=1>', '##META=<ID=escape,D="x\\"y",E=1>',
        '##META=<ID=slashes,D="x\\\\",E=1>', '##META=<ID=junk,D="x"> junk', '##META=<ID=cut,D="x', "##META=<ID=cut2,D=x",
        "##META=<ID=comma,", "##META=<>", "##=x", "##none", "##contig=<ID=x1,length=x>", "##contig=<ID=x2,length=-1>",
        "##contig=<ID=x3,length= 5x>", "##contig=<ID=x4,Length=x>", '##contig=<ID=x5,length="5">',
        '##INFO=<ID=kinds,Number=1,Number=A,Type=Float,Type=Integer,Description="x">',
    ])
    write("taken_place", plain, ['##FILTER=<ID=bare,Description="At 0, which PASS has",IDX=>'])
    write("taken_contig", plain, ["##contig=<ID=k,IDX=4>", "##contig=<ID=l,IDX=4>"])
    write("open_list", plain, ["##META=<ID=S,Values=[a, b>"])
    for name, line in [("no_version", "##note=x"), ("lower_version", "##fileformat=vcfv4.2"), ("blank_first", "")]:
        write(name, plain, [line], first=False)
    write("text_first", plain[:1] + [columns] + plain[1:], columns="text")
    write("hash_first", plain, columns="#text\n" + columns)
    write("blank_header", plain, columns="\n" + columns)
    write("same_names", plain, columns=columns.replace("S2", "S1"))
    write("empty_name", plain, columns=columns.replace("S2", " "))
    write("tab_last", plain, columns=columns + "\t")
    # No sample at all, with and without the FORMAT column, whose record has columns past the header's.
    for name, last in [("no_columns", 8), ("no_names", 9)]:
        cut = lambda line, last: "\t".join(line.split("\t")[:last])
        write(name, plain[:1] + [cut(plain[1], last)], columns=cut(columns, last))
    write_types(write, site, base, alt)
    # Not a single line of any of them is one of the 71, which stay where they are.
    assert body


def write_types(write, site, base, alt):
    """The VCFs whose values reach each width and shape of BCF, and a file of each kind it has."""
    extra = [
        '##FILTER=<ID=IL,Description="An ID of three kinds of line">',
        '##INFO=<ID=IL,Number=.,Type=Integer,Description="Integers">',
        '##INFO=<ID=FL,Number=.,Type=Float,Description="Floats">',
        '##INFO=<ID=ST,Number=.,Type=String,Description="Text">',
        '##INFO=<ID=CH,Number=1,Type=Character,Description="A character">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=IL,Number=.,Type=Integer,Description="Integers">',
        '##FORMAT=<ID=FL,Number=.,Type=Float,Description="Floats">',
        '##FORMAT=<ID=ST,Number=.,Type=String,Description="Text">',
        '##FORMAT=<ID=CH,Number=1,Type=Character,Description="A character">',
        '##ALT=<ID=DEL,Description="Deletion">',
    ]
    lists = [
        "127", "-120", "128", "-121", "32767", "-32760", "32768", "-32761", "2147483647",
        "-2147483392", "-2147483393", "-2147483640", "-2147483641", "-2147483648", "2147483648",
        "3000000000", "1,.,3", ".", ".,.", "1,300,.", "70000,.,-1", "007,+7", "12abc", "",
        ",".join(str(n) for n in range(14)), ",".join(str(n) for n in range(15)),
        ",".join(str(n) for n in range(130)),
    ]
    texts = ["x", "a,b", ".", "", "a,.,b", "y" * 14, "y" * 15, "y" * 127, "y" * 128, "é"]
    floats = ["1", "0.1,.,1e-30", "nan", "inf,-inf", ".", "3.4028236e38", "1e40", "x", "-0"]
    # What a sample column may not hold, each in a file of its own below.
    refused = ["12abc", "x"]
    column = lambda values: "." if values in refused else values
    records = []
    pos = 200
    for values in lists:
        records.append(site(pos, base(pos), alt(pos), f"IL={values}", layout="GT:IL", one=f"0/1:{column(values)}", two="0/1:5"))
        # The 1D score of c1:203 is on a rounding boundary, one side or the other by the CPU
        # (tools/reports/limits.json, nvscorevariants-bits).
        pos += 2 if pos == 202 else 1
    for values in texts:
        records.append(site(pos, base(pos), alt(pos), f"ST={values};DB", layout="GT:ST:CH", one=f"0/1:{values}:c", two="0/1:zz:."))
        pos += 1
    for values in floats:
        records.append(site(pos, base(pos), alt(pos), f"FL={values}", layout="GT:FL", one=f"0/1:{column(values)}", two="0/1:1,2,3"))
        pos += 1
    for one, two in [
        ("0", "0/1"), ("1|0", "./."), (".", "0/1/1"), ("0|1/1", ".|."), ("0/62", "1/1"),
        ("0/63", "1/1"), ("0/64", "1/1"), ("01/1", "0/1"),
    ]:
        records.append(site(pos, base(pos), alt(pos), one=one, two=two))
        pos += 1
    records += [
        site(300, base(300), alt(300), "DB=1;CH=q;IL=1;IL=2", status="IL;LowQual"),
        site(301, base(301), alt(301), "DP=3", layout="DP:GT", one="5", two="6:0/1"),
        site(302, base(302), alt(302), "DP=3", layout="GT:DP:IL:FL:ST", one="0/1", two="0/1:7"),
        site(303, base(303), alt(303), "END=320"),
        site(304, base(304), alt(304), "DP=3", layout="DP:GT", one="5", two="6:0/64"),
        site(400, base(400), "<DEL>", "END=900;DP=3"),
        site(401, base(401), f"{alt(401)},<DEL>,*", "END=402;DP=3"),
        site(500, base(500), alt(500), layout=".", one=".", two="."),
        site(501, base(501), alt(501), "CNN_1D=3;DP=4"),
    ]
    write("types", records, extra)
    # Those that pysam can write as BCF, less the empty text the port's copy of a BCF refuses.
    write("widths", [record for record in records[:-1] if "ST=;" not in record], extra)
    write("gt_letters", [site(300, base(300), alt(300), one="a/b")])
    write("gt_half", [site(300, base(300), alt(300), one="0/")])
    write("gt_empty", [site(300, base(300), alt(300), layout="GT:DP", one=":3", two="0/1:4")])
    write("gt_dropped", [site(300, base(300), alt(300), layout="DP:GT", one="3", two="4")])
    one_line = site(300, base(300), alt(300), "DP=3")
    write("int_letters", [site(300, base(300), alt(300), layout="GT:IL", one="0/1:12abc")], extra)
    write("float_letters", [site(300, base(300), alt(300), layout="GT:FL", one="0/1:1,x")], extra)
    write("gt_tail", [site(300, base(300), alt(300), one="0/1x")])
    write("gt_large", [site(300, base(300), alt(300), one="0/1073741823")])
    write("no_format", [one_line.rsplit("\t", 3)[0]])
    write("format_alone", [one_line.rsplit("\t", 2)[0]])
    write("dot_format_alone", [site(300, base(300), alt(300), layout=".").rsplit("\t", 2)[0]])
    write("dot_format_short", [site(300, base(300), alt(300), layout=".", one=".").rsplit("\t", 1)[0]])
    write("empty_sample", [site(300, base(300), alt(300), two="")])
    write("too_few_samples", [one_line.rsplit("\t", 1)[0]])
    write("too_many_samples", [one_line + "\t0/0"])
    for kind, number in [("Integer", "1"), ("String", "1"), ("Float", ".")]:
        scored = f'##INFO=<ID=CNN_1D,Number={number},Type={kind},Description="Its own">'
        write(f"scored_{kind.lower()}", [one_line, site(400, base(400), alt(400), "CNN_1D=7")], [scored])


#: The VCFs that also come block compressed and as BCF, which one with an undefined tag cannot.
BINARY = [
    "variants", "symbolic", "empty", "gatk_header", "breakend", "end_tag", "not_a_number",
    "short_samples", "multiple_values", "types", "gt_dropped", "scored_integer", "scored_string", "scored_float",
    "blank_end", "odd_lines", "widths",
]


def write_binary(out):
    """Each of BINARY as pysam writes it in the other two forms, then the kinds of BCF there are."""
    for name in BINARY:
        for mode, ending in [("wz", "vcf.gz"), ("wb", "bcf")]:
            path = f"{out}/{name}.{ending}"
            try:
                with pysam.VariantFile(f"{out}/{name}.vcf") as vcf:
                    with pysam.VariantFile(path, mode, header=vcf.header) as copy:
                        for record in vcf:
                            copy.write(record)
            except (OSError, ValueError):
                # Not one that it can write.
                os.remove(path)
    plain = gzip.decompress(open(f"{out}/end_tag.bcf", "rb").read())
    kinds = {
        "plain": plain,
        "older": b"BCF\2\1" + plain[5:],
        "cut": plain[:-7],
        "cut_length": plain + b"\1\0\0",
        "no_header": plain[:40],
        "plain_empty": gzip.decompress(open(f"{out}/empty.bcf", "rb").read()),
        "gzipped": gzip.compress(plain),
    }
    for name, data in kinds.items():
        with open(f"{out}/{name}.bcf", "wb") as bcf:
            bcf.write(data)
    with open(f"{out}/end_tag.vcf", "rb") as vcf, open(f"{out}/gzipped.vcf.gz", "wb") as copy:
        copy.write(gzip.compress(vcf.read()))
    # The contigs of the index, which the header lacks.
    with open(f"{out}/end_tag.vcf", "rb") as vcf:
        bare = b"".join(line for line in vcf if not line.startswith(b"##contig"))
    for name, csi in [("named_by_tbi", False), ("named_by_csi", True), ("named_by_none", None)]:
        with pysam.BGZFile(f"{out}/{name}.vcf.gz", "wb") as copy:
            copy.write(bare)
        if csi is not None:
            pysam.tabix_index(f"{out}/{name}.vcf.gz", preset="vcf", csi=csi)
    # A BCF's text, which may start otherwise.
    end = 9 + int.from_bytes(plain[5:9], "little")
    text = plain[9 : end - 1]
    for name, start in [
        ("other_first", b"##note=x\n" + text), ("hash_line", b"#text\n##note=x\n" + text),
        ("bad_first", b"##META=<>\n" + text), ("alt_first", b"##ALT=<ID=A>\n" + text), ("no_line", text.rsplit(b"#CHROM", 1)[0]),
    ]:
        with pysam.BGZFile(f"{out}/{name}.bcf", "wb") as bcf:
            bcf.write(plain[:5] + (len(start) + 1).to_bytes(4, "little") + start + b"\0" + plain[end:])
    # One record, of no sample or of a contig that the header lacks.
    one = bytearray(gzip.decompress(open(f"{out}/gt_dropped.bcf", "rb").read()))
    at = 9 + int.from_bytes(one[5:9], "little")
    shared = int.from_bytes(one[at : at + 4], "little")
    bare = one[: at + 8 + shared]
    bare[at + 4 : at + 8] = bare[at + 28 : at + 32] = bytes(4)
    one[at + 8] = 9
    for name, data in [("no_samples", bare), ("bad_contig", one)]:
        with pysam.BGZFile(f"{out}/{name}.bcf", "wb") as bcf:
            bcf.write(bytes(data))


def main():
    """Write the FASTA, BAM and VCFs into the directory named on the command line."""
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    rand = Rand(47382911)
    contigs = {
        "c1": contig_sequence(rand, 2600, False),
        "c2": contig_sequence(rand, 1200, True),
    }
    write_fasta(f"{out}/reference.fasta", contigs)
    write_bam(f"{out}/reads.bam", contigs, rand)
    write_vcf(f"{out}/variants.vcf", contigs, rand)
    write_symbolic(f"{out}/symbolic.vcf", f"{out}/variants.vcf")
    write_edges(out, contigs)
    write_binary(out)


if __name__ == "__main__":
    main()
