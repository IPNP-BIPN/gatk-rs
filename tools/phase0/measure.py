"""Phase 0 of the remaining functions: each command on GATK 4.7.0.0 and on the port, on one x86-64 host.

measure.py GATK_SRC PORT WORK. A measurement, not a suite: nothing here is a golden. Everything a run
wrote stays under WORK/out/<case>/<side>; WORK/res.json has the exit codes, the first error line and
the digests of the files, both raw and with the lines that name a command or a date set aside.
"""
import gzip, hashlib, json, os, re, shlex, shutil, subprocess, sys, time

SRC, PORT, B = (os.path.abspath(p) for p in sys.argv[1:4])
I = B + "/in"
R = SRC + "/src/test/resources"
T = R + "/org/broadinstitute/hellbender/tools"
L = R + "/large"
ST = I + "/st"
BROAD = json.load(open("tools/conformance/manifest.json"))["oracle_with_r"]["image"]
# image: how GATK is started in it
IMAGES = {
    "pinned": ("gatk-rs-oracle:4.7.0.0", ["python3", "/opt/gatk/gatk"]),
    "gomp": ("gatk-rs-oracle-gomp:4.7.0.0", ["python3", "/opt/gatk/gatk"]),
    "broad": (BROAD, ["/gatk/gatk"]),
}
C = []


def c(name, *args, sides="gp", prep=None, image="pinned", then=None):
    C.append(dict(id=name, args=[str(a) for a in args], sides=sides, prep=prep, image=image, then=then))


# A3 first: the kernel FASTEST_AVAILABLE takes, and whether the answer moves with it. GATK against GATK.
BAM = ["-I", L + "/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam", "-R", L + "/human_g1k_v37.20.21.fasta"]
DRAG = ["--dragstr-params-path", T + "/haplotypecaller/example.dragstr-params.txt"]
PD = ["--dragen-mode", *DRAG, "--pileup-detection", "--pileup-detection-absolute-alt-depth", "0",
      "--pileup-detection-bad-read-tolerance", "0.40", "--pileup-detection-enable-indel-pileup-calling",
      "--pileup-detection-active-region-phred-threshold", "3.0",
      "--pileup-detection-filter-assembly-alt-bad-read-tolerance", "0.4", "--use-pdhmm"]
D378 = ["--dragen-378-concordance-mode", *DRAG]
J = ["--add-output-vcf-command-line", "false", "-pairHMM", "LOGLESS_CACHING"]
for mode, extra in (("pd", PD), ("d378", D378)):
    for image in ("gomp", "broad", "pinned"):
        for kernel in ("FASTEST_AVAILABLE", "LOGLESS_CACHING", "AVX_LOGLESS_CACHING"):
            if image == "broad" and mode == "d378":
                continue
            c(f"A3.{mode}.{image}.{kernel}", "HaplotypeCaller", *BAM, "-L", "20:10000000-10100000", *extra, *J, "-O", "o.vcf",
              "--pdhmm-results-file", "pd.txt", "--dragen-pd-pair-hmm-implementation", kernel, image=image,
              sides="gp" if image == "pinned" else "g")
for level in ("SCALAR", "AVX2"):  # what GKL runs on a CPU without AVX-512, or without AVX at all
    c(f"A3.pd.gomp.AVX.{level}", "HaplotypeCaller", *BAM, "-L", "20:10000000-10100000", *PD, *J, "-O", "o.vcf", "--pdhmm-results-file", "pd.txt",
      "--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING", "--native-dragen-pd-pair-avx-level", level, image="gomp", sides="g")
c("A3.gvcf.gomp.FASTEST_AVAILABLE", "HaplotypeCaller", *BAM, "-L", "20:10000000-10100000", *D378, *J, "-O", "o.g.vcf", "-ERC", "GVCF",
  "--dragen-pd-pair-hmm-implementation", "FASTEST_AVAILABLE", image="gomp", sides="g")
c("A3.gvcf.gomp.LOGLESS_CACHING", "HaplotypeCaller", *BAM, "-L", "20:10000000-10100000", *D378, *J, "-O", "o.g.vcf", "-ERC", "GVCF",
  "--dragen-pd-pair-hmm-implementation", "LOGLESS_CACHING", image="gomp")
for image in ("pinned", "gomp"):
    c(f"A3.m2.{image}.avx", "Mutect2", *BAM, "-L", "20:10009575-10010175", "-O", "o.vcf", *J, "--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING", image=image)
c("A3.m2.pinned.logless", "Mutect2", *BAM, "-L", "20:10009575-10010175", "-O", "o.vcf", *J, "--dragen-pd-pair-hmm-implementation", "LOGLESS_CACHING")
c("A3.hc.nopd.avx", "HaplotypeCaller", *BAM, "-L", "20:10009575-10010175", "-O", "o.vcf", *J, "--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING")

# A1
A = ["-I", L + "/featureMapping/alignReadsToHaplotypesTest.bam", "-H", L + "/featureMapping/alignReadsToHaplotypesTest.fa", "-E"]
for engine in ("FlowBasedHMM", "FlowBased"):
    c(f"A1.{engine}.expanded", "FlowPairHMMAlignReadsToHaplotypes", "-O", "o.txt", *A, engine)
    c(f"A1.{engine}.concise", "FlowPairHMMAlignReadsToHaplotypes", "-O", "o.txt", *A, engine, "--ref-haplotype", "Hap_2", "--concise-output-format")
# A2
F = ["-R", L + "/Homo_sapiens_assembly38.fasta.gz", "-I", L + "/featureMapping/snv_feature_mapper_input.bam",
     "--copy-attr", "RG", "--limit-score", "100", "--min-score", "0", "--snv-identical-bases", "10"]
c("A2.vcf", "FlowFeatureMapper", *F, "-O", "o.vcf")
c("A2.gvcf", "FlowFeatureMapper", *F, "-O", "o.g.vcf", "--emit-ref-confidence", "GVCF")
c("A2.gvcfgz", "FlowFeatureMapper", *F, "-O", "o.g.vcf.gz", "--emit-ref-confidence", "GVCF", "--gvcf-gq-bands", "20", "--gvcf-gq-bands", "60")
c("A2.bp", "FlowFeatureMapper", *F, "-O", "o.g.vcf", "--emit-ref-confidence", "BP_RESOLUTION")

# A4
W = ["-L", "1"]
g = lambda *n: [x for k in n for x in ("-V", f"{I}/{k}.g.vcf.gz")]
mk = ["GenomicsDBImport", *W, *g("s1"), "--genomicsdb-workspace-path", "ws"]
read = ["SelectVariants", "-R", I + "/hg19mini.fasta", "-V", "gendb://ws", "-O", "read.vcf"]
c("A4.plain", *mk, then=read)
c("A4.update", "GenomicsDBImport", *g("s2"), "--genomicsdb-update-workspace-path", "ws", prep=mk, then=read)
c("A4.update-consolidate", "GenomicsDBImport", *g("s2"), "--genomicsdb-update-workspace-path", "ws", "--consolidate", prep=mk, then=read)
c("A4.header-variant", "GenomicsDBImport", *W, *g("s1"), "--header", I + "/rel.vcf", "--genomicsdb-workspace-path", "ws", then=read)
c("A4.header-relative", "GenomicsDBImport", *W, "--sample-name-map", I + "/one.map", "--header", "rel.vcf", "--genomicsdb-workspace-path", "ws", prep="rel", then=read)
c("A4.header-absolute", "GenomicsDBImport", *W, "--sample-name-map", I + "/one.map", "--header", I + "/rel.vcf", "--genomicsdb-workspace-path", "ws", then=read)
c("A4.map-two-samples", "GenomicsDBImport", *W, "--sample-name-map", I + "/two.map", "--genomicsdb-workspace-path", "ws", then=read)
c("A4.variant-two-samples", "GenomicsDBImport", *W, *g("two"), "--genomicsdb-workspace-path", "ws", then=read)
for k in ("adot", "pgtdot", "ftdot", "gt07"):
    c("A4.gt-" + k, "GenomicsDBImport", *W, *g(k), "--genomicsdb-workspace-path", "ws", then=read)
c("A4.vidmap-relaid", "GenomicsDBImport", *g("s2"), "--genomicsdb-update-workspace-path", "ws", prep=(mk, "vidmap.json"), then=read)
c("A4.callset-relaid", "GenomicsDBImport", *g("s2"), "--genomicsdb-update-workspace-path", "ws", prep=(mk, "callset.json"), then=read)
c("A4.merge-contigs", "GenomicsDBImport", "-L", "1", "-L", "2", "-L", "3", *g("s1"), "--merge-contigs-into-num-partitions", "2", "--genomicsdb-workspace-path", "ws", then=read)
c("A4.update-duplicate", "GenomicsDBImport", *g("s1"), "--genomicsdb-update-workspace-path", "ws", prep=mk, then=read)
c("B4.interval-list", "GenomicsDBImport", "--genomicsdb-update-workspace-path", "ws", "--output-interval-list-to-file", "o.interval_list", prep=mk)

# A5: in the Broad's image, which has the python the tool needs
V20 = L + "/VQSR/recalibrated_chr20_start.vcf"
nv = lambda i, o: ["NVScoreVariants", "-V", i, "-O", o, "-R", L + "/human_g1k_v37.20.21.fasta"]
for ext in ("vcf", "vcf.gz", "bcf"):
    c("A5.out." + ext, *nv(V20, "o." + ext), image="broad", sides="g")
c("A5.in.bcf", *nv("in.bcf", "o.vcf"), image="broad", sides="g", prep=["SelectVariants", "-V", V20, "-O", "in.bcf"])

# A6
c("A6.plain-fasta", "PathSeqBuildKmers", "-R", I + "/hg19mini.fasta", "-O", "o.hss")
c("A6.bgz", "PathSeqBuildKmers", "-R", I + "/hg19mini.fasta.gz", "-O", "o.hss")
for k in ("nogzi", "badgzi", "nofai", "plain"):
    c("A6." + k, "PathSeqBuildKmers", "-R", f"{I}/{k}/hg19mini.fasta.gz", "-O", "o.hss")

# A7
V = ["-V", I + "/in.vcf", "-O", "o.vcf"]
for name, text in (("src", 'vc.getSource() == "Unknown"'), ("gt", "vc.genotype.A.isHet()")):
    c(f"A7.{name}.filtration", "VariantFiltration", *V, "--filter-name", "f", "--filter-expression", text)
    c(f"A7.{name}.select", "SelectVariants", *V, "--select", text)
    c(f"A7.{name}.eval", "VariantEval", "--eval", I + "/in.vcf", "-O", "o.txt", "-R", I + "/hg19mini.fasta", "-select", text.replace("Unknown", "eval"), "-select-name", "s")
for k in ("g.counts.tsv", "g.seg", "g.refseq", "g.pileup", "g.rd.txt", "g.baf.txt", "g.interval_list", "g.table", "g.gff3"):
    c("mask." + k, "VariantFiltration", *V, "--mask", "IN/" + k, "--mask-name", "m", prep="in")
    c("index." + k, "IndexFeatureFile", "-I", "IN/" + k, prep="in")

# lines of known-limits.md and drop-in.md that may be out of date
c("doc.filtervcf-js", "FilterVcf", "--INPUT", I + "/in.vcf", "--OUTPUT", "o.vcf", "--JAVASCRIPT_FILE", "f.js", prep="js")
D = ["DepthOfCoverage", "-R", L + "/Homo_sapiens_assembly38.fasta.gz", "-I", L + "/multiSampleSubsetted.bam", "-L", "chr1:1570000-1571000", "-O", "o"]
c("doc.doc-table", *D, "--output-format", "TABLE")
c("doc.doc-library", *D, "-pt", "library", "-pt", "readgroup")
c("doc.doc-deletions", *D, "--include-deletions")
c("doc.L-unmapped", "PrintReads", "-I", I + "/unm.bam", "-L", "unmapped", "-O", "o.sam")
c("doc.spark-cram-in", "CountReadsSpark", "-I", I + "/sorted.cram", "-R", I + "/hg19mini.fasta", "-O", "o.txt")
c("doc.spark-cram-out", "PrintReadsSpark", "-I", I + "/sorted.bam", "-R", I + "/hg19mini.fasta", "-O", "o.cram")
c("doc.L-vcfgz", "CountVariants", "-V", I + "/in.vcf.gz", "-L", I + "/in.vcf.gz", "-O", "o.txt")
c("doc.overclipped", "CountReads", "-I", I + "/sorted.bam", "--read-filter", "OverclippedReadFilter", "-O", "o.txt")
c("doc.gather-block", "GatherVcfsCloud", "-I", I + "/in.vcf.gz", "-O", "o.vcf.gz", "--gather-type", "BLOCK")
c("doc.bcf-convert", "VcfFormatConverter", "--INPUT", I + "/in.vcf", "--OUTPUT", "o.bcf", "--REQUIRE_INDEX", "false")
c("doc.select-chained", "SelectVariants", *V, "--select", "QD > 2.0 and vc.isSNP()")
c("doc.select-map", "SelectVariants", *V, "--select", 'size({"a":1}) == 1')

# B1
c("B1.concordance-noalt", "Concordance", "--truth", I + "/noalt.vcf", "--evaluation", I + "/in.vcf", "--summary", "s.tsv")
c("B1.sharded-dup", "PrintReadsSpark", "-I", I + "/dup.bam", "-O", "shards", "--sharded-output", "true")
c("B1.single-dup", "PrintReadsSpark", "-I", I + "/dup.bam", "-O", "o.bam")
S = [*BAM, "-L", "20:10000000-10020000", "-O", "o.vcf", "-ERC", "GVCF", "--strict"]
c("B1.strict", "HaplotypeCallerSpark", *S)
c("B1.strict-shuffle", "HaplotypeCallerSpark", *S, "--shuffle")
c("B1.pileup-parts", "PileupSpark", *BAM, "-L", "20:10000000-10000200", "-O", "o.pileup", "--bam-partition-size", "4000000")
c("B1.markdup-ungrouped", "MarkDuplicatesSpark", *BAM[:2], "-O", "o.bam", "--treat-unsorted-as-querygroup-ordered", "true", "--bam-partition-size", "4000000")

# B2
Q = ["-R", ST + "/ref.fasta", "-L", "c1:379000-482000"]
for f in ("ok", "ooo", "fwd", "mvf"):
    c("B2.hc-alleles." + f, "HaplotypeCaller", *Q, "-I", ST + "/r.bam", "--alleles", f"{ST}/{f}.vcf", "-O", "o.vcf")
    c("B2.m2-pon." + f, "Mutect2", *Q, "-I", ST + "/r.bam", "--panel-of-normals", f"{ST}/{f}.vcf", "-O", "o.vcf")
    c("B2.fasta." + f, "FastaAlternateReferenceMaker", *Q, "-V", f"{ST}/{f}.vcf", "-O", "o.fasta")
for f in ("i_ok", "i_fwd", "i_nxt", "i_swp"):
    c("B2.gdb." + f, "GenomicsDBImport", "-L", "c1:379000-482000", "-V", f"{ST}/{f}.g.vcf.gz", "--genomicsdb-workspace-path", "ws",
      then=["SelectVariants", "-R", ST + "/ref.fasta", "-V", "gendb://ws", "-O", "read.vcf"])

# B4: twice in GATK, to see whether the debug files are stable; and the walker's, for comparison
E = [*BAM, "-L", "20:10009575-10010175", *J, "-O", "o.vcf", "--alm-path", "alm.txt", "--debug-assembly-region-state", "state.txt",
     "--debug-assembly-variants-out", "av.vcf", "--debug-genotyper-output", "gt.txt", "--graph-output", "graph.txt",
     "--haplotype-debug-histogram-output", "histo.txt", "--pair-hmm-results-file", "hmm.txt", "--pdhmm-results-file", "pd.txt"]
for n in "123":
    c("B4.spark-debug." + n, "HaplotypeCallerSpark", *E, sides="gp" if n == "1" else "g")
    c("B4.pipeline-debug." + n, "ReadsPipelineSpark", *E, "--known-sites", I + "/none.vcf", sides="gp" if n == "1" else "g")
c("B4.walker-debug", "HaplotypeCaller", *E)

# Third pass (R3): what the first two left open
# B4, one argument at a time and twice each: what GATK leaves on disk, and whether it is stable
DBG = {"alm-path": ["--alm-path", "d.out", "--alm-interval", "20:10009800-10009900"]}
DBG |= {a: ["--" + a, "d.out"] for a in ("debug-assembly-region-state", "debug-genotyper-output", "graph-output",
                                          "haplotype-debug-histogram-output", "pair-hmm-results-file")}
DBG["debug-assembly-variants-out"] = ["--debug-assembly-variants-out", "d.vcf"]
DBG["pdhmm-results-file"] = ["--pdhmm-results-file", "d.out", *PD, "--dragen-pd-pair-hmm-implementation", "LOGLESS_CACHING"]
for a, x in DBG.items():
    base = [*BAM, "-L", "20:10000000-10020000", *J, "-O", "o.vcf", *x]
    for n in "12":
        c(f"R3.B4.hcs.{a}.{n}", "HaplotypeCallerSpark", *base, sides="g")
    c(f"R3.B4.rps.{a}", "ReadsPipelineSpark", *base, "--known-sites", I + "/none.vcf", sides="g")
    c(f"R3.B4.walker.{a}", "HaplotypeCaller", *base)
# A2: the only GVCF run that can succeed has no record; and the bands
F0 = ["-R", L + "/Homo_sapiens_assembly38.fasta.gz", "-I", L + "/featureMapping/snv_feature_mapper_input.bam", "-L", "chr1:1-100", "--emit-ref-confidence", "GVCF"]
c("R3.A2.empty", "FlowFeatureMapper", *F0, "-O", "o.g.vcf")
c("R3.A2.empty.gz", "FlowFeatureMapper", *F0, "-O", "o.g.vcf.gz", "--gvcf-gq-bands", "20", "--gvcf-gq-bands", "60")
for name, bands in (("order", "60 20"), ("zero", "0"), ("high", "101"), ("twice", "20 20")):
    c("R3.A2.bands." + name, "FlowFeatureMapper", *F0, "-O", "o.g.vcf", *[x for b in bands.split() for x in ("--gvcf-gq-bands", b)])
# A5: a BCF 2.2, which GATK does not write and pysam reads
c("R3.A5.in.bcf22", *nv(I + "/v22.bcf", "o.vcf"), image="broad", sides="g")
# A4: each side reads the other's workspace, before and after an update
for name, args, prep in (("plain", mk, None), ("update", ["GenomicsDBImport", *g("s2"), "--genomicsdb-update-workspace-path", "ws"], mk)):
    c("R3.A4.cross." + name, *args, prep=prep, then=read)

# Fourth pass (R4)
# A3: a file that prints whole doubles, under each kernel
for kernel, more in (("FASTEST_AVAILABLE", []), ("LOGLESS_CACHING", []), ("AVX_LOGLESS_CACHING", ["--native-dragen-pd-pair-avx-level", "SCALAR"])):
    c("R4.A3.doubles." + kernel, "HaplotypeCaller", *BAM, "-L", "20:10000000-10100000", *PD, *J, "-O", "o.vcf", "--debug-genotyper-output", "d.out",
      "--dragen-pd-pair-hmm-implementation", kernel, *more, image="gomp", sides="gp" if kernel == "LOGLESS_CACHING" else "g")
# A4: the same two samples, INFO DP declared in the header, and also given by the records
for k in ("dpdecl", "dpgiven"):
    c("R4.A4." + k, "GenomicsDBImport", *W, *g(k), "--genomicsdb-workspace-path", "ws", then=read)
# B4: several partitions, twice
for a, x in DBG.items():
    if a == "alm-path":
        x = ["--alm-path", "d.out", "--alm-interval", "20:10000000-10020000"]
    for n in "123":
        c(f"R4.B4.parts.{a}.{n}", "HaplotypeCallerSpark", *BAM, "-L", "20:10000000-10060000", *J, "-O", "o.vcf", *x, "--bam-partition-size", "1000000", sides="g")

# Fifth pass (R5)
# A5, the port's side: its weights are extracted from the jar by the workflow
for ext in ("vcf", "vcf.gz", "bcf"):
    c("R5.A5.out." + ext, *nv(V20, "o." + ext), image="broad", sides="p")
c("R5.A5.in.bcf21", *nv("in.bcf", "o.vcf"), image="broad", prep=["SelectVariants", "-V", V20, "-O", "in.bcf"])
c("R5.A5.in.bcf22", *nv(I + "/v22.bcf", "o.vcf"), image="broad")
# B1: the documented gaps over several partitions; GATK twice where its own answer may move
SMALL = ["--bam-partition-size", "100000"]
PS = T + "/spark/pathseq/PathSeqFilterSpark/basic_input.bam"
c("R5.B1.pathseq", "PathSeqFilterSpark", "--input", PS, "--paired-output", "pe.bam", "--unpaired-output", "se.bam", "--filter-metrics", "m.txt", *SMALL)
c("R5.B1.pathseq.again", "PathSeqFilterSpark", "--input", PS, "--paired-output", "pe.bam", "--unpaired-output", "se.bam", "--filter-metrics", "m.txt", *SMALL, sides="g")
c("R5.B1.pileup", "PileupSpark", "-I", I + "/sorted.bam", "-R", I + "/hg19mini.fasta", "-O", "o.pileup", "--bam-partition-size", "2000")
c("R5.B1.sharded-dup", "PrintReadsSpark", "-I", I + "/dup.bam", "-O", "shards", "--sharded-output", "true", "--bam-partition-size", "2000")
c("R5.B1.ungrouped", "MarkDuplicatesSpark", "-I", PS, "-O", "o.bam", "--treat-unsorted-as-querygroup-ordered", "true", *SMALL)
for shuffle in ([], ["--shuffle"]):
    for n in "12":
        c(f"R5.B1.strict{''.join(shuffle)}.{n}", "HaplotypeCallerSpark", *BAM, "-L", "20:10000000-10100000", "-O", "o.g.vcf", "-ERC", "GVCF", "--strict", *shuffle,
          "--bam-partition-size", "1000000", sides="gp" if n == "1" else "g")

# Sixth pass (R6): the default mode over several partitions, and the other tools that dedupe or call there
for name, out, *more in (("vcf", "o.vcf"), ("gvcf", "o.g.vcf", "-ERC", "GVCF")):
    for n in "12":
        c(f"R6.B1.default.{name}.{n}", "HaplotypeCallerSpark", *BAM, "-L", "20:10000000-10100000", "-O", out, *more,
          "--bam-partition-size", "1000000", sides="gp" if n == "1" else "g")
c("R6.B1.markdup", "MarkDuplicatesSpark", "-I", BAM[BAM.index("-I") + 1], "-O", "o.bam", "-M", "m.txt", "--bam-partition-size", "4000000")

# Seventh pass (R7), B2: GroundTruthScorer over a features file edited after it was indexed
GT = L + "/groundTruth"
EDITS = ("ok", "up", "down", "swap", "allup", "alldown", "head")
for e in EDITS:
    c("R7.B2.scorer." + e, "GroundTruthScorer", "-R", L + "/Homo_sapiens_assembly38.fasta.gz", "-I", GT + "/gt_scorer_input.bam",
      "--output-csv", "o.csv", "--intervals", "chr9:71000-74000", "--likelihood-calculation-engine", "FlowBased", "--features-file", f"{I}/sc.{e}.vcf")
c("R7.B2.scorer.none", "GroundTruthScorer", "-R", L + "/Homo_sapiens_assembly38.fasta.gz", "-I", GT + "/gt_scorer_input.bam",
  "--output-csv", "o.csv", "--intervals", "chr9:71000-74000", "--likelihood-calculation-engine", "FlowBased")


def edited_features():
    """The same bytes indexed by GATK, then edited in place without moving a line's first byte."""
    text = subprocess.run(["tabix", "-h", GT + "/dbsnp.chr9.vcf.gz", "chr9:1-99999"], capture_output=True, text=True, check=True).stdout
    for e in EDITS:
        path = f"{I}/sc.{e}.vcf"
        open(path, "w").write(text)
        print("index", path, start("g", "pinned", ["IndexFeatureFile", "-I", path], B + "/index", f"sc.{e}.log"), flush=True)
        lines = text.splitlines(True)
        pos = lambda n: int(lines[n].split("\t")[1])
        move = lambda n, to: "\t".join([lines[n].split("\t")[0], str(to)] + lines[n].split("\t")[2:])
        records = [n for n, l in enumerate(lines) if l[0] != "#"]
        near = [n for n in records if 71000 <= pos(n) <= 74000]
        far = [n for n in records if 76000 <= pos(n)]
        note = ""
        if e == "up":
            n = near[0]; note = f"{pos(n)} to 99000"; lines[n] = move(n, 99000)
        elif e == "down":
            n = far[0]; note = f"{pos(n)} to 72500"; lines[n] = move(n, 72500)
        elif e == "swap":
            n, m = next((n, m) for n in near for m in far if len(lines[n]) == len(lines[m]))
            note = f"{pos(n)} and {pos(m)}"; lines[n], lines[m] = lines[m], lines[n]
        elif e == "allup":
            for i, n in enumerate(near):
                lines[n] = move(n, 99000 + i)
        elif e == "alldown":
            for i, n in enumerate(far[:290]):
                lines[n] = move(n, 71001 + 10 * i)
        elif e == "head":
            # the record before the first near one: a scan that stops past the interval stops here
            n = near[0] - 1; note = f"{pos(n)} to 98000"; lines[n] = move(n, 98000)
        assert len("".join(lines)) == len(text)
        open(path, "r+").write("".join(lines))
        print("edit", e, note, len(records), "records", len(near), "near", flush=True)


ASIDE = re.compile(rb"##(GATKCommandLine|source)|# |@PG|#.*(Started|Date)")


def text(path):
    data = open(path, "rb").read()
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(data)
        except Exception:
            pass
    if b"\0" not in data[:4096]:
        data = b"\n".join(l for l in data.split(b"\n") if not ASIDE.match(l))
    return data


def files(directory):
    found = {}
    for root, _, names in os.walk(directory):
        for name in names:
            path = os.path.join(root, name)
            short = os.path.relpath(path, directory)
            if short.startswith(("IN/", "tmp/")) or short in ("LOG", "PREP", "THEN", "in.bcf", "rel.vcf", "f.js"):
                continue
            data = text(path)
            found[short] = [len(data), hashlib.md5(data).hexdigest()[:10]]
    return found


def first(log):
    for line in log.split("\n"):
        m = re.search(r"(A USER ERROR has occurred: .*|gatk_rs::\w+: .*|^(?:Exception in thread \"main\" )?[a-z][\w.]*\.[\w.$]*(?:Exception|Error)\b.*)", line)
        if m:
            return m[1][:400]
    return ""


def start(side, image, args, d, log):
    args = [x.replace("IN/", d + "/IN/", 1) if x.startswith("IN/") else x for x in args]
    if args[0].endswith("Spark") and side == "g":
        args += ["--spark-master", "local[2]"]
    args += ["--TMP_DIR" if args[0] in ("FilterVcf", "VcfFormatConverter") else "--tmp-dir", "/tmp" if args[0] == "NVScoreVariants" else d + "/tmp"]
    if side == "g":
        tag, gatk = IMAGES[image]
        root = os.path.commonpath([SRC, B])
        shell = shlex.join([*gatk, "--java-options", "-Xmx5g", *args])
        cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "-e", "SPARK_LOCAL_IP=127.0.0.1", "-v", f"{root}:{root}", "-w", d,
               "--entrypoint", "bash", tag, "-lc" if image == "broad" else "-c", shell]
    else:
        cmd = [PORT, *args]
    with open(f"{d}/{log}", "w") as out:
        try:
            return subprocess.run(cmd, cwd=d, stdout=out, stderr=subprocess.STDOUT, timeout=900).returncode
        except subprocess.TimeoutExpired:
            return "timeout"


def one(case):
    res = dict(id=case["id"], args=case["args"], image=case["image"])
    for side in case["sides"]:
        d = f"{B}/out/{case['id']}/{side}"
        os.makedirs(d + "/tmp")
        go = lambda args, log: start(side, case["image"], args, d, log)
        prep = case["prep"]
        if prep == "in":
            shutil.copytree(I, d + "/IN", ignore=lambda p, n: [f for f in n if not f.startswith("g.") or (case["args"][0] == "IndexFeatureFile" and f.endswith(".idx"))])
        elif prep == "js":
            open(d + "/f.js", "w").write("variant.getStart() > 200")
        elif prep == "rel":
            shutil.copy(I + "/rel.vcf", d)
        elif prep:
            args, relaid = prep if isinstance(prep, tuple) else (prep, None)
            res.setdefault("prep", {})[side] = go(args, "PREP")
            if side == "g":
                subprocess.run(["sudo", "chown", "-R", str(os.getuid()), d])
            if relaid and os.path.exists(f"{d}/ws/{relaid}"):
                laid = json.load(open(f"{d}/ws/{relaid}"))
                open(f"{d}/ws/{relaid}", "w").write(json.dumps(laid, separators=(",", ":")))
        t = time.time()
        rc = go(case["args"], "LOG")
        seconds = round(time.time() - t, 1)
        then = go(case["then"], "THEN") if case["then"] else None
        if side == "g":
            subprocess.run(["sudo", "chown", "-R", str(os.getuid()), d])
        shutil.rmtree(d + "/tmp", ignore_errors=True)
        log = open(d + "/LOG", errors="replace").read()
        res[side] = dict(rc=rc, s=seconds, then=then, msg=first(log), kernel=re.findall(r"(?:Using|Falling)[^\n]*(?:PDPairHMM|PairHMM)[^\n]*", log), files=files(d))
    return res


def main():
    for name in ("one", "two"):
        path = f"{I}/{name}.map"
        rows = [l.split("\t") for l in open(path).read().splitlines()]
        open(path, "w").write("".join(f"{s}\t{I}/{os.path.basename(p)}\n" for s, p in rows))
    s1 = gzip.open(I + "/s1.g.vcf.gz", "rt").read().replace("##FORMAT=<ID=GT", '##INFO=<ID=DP,Number=1,Type=Integer,Description="d">\n##FORMAT=<ID=GT', 1)
    for k, body in (("dpdecl", s1), ("dpgiven", s1.replace("\t50\t.\t.\t", "\t50\t.\tDP=19\t"))):
        open(f"{I}/{k}.g.vcf", "w").write(body)
        subprocess.run(["bgzip", "-f", f"{I}/{k}.g.vcf"], check=True)
        subprocess.run(["tabix", "-p", "vcf", f"{I}/{k}.g.vcf.gz"], check=True)
    open(I + "/none.vcf", "w").write("##fileformat=VCFv4.2\n##contig=<ID=20,length=63025520>\n##contig=<ID=21,length=48129895>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n20\t100000\t.\tA\tC\t.\t.\t.\n")
    os.makedirs(B + "/index/tmp")
    for f in sorted(os.listdir(I)):
        if f.startswith("g.") and not f.endswith(".idx") or f in ("noalt.vcf", "in.vcf", "none.vcf"):
            print("index", f, start("g", "pinned", ["IndexFeatureFile", "-I", f"{I}/{f}"], B + "/index", f + ".log"), flush=True)
    done, only = {}, re.compile(os.environ.get("ONLY", ""))
    if only.match("R7.B2.scorer.ok"):
        edited_features()
    for case in C:
        if not only.match(case["id"]):
            continue
        r = done[case["id"]] = one(case)
        json.dump(done, open(B + "/res.json", "w"), indent=1)
        g, p = r.get("g"), r.get("p")
        line = f"== {case['id']} [{case['image']}]"
        if g and p:
            a, b = g["files"], p["files"]
            line += f" same {sum(b.get(f) == v for f, v in a.items())}/{len(a)}; differ {[f for f in a if a[f] != b.get(f)][:8]} extra {[f for f in b if f not in a][:5]}"
        print(line)
        if ".cross." in case["id"]:
            for reader, other in ("gp", "pg"):
                d = f"{B}/out/{case['id']}/{reader}-reads-{other}"
                shutil.copytree(f"{B}/out/{case['id']}/{other}/ws", d + "/ws")
                os.makedirs(d + "/tmp")
                rc = start(reader, "pinned", read, d, "LOG")
                body = [l for l in open(d + "/read.vcf") if not ASIDE.match(l.encode())] if rc == 0 else None
                own = f"{B}/out/{case['id']}/{reader}/read.vcf"
                print(f"   {reader} reads {other}'s workspace rc={rc}; as it reads its own: {body == [l for l in open(own) if not ASIDE.match(l.encode())]}")
        for side, name in ((g, "GATK"), (p, "port")):
            if side:
                print(f"   {name} rc={side['rc']} then={side['then']} {side['s']}s {side['kernel']} {side['msg'][:300]}", flush=True)


main()
