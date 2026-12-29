/*
 * ArgumentLimitsDump's question put to tools whose inputs are the covering arrays' fixtures: each is
 * one that let through, or ended otherwise on, a value the port once answered in its own way.
 *
 * The lines are ArgumentLimitsDump's, {F} being the fixtures' folder.
 *
 * Usage: FixtureLimitsDump [tools [arguments]]
 */
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Stream;

public class FixtureLimitsDump {

    static final Path FIXTURES = Path.of("/work/fixtures");
    static final Path IN = ArgumentLimitsDump.DIR.resolve("in");
    static final String REF = " -R {F}/mutect_ref.fasta";
    static final String SPARK = " --spark-master local[1] --conf spark.ui.enabled=false";

    /** What a file the lines read starts with. */
    static final List<String> READ = List.of("dragstr.ba", "dragstr_str.zip", "mutect_ref.", "pathseq_filter.bam",
            "insert_pairs.ba", "reads.ba", "reads.vcf", "requal.ba", "reference.", "sv_cluster_input.vcf", "sv_ploidy.tsv",
            "sv_reference.", "sv_grp_", "jgcs.ped", "jgcs_male1.vcf", "jgcs_ref.", "sv_evidence.ba", "f1r2_tn.tar.gz", "gt.ba",
            "gt_maternal.", "gt_paternal.", "gtrb/", "vr_calls.vcf", "vr_known.vcf", "vr_train.vcf", "hbvr_alleles.vcf",
            "hbvr_haps.ba", "hbvr_reads.ba", "va.ba", "va.vcf", "va_ref.", "split.cram");

    static void tool(final String name, final String line) {
        ArgumentLimitsDump.TOOLS.put(name, name.split("-")[0] + " " + line);
    }

    public static void main(final String[] args) throws Exception {
        ReferenceFilesDump.remove(ArgumentLimitsDump.DIR);
        Files.createDirectories(IN);
        try (final Stream<Path> files = Files.walk(FIXTURES)) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                final String name = FIXTURES.relativize(file).toString();
                if (READ.stream().anyMatch(name::startsWith) && !name.endsWith(".img")) {
                    Files.createDirectories(IN.resolve(name).getParent());
                    Files.copy(file, IN.resolve(name));
                }
            }
        }

        ArgumentLimitsDump.TOOLS.clear();
        // With one shard to write, one that never fills ends the run; with more, GATK never ends.
        tool("SplitCRAM", "-I {F}/split.cram -O {O}-%04d.cram --shard-max-output-count 1");
        tool("GatherVcfsCloud", "-I {F}/reads.vcf -O {O}.vcf --create-output-variant-index false");
        final String dragstr = REF + " -I {F}/dragstr.bam --str-table-path {F}/dragstr_str.zip -O {O}.txt"
                + " --force-estimation true --disable-read-filter WellformedReadFilter";
        tool("CalibrateDragstrModel", dragstr.trim());
        tool("CalibrateDragstrModel-parallel", dragstr.trim() + " --threads 2");
        tool("PathSeqFilterSpark", "-I {F}/pathseq_filter.bam --paired-output {O}.paired.bam --unpaired-output"
                + " {O}.unpaired.bam --is-host-aligned false" + SPARK);
        tool("CollectInsertSizeMetricsSpark", "-I {F}/insert_pairs.bam -O {O}.txt --histogram-plot-file {O}.pdf" + SPARK);
        tool("CompareBaseQualities", "{F}/reads.bam {F}/requal.bam -O {O}.txt");
        final String cluster = "-R {F}/sv_reference.fasta -V {F}/sv_cluster_input.vcf --ploidy-table {F}/sv_ploidy.tsv -O {O}.vcf"
                + " --lenient true";
        tool("SVCluster", cluster);
        tool("GroupedSVCluster", cluster + " --clustering-config {F}/sv_grp_clustering.tsv --stratify-config"
                + " {F}/sv_grp_strata.tsv --track-intervals {F}/sv_grp_track.bed --track-name TR");
        tool("JointGermlineCNVSegmentation", "-R {F}/jgcs_ref.fasta -V {F}/jgcs_male1.vcf --pedigree {F}/jgcs.ped -O {O}.vcf");
        tool("ExtractSVEvidenceSpark", "-I {F}/sv_evidence.bam -O {O} --aligner-index-image image.img"
                + " --kmers-to-ignore kmers.txt" + SPARK);
        tool("LearnReadOrientationModel", "-I {F}/f1r2_tn.tar.gz -O {O}.tar.gz");
        tool("GroundTruthReadsBuilder", "-I {F}/gt.bam" + REF + " --maternal-ref {F}/gt_maternal.fasta --paternal-ref"
                + " {F}/gt_paternal.fasta --ancestral-translators-base-path {F}/gtrb/ --output-csv {O}.csv"
                + " --likelihood-calculation-engine FlowBased");
        tool("GroundTruthScorer", "-I {F}/gt.bam" + REF + " --output-csv {O}.csv --likelihood-calculation-engine FlowBased");
        tool("VariantRecalibrator", "-V {F}/vr_calls.vcf --resource:train,known=false,training=true,truth=true,prior=15.0"
                + " {F}/vr_train.vcf --resource:known,known=true,training=false,truth=false,prior=2.0 {F}/vr_known.vcf"
                + " -an QD -an MQ -an FS -an SOR -mode SNP -O {O}.recal --tranches-file {O}.tranches");
        tool("HaplotypeBasedVariantRecaller", "--alleles-file-vcf {F}/hbvr_alleles.vcf --haplotypes-file-bam {F}/hbvr_haps.bam"
                + " -I {F}/hbvr_reads.bam" + REF + " --matrix-file-csv {O}.csv --pair-hmm-implementation LOGLESS_CACHING");
        tool("HaplotypeCaller-flow", "-I {F}/gt.bam" + REF + " -O {O}.vcf --likelihood-calculation-engine FlowBased");
        tool("VariantAnnotator", "-R {F}/va_ref.fasta -I {F}/va.bam -V {F}/va.vcf -A Coverage -O {O}.vcf");
        ArgumentLimitsDump.files();
        ArgumentLimitsDump.runs(args);
    }
}
