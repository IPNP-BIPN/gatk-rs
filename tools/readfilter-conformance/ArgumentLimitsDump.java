/*
 * What each tool answers when one of its numeric arguments is at the edge of what it takes, or past
 * it, which Barclay lets through wherever the argument declares no bound: the refusal then comes
 * from wherever the value is first used, or there is none.
 *
 * Lines:
 *   file   <name>=<base64>
 *   tool   <case>\t<the command line, {R} {B} {V} {L} {P} {O} as in ReferenceFilesDump, {D} the deep BAM's folder>
 *   run    <case> <argument> <value>\t<ok and a digest of what was written, or the exception>
 */
import java.lang.reflect.Field;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.stream.Stream;

import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.NamedArgumentDefinition;
import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.cmdline.CommandLineProgram;
import org.broadinstitute.hellbender.engine.filters.MappingQualityReadFilter;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.tools.copynumber.CollectAllelicCounts;
import org.broadinstitute.hellbender.utils.Utils;

public class ArgumentLimitsDump {

    static final Path DIR = Path.of("argument-limits-dump").toAbsolutePath();
    static final String DEEP = " -R {D}/ref.fasta -I {D}/reads.bam -L chr1:1-2200 -O {O}.vcf";
    static final Map<String, String> TOOLS = new LinkedHashMap<>();

    static {
        for (final Map.Entry<String, String> tool : ReferenceFilesDump.TOOLS.entrySet()) {
            if (!Set.of("HaplotypeCaller", "Mutect2").contains(tool.getKey())) {
                TOOLS.put(tool.getKey(), tool.getKey() + " " + tool.getValue());
            }
        }
        // It goes on past the first place where the pileup differs.
        TOOLS.merge("CheckPileup", " --continue-after-error true", String::concat);
        TOOLS.put("HaplotypeCaller", "HaplotypeCaller" + DEEP);
        TOOLS.put("HaplotypeCaller-gvcf", "HaplotypeCaller" + DEEP + " -ERC GVCF");
        TOOLS.put("HaplotypeCaller-haploid", "HaplotypeCaller" + DEEP + " -ERC GVCF --sample-ploidy 1");
        TOOLS.put("HaplotypeCaller-pileup", "HaplotypeCaller" + DEEP + " --pileup-detection true --use-pdhmm true");
        TOOLS.put("Mutect2", "Mutect2" + DEEP);
    }

    public static void main(final String[] args) throws Exception {
        ReferenceFilesDump.empty();
        Files.createDirectories(ReferenceFilesDump.DIR.resolve("in"));
        ReferenceFilesDump.remove(DIR);
        Files.createDirectories(DIR.resolve("in/deep"));
        ReferenceFilesDump.limits();
        ReferenceFilesDump.remove(SparkCallerPartitionsDump.DIR);
        Files.createDirectories(SparkCallerPartitionsDump.DIR.resolve("in"));
        SparkCallerPartitionsDump.fixture();
        copy(ReferenceFilesDump.DIR.resolve("in"), DIR.resolve("in"));
        copy(SparkCallerPartitionsDump.DIR.resolve("in"), DIR.resolve("in/deep"));
        Files.delete(DIR.resolve("in/deep/dense.bam"));
        Files.delete(DIR.resolve("in/deep/dense.bai"));
        // With the count of the bases, that its codec asks for.
        final Path pileup = DIR.resolve("in/pileup.pileup");
        Files.writeString(pileup, Files.readString(pileup).replaceFirst("(\\w) (\\w) I", "$1 1 $2 I"));
        new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", pileup.toString()});
        files();
        runs(args);
    }

    /** What the runs read. */
    static void files() throws Exception {
        try (final Stream<Path> files = Files.walk(DIR.resolve("in"))) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                System.out.println("file " + DIR.resolve("in").relativize(file) + "="
                        + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
            }
        }
    }

    /** Each of TOOLS under each value of each of its numbers. */
    static void runs(final String[] args) throws Exception {
        final ClassFinder finder = new ClassFinder();
        finder.find("org.broadinstitute.hellbender", CommandLineProgram.class);
        final Map<String, Class<?>> classes = new LinkedHashMap<>();
        finder.getConcreteClasses().forEach(one -> classes.put(one.getSimpleName(), one));
        // The tools and the arguments to run, when they are given.
        final String[] only = {args.length > 0 ? args[0] : ".*", args.length > 1 ? args[1] : ".*"};
        for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
            if (!tool.getKey().matches(only[0])) {
                continue;
            }
            System.out.println("tool " + tool.getKey() + "\t" + tool.getValue());
            final String name = tool.getValue().split(" ")[0];
            final CommandLineProgram program = (CommandLineProgram) classes.get(name).getDeclaredConstructor().newInstance();
            final Set<String> numbers = new TreeSet<>();
            final Set<String> reals = new TreeSet<>();
            for (final NamedArgumentDefinition one :
                    ((CommandLineArgumentParser) program.getCommandLineParser()).getNamedArgumentDefinitions()) {
                final Class<?> type = one.getUnderlyingFieldClass();
                final String argument = one.getLongName();
                if (!argument.matches(only[1]) || argument.startsWith("gcs-") || argument.contains("threads") || one.isDeprecated()) {
                    continue;
                }
                if (Set.of(int.class, Integer.class, long.class, Long.class, byte.class, Byte.class,
                        short.class, Short.class).contains(type)) {
                    numbers.add(argument);
                } else if (Set.of(double.class, Double.class, float.class, Float.class).contains(type)) {
                    reals.add(argument);
                }
            }
            for (final String argument : numbers) {
                // A byte a partition is a Spark task a byte: hours.
                for (final String value : List.of("-1", "0", argument.equals("bam-partition-size") ? "1000" : "1")) {
                    run(tool.getKey(), argument, value);
                }
            }
            for (final String argument : reals) {
                for (final String value : List.of("-1.0", "0.0", "1.5", "NaN")) {
                    run(tool.getKey(), argument, value);
                }
            }
        }
    }

    @SuppressWarnings("unchecked")
    static List<ReadFilter> filters() throws Exception {
        final Field field = CollectAllelicCounts.class.getDeclaredField("DEFAULT_ADDITIONAL_READ_FILTERS");
        field.setAccessible(true);
        return (List<ReadFilter>) field.get(null);
    }

    static void copy(final Path from, final Path to) throws Exception {
        try (final Stream<Path> files = Files.walk(from)) {
            for (final Path file : files.sorted().toList()) {
                final Path there = to.resolve(from.relativize(file).toString());
                if (Files.isDirectory(file)) {
                    Files.createDirectories(there);
                } else {
                    Files.copy(file, there);
                }
            }
        }
    }

    static void run(final String label, final String argument, final String value) throws Exception {
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final List<String> line = new ArrayList<>();
        for (final String word : TOOLS.get(label).split(" ")) {
            line.add(word.replace("{R}", DIR.resolve("in/good/ref.fasta").toString())
                    .replace("{B}", DIR.resolve("in/same.bam").toString())
                    .replace("{V}", DIR.resolve("in/same.vcf").toString())
                    .replace("{L}", DIR.resolve("in/list.interval_list").toString())
                    .replace("{P}", DIR.resolve("in/pileup.pileup").toString())
                    .replace("{D}", DIR.resolve("in/deep").toString())
                    .replace("{F}", DIR.resolve("in").toString())
                    .replace("{O}", out.resolve("o").toString()));
        }
        line.addAll(List.of("--" + argument, value));
        final String[] answer = {"endless"};
        // One generator serves the JVM: each run starts as a fresh one does.
        Utils.resetRandomGenerator();
        // So does the filter one tool keeps in a static list, which its arguments are written to.
        for (final ReadFilter filter : filters()) {
            if (filter instanceof MappingQualityReadFilter quality) {
                quality.minMappingQualityScore = 30;
                quality.maxMappingQualityScore = null;
            }
        }
        final Thread work = new Thread(null, () -> {
            try {
                new Main().instanceMain(line.toArray(new String[0]));
                answer[0] = "ok";
            } catch (final ThreadDeath e) {
                throw e;
            } catch (final Throwable e) {
                answer[0] = e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                        String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>")
                                // Of a failed Spark task, neither its host nor its stack.
                                .replaceAll("(?s)\\([0-9a-f]+ (executor driver\\): [^\\n]*).*", "(host $1"));
            }
        }, "main", 1 << 26);
        work.start();
        work.join(120_000);
        if (work.isAlive()) {
            work.stop();
            work.join();
        }
        if (answer[0].equals("ok")) {
            // An index of a file in several blocks holds where each is once deflated.
            if (argument.equals("max-variants-per-shard")) {
                try (final Stream<Path> files = Files.list(out)) {
                    for (final Path file : files.filter(one -> one.toString().endsWith(".tbi")).toList()) {
                        Files.write(file, new byte[0]);
                    }
                }
            }
            ReferenceFilesDump.flatten(out);
            answer[0] = "ok " + ReferenceFilesDump.written(out, DIR);
        }
        System.out.println("run " + label + " " + argument + " " + value + "\t" + answer[0]);
        ReferenceFilesDump.remove(out);
    }
}
