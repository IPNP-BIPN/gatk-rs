/*
 * Every read filter --read-filter accepts, with its arguments, through a tool's command line.
 *
 * The filters themselves are measured elsewhere (ReadFilterDump), instance by instance. This
 * dump measures what reaches them from the command line: the filter names the descriptor
 * discovers, each argument a filter declares and the default it starts with. For every filter it
 * runs CountReads once with only the arguments the filter requires, then once more for each
 * optional argument given alone, over ReadFilterDump's corpus. A tool that refused a filter
 * GATK runs, or a default that differs, shows up as a count that differs.
 *
 * The corpus leaves out every record a filter throws on, which ReadFilterDump already measures:
 * the three whose tags are not numbers, and the flow reads the flow-based filters index past.
 * With them, every run of those filters is the same exception and says nothing about the
 * arguments. It also leaves out the records a BAM cannot encode (a base that
 * is not one), which the reader would never hand a tool anyway.
 *
 * Output:
 *
 *     tool\t<every GATKTool whose command line takes --read-filter>
 *     bam\t<the corpus BAM, base64; written at level 0, so its bytes do not depend on the deflater>
 *     argument\t<filter>\t<full name>\t<type>\t<optional|required>\t<default>
 *     case\t<filter>\t<arguments after -I, tab-separated>\t<count | ERROR <class>: <message>>
 *
 * Usage: ReadFilterArgumentsDump
 */

import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor;
import org.broadinstitute.hellbender.engine.GATKTool;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.tools.CountReads;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;

import java.io.ByteArrayOutputStream;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

public class ReadFilterArgumentsDump {

    /** A value for an argument, chosen to separate records of the corpus where it can. */
    static final Map<String, String> VALUES = Map.ofEntries(
            Map.entry("library", "lib1"),
            Map.entry("sample", "sample1"),
            Map.entry("platform-filter-name", "ILLUMINA"),
            Map.entry("black-listed-lanes", "unit-rg1"),
            Map.entry("read-group-black-list", "RG:rg1"),
            Map.entry("keep-read-group", "rg1"),
            Map.entry("read-name", "plain_mapped"),
            Map.entry("read-filter-tag", "TV"),
            Map.entry("read-filter-tag-comp", "1"),
            Map.entry("read-filter-tag-op", "GREATER"),
            Map.entry("read-filter-expression", "TV > 1"),
            Map.entry("keep-intervals", "chr1:1-1000"),
            Map.entry("max-read-length", "9"),
            Map.entry("min-read-length", "5"),
            Map.entry("keep-reverse-strand-only", "true"),
            Map.entry("minimum-mapping-quality", "30"),
            Map.entry("maximum-mapping-quality", "59"),
            Map.entry("max-fragment-length", "150"),
            Map.entry("min-fragment-length", "50"),
            Map.entry("mate-too-distant-length", "150"),
            Map.entry("filter-too-short", "9"),
            Map.entry("max-soft-clipped-ratio", "0.1"),
            Map.entry("max-soft-clipped-leading-trailing-ratio", "0.1"),
            Map.entry("ambig-filter-bases", "1"),
            Map.entry("ambig-filter-frac", "0.01"),
            Map.entry("max-clipped-bases", "5"),
            Map.entry("read-filter-max-hmer", "3"));

    /** The filters that index into a flow read's tags, and throw on the corpus' broken ones. */
    static final Set<String> FLOW = Set.of("FlowBasedTPAttributeSymetricReadFilter",
            "FlowBasedTPAttributeValidReadFilter", "HmerQualitySymetricReadFilter",
            "WellformedFlowBasedReadFilter");

    static final Set<String> THROWING = Set.of(
            "optical_duplicate_not_a_number", "tag_high", "tag_not_a_number");

    /**
     * The tool, built by its no-argument constructor; if that throws, allocated without running it.
     * The two Python example tools build a PythonScriptExecutor in a field initializer, which
     * throws CannotExecuteScript where no `python` is on the PATH, as in the oracle image; whether
     * a tool takes --read-filter does not depend on that field. DefaultReadFiltersDump does the same.
     */
    static GATKTool instance(final Class<?> c) throws Exception {
        try {
            return (GATKTool) c.getDeclaredConstructor().newInstance();
        } catch (final java.lang.reflect.InvocationTargetException e) {
            final Field f = Class.forName("sun.misc.Unsafe").getDeclaredField("theUnsafe");
            f.setAccessible(true);
            final Object unsafe = f.get(null);
            return (GATKTool) unsafe.getClass().getMethod("allocateInstance", Class.class).invoke(unsafe, c);
        }
    }

    public static void main(final String[] args) throws Exception {
        final Path dir = Path.of("read-filter-arguments-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);
        System.out.println("# ReadFilterArgumentsDump: every --read-filter through CountReads");

        final ClassFinder finder = new ClassFinder();
        finder.find("org.broadinstitute.hellbender", GATKTool.class);
        final Set<String> tools = new TreeSet<>();
        for (final Class<?> c : finder.getClasses()) {
            if (Modifier.isAbstract(c.getModifiers()) || c.isInterface() || c.isAnonymousClass()
                    || c.getAnnotation(CommandLineProgramProperties.class) == null) {
                continue;
            }
            try {
                final GATKTool tool = instance(c);
                if (tool.getPluginDescriptors().stream()
                        .anyMatch(d -> d instanceof GATKReadFilterPluginDescriptor)) {
                    tools.add(c.getSimpleName());
                }
            } catch (final Exception e) {
                // A tool that cannot be built without arguments has no command line to ask.
            }
        }
        tools.forEach(tool -> System.out.printf("tool\t%s%n", tool));

        final SAMFileHeader header = ReadFilterDump.header();
        final Path bam = dir.resolve("corpus.bam");
        try (SAMFileWriter writer = new SAMFileWriterFactory().setCompressionLevel(0).makeBAMWriter(header, true, bam)) {
            for (final SAMRecord record : ReadFilterDump.corpus(header)) {
                if (!THROWING.contains(record.getReadName()) && encodes(header, record)
                        && !throwsOnAnyFilter(header, record)) {
                    writer.addAlignment(record);
                }
            }
        }
        System.out.printf("bam\t%s%n", Base64.getEncoder().encodeToString(Files.readAllBytes(bam)));

        final CountReads tool = new CountReads();
        final CommandLineArgumentParser parser = new CommandLineArgumentParser(
                tool, tool.getPluginDescriptors(), Collections.emptySet());
        final GATKReadFilterPluginDescriptor descriptor =
                parser.getPluginDescriptor(GATKReadFilterPluginDescriptor.class);
        for (final String name : new TreeSet<>(descriptor.getAllowedValuesForDescriptorHelp("read-filter"))) {
            final Class<?> filterClass = descriptor.getClassForPluginHelp(name);
            final Object instance = filterClass.getDeclaredConstructor().newInstance();
            final List<String> required = new ArrayList<>();
            final List<String> optional = new ArrayList<>();
            for (Class<?> c = filterClass; c != null && c != Object.class; c = c.getSuperclass()) {
                for (final Field field : c.getDeclaredFields()) {
                    final Argument argument = field.getAnnotation(Argument.class);
                    if (argument == null) {
                        continue;
                    }
                    field.setAccessible(true);
                    final Object value = field.get(instance);
                    System.out.printf("argument\t%s\t%s\t%s\t%s\t%s%n", name, argument.fullName(),
                            field.getType().getSimpleName(), argument.optional() ? "optional" : "required",
                            value instanceof Collection<?> && ((Collection<?>) value).isEmpty() ? "[]" : value);
                    (argument.optional() ? optional : required).add(argument.fullName());
                    if (!VALUES.containsKey(argument.fullName()) && !isBoolean(field)) {
                        System.out.printf("# no value chosen for %s %s%n", name, argument.fullName());
                    }
                }
            }
            final List<String> base = new ArrayList<>(List.of("--read-filter", name));
            for (final String argument : required) {
                base.addAll(List.of("--" + argument, value(argument)));
            }
            run(bam, name, base);
            for (final String argument : optional) {
                final List<String> one = new ArrayList<>(base);
                one.addAll(List.of("--" + argument, value(argument)));
                run(bam, name, one);
            }
        }
    }

    /** Whether a flow-based filter throws on the record. */
    static boolean throwsOnAnyFilter(final SAMFileHeader header, final SAMRecord record) {
        final CountReads tool = new CountReads();
        final GATKReadFilterPluginDescriptor descriptor = new CommandLineArgumentParser(
                tool, tool.getPluginDescriptors(), Collections.emptySet())
                .getPluginDescriptor(GATKReadFilterPluginDescriptor.class);
        for (final String name : descriptor.getAllowedValuesForDescriptorHelp("read-filter")) {
            // Only the filters that run with no argument at all: an unset required argument
            // throws on every record, which is the argument's doing and not the record's.
            if (!FLOW.contains(name)) {
                continue;
            }
            try {
                final ReadFilter filter = (ReadFilter) descriptor.getClassForPluginHelp(name)
                        .getDeclaredConstructor().newInstance();
                filter.setHeader(header);
                filter.test(new SAMRecordToGATKReadAdapter(record));
            } catch (final ReflectiveOperationException e) {
                throw new IllegalStateException(e);
            } catch (final RuntimeException e) {
                return true;
            }
        }
        return false;
    }

    static boolean encodes(final SAMFileHeader header, final SAMRecord record) {
        final BAMRecordCodec codec = new BAMRecordCodec(header);
        codec.setOutputStream(new ByteArrayOutputStream());
        try {
            codec.encode(record);
            return true;
        } catch (final RuntimeException e) {
            return false;
        }
    }

    static boolean isBoolean(final Field field) {
        return field.getType() == boolean.class || field.getType() == Boolean.class;
    }

    static String value(final String argument) {
        return VALUES.getOrDefault(argument, "true");
    }

    static void run(final Path bam, final String name, final List<String> filterArgs) {
        final List<String> argv = new ArrayList<>(List.of("-I", bam.toString()));
        argv.addAll(filterArgs);
        String answer;
        try {
            answer = String.valueOf(new CountReads().instanceMain(argv.toArray(new String[0])));
        } catch (final Exception | AssertionError e) {
            Throwable cause = e;
            while (cause.getCause() != null) {
                cause = cause.getCause();
            }
            answer = "ERROR " + cause.getClass().getName() + ": "
                    + String.valueOf(cause.getMessage()).replace(bam.getParent().toString(), "<dir>")
                            .replace("\n", " ");
        }
        System.out.printf("case\t%s\t%s\t%s%n", name, String.join("\t", filterArgs), answer);
    }
}
