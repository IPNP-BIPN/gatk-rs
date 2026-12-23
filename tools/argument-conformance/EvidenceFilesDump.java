/*
 * What GATK's structural-variant evidence tools read and write, taken from the reference: the text
 * and the binary (.bci) form of each kind of evidence, -L, dictionaries, sample names, malformed and
 * misnamed files, and what CollectSVEvidence makes of reads, sites and intervals out of the ordinary.
 *
 * The inputs and the cases are the files of `evidence_files` beside this program, which the port's test
 * reads too: `cases.txt` holds one command line a case, on tabs. A new case is a new line there.
 *
 * Output:
 *
 *     cwd\t<the directory the cases ran from>
 *     argv\t<case>\t<argument>\t<argument>...
 *     error\t<case>\t<the exception class>:<its message>
 *     kind\t<case>\t<user or other>
 *     printed\t<case>\t<what the tool wrote to the standard output>
 *     text\t<case>\t<a text file the case wrote or changed>\t<its content>
 *     bytes\t<case>\t<any other file the case wrote or changed>\t<its content, in hexadecimal>
 *
 * A case that is refused has its files too: what it leaves is part of its answer. The cases share
 * one `out`, and all run with the JDK's deflater, so that the compressed bytes can be compared.
 *
 * Usage: EvidenceFilesDump
 */

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

public class EvidenceFilesDump {

    static final Path SOURCE = Paths.get(System.getProperty("evidence.files", "/harness/evidence_files"));
    static final Path OUT = Paths.get("out");

    public static void main(final String[] args) throws Exception {
        System.out.println("# EvidenceFilesDump: the evidence tools over text and binary files");
        System.out.printf("cwd\t%s%n", Paths.get("").toAbsolutePath());
        try (final var files = Files.walk(SOURCE)) {
            // In name order, so an index is never older than its file.
            for (final Path file : files.sorted().toList()) {
                final Path copy = Paths.get(SOURCE.relativize(file).toString());
                if (Files.isDirectory(file)) {
                    Files.createDirectories(copy);
                } else {
                    Files.copy(file, copy);
                }
            }
        }
        Files.createDirectories(OUT);
        Map<String, byte[]> before = written();
        for (final String line : Files.readAllLines(SOURCE.resolve("cases.txt"))) {
            if (line.startsWith("#") || line.isBlank()) {
                continue;
            }
            final String[] parts = line.split("\t");
            final List<String> argv = new ArrayList<>(Arrays.asList(parts).subList(1, parts.length));
            argv.addAll(List.of("--use-jdk-deflater", "true"));
            System.out.printf("argv\t%s\t%s%n", parts[0], String.join("\t", argv));
            run(parts[0], argv);
            final Map<String, byte[]> after = written();
            for (final Map.Entry<String, byte[]> file : after.entrySet()) {
                if (!Arrays.equals(before.get(file.getKey()), file.getValue())) {
                    final boolean text = file.getKey().matches(".*\\.(txt|ds|tsv)");
                    System.out.printf("%s\t%s\t%s\t%s%n", text ? "text" : "bytes", parts[0], file.getKey(),
                            text ? PortLimitationDump.escape(new String(file.getValue(), StandardCharsets.UTF_8))
                                    : HexFormat.of().formatHex(file.getValue()));
                }
            }
            before = after;
        }
    }

    static void run(final String name, final List<String> argv) throws Exception {
        final PrintStream original = System.out;
        final ByteArrayOutputStream printed = new ByteArrayOutputStream();
        try {
            System.setOut(new PrintStream(printed, true, StandardCharsets.UTF_8));
            new org.broadinstitute.hellbender.Main().instanceMain(argv.toArray(new String[0]));
        } catch (final Throwable e) {
            System.setOut(original);
            System.out.printf("error\t%s\t%s%n", name,
                    PortLimitationDump.escape(e.getClass().getName() + ":" + e.getMessage()));
            // Which handler `mainEntry` gives it to, which decides the status and the banner.
            System.out.printf("kind\t%s\t%s%n", name,
                    e instanceof org.broadinstitute.hellbender.exceptions.UserException ? "user" : "other");
        } finally {
            System.setOut(original);
        }
        if (printed.size() > 0) {
            System.out.printf("printed\t%s\t%s%n", name,
                    PortLimitationDump.escape(printed.toString(StandardCharsets.UTF_8)));
        }
    }

    /** Every file of `out`, whatever left it. */
    static Map<String, byte[]> written() throws Exception {
        final Map<String, byte[]> files = new TreeMap<>();
        try (final var entries = Files.list(OUT)) {
            for (final Path file : entries.toList()) {
                files.put(file.getFileName().toString(), Files.readAllBytes(file));
            }
        }
        return files;
    }
}
