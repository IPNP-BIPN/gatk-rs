/*
 * What GATK does with reads and reads files at the edges of the formats, taken from the reference:
 * damaged CRAMs, SAM text htsjdk reads leniently, original qualities of the wrong length, reads out
 * of order.
 *
 * The inputs and the cases are the files of `read_inputs` beside this program, which the port's
 * test reads too: `cases.txt` holds one command line a case. A new case is a new line there and
 * nothing else.
 *
 * Output:
 *
 *     cwd\t<the directory the cases ran from>
 *     argv\t<case>\t<argument>\t<argument>...
 *     error\t<case>\t<the exception class>:<its message>
 *     kind\t<case>\t<commandline, user or other>
 *     line\t<case>\t<a text file the run left>\t<a line of it>
 *
 * A text file's header lines are left out where they name the run (`@PG`, `##`), and so is what a
 * refused run left. The name of a SAM's columns is not checked: they are the record's text.
 *
 * Usage: ReadInputsDump
 */

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

public class ReadInputsDump {

    static final Path INPUTS = Paths.get("inputs");
    static final Path OUT = Paths.get("read-inputs");
    static final Path SOURCE = Paths.get("/harness/read_inputs");

    public static void main(final String[] args) throws Exception {
        System.out.println("# ReadInputsDump: reads and reads files at the edges of the formats");
        System.out.printf("cwd\t%s%n", Paths.get("").toAbsolutePath());
        Files.createDirectories(INPUTS);
        try (final var files = Files.list(SOURCE)) {
            // In name order, so an index is never older than its file.
            for (final Path file : files.sorted().toList()) {
                Files.copy(file, INPUTS.resolve(file.getFileName()));
            }
        }
        for (final String line : Files.readAllLines(SOURCE.resolve("cases.txt"))) {
            if (!line.startsWith("#") && !line.isBlank()) {
                final String[] parts = line.split("\\|", 2);
                run(parts[0], parts[1].split(" "));
            }
        }
    }

    static void run(final String name, final String... command) throws Exception {
        final Path dir = OUT.resolve(name);
        Files.createDirectories(dir);
        final List<String> argv = new ArrayList<>();
        for (final String argument : command) {
            argv.add(argument.replace("{out}", dir.toString()));
        }
        System.out.printf("argv\t%s\t%s%n", name, String.join("\t", argv));

        // The tool's own logging carries a clock; what is measured is the files and the refusal.
        final PrintStream original = System.out;
        final ByteArrayOutputStream printed = new ByteArrayOutputStream();
        try {
            System.setOut(new PrintStream(printed, true, StandardCharsets.UTF_8));
            final Object answer =
                    new org.broadinstitute.hellbender.Main().instanceMain(argv.toArray(new String[0]));
            System.setOut(original);
            System.out.printf("answer\t%s\t%s%n", name, answer);
        } catch (final Throwable e) {
            System.setOut(original);
            System.out.printf("error\t%s\t%s%n", name,
                    PortLimitationDump.escape(e.getClass().getName() + ":" + e.getMessage()));
            // Which handler `mainEntry` gives it to, which decides the status and the banner.
            System.out.printf("kind\t%s\t%s%n", name,
                    e instanceof org.broadinstitute.barclay.argparser.CommandLineException ? "commandline"
                            : e instanceof org.broadinstitute.hellbender.exceptions.UserException ? "user"
                            : "other");
            return;
        } finally {
            System.setOut(original);
        }
        try (final var files = Files.list(dir)) {
            for (final Path file : files.sorted().toList()) {
                final String relative = file.getFileName().toString();
                if (!relative.matches(".*\\.(sam|table|txt|csv)")) {
                    continue;
                }
                for (final String line : Files.readString(file, StandardCharsets.ISO_8859_1).split("\n", -1)) {
                    if (!line.startsWith("@PG") && !line.startsWith("##")) {
                        System.out.printf("line\t%s\t%s\t%s%n", name, relative, PortLimitationDump.escape(line));
                    }
                }
            }
        }
    }
}
