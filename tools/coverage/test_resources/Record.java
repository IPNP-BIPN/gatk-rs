package org.broadinstitute.hellbender;

import com.google.gson.Gson;
import org.testng.IInvokedMethod;
import org.testng.IInvokedMethodListener;
import org.testng.ITestResult;
import org.testng.TestNG;
import org.testng.xml.XmlClass;
import org.testng.xml.XmlInclude;
import org.testng.xml.XmlSuite;
import org.testng.xml.XmlTest;

import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileVisitResult;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.SimpleFileVisitor;
import java.nio.file.StandardCopyOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.MessageDigest;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.Deque;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.ArrayList;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.function.Supplier;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

/**
 * Runs some of GATK's own integration tests and writes down each command they give {@link Main}:
 * its arguments, and what stands under the temporary directory at the paths it names, with the
 * content of the files the test wrote itself. `record.sh` compiles and drives it, for the tests
 * whose sources alone do not say what they run, and `test_resources.py record` reads what it leaves.
 *
 * <pre>java -Djava.io.tmpdir=/work/out ... org.broadinstitute.hellbender.Record DIR Class#method...</pre>
 *
 * DIR receives `tests.jsonl`, one line per test method run, and `files/`, named by their SHA-1.
 */
public final class Record implements IInvokedMethodListener {
    private static final Path TMP = Paths.get(System.getProperty("java.io.tmpdir"));
    private static final Pattern NAMED = Pattern.compile(Pattern.quote(TMP + "/") + "[^\\s,:;=\\[\\]'\"]+");

    private static Path directory;
    private static PrintStream log;
    private static String test;
    private static final Map<String, Integer> rows = new HashMap<>();
    private static final List<Map<String, Object>> steps = new ArrayList<>();
    /** What the test's earlier commands wrote, by path: a later command gets it from them. */
    private static final Map<String, String> made = new HashMap<>();

    public static void main(final String[] args) throws IOException {
        directory = Files.createDirectories(Paths.get(args[0]));
        Files.createDirectories(directory.resolve("files"));
        log = new PrintStream(Files.newOutputStream(directory.resolve("tests.jsonl")), true, StandardCharsets.UTF_8);
        final Map<String, List<XmlInclude>> methods = new LinkedHashMap<>();
        for (final String each : Arrays.asList(args).subList(1, args.length)) {
            final String[] parts = each.split("#");
            methods.computeIfAbsent(parts[0], k -> new ArrayList<>()).add(new XmlInclude(parts[1]));
        }
        final XmlSuite suite = new XmlSuite();
        // A test of its own per class, so that one that cannot start does not stop the others.
        methods.forEach((name, included) -> {
            final XmlTest one = new XmlTest(suite);
            one.setName(name);
            final XmlClass type = new XmlClass(name, false);
            type.setIncludedMethods(included);
            one.setXmlClasses(List.of(type));
        });
        final TestNG testng = new TestNG(false);
        testng.addListener(new Record());
        testng.setXmlSuites(List.of(suite));
        testng.run();
        log.close();
        System.exit(0);
    }

    @Override
    public void beforeInvocation(final IInvokedMethod method, final ITestResult result) {
        if (!method.isTestMethod()) {
            return;
        }
        final String name = result.getTestClass().getRealClass().getSimpleName() + "#" + result.getMethod().getMethodName();
        final int row = rows.merge(name, 1, Integer::sum) - 1;
        steps.clear();
        made.clear();
        test = result.getParameters().length == 0 ? name : name + "[" + row + "]";
    }

    @Override
    public void afterInvocation(final IInvokedMethod method, final ITestResult result) {
        if (!method.isTestMethod()) {
            return;
        }
        final Map<String, Object> line = new LinkedHashMap<>();
        line.put("test", test);
        line.put("passed", result.getStatus() == ITestResult.SUCCESS);
        if (result.getThrowable() != null) {
            line.put("threw", String.valueOf(result.getThrowable()));
        }
        line.put("steps", steps);
        log.println(new Gson().toJson(line));
        test = null;
    }

    /** `Main.instanceMain`, which the copy of `Main` compiled beside this class calls through here. */
    static Object command(final String[] args, final Supplier<Object> tool) {
        if (test == null) {
            return tool.get();
        }
        final Map<String, Object> step = new LinkedHashMap<>();
        step.put("args", args);
        step.put("files", standing(args));
        steps.add(step);
        final Map<String, String> before = signatures();
        try {
            return tool.get();
        } catch (final Throwable thrown) {
            step.put("threw", String.valueOf(thrown));
            throw thrown;
        } finally {
            signatures().forEach((path, signature) -> {
                if (!signature.equals(before.get(path))) {
                    made.put(path, signature);
                }
            });
        }
    }

    /**
     * What stands at each path the command names, itself or inside a text file it names, with what
     * lies under it and beside it under its stem (an index, a dictionary): `dir`, `empty`, `step`
     * for what an earlier command wrote, or the digest its content is kept under.
     */
    private static Map<String, String> standing(final String[] args) {
        final Set<Path> entries = entries();
        final Map<String, String> found = new TreeMap<>();
        final Deque<String> texts = new ArrayDeque<>(Arrays.asList(args));
        while (!texts.isEmpty()) {
            final Matcher named = NAMED.matcher(texts.pop());
            while (named.find()) {
                final String name = named.group().replaceAll("/+$", "");
                final int dot = name.indexOf('.', name.lastIndexOf('/'));
                final String stem = dot < 0 ? name : name.substring(0, dot);
                for (Path up = Paths.get(name).getParent(); up != null && !up.equals(TMP); up = up.getParent()) {
                    if (Files.isDirectory(up)) {
                        found.put(up.toString(), "dir");
                    }
                }
                for (final Path entry : entries) {
                    final String path = entry.toString();
                    if (!found.containsKey(path) && (path.equals(name) || path.startsWith(name + "/") || path.startsWith(stem + "."))) {
                        found.put(path, keep(entry, texts));
                    }
                }
            }
        }
        return found;
    }

    private static String keep(final Path entry, final Deque<String> texts) {
        try {
            if (Files.isDirectory(entry)) {
                return "dir";
            }
            if (Files.size(entry) == 0) {
                return "empty";
            }
            if (signature(entry).equals(made.get(entry.toString()))) {
                return "step";
            }
            final byte[] content = Files.readAllBytes(entry);
            final String text = new String(content, StandardCharsets.ISO_8859_1);
            if (text.indexOf('\0') < 0) {
                texts.push(text);
            }
            final StringBuilder digest = new StringBuilder();
            for (final byte b : MessageDigest.getInstance("SHA-1").digest(content)) {
                digest.append(String.format("%02x", b));
            }
            Files.copy(entry, directory.resolve("files").resolve(digest.toString()), StandardCopyOption.REPLACE_EXISTING);
            return digest.toString();
        } catch (final IOException e) {
            throw new UncheckedIOException(e);
        } catch (final java.security.NoSuchAlgorithmException e) {
            throw new IllegalStateException(e);
        }
    }

    /** Every path under the temporary directory, in order, but for what goes while it is read (Spark's own files). */
    private static Set<Path> entries() {
        final Set<Path> found = new TreeSet<>();
        try {
            Files.walkFileTree(TMP, new SimpleFileVisitor<>() {
                @Override
                public FileVisitResult preVisitDirectory(final Path directory, final BasicFileAttributes attributes) {
                    return visitFile(directory, attributes);
                }

                @Override
                public FileVisitResult visitFile(final Path file, final BasicFileAttributes attributes) {
                    found.add(file);
                    return FileVisitResult.CONTINUE;
                }

                @Override
                public FileVisitResult visitFileFailed(final Path file, final IOException gone) {
                    return FileVisitResult.CONTINUE;
                }

                @Override
                public FileVisitResult postVisitDirectory(final Path directory, final IOException gone) {
                    return FileVisitResult.CONTINUE;
                }
            });
        } catch (final IOException e) {
            throw new UncheckedIOException(e);
        }
        return found;
    }

    private static Map<String, String> signatures() {
        return entries().stream().filter(Files::isRegularFile).collect(Collectors.toMap(Path::toString, Record::signature));
    }

    private static String signature(final Path file) {
        try {
            return Files.size(file) + " " + Files.getLastModifiedTime(file);
        } catch (final IOException e) {
            return "gone";
        }
    }
}
