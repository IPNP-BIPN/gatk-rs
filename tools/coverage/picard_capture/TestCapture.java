package picard.cmdline;

import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.lang.reflect.Method;
import java.nio.channels.FileChannel;
import java.nio.channels.FileLock;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

/** Capture-only (gatk-rs test replay, never the oracle): log each tool run a test makes, with copies of its non-testdata inputs. */
final class TestCapture {
    private static final String DIR = System.getenv("PICARD_CAPTURE");
    private static int sequence = 0;

    static synchronized String record(final CommandLineProgram program, final String[] argv) {
        if (DIR == null) return null;
        String id = null;
        try {
            String test = "?", params = "[]";
            int row = -1;
            try {
                final Object result = Class.forName("org.testng.Reporter").getMethod("getCurrentTestResult").invoke(null);
                if (result != null) {
                    final Object testClass = call(result, "getTestClass");
                    final Object method = call(result, "getMethod");
                    test = ((Class<?>) call(testClass, "getRealClass")).getSimpleName() + "#" + call(method, "getMethodName");
                    row = (Integer) call(result, "getParameterIndex");
                }
            } catch (final Exception e) {
                test = "?" + e;
            }
            id = ProcessHandle.current().pid() + "-" + (sequence++);
            final Path into = Paths.get(DIR, "files", id);
            final List<String> copied = new ArrayList<>();
            for (final String token : argv) {
                final String word = token.contains("=") ? token.substring(token.indexOf('=') + 1) : token;
                final String value = word.startsWith("file:") ? word.substring("file:".length()) : word;
                final File file = new File(value);
                if (value.isEmpty() || !file.exists() || file.getAbsolutePath().contains("/testdata/")) continue;
                if (file.isFile() && file.length() > 64L << 20) continue;
                Files.createDirectories(into);
                final Path target = into.resolve(String.valueOf(copied.size()));
                if (file.isDirectory()) {
                    try (Stream<Path> walk = Files.walk(file.toPath())) {
                        for (final Path p : (Iterable<Path>) walk::iterator) {
                            final Path t = target.resolve(file.toPath().relativize(p).toString());
                            if (Files.isDirectory(p)) Files.createDirectories(t); else Files.copy(p, t, StandardCopyOption.REPLACE_EXISTING);
                        }
                    }
                } else {
                    Files.copy(file.toPath(), target, StandardCopyOption.REPLACE_EXISTING);
                }
                copied.add(json(file.getAbsolutePath()) + ":" + json(target.toString()));
            }
            final StringBuilder line = new StringBuilder("{\"id\":").append(json(id)).append(",\"test\":").append(json(test))
                    .append(",\"row\":").append(row).append(",\"tool\":").append(json(program.getClass().getSimpleName())).append(",\"argv\":[");
            for (int i = 0; i < argv.length; i++) line.append(i == 0 ? "" : ",").append(json(argv[i]));
            line.append("],\"copied\":{").append(String.join(",", copied)).append("}}\n");
            Files.createDirectories(Paths.get(DIR));
            try (FileChannel channel = FileChannel.open(Paths.get(DIR, "capture.lock"), java.nio.file.StandardOpenOption.CREATE, java.nio.file.StandardOpenOption.WRITE);
                 FileLock lock = channel.lock(); FileWriter out = new FileWriter(Paths.get(DIR, "capture.jsonl").toFile(), true)) {
                out.write(line.toString());
            }
        } catch (final IOException | RuntimeException e) {
            System.err.println("TestCapture: " + e);
        }
        return id;
    }

    /** What the run returned: a test that passed asserted it, so the replay expects the same. */
    static synchronized int exit(final String id, final int ret) {
        if (DIR == null || id == null) return ret;
        try (FileChannel channel = FileChannel.open(Paths.get(DIR, "capture.lock"), java.nio.file.StandardOpenOption.CREATE, java.nio.file.StandardOpenOption.WRITE);
             FileLock lock = channel.lock(); FileWriter out = new FileWriter(Paths.get(DIR, "exits.jsonl").toFile(), true)) {
            out.write("{\"id\":" + json(id) + ",\"exit\":" + ret + "}\n");
        } catch (final IOException | RuntimeException e) {
            System.err.println("TestCapture: " + e);
        }
        return ret;
    }

    private static Object call(final Object target, final String name) throws ReflectiveOperationException {
        final Method method = target.getClass().getMethod(name);
        method.setAccessible(true);
        return method.invoke(target);
    }

    private static String json(final String s) {
        final StringBuilder b = new StringBuilder("\"");
        for (final char c : s.toCharArray()) {
            if (c == '"' || c == '\\') b.append('\\').append(c);
            else if (c < 0x20) b.append(String.format("\\u%04x", (int) c));
            else b.append(c);
        }
        return b.append('"').toString();
    }
}
