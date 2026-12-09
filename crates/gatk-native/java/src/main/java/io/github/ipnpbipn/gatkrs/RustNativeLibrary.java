package io.github.ipnpbipn.gatkrs;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.Locale;

/**
 * Loads libgatk_native, the Rust kernels, once per JVM.
 *
 * The library comes from the system property {@code gatkrs.native.library} when it is set and not
 * empty, and otherwise from this jar's resources for the running platform: linux-x86_64,
 * linux-aarch64 or macos-aarch64.
 */
public final class RustNativeLibrary {
    /** Overrides the bundled library with a path, for a platform the jar does not carry. */
    public static final String PATH_PROPERTY = "gatkrs.native.library";

    private static File loaded;
    private static Throwable failure;

    private RustNativeLibrary() {}

    /** The platform's directory under {@code native/}, or null if the jar has none for it. */
    static String platform() {
        final String os = System.getProperty("os.name", "").toLowerCase(Locale.ROOT);
        final String arch = System.getProperty("os.arch", "").toLowerCase(Locale.ROOT);
        final String cpu = arch.equals("amd64") || arch.equals("x86_64") ? "x86_64"
                : arch.equals("aarch64") || arch.equals("arm64") ? "aarch64" : null;
        if (cpu == null) return null;
        if (os.startsWith("linux")) return "linux-" + cpu;
        if (os.startsWith("mac")) return "macos-" + cpu;
        return null;
    }

    /**
     * Loads the library if it is not loaded yet, and returns the file it was loaded from: the path
     * that {@code LIBBWA_PATH} and {@code LIBFML_PATH} take.
     *
     * @throws IllegalStateException with the reason when it cannot be loaded
     */
    public static synchronized File load() {
        if (loaded != null) return loaded;
        if (failure != null) throw new IllegalStateException("libgatk_native could not be loaded: " + failure.getMessage(), failure);
        try {
            final File file = locate();
            System.load(file.getAbsolutePath());
            loaded = file;
            return loaded;
        } catch (final RuntimeException | IOException | UnsatisfiedLinkError e) {
            failure = e;
            throw new IllegalStateException("libgatk_native could not be loaded: " + e.getMessage(), e);
        }
    }

    /** Whether {@link #load()} succeeds on this platform. */
    public static boolean isSupported() {
        try {
            load();
            return true;
        } catch (final IllegalStateException e) {
            return false;
        }
    }

    private static File locate() throws IOException {
        final String override = System.getProperty(PATH_PROPERTY);
        if (override != null && !override.isEmpty()) return new File(override);
        final String platform = platform();
        if (platform == null) {
            throw new IllegalStateException("no libgatk_native for os.name=" + System.getProperty("os.name")
                    + " os.arch=" + System.getProperty("os.arch") + "; set " + PATH_PROPERTY);
        }
        final String name = platform.startsWith("macos") ? "libgatk_native.dylib" : "libgatk_native.so";
        final String resource = "native/" + platform + "/" + name;
        try (InputStream in = RustNativeLibrary.class.getResourceAsStream(resource)) {
            if (in == null) throw new IllegalStateException("this jar carries no " + resource + "; set " + PATH_PROPERTY);
            final File file = File.createTempFile("libgatk_native", name.substring(name.lastIndexOf('.')));
            file.deleteOnExit();
            Files.copy(in, file.toPath(), StandardCopyOption.REPLACE_EXISTING);
            return file;
        }
    }
}
