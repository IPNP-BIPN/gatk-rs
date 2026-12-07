import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.engine.GATKTool;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.*;

/**
 * Every GATKTool's getDefaultReadFilters(), the filters themselves rather than the descriptor's
 * sorted view: their simple class names in the order the tool returns them, which is the order
 * they are applied in.
 *
 * Output, sorted by tool:
 *
 *     <tool>\t<filter>,<filter>,...
 *
 * A tool whose constructor throws is allocated without it, as {@link #instance} says. A tool whose
 * getDefaultReadFilters() still throws prints ERROR and the class thrown.
 * Spark tools are no GATKTool and are not listed.
 *
 * Usage: DefaultReadFiltersDump
 */
public class DefaultReadFiltersDump {
    public static void main(String[] args) {
        ClassFinder finder = new ClassFinder();
        finder.find("org.broadinstitute.hellbender", GATKTool.class);
        TreeMap<String, String> out = new TreeMap<>();
        for (Class<?> c : finder.getClasses()) {
            if (Modifier.isAbstract(c.getModifiers()) || c.isInterface() || c.isAnonymousClass()
                    || c.getAnnotation(CommandLineProgramProperties.class) == null) continue;
            String name = c.getSimpleName();
            try {
                GATKTool tool = instance(c);
                List<ReadFilter> filters = tool.getDefaultReadFilters();
                StringJoiner j = new StringJoiner(",");
                for (ReadFilter f : filters) j.add(f.getClass().getSimpleName());
                out.put(name, j.toString());
            } catch (Throwable t) {
                Throwable cause = t.getCause() != null ? t.getCause() : t;
                out.put(name, "ERROR " + cause.getClass().getSimpleName());
            }
        }
        out.forEach((k, v) -> System.out.println(k + "\t" + v));
    }

    /**
     * The tool, built by its no-argument constructor; if that throws, allocated without running it.
     * ExamplePostTraversalPythonExecutor and ExampleStreamingPythonExecutor build a
     * PythonScriptExecutor in a field initializer, which throws CannotExecuteScript where no
     * `python` is on the PATH, as in the oracle image. Their default read filters are their
     * walker's and read no field, so this measures the method rather than the host.
     */
    static GATKTool instance(Class<?> c) throws Exception {
        try {
            return (GATKTool) c.getDeclaredConstructor().newInstance();
        } catch (java.lang.reflect.InvocationTargetException e) {
            Field f = Class.forName("sun.misc.Unsafe").getDeclaredField("theUnsafe");
            f.setAccessible(true);
            Object unsafe = f.get(null);
            return (GATKTool) unsafe.getClass().getMethod("allocateInstance", Class.class).invoke(unsafe, c);
        }
    }
}
