import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.engine.GATKTool;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;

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
 * A tool whose constructor or getDefaultReadFilters() throws prints ERROR and the class thrown.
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
                GATKTool tool = (GATKTool) c.getDeclaredConstructor().newInstance();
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
}
