/*
 * What JexlExpressionReadTagValueFilter decides, taken from the reference.
 *
 * This is the 56th read filter and the only one that runs an expression language. Its answers are
 * not really the filter's: they are commons-jexl 2.1.1's, reached through one detail of the filter
 * that changes everything downstream. The context is
 *
 *     public Object get(final String name) { return read.getAttributeAsString(name); }
 *
 * so every attribute arrives as a **String**, whatever it is in the BAM. Which branch of
 * JexlArithmetic.compare then runs is decided by the *literal's* type rather than the tag's:
 *
 *   - `NM > 3`: 3 is an Integer, isNumberable is true, both sides go through toLong, and
 *     toLong of a non-numeric string throws rather than answering false;
 *   - `NM > 3.5`: 3.5 is a **Float**, because ASTNumberLiteral.setReal defaults to Float, so
 *     isFloatingPoint is true and both sides go through toDouble instead;
 *   - `NM > '3'`: neither side is a number, so it is a lexicographic String comparison, and
 *     "30" > "3" is true for a different reason than 30 > 3 is.
 *
 * The filter's own test is `!v.equals(Boolean.TRUE)`, so a null result is a NullPointerException
 * rather than a false, and a non-boolean result is a quiet false.
 *
 * The matrix is expressions x reads, because a coercion's outcome depends on both.
 *
 * Output:
 *
 *     eval\t<expression>\t<read>\t<ok:value|E:class>
 *     filter\t<expression>\t<read>\t<true|false|E:class>
 *     attr\t<read>\t<tag>=<the string the context hands over>
 *     value\t<name>\t<class>\t<value>
 *     expr\t<expression>\t<ok:value|E:class: message>
 *
 * The `expr` rows are the engine alone, over the typed values of the `value` rows: what its grammar
 * takes, and the message of what it refuses. The first ones are written out, the others drawn from
 * the grammar with a fixed seed, one in eight with a character taken out.
 *
 * Usage: JexlFilterDump
 */

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.TextCigarCodec;
import htsjdk.variant.variantcontext.VariantContextUtils;
import org.apache.commons.jexl2.Expression;
import org.apache.commons.jexl2.JexlContext;
import org.apache.commons.jexl2.MapContext;
import org.broadinstitute.hellbender.engine.filters.JexlExpressionReadTagValueFilter;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

public class JexlFilterDump {

    static final int CONTIG_LENGTH = 200;

    /** The tags every probed read carries, in the order they are reported. */
    static final String[] TAGS = {"NM", "AS", "RA", "FL", "EM", "NG", "BI"};

    /**
     * The reads, by label. Each is a map of tag to value, and the value's Java type is chosen so
     * that getAttributeAsString has something different to render each time.
     */
    static Map<String, Map<String, Object>> reads() {
        final Map<String, Map<String, Object>> reads = new LinkedHashMap<>();
        // An ordinary read: small integers, a string that looks like a number.
        reads.put("plain", Map.of("NM", 3, "AS", 100, "RA", "30", "FL", 2.5f, "EM", "", "NG", 0));
        // The one that separates integral from lexicographic comparison: "30" > "3" but 30 < 300.
        reads.put("big", Map.of("NM", 300, "AS", 5, "RA", "300", "FL", 12.0f, "EM", "", "NG", 0));
        // Non-numeric tag values, which make every numeric coercion throw.
        reads.put("text", Map.of("NM", "abc", "AS", "x", "RA", "hello", "FL", "y", "EM", "",
                "NG", "0"));
        // A tag whose value has a decimal point, so isFloatingPointNumber is true for a *String*.
        reads.put("decimal", Map.of("NM", "3.0", "AS", "2.5", "RA", "1e3", "FL", 1.5f, "EM", "",
                "NG", "0"));
        // A read missing NM entirely: the context returns null, which every operator refuses.
        reads.put("missing", Map.of("AS", 7, "RA", "7", "FL", 1.0f, "EM", "", "NG", 0));
        // Boolean-looking strings, since toBoolean of a String is `"true".equals(s)`.
        reads.put("boolish", Map.of("NM", "true", "AS", "false", "RA", "TRUE", "FL", 1.0f,
                "EM", "", "NG", 0));
        return reads;
    }

    /** The expressions probed, chosen for the coercion each one forces. */
    static final String[] EXPRESSIONS = {
        // Integral versus floating versus lexicographic, over the same tag.
        "NM > 3",
        "NM > 3.5",
        "NM > '3'",
        "NM == 3",
        "NM == '3'",
        "NM != 3",
        "NM < 3",
        "NM <= 3",
        "NM >= 3",
        // Long and explicit-double literals, which take different branches again.
        "NM > 3L",
        "NM > 3.0d",
        // Arithmetic, where only `+` falls back to concatenation.
        "NM + 1 == 4",
        "NM - 1 == 2",
        "NM * 2 == 6",
        "NM / 3 == 1",
        "NM % 2 == 1",
        // A String tag with a decimal point sends even a whole-number literal down the double path.
        "RA + 1 == 31",
        "RA > 3",
        // Booleans and logic.
        "NM > 1 && AS > 1",
        "NM > 1000 || AS > 1",
        "!(NM > 1000)",
        "NM",
        "EM",
        // The empty and null cases, where the filter's own equals(Boolean.TRUE) is what throws.
        "empty(EM)",
        "empty(NM)",
        "NG == 0",
        "NG == null",
        // A tag no read carries at all.
        "ZZ == 1",
        "ZZ == null",
        // Numbers that only differ once coerced.
        "AS > NM",
        "AS == NM",
    };

    /** The constructs of the language, one each, and the ways to get one wrong. */
    static final String[] CONSTRUCTS = {
        "1e-5", "1.0e-5", "1.e5", "1.", "1.e-5", ".5", "1e5", "1E+5", "1e5f", "1e5d", "1.5e3b",
        "1.5b + 1", "1.5B", "2h + 1", "2H * 3", "0x1F", "0X1f", "0x1Fl", "017", "08", "09", "0", "00",
        "0l", "5L", "5l", "2147483648", "9223372036854775808", "9223372036854775807", "1.5f", "1.5d",
        "1d", "1f", "1b", "0.1", "0.1 + 0.2", "0.1f + 0.2f", "$I", "@I", "I@", "a$b", "I == 5 and D > 1",
        "I == 5 AND D > 1", "I == 5 or D > 1", "I eq 5", "I lt 5", "I le 5", "I div 2", "I mod 2",
        "not B", "!C", "!!B", "- I", "- - I", "--I", "-5", "-(5)", "-'5'", "-T", "-D", "-B", "+I",
        "I + -1", "I - -1", "~I", "~T", "~ 5", "I & 4 | 2 ^ 1", "I == 5 & 1", "1 | 2 == 3", "D ? 1 : 2",
        "Z ? 1 : 2", "V ? 1 : 2", "S ? 1 : 2", "W ? 1 : 2", "NU ? 1 : 2", "NA ? 1 : 2", "Q ? 1 : 2",
        "Q ?: 2", "NU ?: 2", "S ?: 2", "Z ?: 2", "B ? C ? 1 : 2 : 3", "B ? 1 : C ? 2 : 3", "Q.r ?: 2",
        "S =~ 'hel.*'", "S =~ 'hel'", "S !~ 'hel'", "S =~ S", "S =~ ['hello','x']", "S =~ ['x']",
        "S !~ ['x']", "S =~ ('hello')", "5 =~ [5,6]", "I =~ [5,6]", "T =~ [12]", "'a' =~ {'a':1}",
        "NU =~ 'a'", "NU =~ NU", "S =~ NU", "S =~ '['", "S =~ 1", "I =~ '5'", "I =~ 5",
        "S =~ '(?i)HELLO'", "S =~ 'h\\w+'", "S =~ '\\bhello'", "S =~ 'h(?=e).*'", "size(S)", "size(I)",
        "size(NU)", "size(V)", "size S", "S.size()", "S.length()", "empty(S)", "empty(V)", "empty V",
        "empty I", "empty(Z)", "empty(NU)", "empty(Q)", "empty 5", "empty(I + 1)", "empty S == false",
        "empty(S) == false", "S.startsWith('he')", "S.contains('ell')", "S.indexOf('l')",
        "S.toUpperCase()", "S.substring(1)", "S.substring(1,3)", "S.substring(9)", "S.equals('hello')",
        "S.equals(5)", "S.equalsIgnoreCase('HELLO')", "S.isEmpty()", "S.matches('h.*')", "S.foo()",
        "S.length(1)", "S.length", "S.length().foo()", "S.charAt(1)", "S.split('l')", "I.toString()",
        "I.intValue()", "D.intValue()", "D.isNaN()", "'abc'.length()", "\"abc\".startsWith(\"a\")",
        "(S).length()", "(S + 'x').length()", "S.toString().length()", "Q.foo()", "NU.foo()", "Q.x",
        "Q.x.y", "Q.x.y > 1", "S.x", "NU.x", "I.x", "Q", "NU", "NU == null", "NU == 1", "null == NU",
        "NU != null", "Q == null", "null == null", "null", "NU + 1", "NU + NU", "1 + NU", "NU > 1",
        "NU && B", "B && NU", "!NU", "-NU", "I / 0", "D / 0", "I % 0", "D % 0.0", "I / 2", "I / 2.0",
        "N / 2", "N % 2", "D % 2", "L * L", "L * L * L", "L + 1", "I - 'a'", "I + 'a'", "S * 2", "B + 1",
        "B - 1", "B > 1", "B > C", "B == 1", "B == 'true'", "B == S", "B == T", "C == V", "C == W",
        "S && B", "W && B", "V && B", "T || C", "NA && B", "D == E", "D > NA", "NA == NA", "NA < D",
        "NA == ''", "V == NA", "V > 1", "V > 1.0", "V < 0.5", "T == 12", "T == 12.0", "U == 2.5",
        "U > 2", "U + 1", "T + 1", "T + T", "T + S", "U + U", "V + 1", "V * 2", "S < 'i'", "S > 5",
        "D > 2", "D > 1", "D < 1", "D == 2", "D == 0", "I < D", "5 == 5.0", "5 = 5", "I = 6", "I == 5;",
        "I == 5; C", "I == 5; ;", ";", "I == 5 5", "I 5", "I > 1 > 0", "I == 5 == true", "I < 1 < 1",
        "1 < 2 == true", "1 + 2 * 3", "(1 + 2) * 3", "1 - 2 - 3", "8 / 2 / 2", "true", "TRUE", "True",
        "true == 1", "true == 'true'", "if (B) { 1 } else { 2 }", "if (B) 1", "return 1", "var x = 1",
        "{ 1 }", "{:}", "{'a':1}", "[]", "[1,2]", "[1,'a']", "math:abs(1)", "foo(1)", "foo()", "#1",
        "I // comment", "I ## comment", "I /* c */ + 1", "I # 1", "'it\\'s'", "\"it's\"", "\"a\\\"b\"",
        "'a\"b'", "'a\\\\b'", "'a\\nb'", "'a\\tb'", "'a\\.b'", "'a\\u0041'", "'unterminated",
        "\"unterminated", "''", "\"\"", "I ==", "== I", "(I", "I)", "()", "I &&", "&& I", "I & & 1",
        "I === 5", "I <> 5", "I => 5", "I =< 5", "I not 5", "size", "empty", "size == 1", "and",
        "I == 5 && !(D > 3 || S == 'x')", "!I == 5", "!B && C", "!S == 'hello'", "not I == 5",
        "not (I == 5)", "-I == -5", "-I * 2", "I*-1", "I -1", "I-1", "2.5.intValue()", "X_1", "X_1 > 0",
        "I\u00e9", "\u00e9", "'\u00e9'", "S == '\u00e9'", "I\u00b75", "vc.isSNP()", "S & 1", "D & 1",
        "U & 1", "E | 1", "1.5 & 1", "I == 5 and I == 5 5", "I == 5 and I == 5 and 5",
        "I == 5 and I == 5 and I == 5 5", "I == 5 and I == 5 and I == 5 and I == 5 5",
        "I == 5 and I == 5 and I == 5 and I == 5 'abc'",
        "I == 5 and I == 5 and I == 5 and I == 5 S.length()",
        "I == 5 and I == 5 and I == 5 and I == 5 S and", "I == 5 and (I == 5 and I",
        "I == 5 and (I == 5 and)", "I == 5 and (I == 5", "(I ==)", "(I == 5 5)", "(I == 5 5) and B",
        "S.length(", "S.length(5", "S.length(,)", "S.", "S.5", "S.true", "[1,", "[1 2]", "[,]", "size(",
        "size()", "empty()", "empty(", "B ? 1", "B ? 1 :", "B ? : 1", "B ?", "B ?: ", "B ?: 1 : 2", "!",
        "not", "-", "I -", "I + + 1", "I * * 1", "I == 5;; 5 5", "I == 5; 5 5", "I == 5; I ==", "I  5",
        "I =~", "I =~ =~", "I ! 5", "I !~", "I ~ 5", "'a' 'b'", "\"a\" 5.5", "5.5 5", "5.5 5.5d",
        "null 5", "5 null", "true false", "5 true", "(5)(5)", "(5)5", "5(5)", "5 (5)", "5 [1]", "S[1]",
        "S [1]", "5 {1}", "S {1}", "B if", "B if (B) 1", "if", "if (", "if (B) {", "(B) and", "((B)",
        "((B) and B))", "((B) and (B)) and (B or C", "xor", "I xor 5", "= 5", "5 =", "I = ", "I = = 5",
        "I = 5 = 5", "I == 5 = 5", "I + 5 = 5", "B or I = 5", "S.length() = 5", "(I) = 5", "for",
        "while (C) { 1 }", "return", "return I 5", "var", "{", "}", "I }", "I ]", "I :", "I , 5",
        "I ;5 5", "1.5.5", "1..5", "1.5e", "1.5e+", "1.5e+3", "1.5E3", "1.5e-3f", "0x", "0xg", "0x1.5",
        "1l5", "5a", "5_", "a5", "_",
    };

    /** What the drawn expressions are made of. */
    static final String[] ATOMS = {
        "I", "N", "Z", "L", "D", "E", "B", "C", "S", "T", "U", "V", "W", "NU", "Q", "5", "0", "3L",
        "2.5", "1.0d", "'12'", "'hello'", "\"x\"", "true", "false", "null", "['12', 5]", "T.length()",
        "S.startsWith('h')", "Q.length()", "size(S)", "empty(V)", "empty NU",
    };
    static final String[] INFIX = {
        "==", "!=", "<", "<=", ">", ">=", "&&", "||", "and", "or", "eq", "ne", "lt", "le", "gt", "ge",
        "+", "-", "*", "/", "%", "div", "mod", "&", "|", "^", "=~", "!~", "?:",
    };

    static String draw(final java.util.Random random, final int depth) {
        final int kind = depth == 0 ? 0 : random.nextInt(10);
        if (kind < 3) {
            return ATOMS[random.nextInt(ATOMS.length)];
        } else if (kind == 3) {
            return new String[] {"!", "not ", "-", "~"}[random.nextInt(4)] + draw(random, depth - 1);
        } else if (kind == 4) {
            return "(" + draw(random, depth - 1) + ")";
        } else if (kind == 5) {
            return draw(random, depth - 1) + " ? " + draw(random, depth - 1) + " : "
                    + draw(random, depth - 1);
        }
        return draw(random, depth - 1) + " " + INFIX[random.nextInt(INFIX.length)] + " "
                + draw(random, depth - 1);
    }

    static Map<String, Object> values() {
        final Map<String, Object> values = new LinkedHashMap<>();
        values.put("I", 5);
        values.put("N", -3);
        values.put("Z", 0);
        values.put("L", 5000000000L);
        values.put("D", 2.5);
        values.put("E", 3.0);
        values.put("NA", Double.NaN);
        values.put("B", true);
        values.put("C", false);
        values.put("S", "hello");
        values.put("T", "12");
        values.put("U", "2.5");
        values.put("V", "");
        values.put("W", "false");
        values.put("X_1", "1");
        values.put("NU", null);
        return values;
    }

    /** JexlException.parserError cuts the text at the error's column, and throws where that is past its end. */
    static String messageOf(final Exception e) {
        try {
            return String.valueOf(e.getMessage());
        } catch (final StringIndexOutOfBoundsException unsaid) {
            return "getMessage throws " + unsaid;
        }
    }

    static void probeEngine(final String expression, final Map<String, Object> values) {
        String outcome;
        try {
            final Object value = VariantContextUtils.engine.get().createExpression(expression)
                    .evaluate(new MapContext(new LinkedHashMap<>(values)));
            outcome = value == null ? "ok:null" : "ok:" + value.getClass().getSimpleName() + ":"
                    + (value.getClass().isArray() ? "" : value);
        } catch (final Exception e) {
            outcome = "E:" + e.getClass().getName() + ": " + messageOf(e).replace("\n", "\\n");
        }
        System.out.printf("expr\t%s\t%s%n", expression, outcome);
    }

    public static void main(final String[] args) {
        final SAMFileHeader header = new SAMFileHeader();
        header.setSequenceDictionary(new SAMSequenceDictionary(
                List.of(new SAMSequenceRecord("chr1", CONTIG_LENGTH))));

        System.out.println("# JexlFilterDump: what the expression filter decides");

        final Map<String, Map<String, Object>> reads = reads();

        // What the context actually hands the engine, per read. Without this the port would be
        // comparing its own rendering of a tag rather than the reference's.
        for (final Map.Entry<String, Map<String, Object>> entry : reads.entrySet()) {
            final GATKRead read = makeRead(header, entry.getKey(), entry.getValue());
            for (final String tag : TAGS) {
                final String value = read.getAttributeAsString(tag);
                System.out.printf("attr\t%s\t%s=%s%n", entry.getKey(), tag,
                        value == null ? "null" : value);
            }
        }

        for (final String expression : EXPRESSIONS) {
            for (final Map.Entry<String, Map<String, Object>> entry : reads.entrySet()) {
                final GATKRead read = makeRead(header, entry.getKey(), entry.getValue());
                probeEvaluation(expression, entry.getKey(), read);
                probeFilter(expression, entry.getKey(), read);
            }
        }

        final Map<String, Object> values = values();
        values.forEach((name, value) -> System.out.printf("value\t%s\t%s\t%s%n", name,
                value == null ? "null" : value.getClass().getSimpleName(), value));
        for (final String expression : CONSTRUCTS) {
            probeEngine(expression, values);
        }
        final java.util.Random random = new java.util.Random(47);
        for (int drawn = 0; drawn < 4000; drawn++) {
            String expression = draw(random, 3);
            if (random.nextInt(8) == 0) {
                final int at = random.nextInt(expression.length());
                expression = expression.substring(0, at) + expression.substring(at + 1);
            }
            if (!expression.isBlank()) {
                probeEngine(expression, values);
            }
        }
    }

    /** The engine's own answer, before the filter interprets it. */
    static void probeEvaluation(final String expression, final String label, final GATKRead read) {
        String outcome;
        try {
            final Expression compiled = VariantContextUtils.engine.get().createExpression(expression);
            final Object value = compiled.evaluate(new ReadContext(read));
            outcome = value == null
                    ? "ok:null"
                    : "ok:" + value.getClass().getSimpleName() + ":" + value;
        } catch (final Exception e) {
            outcome = "E:" + e.getClass().getName();
        }
        System.out.printf("eval\t%s\t%s\t%s%n", expression, label, outcome);
    }

    /** The filter's answer, which is `!v.equals(Boolean.TRUE)` over the same value. */
    static void probeFilter(final String expression, final String label, final GATKRead read) {
        String outcome;
        try {
            final JexlExpressionReadTagValueFilter filter =
                    new JexlExpressionReadTagValueFilter(Collections.singletonList(expression));
            outcome = Boolean.toString(filter.test(read));
        } catch (final Exception e) {
            outcome = "E:" + e.getClass().getName();
        }
        System.out.printf("filter\t%s\t%s\t%s%n", expression, label, outcome);
    }

    /** The filter's own GATKReadJexlContext, which is private, rebuilt with the same three methods. */
    static final class ReadContext implements JexlContext {
        private final GATKRead read;

        ReadContext(final GATKRead read) {
            this.read = read;
        }

        @Override
        public Object get(final String name) {
            return read.getAttributeAsString(name);
        }

        @Override
        public void set(final String name, final Object value) {
            throw new IllegalArgumentException("setting attributes is not allowed");
        }

        @Override
        public boolean has(final String name) {
            return read.hasAttribute(name);
        }
    }

    static GATKRead makeRead(final SAMFileHeader header, final String label,
                             final Map<String, Object> attributes) {
        final SAMRecord record = new SAMRecord(header);
        record.setReadName("read-" + label);
        record.setReferenceName("chr1");
        record.setAlignmentStart(101);
        record.setCigar(TextCigarCodec.decode("10M"));
        record.setReadBases("ACGTACGTAC".getBytes());
        final byte[] quals = new byte[10];
        java.util.Arrays.fill(quals, (byte) 30);
        record.setBaseQualities(quals);
        record.setMappingQuality(60);
        for (final Map.Entry<String, Object> entry : attributes.entrySet()) {
            record.setAttribute(entry.getKey(), entry.getValue());
        }
        return new SAMRecordToGATKReadAdapter(record);
    }
}
