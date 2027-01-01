/*
 * What the tools that copy or read a tag do when its type is not the one they expect: GATK renders
 * the value by its toString(), converts it, or throws.
 *
 * Lines:
 *   file   <name>=<base64>
 *   run    <tool> <tag:type:value>\t<command line>\t<ok, or the exception>
 *   read   <a line of what it wrote, an array's address as <address>>
 */
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.utils.Utils;

public class TagTypesDump {

    static final Path DIR = Path.of("tag-types-dump").toAbsolutePath();
    static final List<String> TYPES = List.of("i:3", "i:-2", "Z:3", "Z:x", "Z:", "A:7", "A:q", "f:1.5", "f:2",
            "f:1.0E10", "H:33", "B:c,51", "B:C,51,52", "B:s,1", "B:S,1", "B:i,1", "B:I,1", "B:f,1");
    static final Map<String, String> TOOLS = new LinkedHashMap<>();

    static {
        TOOLS.put("AddOriginalAlignmentTags", "NM");
        TOOLS.put("PrintDistantMates", "NM");
        TOOLS.put("SplitNCigarReads", "NM SA");
        TOOLS.put("TransferReadTags", "XT");
        TOOLS.put("PrintReads", "RG");
        TOOLS.put("CountReads", "RG");
        TOOLS.put("Pileup", "RG");
        TOOLS.put("ReadAnonymizer", "NM MD");
    }

    public static void main(final String[] args) throws Exception {
        if (Files.exists(DIR)) {
            ReferenceFilesDump.remove(DIR);
        }
        final Path in = Files.createDirectories(DIR.resolve("in"));
        final String bases = "ACGTTGCAAC".repeat(40);
        final String dictionary = "@SQ\tSN:chr1\tLN:400\n@SQ\tSN:chr2\tLN:400\n";
        Files.writeString(in.resolve("ref.fasta"), ">chr1\n" + bases + "\n>chr2\n" + bases + "\n");
        Files.writeString(in.resolve("ref.fasta.fai"), "chr1\t400\t6\t400\t401\nchr2\t400\t413\t400\t401\n");
        Files.writeString(in.resolve("ref.dict"), "@HD\tVN:1.6\n" + dictionary);
        for (final String name : List.of("ref.fasta", "ref.fasta.fai", "ref.dict")) {
            file(in.resolve(name));
        }
        for (final String asked : List.of("XU", "XTT", "X", "1X", "X_", "xt")) {
            run("TransferReadTags", "XT", "i:3", dictionary, bases, asked);
        }
        for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
            for (final String tag : tool.getValue().split(" ")) {
                for (final String type : TYPES) {
                    run(tool.getKey(), tag, type, dictionary, bases);
                }
            }
        }
    }

    static void run(final String tool, final String tag, final String type, final String dictionary,
                    final String bases) throws Exception {
        run(tool, tag, type, dictionary, bases, "XT");
    }

    static void run(final String tool, final String tag, final String type, final String dictionary,
                    final String bases, final String asked) throws Exception {
        final Path in = DIR.resolve("in");
        final String group = "@RG\tID:g\tSM:s\n";
        // An N is what SplitNCigarReads splits, and what the default filters of the others drop.
        final String cigar = tool.equals("SplitNCigarReads") ? "10M10N10M" : "20M";
        final String sorted = tool.equals("TransferReadTags") ? "queryname" : "coordinate";
        final String header = "@HD\tVN:1.6\tSO:" + sorted + "\n" + dictionary + group;
        final String sequence = bases.substring(0, 10) + bases.substring(20, 30);
        final String tail = "\t" + sequence + "\t" + "I".repeat(20)
                + (tag.equals("RG") ? "" : "\tRG:Z:g") + "\t" + tag + ":" + type + "\n";
        Files.writeString(in.resolve("reads.sam"), header
                + "r1\t97\tchr1\t1\t60\t" + cigar + "\tchr2\t11\t0" + tail);
        Files.writeString(in.resolve("unmapped.sam"), "@HD\tVN:1.6\tSO:queryname\n" + group
                + "r1\t77\t*\t0\t0\t*\t*\t0\t0" + tail);
        final String extra = switch (tool) {
            case "TransferReadTags" -> " --unmapped-sam {I}/unmapped.sam --read-tags " + asked;
            case "SplitNCigarReads", "ReadAnonymizer", "Pileup" -> " -R {I}/ref.fasta";
            default -> "";
        };
        final String line = tool + " -I {I}/reads.sam" + extra + (tool.equals("CountReads") ? "" : " -O {O}/o.sam");
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final List<String> words = new ArrayList<>();
        for (final String word : line.split(" ")) {
            words.add(word.replace("{I}", in.toString()).replace("{O}", out.toString()));
        }
        String answer = "ok";
        Utils.resetRandomGenerator();
        try {
            new Main().instanceMain(words.toArray(new String[0]));
        } catch (final Throwable e) {
            answer = e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                    String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>"));
        }
        System.out.println("run " + tool + " " + tag + ":" + type
                + (asked.equals("XT") ? "" : " " + asked) + "\t" + line + "\t" + address(answer));
        file(in.resolve("reads.sam"));
        if (tool.equals("TransferReadTags")) {
            file(in.resolve("unmapped.sam"));
        }
        if (answer.equals("ok") && Files.exists(out.resolve("o.sam"))) {
            for (final String read : Files.readAllLines(out.resolve("o.sam"))) {
                if (!read.startsWith("@")) {
                    System.out.println("read " + address(read));
                }
            }
        }
        ReferenceFilesDump.remove(out);
    }

    static String address(final String text) {
        return text.replaceAll("\\[[BSIF]@[0-9a-f]+", "<address>");
    }

    static void file(final Path file) throws Exception {
        System.out.println("file " + file.getFileName() + "="
                + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
    }
}
