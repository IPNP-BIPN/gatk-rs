/*
 * Every CRAM given, decoded with the reference's own htsjdk and written as SAM beside it
 * (`<name>.sam`), which is what the bit-identity job compares: the content, not the codec's bytes.
 *
 * Usage: DecodeCram <reference.fasta> <file.cram>...
 */

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.File;

public final class DecodeCram {
    public static void main(final String[] args) throws Exception {
        final SamReaderFactory factory = SamReaderFactory.makeDefault()
                .referenceSequence(new File(args[0]))
                .validationStringency(ValidationStringency.SILENT);
        for (int i = 1; i < args.length; i++) {
            final File cram = new File(args[i]);
            try (SamReader reader = factory.open(cram)) {
                try (SAMFileWriter writer = new SAMFileWriterFactory()
                        .makeSAMWriter(reader.getFileHeader(), true, new File(args[i] + ".sam"))) {
                    for (final SAMRecord record : reader) {
                        writer.addAlignment(record);
                    }
                }
            }
        }
    }
}
