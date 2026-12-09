package io.github.ipnpbipn.gatkrs;

import htsjdk.samtools.util.zip.DeflaterFactory;

import java.util.zip.Deflater;

/** BGZF deflaters from {@link RustDeflater}; a zlib-wrapped one, which BGZF never asks for, is the JDK's. */
public final class RustDeflaterFactory extends DeflaterFactory {
    public RustDeflaterFactory() {
        RustNativeLibrary.load();
    }

    @Override
    public Deflater makeDeflater(final int compressionLevel, final boolean gzipCompatible) {
        return gzipCompatible ? new RustDeflater(compressionLevel) : new Deflater(compressionLevel, false);
    }
}
