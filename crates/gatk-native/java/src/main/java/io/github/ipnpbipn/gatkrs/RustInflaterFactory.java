package io.github.ipnpbipn.gatkrs;

import htsjdk.samtools.util.zip.InflaterFactory;

import java.util.zip.Inflater;

/** BGZF inflaters from {@link RustInflater}; a zlib-wrapped one, which BGZF never asks for, is the JDK's. */
public final class RustInflaterFactory extends InflaterFactory {
    public RustInflaterFactory() {
        RustNativeLibrary.load();
    }

    @Override
    public Inflater makeInflater(final boolean gzipCompatible) {
        return gzipCompatible ? new RustInflater() : new Inflater(false);
    }
}
