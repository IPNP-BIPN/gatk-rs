package io.github.ipnpbipn.gatkrs;

import java.util.zip.DataFormatException;
import java.util.zip.Inflater;

/**
 * A raw-inflate {@link Inflater} for the way BGZF uses one: {@code reset}, {@code setInput} with a
 * whole block, one {@code inflate} into a buffer sized for it.
 */
public final class RustInflater extends Inflater {
    private byte[] input = new byte[0];
    private int offset;
    private int length;
    private boolean finished;

    public RustInflater() {
        super(true);
        RustNativeLibrary.load();
    }

    @Override
    public void setInput(final byte[] b, final int off, final int len) {
        input = b;
        offset = off;
        length = len;
        finished = false;
    }

    @Override
    public int inflate(final byte[] b, final int off, final int len) throws DataFormatException {
        if (finished || length == 0) return 0;
        final int n;
        try {
            n = inflateNative(input, offset, length, b, off, len);
        } catch (final IllegalStateException e) {
            throw new DataFormatException(e.getMessage());
        }
        if (n < 0) throw new DataFormatException("the inflated block is longer than the " + len + " bytes given for it");
        finished = true;
        return n;
    }

    @Override
    public int inflate(final byte[] b) throws DataFormatException {
        return inflate(b, 0, b.length);
    }

    @Override
    public boolean finished() {
        return finished;
    }

    @Override
    public boolean needsInput() {
        return length == 0 || finished;
    }

    @Override
    public void reset() {
        input = new byte[0];
        length = 0;
        finished = false;
    }

    @Override
    public void end() {
        reset();
        super.end();
    }

    private static native int inflateNative(byte[] in, int inOffset, int inLength, byte[] out, int outOffset, int outCapacity);
}
