package io.github.ipnpbipn.gatkrs;

import java.util.Arrays;
import java.util.zip.Deflater;

/**
 * A raw-deflate {@link Deflater} that writes GKL's {@code IntelDeflater} bytes at every level, on
 * any CPU, for the way BGZF uses one: {@code reset}, {@code setInput}, {@code finish}, one
 * {@code deflate} into a buffer large enough. Input is compressed in one piece at the first
 * {@code deflate} after {@code finish}; before {@code finish} there is no output, which a
 * {@code Deflater} is allowed to say. When the result does not fit, nothing is written and
 * {@link #finished()} stays false, which is what makes htsjdk store the block instead.
 */
public final class RustDeflater extends Deflater {
    private final int level;
    private byte[] input = new byte[0];
    private int inputLength;
    private boolean finishCalled;
    private boolean finished;

    public RustDeflater(final int level) {
        super(level, true);
        this.level = level;
        RustNativeLibrary.load();
    }

    @Override
    public void setInput(final byte[] b, final int off, final int len) {
        if (inputLength + len > input.length) input = Arrays.copyOf(input, Math.max(inputLength + len, input.length * 2));
        System.arraycopy(b, off, input, inputLength, len);
        inputLength += len;
    }

    @Override
    public void finish() {
        finishCalled = true;
    }

    @Override
    public int deflate(final byte[] b, final int off, final int len, final int flush) {
        if (!finishCalled || finished) return 0;
        final int n = deflateNative(input, 0, inputLength, level, b, off, len);
        if (n < 0) return 0;
        finished = true;
        return n;
    }

    @Override
    public boolean finished() {
        return finished;
    }

    @Override
    public boolean needsInput() {
        return !finishCalled;
    }

    @Override
    public void reset() {
        inputLength = 0;
        finishCalled = false;
        finished = false;
    }

    @Override
    public void end() {
        input = new byte[0];
        reset();
        super.end();
    }

    private static native int deflateNative(byte[] in, int inOffset, int inLength, int level, byte[] out, int outOffset, int outCapacity);
}
