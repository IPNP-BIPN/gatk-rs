package org.broadinstitute.hellbender.utils.bwa;

/** The native method of gatk-bwamem-jni's class of this name that the tests here call. */
public final class BwaMemIndex {
    private BwaMemIndex() {}

    public static native boolean createIndexImageFile(String indexPrefix, String imageName);
}
