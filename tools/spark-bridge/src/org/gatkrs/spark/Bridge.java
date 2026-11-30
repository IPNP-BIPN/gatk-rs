package org.gatkrs.spark;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.EOFException;
import java.io.File;
import java.io.IOException;
import java.io.Serializable;
import java.net.InetAddress;
import java.net.ServerSocket;
import java.net.Socket;
import java.net.SocketTimeoutException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;

import org.apache.spark.Partitioner;
import org.apache.spark.SparkConf;
import org.apache.spark.SparkFiles;
import org.apache.spark.TaskContext;
import org.apache.spark.api.java.JavaPairRDD;
import org.apache.spark.api.java.JavaRDD;
import org.apache.spark.api.java.JavaSparkContext;

import scala.Tuple2;

/**
 * Runs a gatk-rs tool on a Spark master. The gatk-rs binary is the driver: it owns the stage
 * graph and asks this process for one stage at a time over a loopback socket. Spark schedules
 * each stage's tasks and shuffles what they emit; a task pipes its partition through the same
 * binary, started with {@code GATK_RS_SPARK_TASK} set.
 *
 * <p>Usage, through spark-submit: {@code Bridge <gatk-rs binary> <the tool's command line>}.
 */
public final class Bridge {
    static final String TASK_ENV = "GATK_RS_SPARK_TASK";
    static final String BRIDGE_ENV = "GATK_RS_SPARK_BRIDGE";
    /** Test hook, {@code <dir>:<stage>:<partition>}: that task's process is killed once. */
    static final String FAIL_ONCE_ENV = "GATK_RS_SPARK_FAIL_ONCE";

    private Bridge() {}

    public static void main(final String[] args) throws Exception {
        final String binary = new File(args[0]).getCanonicalPath();
        final String[] toolArgs = Arrays.copyOfRange(args, 1, args.length);
        final JavaSparkContext context = new JavaSparkContext(
                new SparkConf().setAppName("gatk-rs " + (toolArgs.length > 0 ? toolArgs[0] : "")));
        context.addFile(binary);
        final Setup setup = new Setup(new File(binary).getName(), toolArgs,
                new File(".").getCanonicalPath());
        int status;
        try (ServerSocket server = new ServerSocket(0, 1, InetAddress.getLoopbackAddress())) {
            final List<String> command = new ArrayList<>();
            command.add(binary);
            command.addAll(Arrays.asList(toolArgs));
            final ProcessBuilder builder = new ProcessBuilder(command).inheritIO();
            builder.environment().put(BRIDGE_ENV, String.valueOf(server.getLocalPort()));
            builder.environment().remove(TASK_ENV);
            final Process driver = builder.start();
            // The driver connects when it reaches its stage graph; it may fail before that.
            server.setSoTimeout(500);
            Socket socket = null;
            while (socket == null && driver.isAlive()) {
                try {
                    socket = server.accept();
                } catch (final SocketTimeoutException again) {
                    // Still starting.
                }
            }
            if (socket != null) {
                try (Socket open = socket) {
                    serve(context, setup, open);
                }
            }
            status = driver.waitFor();
        }
        context.stop();
        System.exit(status);
    }

    /** What every task needs to start the binary as the driver was started. */
    static final class Setup implements Serializable {
        private static final long serialVersionUID = 1L;
        final String fileName;
        final String[] args;
        final String directory;

        Setup(final String fileName, final String[] args, final String directory) {
            this.fileName = fileName;
            this.args = args;
            this.directory = directory;
        }
    }

    /** A stage's output partitions, and one more for the frames bound for the driver. */
    static final class Targets extends Partitioner {
        private static final long serialVersionUID = 1L;
        private final int partitions;

        Targets(final int partitions) {
            this.partitions = partitions;
        }

        @Override
        public int numPartitions() {
            return partitions + 1;
        }

        @Override
        public int getPartition(final Object key) {
            final int target = (Integer) key;
            return target < 0 ? partitions : target;
        }

        @Override
        public boolean equals(final Object other) {
            return other instanceof Targets && ((Targets) other).partitions == partitions;
        }

        @Override
        public int hashCode() {
            return partitions;
        }
    }

    /** The driver's requests: 1 runs a stage, 2 forgets a dataset, 0 (or the end) stops. */
    static void serve(final JavaSparkContext context, final Setup setup, final Socket socket)
            throws IOException {
        final DataInputStream in = new DataInputStream(new BufferedInputStream(socket.getInputStream()));
        final DataOutputStream out = new DataOutputStream(new BufferedOutputStream(socket.getOutputStream()));
        final Map<Integer, JavaPairRDD<Integer, byte[]>> datasets = new HashMap<>();
        int nextId = 0;
        while (true) {
            final int op = in.read();
            if (op <= 0) {
                return;
            }
            if (op == 2) {
                datasets.remove(in.readInt());
                continue;
            }
            final String name = in.readUTF();
            final byte[] blob = readBytes(in);
            final int kind = in.readByte();
            final List<byte[]> descriptors = new ArrayList<>();
            JavaPairRDD<Integer, byte[]> first = null;
            JavaPairRDD<Integer, byte[]> second = null;
            if (kind == 0) {
                final int count = in.readInt();
                for (int i = 0; i < count; i++) {
                    descriptors.add(readBytes(in));
                }
            } else {
                first = datasets.get(in.readInt());
                if (kind == 2) {
                    second = datasets.get(in.readInt());
                }
            }
            final int partitions = in.readInt();
            try {
                final JavaPairRDD<Integer, byte[]> shuffled =
                        stage(context, setup, name, blob, kind, descriptors, first, second, partitions);
                final List<Tuple2<Integer, byte[]>> collected =
                        shuffled.collectPartitions(new int[] {partitions})[0];
                int id = -1;
                if (partitions > 0) {
                    id = nextId++;
                    datasets.put(id, shuffled);
                }
                out.writeByte(0);
                out.writeInt(id);
                out.writeInt(collected.size());
                for (final Tuple2<Integer, byte[]> frame : collected) {
                    out.writeInt(frame._2().length);
                    out.write(frame._2());
                }
            } catch (final Exception failure) {
                String message = String.valueOf(failure.getMessage());
                message = message.length() > 20000 ? message.substring(0, 20000) : message;
                out.writeByte(1);
                out.writeUTF(failure.getClass().getName() + ": " + message);
            }
            out.flush();
        }
    }

    static JavaPairRDD<Integer, byte[]> stage(
            final JavaSparkContext context, final Setup setup, final String name, final byte[] blob,
            final int kind, final List<byte[]> descriptors, final JavaPairRDD<Integer, byte[]> first,
            final JavaPairRDD<Integer, byte[]> second, final int partitions) {
        final Targets targets = new Targets(partitions);
        final JavaRDD<Tuple2<Integer, byte[]>> emitted;
        if (kind == 0) {
            // One descriptor a partition.
            emitted = context.parallelize(descriptors, Math.max(descriptors.size(), 1))
                    .mapPartitions(input -> task(setup, name, blob, partitions, 0, input, null));
        } else {
            // The last partition of a dataset holds what went to the driver: no task reads it.
            final int last = first.getNumPartitions() - 1;
            if (second == null) {
                emitted = first.values().mapPartitions(input ->
                        TaskContext.getPartitionId() == last
                                ? new ArrayList<Tuple2<Integer, byte[]>>().iterator()
                                : task(setup, name, blob, partitions, 1, input, null));
            } else {
                emitted = first.values().zipPartitions(second.values(), (a, b) ->
                        TaskContext.getPartitionId() == last
                                ? new ArrayList<Tuple2<Integer, byte[]>>().iterator()
                                : task(setup, name, blob, partitions, 2, a, b));
            }
        }
        return emitted.mapToPair(frame -> frame).partitionBy(targets);
    }

    /** One task: its input into the binary's stdin, its frames out of its stdout. */
    static Iterator<Tuple2<Integer, byte[]>> task(
            final Setup setup, final String name, final byte[] blob, final int partitions,
            final int kind, final Iterator<byte[]> first, final Iterator<byte[]> second)
            throws IOException {
        final int partition = TaskContext.getPartitionId();
        final File binary = new File(SparkFiles.get(setup.fileName));
        if (!binary.canExecute() && !binary.setExecutable(true)) {
            throw new IOException("cannot make " + binary + " executable");
        }
        final List<String> command = new ArrayList<>();
        command.add(binary.getPath());
        command.addAll(Arrays.asList(setup.args));
        final ProcessBuilder builder = new ProcessBuilder(command)
                .redirectError(ProcessBuilder.Redirect.INHERIT);
        builder.environment().put(TASK_ENV, "1");
        builder.environment().remove(BRIDGE_ENV);
        // Paths on the command line are the driver's: run where it runs, on the shared file system.
        final File directory = new File(setup.directory);
        if (directory.isDirectory()) {
            builder.directory(directory);
        }
        final Process process = builder.start();
        final boolean kill = failOnce(name, partition);
        try (DataOutputStream stdin = new DataOutputStream(
                new BufferedOutputStream(process.getOutputStream(), 1 << 20))) {
            stdin.writeUTF(name);
            stdin.writeInt(blob.length);
            stdin.write(blob);
            stdin.writeInt(partition);
            stdin.writeInt(partitions);
            stdin.writeByte(kind);
            copy(first, stdin);
            if (second != null) {
                stdin.writeInt(-1);
                copy(second, stdin);
            }
        }
        final DataInputStream stdout = new DataInputStream(
                new BufferedInputStream(process.getInputStream(), 1 << 20));
        return new Iterator<Tuple2<Integer, byte[]>>() {
            private boolean sent;
            private Tuple2<Integer, byte[]> next = advance();

            private Tuple2<Integer, byte[]> advance() {
                try {
                    if (kill && sent) {
                        // What a task sent before it died must not reach the next stage.
                        process.destroyForcibly().waitFor();
                        throw new IOException("gatk-rs task " + name + " " + partition
                                + " killed by " + FAIL_ONCE_ENV);
                    }
                    sent = true;
                    final int target;
                    try {
                        target = stdout.readInt();
                    } catch (final EOFException end) {
                        final int status = process.waitFor();
                        if (status != 0) {
                            throw new IOException("gatk-rs task " + name + " " + partition
                                    + " exited with status " + status);
                        }
                        return null;
                    }
                    final byte[] frame = readBytes(stdout);
                    return new Tuple2<>(target, frame);
                } catch (final IOException | InterruptedException failure) {
                    process.destroyForcibly();
                    throw new RuntimeException(failure);
                }
            }

            @Override
            public boolean hasNext() {
                return next != null;
            }

            @Override
            public Tuple2<Integer, byte[]> next() {
                if (next == null) {
                    throw new NoSuchElementException();
                }
                final Tuple2<Integer, byte[]> current = next;
                next = advance();
                return current;
            }
        };
    }

    private static boolean failOnce(final String stage, final int partition) throws IOException {
        final String spec = System.getenv(FAIL_ONCE_ENV);
        if (spec == null) {
            return false;
        }
        final String[] parts = spec.split(":");
        return parts.length == 3 && parts[1].equals(stage)
                && Integer.parseInt(parts[2]) == partition
                && new File(parts[0], stage + "-" + partition).createNewFile();
    }

    private static void copy(final Iterator<byte[]> frames, final DataOutputStream out)
            throws IOException {
        while (frames.hasNext()) {
            final byte[] frame = frames.next();
            out.writeInt(frame.length);
            out.write(frame);
        }
    }

    private static byte[] readBytes(final DataInputStream in) throws IOException {
        final byte[] bytes = new byte[in.readInt()];
        in.readFully(bytes);
        return bytes;
    }
}
