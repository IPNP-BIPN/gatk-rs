# Blockers

Work that cannot go on without a decision or data that the port's authors do not have. Each entry
says what is blocked, why, and what unblocks it. Remove an entry when it is resolved.

## CRAM read-ahead threads slow CountReads.cram on Linux (2026-12-10)

- **What.** CountReads on the pinned chr20 CRAM uses 135 s of CPU on Linux x86-64 against GATK's
  58 s, and 149 s against 57 s on arm64. On one core the port uses 52 s and 54 s.
- **Why.** htsjdk-rs commit b318556 (in the pinned rev 306f739) sends each container's
  decompression to the global rayon pool, while decoding stays on the reader's thread. Idle
  workers spin between the short jobs. Measured: 1 thread 53 s wall / 53 s CPU, 4 threads 103 s
  / 160 s on arm64.
- **Blocked on.** The clean fix is inside htsjdk-rs, which decision 0056 retires. Benjamin
  decides between a fix in htsjdk-rs (the branch `revert/cram-read-ahead` exists, unmerged)
  and a cap from gatk-rs.

## GRCh38 for the bwa-mem4 index check

- **Blocked on.** A download of about 1 GB, which needs Benjamin's go-ahead.
