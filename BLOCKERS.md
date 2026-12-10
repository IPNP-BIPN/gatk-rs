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
- **Decided (2026-12-10).** No fix in htsjdk-rs: decision 0056 retires it. The CRAM read path
  goes to noodles-cram at step A7 of the migration, and the threading is measured there, against
  these numbers. No interim cap in gatk-rs. The throwaway branches (htsjdk-rs
  `revert/cram-read-ahead`, `measure/cram-no-read-ahead-306f739`; gatk-rs
  `deps/htsjdk-rs-no-cram-read-ahead`, `perf/cram-serial-decode`) wait for Benjamin's word to be
  deleted.

## GRCh38 for the bwa-mem4 index check

- **Blocked on.** A download of about 1 GB, which needs Benjamin's go-ahead.
