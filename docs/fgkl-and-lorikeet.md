# fgkl and Lorikeet against the callers' kernels

Issue #1391.

**Verdicts:**

- **fgkl Smith-Waterman: adopt.** Its aligner gives the golden's offset and CIGAR on all 704
  alignments, on both scalar and NEON. It agrees with the port on 32,000 synthetic alignments, and
  it is **14× faster**.
- **fgkl PairHMM: adopt, ahead of the Java-order kernel** (PR #1734). On its own it moves calls,
  in either precision: in double, 16 Mutect2 records and one GVCF record of HG002 chr20, and two
  Mutect2 calls from PASS to filtered ([below](#calls)). So it only tells which answers count, and the
  Java-order kernel computes those: the calls are the Java order's, by construction
  ([below](#the-default)). Its first verdict, kept below, was "don't adopt", on bit-identity alone.
- **Lorikeet: leave.** It is AGPL-3.0, has had no commit since 2024-01, and makes no byte claim.

The rule from the issue was that a kernel differing by one ULP is not adopted. Smith-Waterman
differs by 0 ULP on every input measured. Decision 0056 replaced that rule for the PairHMM with one on
calls: GIAB F1 not lower than GATK Java's, every oracle divergence listed and judged by Benjamin, no
speed regression.

## PairHMM under decision 0056

### The default

`--pair-hmm-implementation FASTEST_AVAILABLE`, the default, has fgkl's kernel
(`gatk_engine::pairhmm_fgkl`, fgkl at b31732c, the same rev as `fgkl-smithwaterman`) answer every
pair of a read and a haplotype, then the Java-order kernel answer again each pair that counts. Two
steps of the engine say which do not:

- `normalizeLikelihoods` raises every answer more than 4.5 below the read's best (in log10, the
  mismapping cap) to that floor. Such an answer need only be known to be below it.
- `filterPoorlyModeledEvidence` drops a read whose best answer is under a threshold. None of that
  read's answers is used.

Both comparisons allow for the kernel's error. The two kernels run the same recurrence, which only
adds and multiplies numbers that are not negative. So an answer is off by one rounding per operation
at most, 0.0013 in log10 for a read and a haplotype of 4,000 bases together in single precision, and
by what underflows, under 0.006. The margin is 0.01 on each answer compared. Longer pairs, and gap
opening qualities under 4, go to the Java order alone. So the normalised likelihoods are the Java
order's bit for bit, and nothing after them can move.

fgkl does not recompute in double precision what it loses in single: such an answer is under 10⁻⁶⁴,
which is enough to know that it does not count beside a better one, or that the filter drops the read.
Where neither holds, the Java order answers. That spares each thread the second set of matrices.

Checked with a build that computed every matrix both ways, and used fgkl from two haplotypes up:
`HaplotypeCaller` and `Mutect2` over HG002 chr20, and `HaplotypeCaller` over 20 Mb of NA12878, 195,263
matrices of 102.7 million pairs. None differs. fgkl's largest error was 3.8·10⁻⁶.

From 3 to 31 haplotypes the Java order itself answers, on a band of diagonals
(`gatk_engine::pair_hmm_band`), where the CPU computes four pairs at a time. Fewer cells are computed,
and a bound of all the others shows that the logarithm is the whole matrix's. fgkl keeps the matrices
of more haplotypes, and those from 16 up on AVX-512.

Under `--disable-symmetric-hmm-normalizing`, which DRAGEN mode sets, the reference haplotype does not
count for the best answer of the first rule, and does for the second.

The Java order runs alone below 16 haplotypes, where most answers count and fgkl gained nothing,
and where an answer below the floor can be seen: `--pair-hmm-results-file`,
`--debug-genotyper-output`, or no mismapping cap.

It runs in single precision on the widest backend the CPU has, chosen at run time: AVX-512, then
AVX2, then NEON, then scalar. `GATK_RS_FGKL_PAIRHMM=<widest|scalar|neon|avx2|avx512>-<float|double>`
picks another, for the same calls. `LOGLESS_CACHING` names the Java-order kernel alone, and
`AVX_LOGLESS_CACHING` the GKL port (#1662), which gives GATK's own `FASTEST_AVAILABLE` records on an
AVX host.

Over HG002 chr20, with 16 haplotypes or more, 48% of the pairs are computed again in the Java order.
[Entry 13 of speed/targets.md](speed/targets.md) has what that saves.

### fgkl alone

The rest of this section measures fgkl's kernel **alone**, as PR #1734 first had it, against the
Java-order kernel and the GKL port, from the release build as shipped (`--profile dist`). Data,
scripts and raw results: the throwaway branch `claude/fgkl-pairhmm-bench`, CI runs 48333943907 and
48341100350.

### Calls

| Input | fgkl, double (scalar, AVX2, AVX-512, NEON) | fgkl, float (AVX2, AVX-512, NEON) | GKL port |
| --- | --- | --- | --- |
| HaplotypeCaller and Mutect2 goldens (28 test files, every `assert_eq!` softened so each lists all its differences; x86-64) | No VCF record differs. Only debug likelihood dumps differ, in their last digits (8 assertions) | 4 records in 4 cases: DRAGEN `chr1:700` GQ 46→45, PL 48→47; Mutect2 `ECNTH` in 3 cases | 2 records in 2 cases (Mutect2), one shared with fgkl float |
| HaplotypeCaller, 4 Mb window (NA12878 chr20:10–14 Mb, 6,474 records; x86-64 and macOS) | Identical | Identical | 3 PLs differ by 1 |
| HaplotypeCaller, full chr20 (130,946 records; macOS) | Identical (scalar and NEON double) | 26 sites: QUAL, PL, AD, DP and rank sums; no GT | 47 sites: the same kind; no GT |
| HaplotypeCaller `-ERC GVCF`, HG002 full chr20 (10,797,380 records; macOS) | 1 record: 2 PLs of `<NON_REF>` (NEON; below) | Not run | Not run |
| Mutect2 tumor-only, HG002 full chr20 (138,285 records; macOS), then FilterMutectCalls | 16 records: `ECNTH` at 15, AD, DP and TLOD at 1; then 2 FILTER changes (NEON; below) | Not run | Not run |
| Mutect2 tumor-only, 4 Mb window (6,538 records), then FilterMutectCalls | Identical | `ECNTH` at 56 sites; after FilterMutectCalls 12 FILTER changes (11 `clustered_events`, 1 `germline`) and GERMQ ±1 at 56 | `ECNTH` at 60 sites, TLOD at 6; 12 FILTER changes |

The port's two kernels reproduce GATK 4.7.0.0 on the window, record for record: the Java-order kernel
equals GATK `LOGLESS_CACHING`, the GKL port equals GATK `FASTEST_AVAILABLE` on an AVX x86 host. GATK's
own two kernels differ on 3 PLs there (broadinstitute/gatk#9612).

Where fgkl float differs, the cause is the same each time: its likelihoods move by up to 1.7·10⁻⁶ in
log10, which reorders haplotypes that the Java kernel scores as tied or within 3.9·10⁻⁷ (5,634 of
109,160 reads in the goldens' traces change their best haplotype, every one of them across such a
near-tie), or pushes a value over a rounding boundary. Mutect2's `ECNTH` counts the events on each alt
allele's best-supported haplotype, so it follows those reorderings, and FilterMutectCalls'
`clustered_events` reads it (`--max-events-in-haplotype`, default 2). In double precision fgkl differs
from the Java kernel only in the last bits of some likelihoods (its final `log10`, and FMA in the
vector backends). Nothing downstream moved on the inputs above.

Records move on HG002 chr20, macOS. In `Mutect2` tumor-only, 16 of 138,285: `ECNTH` at 15 sites, and
one read more in AD, DP and TLOD at chr20:31062247. After FilterMutectCalls 58 records differ, and
two go from PASS to `clustered_events` (chr20:57561898 and 57561937). At the four sites checked,
GATK 4.7.0.0 run on that machine gives the Java-order kernel's records. The likelihoods agree to 7 digits; near-ties decide.

One record moves in the GVCF (`-ERC GVCF`) of HG002 chr20, 10,797,380 records on
macOS. At chr20:31054766 the last two PLs, `T`/`<NON_REF>` and `<NON_REF>`/`<NON_REF>`, are
8782,8483 with fgkl's double kernel, scalar or NEON. They are 8801,8505 with the Java-order kernel
and with GATK 4.7.0.0 run on that machine, and 9035,8775 with the GKL port. For one read, two alleles
tie exactly in the Java kernel and differ by 5.7·10⁻¹⁴ in fgkl's. `<NON_REF>` takes the median of the
alleles strictly below the best, so the second allele enters it: -4.89 in place of -7.14.

### GIAB

hap.py v0.3.12 (vcfeval) against HG001 v4.2.1, PASS rows. Every kernel gives the same numbers, and so
does GATK 4.7.0.0 with either of its kernels:

| Region | Type | TP | FN | FP | Recall | Precision | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 4 Mb window (x86-64 calls) | SNV | 4,842 | 36 | 10 | 0.992620 | 0.997939 | 0.995273 |
| 4 Mb window (x86-64 calls) | Indel | 772 | 8 | 3 | 0.989744 | 0.996273 | 0.992998 |
| Full chr20 (macOS calls) | SNV | 68,846 | 329 | 571 | 0.995244 | 0.991777 | 0.993508 |
| Full chr20 (macOS calls) | Indel | 9,905 | 69 | 70 | 0.993082 | 0.993217 | 0.993150 |

On full chr20 that includes fgkl float and the GKL port, whose 26 and 47 differing sites change no
decision hap.py makes. GATK Java was run on the window only.

### Speed

Wall, user and peak RSS of the whole tool, and the time inside the PairHMM (an instrumented copy of
the same build, throwaway branch), best of 5 after a discarded first run, kernels interleaved on one
host.

Linux x86-64, GitHub-hosted `ubuntu-24.04` runners, 4 vCPUs (CI run 48341100350; each tool on its own
runner, so compare kernels within a table, not across):

| Tool, window | Kernel | Wall s | User s | Peak RSS MiB | PairHMM s |
| --- | --- | --- | --- | --- | --- |
| HaplotypeCaller (Xeon Platinum 8573C, AVX-512) | Java-order (default) | 45.1 | 45.7 | 111 | 12.11 |
| | GKL port | 46.5 | 47.1 | 111 | 13.21 |
| | fgkl AVX-512 double | 34.7 | 35.2 | 126 | 1.77 |
| | fgkl AVX2 double | 34.6 | 35.1 | 118 | 1.88 |
| | fgkl AVX-512 float | 34.1 | 34.7 | 143 | 1.22 |
| | fgkl AVX2 float | 34.0 | 34.6 | 123 | 1.31 |
| | fgkl scalar double | 36.5 | 37.1 | 118 | 3.53 |
| Mutect2 (Xeon Platinum 8370C, AVX-512) | Java-order (default) | 76.3 | 76.5 | 1,113 | 24.11 |
| | GKL port | 68.6 | 68.7 | 1,113 | 17.05 |
| | fgkl AVX-512 double | 54.5 | 54.8 | 1,113 | 2.56 |
| | fgkl AVX2 double | 53.3 | 53.4 | 1,113 | 2.24 |
| | fgkl AVX-512 float | 53.7 | 53.9 | 1,113 | 1.75 |
| | fgkl AVX2 float | 52.6 | 52.8 | 1,113 | 1.54 |
| | fgkl scalar double | 55.9 | 56.1 | 1,113 | 4.31 |

The first run (48333943907, EPYC 7763 without AVX-512 for HaplotypeCaller, EPYC 9V74 for Mutect2)
agrees: HaplotypeCaller 42.4 s Java-order, 39.0 s GKL port, 34.3 s fgkl AVX2 float, 36.5 s scalar
double; Mutect2 57.3, 47.0, 42.3 and 45.0 s. The GKL port is slower than the Java-order kernel on the
8573C (13.2 s against 12.1 s in the PairHMM) although faster on both EPYCs. GATK 4.7.0.0 itself
(the Broad's image, its OpenMP AVX PairHMM, JVM start-up included) took 73.8 s on the window with its AVX kernel.

Apple M4 Max (shared with other sessions; user time tracks wall):

| Tool, input | Kernel | Wall s | User s | Peak RSS MiB | PairHMM s |
| --- | --- | --- | --- | --- | --- |
| HaplotypeCaller, window | Java-order (default) | 22.3 | 22.6 | 130 | 6.93 |
| | GKL port | 19.3 | 19.6 | 144 | 3.91 |
| | fgkl NEON float | 16.0 | 16.3 | 141 | 0.67 |
| | fgkl scalar double | 16.9 | 17.2 | 135 | 1.57 |
| Mutect2, window | Java-order (default) | 34.8 | 35.0 | 1,080 | 10.56 |
| | GKL port | 29.8 | 30.0 | 1,101 | 5.53 |
| | fgkl NEON float | 25.0 | 25.2 | 1,092 | 0.84 |
| | fgkl scalar double | 26.1 | 26.3 | 1,084 | 1.93 |
| HaplotypeCaller, full chr20 (one run each, the second of two) | Java-order (default) | 1,052.6 | 1,054.8 | 678 | 729.7 |
| | GKL port | 648.8 | 652.6 | 730 | 323.9 |
| | fgkl NEON double | 428.7 | 433.4 | 686 | 84.5 |
| | fgkl NEON float | 373.2 | 378.7 | 697 | 46.2 |
| | fgkl scalar double | 430.4 | 435.4 | 690 | 105.1 |

The PairHMM is about 30 % of HaplotypeCaller's time on the window and about 70 % on full chr20, where
deep regions dominate, so the gain for the whole tool grows with the data.

### Decision

`FASTEST_AVAILABLE` first resolved to fgkl alone, in double precision (2026-12-09), on the evidence of
NA12878 and the goldens. HG002 chr20 then moved 17 records, so it now runs ahead of the Java-order
kernel, as [above](#the-default). That keeps a little under half of what fgkl alone saves.

On an x86 host with AVX, Java GATK's `FASTEST_AVAILABLE` resolves to GKL's kernel, so neither the old
nor the new default reproduces it byte for byte there; `AVX_LOGLESS_CACHING` does. GATK's own two
kernels disagree on PLs (broadinstitute/gatk#9612).

### The cross-CPU gate

`.github/workflows/pairhmm-cross-cpu.yml` checks that the default kernel writes the same VCF whatever
the backend and CPU. It runs HaplotypeCaller and Mutect2 on the validation-data-v1 window
(chr20:10-14 Mb) with the Java-order kernel alone, then once per backend, forced through
`GATK_RS_FGKL_PAIRHMM`:

- on x86-64, scalar, AVX2 and AVX-512, on two runners;
- on arm64, scalar and NEON.

`tools/validation/backend_identity.py` then compares every output with the first, byte for byte
once decompressed. Only the header lines that name the command line or a path are left aside:
`##GATKCommandLine`, `##source` and `##reference`. Any difference fails the gate and prints the first
differing records. A difference is listed for judgment under decision 0056, never masked.

The workflow runs on a pull request that touches the kernel or `Cargo.lock`, and on main.

What the gate does not cover:

- **Full genomes.** The window is 4 Mb. Full chr20 was compared on the Mac only.
- **libm elsewhere in the pipeline.** Other code paths take `exp`, `log` and `log10` from the
  platform. Where those differ between CPUs, they can move bits that this gate attributes to no
  kernel (known-limits.md, section 3).
- **AVX-512 on every run.** Hosted x86 runners are a mix of CPUs. AVX-512 runs only where the
  runner has it; the two x86 jobs make that likelier, and a run where neither has it says so.

## The table

| | fgkl | Lorikeet |
| --- | --- | --- |
| What | PairHMM, partially determined PairHMM and Smith-Waterman kernels for GATK's native bindings: scalar, NEON, AVX2, AVX-512 | HaplotypeCaller re-implemented in Rust |
| Source read | `fulcrumgenomics/fgkl` at b31732c, v0.2.0 | `rhysnewell/Lorikeet` at 3fbbdec (2024-01-15), after v0.6.0rc1 |
| Licence | MIT | `LICENSE` says AGPL-3.0, while `Cargo.toml` says GPL-3.0 |
| Against the guard | Acceptable. `fgkl-pairhmm` and `fgkl-smithwaterman` have no dependencies, and their scalar `reference` modules port GATK's Apache-2.0 Java | **Refused** (GPL family) |
| Maintenance | Active: 0.1.0, then 0.2.0, from Fulcrum Genomics | Nothing since 2024-01, still a release candidate |
| Its claim | Double precision byte-identical to `LoglessPairHMM` in 0.1.0; sharing changes rare last digits. Smith-Waterman reproduces `SmithWatermanJavaAligner` exactly | Speed on par with the Java. No byte claim |
| PairHMM against the oracle | See below: never 0 ULP on x86-64 Linux (its final `log10`); on macOS 0 ULP only with scalar double, a table fix, and one haplotype per call | Not measured |
| Smith-Waterman against the oracle | 704/704 alignments of the golden, plus 32,000/32,000 synthetic ones against the port | Uses the `gkl` crate (see below) |
| Speed where equal | PairHMM 5.3× and 16× (macOS only); Smith-Waterman 14× | — |
| Verdict | Smith-Waterman: adopt. PairHMM: don't; speed up the port's kernel | Leave |

## How it was measured

The oracle's answers come from the pinned GATK 4.7.0.0. A harness in GATK's own package calls
`LoglessPairHMM.computeReadLikelihoodGivenHaplotypeLog10` and prints its
`doubleToRawLongBits`, because `--pair-hmm-results-file` prints `%e` and hides the last digits.
There are two corpora:

- **Real:** 220 pairs from 3 haplotype sets × 99 reads that the reference's own HaplotypeCaller
  formed on `svbp_reads.bam`.
- **Synthetic:** 20,000 pairs from `make_pairs.py` with seed 1391. Haplotypes are 1–620 bp and
  reads 1–255 bp. There are 3% mismatches, 0.5% `N`, and an indel in 1 read in 5. Base qualities are
  0–6, 60 or 93, or 2–41.

The port is bit-identical to the oracle on all 20,220 pairs, so batched results, which have no
oracle answer of their own, are compared with the port. A read-haplotype pair's answer in GATK does
not depend on the batch it came in.

Smith-Waterman is compared with the port's `smith_waterman.txt.gz` golden:

- 46 pairs × 4 parameter sets × 4 overhang strategies;
- the 2,000 first synthetic pairs, aligned as haplotype against read, with every parameter set and
  strategy, against the port.

The probe crate lives outside the repository (session notes, `fgkl-1391/`). Every timing is three
alternating runs of `/usr/bin/time -l` on an Apple M4 Max, as cycles elapsed. Wall time was noisy
because other sessions shared the machine; cycles were not.

## PairHMM: the measurements

### On x86-64 Linux: the verdict

Measured for #1433, in a `linux/amd64` container against the same oracle bits (x86-64 Java):

| Configuration | Real (220) | Synthetic (20,000) |
| --- | --- | --- |
| The port | 220, 0 ULP | 20,000, 0 ULP |
| fgkl 0.2.0, scalar double, one haplotype per call | 220 | 19,993 (7 differ, worst 256 ULP) |
| The same with the table fix below | 220 | 19,993 (the same 7) |

On Linux, `10f64.powf(x)` already compiles to `pow`, so the table fix changes nothing. The 7 are
the last step: the port's own recursion with only its final `log10` swapped for `f64::log10`
reproduces exactly those 7. The port uses `jmath::math::log10`, a port of Java's.

Upstream's answer on fulcrumgenomics/fgkl#25: every difference is within its documented tolerance
(10⁻⁹ in log10), HotSpot's `Math.pow` and `Math.log10` give different bits on x86-64 and on
aarch64, and matching one JVM's bits is not a goal. The oracle, and every golden, is x86-64 Java,
so that is the JVM the port has to match.

### On macOS (aarch64): what led to the first verdict

The rest of this section was measured on an Apple M4 Max. It explains the three causes, but its
0 ULP result does not hold on Linux.

As published (0.2.0), against the oracle's bits:

| Configuration | Real (220) | Synthetic (20,000) |
| --- | --- | --- |
| The port | 220, 0 ULP | 20,000, 0 ULP |
| fgkl `reference` (its scalar port of the Java) | 220 | 19,962 (38 differ, worst 128 ULP) |
| fgkl scalar double, one pair per call | 220 | 19,962 (38 differ, worst 128 ULP) |
| fgkl NEON double, one pair per call | 219 (worst 8 ULP) | 19,918 (82 differ, worst 128 ULP) |
| fgkl scalar or NEON float | 30 | about 7,650 (worst 5.5·10¹⁰ ULP) |

### Three causes, each isolated

1. **The tables: `10f64.powf(x)`.** `model.rs` builds the error-probability and match-to-match
   tables with a literal base of 10, and the compiler does not compute that as `pow(10, x)`. The
   port builds its tables with `std::hint::black_box(10f64).powf(x)` for this reason. Swapping the
   final `log10` for Java's (`jmath`) changes nothing: still 38 differ. Adding `black_box` to the
   four `powf` calls in a scratch copy makes fgkl's reference 20,220/20,220 identical on macOS. On
   Linux the compiler already calls `pow`, and the final `log10` differs instead (see above).

2. **Fused multiply-add in every SIMD backend.** Vector `mul_add` is `vfmaq_f64` on NEON and
   `_mm*_fmadd_pd` on AVX2 and AVX-512. It rounds once where Java's `a * b + c` rounds twice. The
   scalar backend does not fuse. With the tables fixed:

   | With the table fix | Real (220) | Synthetic (20,000) |
   | --- | --- | --- |
   | fgkl `reference` | 220 | 20,000 |
   | fgkl scalar double, one pair per call | 220 | 20,000 |
   | fgkl NEON double, one pair per call | 219 (worst 8 ULP) | 19,933 (67 differ, worst 16 ULP) |

   NEON, AVX2 and AVX-512 double are therefore out under the rule, and so is float.

3. **The prefix shared between haplotypes.** A call with several haplotypes always shares forward
   columns over their common prefix. `Config.share_suffixes` controls only the suffix half.
   `kernel.rs:641` rescales the shared state by `src.hap_len / hap_len`. GATK seeds each haplotype
   with `2^1020 / its own length`, so the rescale rounds. With the tables fixed and sharing off:
   - every read of a chunk against one haplotype differs on 0 of 6,400 pairs;
   - one read against 16 haplotypes differs on 4 of 6,400, each by 1 ULP, and each is exact when
     computed alone;
   - 16 × 16 batches differ on 180 of 320,000 (worst 512 ULP), and on 211 with sharing on.

   **The exact shape on macOS is one haplotype per call, with all of a region's reads in it**:
   **320,000/320,000** synthetic and **3,472/3,472** real batched pairs identical to the port,
   0 ULP.

### Speed, where the bits are equal (macOS)

| Shape | The port | fgkl scalar double (tables fixed) | Ratio |
| --- | --- | --- | --- |
| One pair per call, synthetic set × 3 (917 M cells) | 36.3–37.4 G cycles | 6.91–7.01 G | **5.3×** |
| Reads of each chunk of 16 against one haplotype per call, 2,000 pairs (32,000 likelihoods) | 18.8–19.1 G | 1.15–1.19 G | **16×** |

The port runs at about 40 cycles per cell. fgkl's scalar kernel does the same operations in the
same order, apart from its last `log10`, so 5–16× is within reach of the port's own kernel without
SIMD and without losing a bit: no matrices allocated per pair, and the tables built once per read.

## Smith-Waterman: the measurements

| Input | Result |
| --- | --- |
| The golden: 46 pairs × 4 parameter sets × 4 strategies, scalar and NEON | 704/704 alignments identical (offset and CIGAR). The 32 empty-reference and empty-alternate rows are refused by both sides; GATK throws `IllegalArgumentException` and fgkl returns `sequences must be non-empty` |
| 2,000 synthetic pairs × 16 settings (32,000 alignments), against the port | 32,000/32,000 identical. Both sides wrote the same 558,874 characters |
| Speed on those 32,000 alignments | The port 9.35–9.43 G cycles; fgkl (NEON) 0.67 G: **14×** |

Smith-Waterman is integer arithmetic, so FMA and the tables do not touch it.

## What adopting would take

Smith-Waterman only. It is integer arithmetic, so the platform's libm does not touch it. #1433
adds `fgkl-smithwaterman` at a pinned commit, the way bwa-mem4 is pinned. `Aligner::new` picks the
widest backend the CPU has, so x86-64 CI runs AVX2 or AVX-512 against the goldens and covering
arrays of HaplotypeCaller and Mutect2.

PairHMM: see [PairHMM under decision 0056](#pairhmm-under-decision-0056).

## Why Lorikeet is left

- The project's licence guard refuses GPL-family source.
- It reimplements the HaplotypeCaller algorithm and does not port its bytes.
- Its PairHMM and Smith-Waterman are the `gkl` crate 0.1.1 (philipc/gkl-rs, Apache-2.0), a binding
  to Intel GKL's AVX C kernels. Those are the vectorised kernels #251 compares with
  `LoglessPairHMM`, so there is nothing new to measure.
- The port's corpus already holds the reference's own HaplotypeCaller rows, so Lorikeet adds little
  as a source of test cases.
