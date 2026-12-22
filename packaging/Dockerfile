# The image to run gatk-rs in, e.g. as a WDL task's `docker:`. It is not the oracle image
# (tools/oracle), which runs GATK itself.
#
#   docker build -f packaging/Dockerfile -t gatk-rs .
#   docker run --rm -v "$PWD":/data -w /data gatk-rs gatk-rs HaplotypeCaller -R ref.fa -I in.bam -O out.g.vcf.gz -ERC GVCF
#
# `gatk` is opt-in, for a WDL task that calls `gatk` by name (docs/drop-in.md):
#
#   docker build -f packaging/Dockerfile --build-arg GATK_ALIAS=1 -t gatk-rs-as-gatk .
#
# It carries `gatk-rs` and, beside it, picard-rs's 121 Picard tools, so `gatk-rs MarkDuplicates ...` runs
# as it does in broadinstitute/gatk, where Picard is in the jar. The image has bash, because
# Cromwell runs a task's script with it, and R with ggplot2 and cowplot, which draw the plots
# (docs/plots.md). It has no JVM or Python: the tools that need those refuse with a message
# (docs/drop-in.md).

# Pinned toolchain: 1.99 and 1.100 miscompile SplitVcfs in release.
FROM rust:1.98.0-bookworm AS build
# picard-rs at a pinned revision; isal-sys builds ISA-L with autotools and nasm.
# This revision (picard-rs remote-io/object-store) reads `--INPUT x` as GATK does (picard-rs #544)
# and stages gs://, s3:// and http(s):// paths; move it to main once that branch is merged.
ARG PICARD_RS_REV=54fc3ba4fcdeea29989a13bfa2fa199273f8d9de
RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends cmake nasm autoconf automake libtool \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src/gatk-rs
COPY . .
RUN cargo build --profile dist --locked -p gatk-cli \
 && install -D target/dist/gatk-rs /out/gatk-rs
# --build-arg CARGO_BUILD_JOBS=4 where 121 fat-LTO links at once run out of memory (8 GB Docker).
ARG CARGO_BUILD_JOBS
RUN git clone -q https://github.com/IPNP-BIPN/picard-rs /src/picard-rs \
 && cd /src/picard-rs && git checkout -q "$PICARD_RS_REV" \
 && cargo build --profile dist --locked \
 && for src in crates/picard-analysis/src/bin/*.rs; do \
      install "target/dist/$(basename "$src" .rs)" /out/; \
    done

FROM debian:bookworm-slim
ARG GATK_ALIAS=0
RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends bash ca-certificates procps \
      r-base-core r-cran-ggplot2 r-cran-cowplot \
 && rm -rf /var/lib/apt/lists/* \
 && Rscript -e 'for (p in c("ggplot2", "cowplot")) library(p, character.only=TRUE)'
COPY --from=build /out/ /usr/local/bin/
COPY LICENSE NOTICE THIRD-PARTY-NOTICES /usr/share/doc/gatk-rs/
# broadinstitute/gatk keeps its launcher at /gatk/gatk, and some WDLs call it by that path.
RUN gatk-rs --version \
 && if [ "$GATK_ALIAS" = 1 ]; then ln -s gatk-rs /usr/local/bin/gatk && gatk --version \
      && mkdir -p /gatk && ln -s /usr/local/bin/gatk /gatk/gatk; fi
CMD ["bash"]
