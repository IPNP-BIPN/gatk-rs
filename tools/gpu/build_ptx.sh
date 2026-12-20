#!/bin/sh
# Builds crates/gatk-engine/src/gpu/kernels.ptx from the Rust kernels (crates/gatk-gpu-kernels),
# in Rust-CUDA's own image (LLVM 7, libNVVM, CUDA 12.8), pinned by digest. No NVIDIA device or
# driver is needed to compile. The toolchain, the registry and the build tree live in named
# volumes, so a second run is quick and nothing is written to the checkout but the PTX.
#
# The digest is what `:main` pointed at on 2026-11-30. Rust-CUDA tags no release, so a rebuild of
# `:main` leaves this version untagged and its owner may delete it: if the pull fails, build the
# image from Rust-CUDA's container/ubuntu24-cuda12/Dockerfile at the revision Cargo.toml names.
# The image is 17 GiB unpacked.
#
#   tools/gpu/build_ptx.sh          build and write kernels.ptx
#   tools/gpu/build_ptx.sh --check  compile the kernels again from nothing and fail if the
#                                   versioned kernels.ptx is not, byte for byte, what comes out
set -eu

IMAGE=ghcr.io/rust-gpu/rust-cuda-ubuntu24-cuda12@sha256:814b14f82c26d2d778ce3dc702ca412d22b501b88bdc2f20b77ee00b0405cb13
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
PTX=crates/gatk-engine/src/gpu/kernels.ptx
BUILD='cargo build --release --locked'

if [ "${1:-}" = "--check" ]; then
    cp "$ROOT/$PTX" "$ROOT/$PTX.versioned"
    trap 'mv "$ROOT/$PTX.versioned" "$ROOT/$PTX"' EXIT
    rm "$ROOT/$PTX"
    # Forget the device build and the build script's run, so the PTX is compiled, not copied.
    # The backend itself stays built: it is Rust-CUDA's, pinned, and takes minutes.
    BUILD="rm -rf /target/cuda-builder/nvptx64-nvidia-cuda /target/release/build/gatk-cuda-kernels-build-* /target/release/.fingerprint/gatk-cuda-kernels-build-* && $BUILD"
fi

docker run --rm \
    -v "$ROOT":/work \
    -v gatk-rs-cuda-rustup:/root/.rustup \
    -v gatk-rs-cuda-cargo:/root/.cargo/registry \
    -v gatk-rs-cuda-git:/root/.cargo/git \
    -v gatk-rs-cuda-target:/target \
    -e CARGO_TARGET_DIR=/target \
    -w /work/tools/gpu/cuda-kernels \
    --entrypoint /bin/sh \
    "$IMAGE" -c "$BUILD"

if [ "${1:-}" = "--check" ]; then
    cmp "$ROOT/$PTX" "$ROOT/$PTX.versioned"
    echo "kernels.ptx is what the Rust kernels compile to"
fi
