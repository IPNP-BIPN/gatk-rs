#!/usr/bin/env bash
# The port's linux binary, which run_array.py runs INSIDE the oracle image: built in Docker from a
# tree, for the image's architecture, with the pinned toolchain and the shipped `dist` profile.
#
#     tools/coverage/build_port_linux.sh arm64 <cargo-target-dir> [tree]
#     tools/coverage/build_port_linux.sh amd64 <cargo-target-dir> [tree]
#
# The container is always the docker host's own architecture; the other one is cross-compiled with
# Debian's gcc for it, because an emulated build runs out of memory. The target directory is
# cargo's: outside the tree, and one per tree, since two trees mounted at one /src and sharing a
# target get each other's artefacts. The binary's path is the last line printed.
set -euo pipefail
usage="usage: build_port_linux.sh arm64|amd64 <cargo-target-dir> [tree]"
arch=${1:?$usage}
target=${2:?$usage}
tree=$(cd "${3:-$(dirname "$0")/../..}" && pwd)
case $arch in
  arm64) triple=aarch64-unknown-linux-gnu ;;
  amd64) triple=x86_64-unknown-linux-gnu ;;
  *) echo "$usage" >&2; exit 2 ;;
esac
host=$(docker version --format '{{.Server.Arch}}')
mkdir -p "$target/cargo-registry" "$target/cargo-git"
target=$(cd "$target" && pwd)
toolchain=$(sed -n 's/^channel = "\(.*\)"/\1/p' "$tree/rust-toolchain.toml")

cross=()
setup="true"
if [ "$arch" != "$host" ]; then
  gnu=${triple%%-*}-linux-gnu
  env=$(echo "$triple" | tr 'a-z-' 'A-Z_')
  cc=$(echo "$triple" | tr '-' '_')
  cross=(-e "CARGO_TARGET_${env}_LINKER=$gnu-gcc" -e "CC_$cc=$gnu-gcc" -e "CXX_$cc=$gnu-g++" -e "AR_$cc=$gnu-ar")
  pkg=${gnu//_/-}
  setup="apt-get update -qq && apt-get install -y -qq gcc-$pkg g++-$pkg libc6-dev-$arch-cross >/dev/null && rustup target add $triple"
fi

docker run --rm --platform "linux/$host" --memory 24g \
  -v "$tree":/src:ro -v "$target":/target \
  -v "$target/cargo-registry":/usr/local/cargo/registry -v "$target/cargo-git":/usr/local/cargo/git \
  -e CARGO_TARGET_DIR=/target -e CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-4}" ${cross[@]+"${cross[@]}"} \
  -w /src "rust:$toolchain-bookworm" \
  sh -c "$setup && cargo build --locked --profile dist -p gatk-cli --target $triple"

# The binary has to start in the oracle image of its architecture, on that image's glibc. Named by
# the architecture alone: GATK_RS_ORACLE_IMAGE may be exported for the other one.
image=gatk-rs-oracle$([ "$arch" = amd64 ] || echo "-$arch"):4.7.0.0
docker run --rm --platform "linux/$arch" --memory 2g -v "$target/$triple/dist":/port:ro "$image" \
  "/port/gatk --version" >&2
echo "$target/$triple/dist/gatk"
