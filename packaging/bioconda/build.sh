#!/bin/bash
set -euxo pipefail
# The `dist` profile is the one the release ships and speed.yml measures.
cargo build --profile dist --locked -p gatk-cli
install -Dm755 target/dist/gatk "${PREFIX}/bin/gatk"
