#!/bin/bash
# Builds gatk-rs-spark-bridge.jar against the Spark in a jar that has it: build.sh SPARK_JARS [OUT]
# SPARK_JARS: a directory of Spark's jars, or one jar bundling them (the GATK package jar does).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
spark=$1
out=${2:-$here/gatk-rs-spark-bridge.jar}
classpath=$spark; [ -d "$spark" ] && classpath="$spark/*"
classes=$(mktemp -d)
trap 'rm -r "$classes"' EXIT
javac --release 8 -nowarn -cp "$classpath" -d "$classes" "$here"/src/org/gatkrs/spark/*.java
jar cf "$out" -C "$classes" .
echo "$out: $(wc -c < "$out") bytes"
