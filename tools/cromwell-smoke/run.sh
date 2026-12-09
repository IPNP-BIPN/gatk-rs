#!/usr/bin/env bash
# Runs remote_inputs.wdl under Cromwell's local backend with the port's image and with GATK
# 4.7.0.0's, then compares the outputs (compare.py). Nothing is pushed anywhere; both images are
# local.
#
#   tools/cromwell-smoke/run.sh CROMWELL_JAR PORT_IMAGE [ORACLE_IMAGE]
#
# Tested with Cromwell 91; 92's local backend refuses the `docker` runtime attribute. Needs Docker
# and Java 17 (JAVA=/path/to/java if `java` is older). ORACLE_IMAGE defaults to tools/oracle's
# gatk-rs-oracle:4.7.0.0.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cromwell="$1"
port="$2"
oracle="${3:-gatk-rs-oracle:4.7.0.0}"
work="$(mktemp -d)"
cd "$work"

run() {
  local name="$1" inputs="$2"
  echo "$inputs" > "$name.inputs.json"
  "${JAVA:-java}" -Dbackend.providers.Local.config.root="$work/$name-executions" \
    -jar "$cromwell" run "$here/remote_inputs.wdl" \
    --inputs "$name.inputs.json" --metadata-output "$name.metadata.json" > "$name.log" 2>&1 \
    || { tail -50 "$name.log"; exit 1; }
}

run port "{\"RemoteInputs.docker\": \"$port\", \"RemoteInputs.gatk\": \"gatk-rs\", \"RemoteInputs.picard\": \"\"}"
run oracle "{\"RemoteInputs.docker\": \"$oracle\", \"RemoteInputs.gatk\": \"python3 /opt/gatk/gatk\", \"RemoteInputs.picard\": \"python3 /opt/gatk/gatk\"}"
python3 "$here/compare.py" port.metadata.json oracle.metadata.json
echo "work directory: $work"
