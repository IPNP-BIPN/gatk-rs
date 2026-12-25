#!/bin/bash
# record.sh GATK_CHECKOUT GATK_JAR OUT [TESTS]
#
# Runs the GATK integration tests named in TESTS (record.txt beside this script, a Class#method per
# line) with Record.java writing down each command they give GATK's Main and the files it reads.
# `test_resources.py record --gatk GATK OUT` folds what this leaves in OUT into recorded.json and inputs/.
#
# GATK_CHECKOUT is the tag GATK_JAR was built from, its LFS files fetched; it is only read, and the
# container mounts it read-only. A JDK 17 compiles the tests against that jar and the test libraries
# Gradle cached when GATK was last built ($GRADLE_CACHE). They run in $IMAGE, the oracle's unless set.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
gatk=$(cd "$1" && pwd)
jar=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
mkdir -p "$3"
out=$(cd "$3" && pwd)
tests=${4:-$here/record.txt}
cache=${GRADLE_CACHE:-$HOME/.gradle/caches/modules-2/files-2.1}

build=$out/build
rm -rf "$build" "$out/tests.jsonl" "$out/files"
mkdir -p "$build/src" "$build/classes" "$build/jars"
# The versions GATK 4.7.0.0's build.gradle resolves for its testUtils and test source sets.
for library in org.testng/testng/7.7.0 org.jcommander/jcommander/1.83 com.google.jimfs/jimfs/1.1 \
  org.mockito/mockito-core/2.28.2 net.bytebuddy/byte-buddy/1.9.10 net.bytebuddy/byte-buddy-agent/1.9.10 \
  org.objenesis/objenesis/2.6 com.google.guava/guava/32.1.3-jre 'org.apache.hadoop/*/3.3.6' 'org.eclipse.jetty/*/9.4.56.v20240826'; do
  # shellcheck disable=SC2086 # the hadoop and jetty entries are patterns
  find "$cache"/$library -name '*.jar' ! -name '*-sources.jar' -exec cp {} "$build/jars/" \;
done

python3 - "$gatk" "$build" "$here/Record.java" "$tests" <<'P'
import pathlib, re, shutil, sys

gatk, build, record, tests = map(pathlib.Path, sys.argv[1:])
source = build / "src"
for tree in ("testUtils", "test"):
    shutil.copytree(gatk / "src" / tree / "java", source, dirs_exist_ok=True)
for path in source.rglob("*.java"):
    text = path.read_text(encoding="utf-8")
    # GATK's jar carries Guava, but not Jimfs, under a prefix of its own, which its methods' signatures name.
    new = re.sub(r"com\.google\.common(?!\.jimfs)", r"org.broadinstitute.hellbender.relocated.\g<0>", text)
    # A test runs even where the one it depends on fails, as a Python tool's may in the image.
    new = new.replace("dependsOnMethods =", "alwaysRun = true, dependsOnMethods =")
    # ReblockGVCFUnitTest writes its input in the working directory, which is the read-only checkout here.
    new = new.replace("new File(inputPrefix+inputSuffix)", 'new File("/work/out", inputPrefix+inputSuffix)')
    if new != text:
        path.write_text(new, encoding="utf-8")
package = source / "org/broadinstitute/hellbender"
shutil.copy(record, package)
main = (gatk / "src/main/java/org/broadinstitute/hellbender/Main.java").read_text(encoding="utf-8")
call = "return instanceMain(args, getPackageList(), getClassList(), getCommandLineName());"
assert main.count(call) == 1, "Main.instanceMain has changed"
recorded = call.replace("return instanceMain", "return Record.command(args, () -> instanceMain").replace(");", "));")
(package / "Main.java").write_text(main.replace(call, recorded), encoding="utf-8")
names, files = [], {str(package / "Main.java"), str(package / "Record.java")}
for line in tests.read_text().split():
    name, method = line.split("#")
    (path,) = source.rglob(name + ".java")
    files.add(str(path))
    names.append(".".join(path.relative_to(source).with_suffix("").parts) + "#" + method)
(build / "tests").write_text(" ".join(names))
# javac reads its arguments from this file, where a path with a space needs quotes.
(build / "files").write_text("".join('"%s"\n' % path for path in sorted(files)))
P
javac -proc:none -nowarn -encoding UTF-8 -d "$build/classes" -cp "$jar:$build/jars/*" \
  -sourcepath "$build/src" "@$build/files"

opens=$(cd "$here/.." && python3 -c 'import run_array; print(run_array.JAVA_OPENS)')
docker run --rm --init -v "$gatk:/work/fixtures:ro" -v "$out:/record" -w /work/fixtures \
  "${IMAGE:-gatk-rs-oracle:4.7.0.0}" "mkdir -p /work/out; exec java $opens -Xmx6g \
  -Djava.io.tmpdir=/work/out -cp \"/record/build/classes:\${ORACLE_CP%%:*}:/record/build/jars/*:src/test/resources\" \
  org.broadinstitute.hellbender.Record /record \$(cat /record/build/tests)"
rm -rf "$build"
