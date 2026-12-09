# The drift oracle: the pinned oracle image (tools/oracle) with its GATK jar swapped for one built
# from upstream source. Everything else, the JDK, the probe, the entry point, stays the pinned
# image's, so a suite that passes under gatk-rs-oracle:4.7.0.0 and fails here fails because of the
# jar and nothing else.
#
#     docker build --platform linux/amd64 -t gatk-rs-drift:head \
#       --build-arg JAR=oracle.jar -f tools/drift/Dockerfile <dir holding oracle.jar>
#
# tools/drift/drift.py builds the jar and calls this; see tools/drift/README.md.

ARG BASE=gatk-rs-oracle:4.7.0.0
FROM ${BASE}

ARG JAR=oracle.jar
COPY ${JAR} /opt/drift/gatk-package-local.jar

ENV GATK_JAR=/opt/drift/gatk-package-local.jar
ENV GATK_LOCAL_JAR=/opt/drift/gatk-package-local.jar
ENV ORACLE_CP=/opt/drift/gatk-package-local.jar:/opt/oracle/classes

# drift.py builds every jar with -DversionOverride=4.7.0.0, because the version is written into
# headers (@PG VN, ##GATKCommandLine) that every golden carries: without the override each one would
# diverge on the version string alone. The probe still checks the jar answers to that version.
WORKDIR /opt/oracle
RUN rm -rf classes && mkdir classes && javac -cp "$ORACLE_CP" -d classes OracleProbe.java \
 && java -Dsamjdk.use_libdeflate=false -cp "$ORACLE_CP:classes" OracleProbe
WORKDIR /work
