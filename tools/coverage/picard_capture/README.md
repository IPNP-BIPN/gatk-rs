# Capturing Picard's own test run

`picard_tests.py extract` reads most of Picard's tests statically. The rest, tests that build
their input in Java (`SamFileTester`, `SAMRecordSetBuilder`) or whose sources the partial
evaluator cannot follow, come from a capture of Picard's test suite. The capture is taken once per
Picard release, and it is never used for the oracle.

1. Check out the pinned Picard tag (`picard.json` `source`) at a path **without spaces**: some
   Picard tests use a file path as a URI and fail otherwise, which makes TestNG skip whole classes.
2. Copy `TestCapture.java` to `src/main/java/picard/cmdline/` and apply the patch:
   `git apply CommandLineProgram.patch`.
3. Run the suite in an English locale, because Picard's tests parse numbers with the default locale:

       LC_ALL=en_US.UTF-8 JAVA_TOOL_OPTIONS="-Duser.language=en -Duser.country=US" \
         PICARD_CAPTURE=/abs/capture ./gradlew test -x barclayTest

   `-x barclayTest`: that task fails on its own, and `test` depends on it.
4. Copy `build/test-results/test/*.xml` to `/abs/capture/results/`, and write
   `{"checkout": "<the checkout's absolute path>"}` to `/abs/capture/root.json`.
5. `python3 tools/coverage/picard_tests.py extract --picard <checkout> --constants <htsjdk>/src/main/java --capture /abs/capture`

`capture.jsonl` holds each tool run's arguments, test, row and copies of its inputs from outside
`testdata/`. `exits.jsonl` holds what each run returned. Picard's Gradle build never runs
`picard.sam.markduplicates.CollectDuplicateMetricsTest`; run it by hand with
`org.testng.TestNG -testclass` on the test classpath, and add its report.
