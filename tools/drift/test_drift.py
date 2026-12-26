#!/usr/bin/env python3
"""Self-checks for drift.py's search and jar overlay, which run without Docker or a network.

    python3 tools/drift/test_drift.py
"""

import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import drift  # noqa: E402

DIVERGES = drift.diverges    # the tests below replace it
SEQ = [("gatk", f"g{i}", f"gatk commit {i}") for i in range(13)] + \
      [("htsjdk", f"h{i}", f"htsjdk commit {i}") for i in range(161)] + \
      [("picard", f"p{i}", f"picard commit {i}") for i in range(3)]


class Bisect(unittest.TestCase):
    def run_with(self, first_bad, unbuildable=()):
        """Bisect keys whose first diverging state is `first_bad[key]` (None: diverges at the pins)."""
        calls = []

        def diverges(clones, cache, seq, i, keys, t):
            calls.append(i)
            if i in unbuildable:
                return None
            return {k: first_bad[k] is None or i >= first_bad[k] for k in keys}

        drift.sequence, drift.diverges = (lambda clones: SEQ), diverges
        return drift.bisect(None, None, sorted(first_bad), 2, self.details), calls

    details = None

    def test_finds_each_culprit_and_shares_states(self):
        result, calls = self.run_with({"suite:a": 5, "heads:suite:b": 100, "heads:array:X": 175,
                                       "suite:c": None})
        self.assertEqual(result["suite:a"]["sha"], "g4")      # state 5 = first five commits
        self.assertEqual(result["heads:suite:b"]["sha"], "h86")
        self.assertEqual(result["heads:suite:b"]["state"], "gatk=g12,htsjdk=h86,picard=3.5.0")
        self.assertEqual(result["heads:array:X"]["sha"], "p0")    # 13 + 161 commits before it
        self.assertEqual(result["suite:c"]["verdict"], "diverges at the pins already")
        self.assertEqual(len(calls), len(set(calls)))         # no state is built twice
        self.assertLess(len(calls), 3 * 9)

    def test_a_gatk_key_is_searched_among_gatk_commits_only(self):
        # GATK master with its pinned dependencies agrees with 4.7.0.0: the key is not GATK's.
        result, calls = self.run_with({"suite:a": 100})
        self.assertEqual(result["suite:a"]["verdict"], "did not reproduce at the head")
        self.assertEqual(sorted(calls), [0, 13])   # its two ends, nothing between

    def test_one_search_per_shared_failure(self):
        line = 'Exception in thread "main" java.lang.NoSuchFieldError: REFERENCE_FASTA'
        self.details = {f"heads:suite:{n}": {"detail": f"FAIL {n} / {line}"} for n in "abc"}
        result, calls = self.run_with({f"heads:suite:{n}": 20 for n in "abc"})
        self.assertEqual({r["sha"] for r in result.values()}, {"h6"})
        self.assertEqual(result["heads:suite:b"]["via"], "heads:suite:a")
        self.assertLess(len(calls), 12)

    def test_out_of_time_leaves_keys_for_the_next_run(self):
        def diverges(clones, cache, seq, i, keys, t):
            return {k: True for k in keys}
        drift.sequence, drift.diverges = (lambda clones: SEQ), diverges
        self.assertEqual(drift.bisect(None, None, ["suite:a"], 2, None, budget=-1), {})

    def test_a_refused_download_is_not_a_commit_that_does_not_build(self):
        real, drift.build_jar = drift.build_jar, None
        self.addCleanup(setattr, drift, "build_jar", real)
        for said, left in (("fatal: unable to access 'https://x/': The requested URL returned error: 403", True),
                           ("X.java:3: error: cannot find symbol", False)):
            def build_jar(*args, said=said):
                raise RuntimeError(said)
            drift.build_jar = build_jar
            if left:
                self.assertRaises(drift.OutOfTime, DIVERGES, "clones", "cache", SEQ, 1, ["suite:a"], 2)
            else:
                self.assertIsNone(DIVERGES("clones", "cache", SEQ, 1, ["suite:a"], 2))

    def test_a_flake_is_not_bisected(self):
        calls = []

        def diverges(clones, cache, seq, i, keys, t):
            calls.append(i)
            return {k: False for k in keys}       # the nightly failure does not come back

        drift.sequence, drift.diverges = (lambda clones: SEQ), diverges
        result = drift.bisect(None, None, ["suite:flaky"], 2)
        self.assertEqual(result["suite:flaky"]["verdict"], "did not reproduce at the head")
        self.assertEqual(sorted(calls), [0, 13])   # its two ends, nothing between

    def test_steps_over_an_unbuildable_state(self):
        mid = len(SEQ) // 2
        result, _ = self.run_with({"heads:suite:a": 20}, unbuildable={mid})
        self.assertEqual(result["heads:suite:a"]["sha"], "h6")


class Overlay(unittest.TestCase):
    def test_layer_replaces_its_whole_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            fat, layer, out = (Path(tmp) / n for n in ("fat.jar", "layer.jar", "out.jar"))
            with zipfile.ZipFile(fat, "w") as z:
                z.writestr("META-INF/MANIFEST.MF", "Implementation-Version: 4.7.0.0\n")
                z.writestr("htsjdk/A.class", "old")
                z.writestr("htsjdk/Gone.class", "old")
                z.writestr("org/broadinstitute/Main.class", "gatk")
            with zipfile.ZipFile(layer, "w") as z:
                z.writestr("META-INF/MANIFEST.MF", "Implementation-Version: 5.1.0\n")
                z.writestr("htsjdk/", "")
                z.writestr("htsjdk/A.class", "new")
                z.writestr("log4j2.xml", "layer's")
            drift.overlay(fat, [layer], out)
            with zipfile.ZipFile(out) as z:
                self.assertEqual(z.read("htsjdk/A.class"), b"new")
                self.assertIn("htsjdk/", z.namelist())
                self.assertNotIn("htsjdk/Gone.class", z.namelist())
                self.assertEqual(z.read("org/broadinstitute/Main.class"), b"gatk")
                self.assertIn(b"4.7.0.0", z.read("META-INF/MANIFEST.MF"))
                self.assertNotIn("log4j2.xml", z.namelist())


    def test_a_rebuilt_jar_keeps_the_released_ones_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            jar = Path(tmp) / "a.jar"
            with zipfile.ZipFile(jar, "w") as z:
                for name in ("New.class", "B.class", "A.class"):
                    z.writestr(name, name)
            drift.in_order(jar, ["A.class", "Gone.class", "B.class"])
            with zipfile.ZipFile(jar) as z:
                self.assertEqual(z.namelist(), ["A.class", "B.class", "New.class"])
                self.assertEqual([z.read(n).decode() for n in z.namelist()], z.namelist())


class Replay(unittest.TestCase):
    def test_a_row_names_the_first_line_that_moved(self):
        self.assertEqual(drift.first_difference("a\\nb\\nc", "a\\nB"), "`b` became `B`")
        self.assertEqual(drift.first_difference("a", "a\\nb"), "`(nothing)` became `b`")
        self.assertEqual(drift.first_difference("x" * 500 + "a", "x" * 500 + "b"),
                         "`" + "x" * 60 + "a` became `" + "x" * 60 + "b`")

    def test_both_sides_of_an_array_read_the_pinned_gatks_inputs(self):
        calls = []
        drift.run_array.build_fixtures = lambda workdir: calls.append("build") or workdir / "fixtures"
        drift.sh = lambda cmd, env=None: (
            calls.append((env["GATK_RS_ORACLE_IMAGE"], Path(cmd[cmd.index("--fixtures-dir") + 1]).name)),
            Path(cmd[cmd.index("--corpus") + 1]).write_text(f"reference\t0\t{len(calls)}\n"))
        found = drift.replay("head", [], ["T"])
        self.assertEqual(calls, ["build", (drift.BASE_IMAGE, "fixtures"), ("head", "fixtures")])
        self.assertEqual(found["array:T"]["detail"], "rows 0; row 0: `2` became `3`")


class Report(unittest.TestCase):
    def test_a_decided_key_opens_nothing_until_the_pins_move(self):
        body = "<!-- drift-key: suite:a -->"
        culprit = {"verdict": "culprit", "project": "gatk", "sha": "abc" * 10, "subject": "x"}
        for closed, verbs in ((body + drift.PINS_MARK, []), (body + "<!-- drift-pins: gatk=4.6 -->", ["create"])):
            drift.open_issues = lambda repo, label=None, state="open": \
                [{"number": 9, "title": "", "body": closed}] if state == "closed" else []
            actions = drift.report("o/r", {"suite:a"}, {"suite:a": {"kind": "content"}},
                                   {"suite:a": culprit}, {}, dry_run=True)
            self.assertEqual([a[0] for a in actions], verbs)

    def test_groups_by_culprit_and_closes_only_what_it_covered(self):
        drift.open_issues = lambda repo, label=None, state="open": [] if state == "closed" else [
            {"number": 7, "title": "", "body": "<!-- drift-key: suite:old -->"},
            {"number": 8, "title": "", "body": "<!-- drift-key: suite:unreplayed -->"},
        ]
        culprit = {"verdict": "culprit", "project": "gatk", "sha": "abc" * 10, "subject": "x (#1)"}
        actions = drift.report(
            "o/r", {"suite:old", "suite:a", "suite:b"},
            {"suite:a": {"kind": "content"}, "suite:b": {"kind": "harness"},
             "suite:flaky": {"kind": "content"}, "suite:later": {"kind": "content"}},
            {"suite:a": culprit, "suite:b": {**culprit, "via": "suite:a"},
             "suite:flaky": {"verdict": "did not reproduce at the head"}},
            {"gatk": "f" * 40}, dry_run=True,
        )
        verbs = [(a[0], a[1]) for a in actions]
        self.assertEqual(verbs, [("create", None), ("close", 7)])
        body = actions[0][3]
        self.assertIn("`x (#1)`", body)                       # subject only inside a code span
        self.assertIn("<!-- drift-key: suite:a -->", body)
        self.assertIn("same failure line as suite:a, not searched itself", body)


if __name__ == "__main__":
    unittest.main()
