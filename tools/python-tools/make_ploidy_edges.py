#!/usr/bin/env python3
"""DetermineGermlineContigPloidy at the edges of what gcnvkernel takes: the inputs, and the table
of runs, one `name<TAB>arguments` line each on stdout, `@F@` standing for the fixture directory.

The Java checks none of the inference arguments (`HybridADVIArgumentCollection.validate` says so):
gcnvkernel asserts on them, and on the sample names, the priors, the model and the read depth.

Usage: make_ploidy_edges.py <directory of make_gcnv_fixture.py> <a cohort run's model directory>
"""
import shutil
import sys

SAMPLES = 6
QUICK = {
    "max-advi-iter-first-epoch": "60",
    "max-advi-iter-subsequent-epochs": "30",
    "num-thermal-advi-iters": "30",
    "max-training-epochs": "4",
    "min-training-epochs": "1",
    "max-calling-iters": "3",
    "log-emission-samples-per-round": "50",
    "log-emission-sampling-rounds": "4",
    "convergence-snr-averaging-window": "20",
    "convergence-snr-countdown-window": "5",
    "convergence-snr-trigger-threshold": "0.5",
}
BOUNDS = [
    ("learning-rate", "0"),
    ("adamax-beta-1", "0"),
    ("adamax-beta-2", "0"),
    ("log-emission-samples-per-round", "0"),
    ("log-emission-sampling-rounds", "0"),
    ("log-emission-sampling-median-rel-error", "0"),
    ("log-emission-sampling-median-rel-error", "1"),
    ("max-advi-iter-first-epoch", "0"),
    ("min-training-epochs", "0"),
    ("min-training-epochs", "5"),
    ("max-training-epochs", "0"),
    # 60 + 3 * 30 iterations in all
    ("num-thermal-advi-iters", "0"),
    ("num-thermal-advi-iters", "150"),
    ("num-thermal-advi-iters", "151"),
    ("initial-temperature", "0.5"),
    ("convergence-snr-averaging-window", "10"),
    ("convergence-snr-averaging-window", "11"),
    ("convergence-snr-countdown-window", "0"),
    ("convergence-snr-trigger-threshold", "0"),
    ("max-calling-iters", "0"),
    ("caller-update-convergence-threshold", "0"),
    ("caller-internal-admixing-rate", "0"),
    ("caller-external-admixing-rate", "0"),
    ("caller-external-admixing-rate", "1"),
    ("caller-external-admixing-rate", "1.5"),
]


def main():
    """Write the inputs beside the fixture's and print the runs."""
    fixture, model = sys.argv[1:3]

    def read(name):
        with open("%s/%s" % (fixture, name)) as f:
            return f.read()

    def write(name, text):
        with open("%s/%s" % (fixture, name), "w", newline="") as f:
            f.write(text)

    def counted(name, sample, change):
        """`sample`'s counts, `change(contig, count)` in place of each."""
        lines = []
        for line in read("sample%d.counts.tsv" % sample).splitlines():
            fields = line.split("\t")
            if line[0] != "@" and fields[0] != "CONTIG":
                fields[3] = str(change(fields[0], fields[3]))
            lines.append("\t".join(fields) + "\n")
        write(name, "".join(lines))

    counted("twin.counts.tsv", 0, lambda contig, count: count)
    counted("none.counts.tsv", 5, lambda contig, count: 0)
    # 60 intervals of 5e7: past what Java's int sum holds, within gcnvkernel's uint32.
    counted("deep.counts.tsv", 5, lambda contig, count: 50000000 if contig == "chr1" else count)
    for sample in range(SAMPLES):
        counted("no_x%d.counts.tsv" % sample, sample,
                lambda contig, count: 0 if contig == "chrX" else count)
    write("chr1.interval_list", "".join(
        line + "\n" for line in read("intervals.interval_list").splitlines()
        if line[0] == "@" or line.startswith("chr1\t")))

    priors = read("priors.tsv").splitlines()
    tables = {
        "twice": priors + ["chrX\t0.97\t0.01\t0.01\t0.01"],
        "tab": priors[:1] + [row + "\t" for row in priors[1:]],
        "sum": priors[:1] + ["chr1\t1\t1\t97\t1", "chr2\t0\t0\t1\t0", "chrX\t0\t0.5\t0.5\t0"],
        "negative": priors[:-1] + ["chrX\t-0.01\t0.51\t0.49\t0.01"],
        "missing": priors[:-1],
        "short": priors[:-1] + ["chrX\t0.01\t0.49\t0.49"],
        "one": ["CONTIG_NAME\tPLOIDY_PRIOR_0", "chr1\t1", "chr2\t1", "chrX\t1"],
        "order": ["\t".join(row.split("\t")[i] for i in (0, 3, 1, 4, 2)) for row in priors],
        "comment": ["@HD\tVN:1.6", "@CO\tpriors"] + priors,
        "crlf": [row + "\r" for row in priors] + ["\r"],
    }
    for name, rows in tables.items():
        write("priors.%s.tsv" % name, "\n".join(rows) + "\n")

    for name in ("plain", "no_version", "old", "short", "chr1"):
        shutil.copytree(model, "%s/model.%s" % (fixture, name))
    shutil.move(fixture + "/model.no_version/gcnvkernel_version.json",
                fixture + "/model.no_version/gcnvkernel_version.txt")
    write("model.old/gcnvkernel_version.json", '{\n "version": "0.1"\n}\n')
    mean = "model.short/mu_mean_bias_j_interval__.tsv"
    write(mean, "".join(line + "\n" for line in read(mean).splitlines()[:-1]))
    for table in ("interval_list", "contig_ploidy_prior"):
        name = "model.chr1/%s.tsv" % table
        write(name, "".join(line + "\n" for line in read(name).splitlines()
                            if not line.startswith(("chr2\t", "chrX\t"))))
    for vector in ("mu_mean_bias_j_interval", "std_mean_bias_j_interval", "mu_psi_j_log", "std_psi_j_log"):
        name = "model.chr1/%s__.tsv" % vector
        # Two lines of header, the column's name and chr1's value.
        write(name, "\n".join(read(name).replace("(3,)", "(1,)").splitlines()[:4]) + "\n")

    def cohort(last="sample5", priors="priors", counts="sample", intervals="intervals"):
        files = ["%s%d" % (counts, i) for i in range(SAMPLES - 1)] + [last]
        return "".join("-I @F@/%s.counts.tsv " % f for f in files) + (
            "-L @F@/%s.interval_list --interval-merging-rule OVERLAPPING_ONLY "
            "--contig-ploidy-priors @F@/%s.tsv" % (intervals, priors))

    def case(model, *samples):
        return "".join("-I @F@/sample%d.counts.tsv " % s for s in samples) + (
            "--model @F@/model.%s" % model)

    runs = [("%s=%s" % bound, cohort(), dict([bound])) for bound in BOUNDS]
    runs += [
        ("no-annealing", cohort(), {"num-thermal-advi-iters": "0", "disable-annealing": "true"}),
        ("same-name", cohort("twin"), {}),
        ("no-counts", cohort("none"), {}),
        ("deep-contig", cohort("deep"), {}),
        ("empty-contig", cohort("no_x5", counts="no_x"), {}),
        ("one-contig", cohort(intervals="chr1"), {}),
    ]
    runs += [("priors-" + name, cohort(priors="priors." + name), {}) for name in tables]
    runs += [
        ("case-one-sample", case("plain", 3), {}),
        ("case-one-contig", case("chr1", 0, 3), {}),
        ("case-one-contig-one-sample", case("chr1", 3), {}),
        ("case-old-version", case("old", 0, 3), {}),
        ("case-no-version", case("no_version", 0, 3), {}),
        ("case-short-model", case("short", 0, 3), {}),
        ("case-same-name", "-I @F@/twin.counts.tsv " + case("plain", 0), {}),
    ]
    for name, inputs, changed in runs:
        settings = {**QUICK, **changed}
        print("%s\t%s %s" % (name, inputs, " ".join("--%s %s" % s for s in settings.items())))


if __name__ == "__main__":
    main()
