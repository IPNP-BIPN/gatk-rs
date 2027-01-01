#!/usr/bin/env python3
"""Self-check: the covering array's rewrites are exactly the ones `run_array.NORMALISATIONS` declares.

Every `note("...")` in run_array.py names a declared rule, every declared rule is noted somewhere,
an undeclared one is refused, and a few rules fire on the inputs they exist for and stay silent
on the ones they do not.

    python3 tools/coverage/check_normalisations.py
"""

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402

source = (HERE / "run_array.py").read_text() + (HERE / "test_resources.py").read_text()
noted = set(re.findall(r'note\("([a-z0-9-]+)"\)', source)) | set(re.findall(r'\("(error-[a-z-]+)", ', source))
declared = set(run_array.NORMALISATIONS)
assert noted == declared, f"noted but undeclared: {noted - declared}; declared but never noted: {declared - noted}"
assert all(kind in ("decode", "mask") for kind, _ in run_array.NORMALISATIONS.values())

try:
    run_array.note("not-a-rule")
    raise AssertionError("an undeclared rule was accepted")
except KeyError:
    pass


def fired(call):
    run_array.FIRED.clear()
    result = call()
    return result, set(run_array.FIRED)


# A rule left out, as tools/reports/prove_limits.py leaves one out, is the only one not applied; it is still noted.
dated = "12:34:56.789 ERROR Executor - Exception in task 1.0 in stage 2.0 (TID 3) /temp45.x"
for run_array.OFF, said in ((None, "ERROR Executor - Exception in task 0.0 in stage 2.0 (TID 2) /temp<n>.x"),
                            ("error-log-time", "12:34:56.789 ERROR Executor - Exception in task 0.0 in stage 2.0 (TID 2) /temp<n>.x"),
                            ("error-temp-file", "ERROR Executor - Exception in task 0.0 in stage 2.0 (TID 2) /temp45.x")):
    line, rules = fired(lambda: run_array.first_error(dated, "ReadsPipelineSpark"))
    assert line == said and rules == {"error-log-time", "error-spark-task", "error-temp-file"}, (line, rules)
run_array.OFF = None
line, rules = fired(lambda: run_array.first_error(dated, "PileupSpark"))
assert "task 1.0 in stage 2.0 (TID 3)" in line and rules == {"error-log-time", "error-temp-file"}, (line, rules)
proven = [limit["tools"] for limit in json.loads((HERE.parent / "reports" / "limits.json").read_text())["limits"] if "run_array:error-spark-task" in (limit.get("rules") or [])]
assert proven == [sorted(run_array.FIRST_TASK_TOOLS)], proven

# The last-digit rules round what an EM loop converged to and nothing shorter, and only for a test a limit names.
near, far = "p=-11.455949718485078\tn=100\t0.25\t1.0E-10", "p=-11.45594971848511\tn=100\t0.25\t1.0E-10"
assert run_array.learned_priors_rounded(near) == run_array.learned_priors_rounded(far) == "p=-11.4559497\tn=100\t0.25\t1.0E-10"
assert run_array.learned_priors_rounded("-11.4559498123") != run_array.learned_priors_rounded(near)
assert not run_array.ulp("learned-priors-ulp")

text, rules = fired(lambda: run_array.without_start_time("# Started on: Mon Dec 07 10:00:00 UTC 2026\nx\n"))
assert rules == {"start-time"} and "<start time>" in text, (text, rules)
_, rules = fired(lambda: run_array.without_start_time("no clock here\n"))
assert rules == set(), rules

# A command line copied from an input keeps its date; the run's own goes.
dated = '##GATKCommandLine=<ID=X,Date="{}">\n'
_, rules = fired(lambda: run_array.without_start_time(dated.format("Thu Jun 05 22:02:01 EST 2014")))
assert rules == set(), rules
_, rules = fired(lambda: run_array.without_start_time(dated.format(f"June 5, {run_array.THIS_YEAR} at 10:02:01 PM CET")))
assert rules == {"start-time"}, rules

# A BCF's date goes, with its share of the header's length, and nothing else does.
def bcf(date, record):
    header = b'##GATKCommandLine=<ID=X,Date="' + date + b'">\n\0'
    return b"BCF\2\1" + len(header).to_bytes(4, "little") + header + record


early, late = bcf(b"9:59", b"\xff1"), bcf(b"10:00", b"\xff1")
assert run_array.bcf_without_date(early) == run_array.bcf_without_date(late) == bcf(b"", b"\xff1")
assert run_array.bcf_without_date(early) != run_array.bcf_without_date(bcf(b"9:59", b"\xff2"))

line, rules = fired(lambda: run_array.first_error("12:34:56.789 A USER ERROR has occurred: bad"))
assert rules == {"error-log-time"} and line == "A USER ERROR has occurred: bad", (line, rules)
_, rules = fired(lambda: run_array.identity_hashes_masked("x.dot", "a_id_123_seq (45)"))
assert rules == {"identity-hashes"}, rules
_, rules = fired(lambda: run_array.identity_hashes_masked("out.vcf", "a_id_123_seq (45)"))
assert rules == set(), rules

# A MAF's two tool lines, under three dates GATK's own set was read at (apart in each order, then in
# one bucket): the set's order is one answer, whatever the date, and the other order is another.
def maf_header(date, order):
    lines = {"s": "## source=Funcotator\n",
             "c": '## GATKCommandLine=<ID=Funcotator,CommandLine="Funcotator --output x.maf",Version="4.7.0.0",'
                  f'Date="{date}">\n'}
    text = "".join(lines[line] for line in order) + "##  Funcotator 4.7.0.0 | Date 20261322T081302 | x\nchr1\n"
    return fired(lambda: run_array.without_start_time(text))


maf_orders = {"December 23, 2026 at 2:36:51 PM CET": "sc", "December 27, 2026 at 3:31:34 AM CET": "cs",
              "January 7, 2027 at 10:02:29 PM CET": "sc"}
right = [maf_header(date, order) for date, order in maf_orders.items()]
assert right[0] == right[1] == right[2] and right[0][1] == {"start-time", "maf-header-order"}, right
assert 'Version="4.7.0.0",Date="<date>">' in right[0][0], right
for date, order in maf_orders.items():
    text, rules = maf_header(date, order[::-1])
    assert text != right[0][0] and rules == {"start-time"}, (date, text, rules)

# An index whose indexed file is not an output (IndexFeatureFile's) is its inflated bytes.
import tempfile  # noqa: E402
with tempfile.TemporaryDirectory() as tmp:
    eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    assert run_array.bgzf_content(Path(tmp) / "in.tbi", eof).startswith("INDEX CONTENT")
# How long an assembly took is set aside, how many contigs it gave is not.
line = "0\t21:1-9\tproduced {} contigs in {} secs.\n"
timed = [fired(lambda: run_array.without_start_time(line.format(*said))) for said in ((7, 1), (7, 0), (8, 0))]
assert timed[0] == timed[1] != timed[2] and timed[0][1] == {"assembly-seconds"}, timed
# One ulp of x86-64 Java's log10 against the port's (the matrix of fuzz case HBVR/HOSTILE).
assert run_array.log10_ulp_rounded("V:10 0 1 60 -2.2560418816392485 -16.521042908945788 G") == \
    run_array.log10_ulp_rounded("V:10 0 1 60 -2.2560418816392485 -16.521042908945844 G") == \
    "V:10 0 1 60 -2.256041881639 -16.521042908946 G"
assert run_array.likelihood_matrix(["--matrix-file-csv=/work/out/m.csv"]) == "m.csv"
# A BGZF header block with a raw tail, as ConvertHeaderlessHadoopBamShardToBam writes for a VCF shard:
# judged by the inflated block and the tail as written, whatever deflate wrote the block.
import gzip, tempfile, zlib  # noqa: E401,E402


def bgzf_block(data, level):
    deflater = zlib.compressobj(level, zlib.DEFLATED, -15)
    body = deflater.compress(data) + deflater.flush()
    size = 18 + len(body) + 8 - 1
    return (run_array.BGZF_MAGIC + b"\0\0\0\0\0\xff\x06\0BC\x02\0" + size.to_bytes(2, "little")
            + body + zlib.crc32(data).to_bytes(4, "little") + len(data).to_bytes(4, "little"))


# `gzip.decompress` in CI's Python 3.14.4 is quadratic in the blocks: 90 minutes of HaplotypeCaller's job at scale.
assert "gzip.decompress(" not in (HERE / "run_array.py").read_text()
blocks = bgzf_block(b"one\n", 2) + bgzf_block(b"two\n", 6) + eof
assert run_array.inflated(blocks) == run_array.inflated(blocks + bytes(9)) == b"one\ntwo\n" and run_array.inflated(b"") == b""
for damaged, error in ((blocks[:-30], EOFError), (blocks + b"tail", OSError)):
    try:
        run_array.inflated(damaged)
        raise AssertionError("a damaged file was accepted")
    except error:
        pass

with tempfile.TemporaryDirectory() as tmp:
    judged = []
    for level in (1, 9):
        path = Path(tmp) / f"converted{level}.bam"
        path.write_bytes(bgzf_block(b"BAM\1" + b"@HD\tVN:1.6\n" * 50, level) + b"##fileformat=VCFv4.2\n")
        judged.append(run_array.bgzf_content(path, path.read_bytes()))
    assert judged[0] == judged[1] and "after the last block" in judged[0], judged
    # The same inside a zip, where another content still differs.
    import io, zipfile  # noqa: E401,E402
    zipped = []
    for text, level in ((b"BAM\1\xff", 1), (b"BAM\1\xff", 9), (b"BAM\1\xfe", 9)):
        raw = io.BytesIO()
        with zipfile.ZipFile(raw, "w") as archive:
            archive.writestr("haplotypes.bam", bgzf_block(text * 50, level))
        zipped.append(run_array.zip_members(raw.getvalue()))
    assert zipped[0] == zipped[1] != zipped[2] and "BGZF CONTENT" in zipped[0], zipped
    # Its .md5, which digests the compressed bytes, is judged by whether it is that file's digest.
    import hashlib  # noqa: E402
    md5 = Path(tmp) / "converted1.bam.md5"
    for text, verdict in ((hashlib.md5((Path(tmp) / "converted1.bam").read_bytes()).hexdigest(), "matches it"),
                          ("0" * 32, "DOES NOT MATCH IT")):
        md5.write_text(text)
        answer, rules = fired(lambda: run_array.read_output(Path(tmp)))
        line = next(l for l in answer.split("\n") if l.startswith("converted1.bam.md5"))
        assert rules >= {"md5-of-compressed"} and line.endswith(verdict), (line, rules)

# A Tribble index's mtime is masked only for a file the row wrote; a fixture's is compared as is.
def tribble(path):
    return b"TIDX" + bytes(8) + path + b"\0" + (5).to_bytes(8, "big") + (123).to_bytes(8, "big") + b"rest"


assert run_array.tribble_index_masked(tribble(b"/work/fixtures/a.vcf")) is None
assert run_array.tribble_index_masked(tribble(b"/work/out/a.vcf")).endswith(bytes(8) + b"rest")
assert run_array.tribble_index_masked(tribble(b"file:///work/out/a.vcf")).endswith(bytes(8) + b"rest")
assert run_array.tribble_index_masked(tribble(b"file:///work/fixtures/a.vcf")) is None

# GATK's empty AS_MQ element and the port's `.` are one answer, in the VCF and in its .md5; any other
# difference, and any other key's empty element, still is one.
def as_mq_answer(info, md5=None):
    with tempfile.TemporaryDirectory() as tmp:
        vcf = Path(tmp) / "o.vcf"
        vcf.write_text(f"##fileformat=VCFv4.2\n#CHROM\tPOS\nchr1\t10\t.\tA\tC,<NON_REF>\t.\t.\t{info}\tGT\t0/1\n")
        (Path(tmp) / "o.vcf.md5").write_text(md5 or hashlib.md5(vcf.read_bytes()).hexdigest())
        return fired(lambda: run_array.read_output(Path(tmp)))


gatk, port = as_mq_answer("DP=3;AS_MQ=57.52,;X=1"), as_mq_answer("DP=3;AS_MQ=57.52,.;X=1")
assert gatk[0] == port[0] and "as-mq-missing-element" in gatk[1], (gatk, port)
assert as_mq_answer("AS_MQ=57.52,")[0] != as_mq_answer("AS_MQ=57.53,.")[0]
assert as_mq_answer("AS_FS=57.52,")[0] != as_mq_answer("AS_FS=57.52,.")[0]
assert as_mq_answer("XAS_MQ=1,")[0] != as_mq_answer("XAS_MQ=1,.")[0]
assert as_mq_answer("AS_MQ=57.52,", "0" * 32)[0] != port[0]

# The .md5 of a dated VCF is read as that of the text without the date. A record that differs, a
# digest that is not the file's, and the .md5 of a VCF without a date still differ.
def dated_md5(date, position=10, md5=None, info="DP=3"):
    with tempfile.TemporaryDirectory() as tmp:
        vcf = Path(tmp) / "o.vcf"
        line = f'##GATKCommandLine=<ID=HaplotypeCaller,Version="4.7.0.0",Date="{date}">\n' if date else ""
        vcf.write_text(f"##fileformat=VCFv4.2\n{line}#CHROM\tPOS\nchr1\t{position}\t.\tA\tC,<NON_REF>\t.\t.\t{info}\tGT\t0/1\n")
        (Path(tmp) / "o.vcf.md5").write_text(md5 or hashlib.md5(vcf.read_bytes()).hexdigest())
        # The digest's own line: whatever fires there is not the VCF's doing.
        answer, rules = fired(lambda: run_array.md5_of_dated(vcf.with_name("o.vcf.md5"), (Path(tmp) / "o.vcf.md5").read_bytes()))
        assert answer is None or run_array.OFF or f"o.vcf.md5: {answer}" in run_array.read_output(Path(tmp)).split("\n"), answer
        filled = "as-mq-missing-element" in rules
        answer, rules = fired(lambda: run_array.read_output(Path(tmp)))
        return answer.split("o.vcf.md5: ")[1], "md5-of-dated" in rules, filled


noon, later = "December 24, 2026 at 12:00:00 PM UTC", "December 24, 2026 at 1:00:01 PM UTC"
assert dated_md5(noon) == dated_md5(later) and dated_md5(noon)[1], dated_md5(noon)
run_array.OFF = "md5-of-dated"
assert dated_md5(noon)[0] != dated_md5(later)[0], "the rule is not what makes them agree"
run_array.OFF = None
assert dated_md5(noon)[0] != dated_md5(later, 11)[0], "a record that differs is hidden"
assert dated_md5(noon, md5="0" * 32) == ("0" * 32, False, False), "a wrong digest passes"
assert dated_md5(None)[0] != dated_md5(None, 11)[0] and not dated_md5(None)[1], "the rule goes over a VCF without a date"
# The same of a BCF, whose header's length holds the date's.
def bcf_md5(raw, md5=None):
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "o.bcf").write_bytes(raw)
        (Path(tmp) / "o.bcf.md5").write_text(md5 or hashlib.md5(raw).hexdigest())
        answer, rules = fired(lambda: run_array.read_output(Path(tmp)))
        return answer.split("o.bcf.md5: ")[1], "md5-of-dated" in rules


assert bcf_md5(early) == bcf_md5(late) and bcf_md5(early)[1], bcf_md5(early)
assert bcf_md5(early)[0] != bcf_md5(bcf(b"9:59", b"\xff2"))[0], "a record that differs is lost"
assert bcf_md5(early, "0" * 32) == ("0" * 32, False), "a wrong digest is not compared as written"
undated = b"BCF\x02\x02" + (3).to_bytes(4, "little") + b"##x\xff1"
assert bcf_md5(undated) == (hashlib.md5(undated).hexdigest(), False), "the rule goes over a BCF without a date"
# An empty AS_MQ element filled in that text is the other rule at work: noted, and without it the two differ.
empty, dot = (lambda: dated_md5(noon, info="AS_MQ=57.52,")), (lambda: dated_md5(later, info="AS_MQ=57.52,."))
assert empty()[0] == dot()[0] and empty()[1:] == (True, True) and dot()[1:] == (True, False), (empty(), dot())
run_array.OFF = "as-mq-missing-element"
assert empty()[0] != dot()[0] and empty()[1], "the filling hides behind md5-of-dated"
run_array.OFF = None

# A dated VCF's tabix is compared whole: the same record behind dates of two widths, in one block or
# in two, resolves to one position, and an index that points elsewhere still differs.
def dated_tabix(date, split, offset=0):
    head = b'##GATKCommandLine=<ID=X,Date="' + date + b'">\n'
    record = b"1\t5\n"
    blocks = [head, record] if split else [head + record]
    first = (len(bgzf_block(head, 6)) << 16) if split else len(head)
    end = (sum(len(bgzf_block(b, 6)) for b in blocks) << 16) + offset
    ints = lambda *values: b"".join(v.to_bytes(4, "little") for v in values)  # noqa: E731
    index = b"TBI\1" + ints(1, 2, 1, 2, 0, 35, 0, 2) + b"1\0" + ints(1, 4681, 1)
    index += first.to_bytes(8, "little") + end.to_bytes(8, "little") + ints(1) + first.to_bytes(8, "little")
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "o.vcf.gz").write_bytes(b"".join(bgzf_block(b, 6) for b in blocks))
        (Path(tmp) / "o.vcf.gz.tbi").write_bytes(bgzf_block(index, 6))
        return fired(lambda: run_array.read_output(Path(tmp)))


reference = dated_tabix(b"9:00 PM", True)
assert "virtual offsets resolved" in reference[0] and "start-time" in reference[1], reference
assert reference[0] == dated_tabix(b"10:00 PM", True)[0] == dated_tabix(b"10:00 PM", False)[0]
assert reference[0] != dated_tabix(b"9:00 PM", True, offset=1)[0]

# noodles cuts a block at 65,495 bytes of text and htsjdk at 65,498, and htsjdk joins two chunks of a bin
# where one block holds the end of the first and the start of the second: one text has two right indexes.
# Each is right for its own cuts only, and an index wrong for them, on either side, still differs.
def recut_tabix(folder, cut, bins, date=b"9:00 PM", linear=0):
    """A VCF of two blocks, cut `cut` bytes into its second record, and a `.tbi` of `bins`, whose chunks
    are (first record, last record)."""
    head = b'##GATKCommandLine=<ID=X,Date="' + date + b'">\n#CHROM\n'
    lines = [b"1\t%d\t.\tA\t<X>\t.\t.\t%s\n" % line for line in ((5, b"DP=1"), (6, b"DP=1;END=20000"), (7, b"END=7"))]
    text = head + b"".join(lines)
    at = [len(head) + sum(map(len, lines[:i])) for i in range(4)]
    cut += at[1]
    blocks = [bgzf_block(text[:cut], 6), bgzf_block(text[cut:], 6)]
    virtual = lambda p: (p if p < cut else (len(blocks[0]) << 16) + p - cut).to_bytes(8, "little")  # noqa: E731
    ints = lambda *values: b"".join(v.to_bytes(4, "little") for v in values)  # noqa: E731
    index = b"TBI\1" + ints(1, 2, 1, 2, 0, 35, 0, 2) + b"1\0" + ints(len(bins))
    for bin_id, chunks in bins.items():
        index += ints(bin_id, len(chunks)) + b"".join(virtual(at[a]) + virtual(at[b + 1]) for a, b in chunks)
    index += ints(2) + virtual(at[linear]) + virtual(at[1])
    folder.mkdir(exist_ok=True)
    (folder / "o.vcf.gz").write_bytes(b"".join(blocks))
    (folder / "o.vcf.gz.tbi").write_bytes(bgzf_block(index, 6))
    return folder / "o.vcf.gz.tbi"


with tempfile.TemporaryDirectory() as tmp:
    parted, joined = {4681: [(0, 0), (2, 2)], 585: [(1, 1)]}, {4681: [(0, 2)], 585: [(1, 1)]}
    # Within the second record's 31 bytes, or past them, where the first block holds the third one's start.
    inside, after = 9, 45
    same = lambda gatk, port: run_array.same_tabix_but_cuts(  # noqa: E731
        recut_tabix(Path(tmp) / "gatk", *gatk), recut_tabix(Path(tmp) / "port", *port))
    assert same((after, joined), (inside, parted)) and same((inside, parted), (after, joined))
    assert same((after, joined), (inside, parted, b"10:00 PM"))
    for wrong in ({4681: [(0, 2)], 585: [(1, 1)]}, {4681: [(0, 0)], 585: [(1, 1)]},
                  {4681: [(0, 0), (2, 2)], 585: [(1, 2)]}, {4681: [(0, 0), (2, 2)]}):
        assert not same((after, joined), (inside, wrong)), wrong
    assert not same((after, parted), (inside, parted))
    assert not same((after, joined), (inside, parted, b"9:00 PM", 1))
    # What the scale run calls the two files.
    sys.path.insert(0, str(HERE.parent / "speed"))
    import bench  # noqa: E402
    for port_bins, equal in ((parted, True), ({4681: [(0, 0)], 585: [(1, 1)]}, False)):
        recut_tabix(Path(tmp) / "oracle", after, joined)
        recut_tabix(Path(tmp) / "port", inside, port_bins)
        files = bench.compare_step(Path(tmp))
        assert {name: f["equal"] for name, f in files.items()} == {"o.vcf.gz": True, "o.vcf.gz.tbi": equal}, files

# A measurement names the rows it was made on: another argument in one of them, or an entry written
# before there was a digest whose count is another, is a measurement of an older array.
with tempfile.TemporaryDirectory() as tmp:
    committed, run_array.ARRAYS = run_array.ARRAYS, Path(tmp)
    rows = lambda *values: (Path(tmp) / "T.t2.json").write_text(json.dumps(  # noqa: E731
        {"array": [{"arguments": [f"--x={value}"]} for value in values]}))
    rows(1, 2)
    entry = {"t": 2, "rows": 2, "array": run_array.array_digest("T", 2)}
    before = {"t": 2, "rows": 2}
    assert not run_array.on_an_older_array("T", entry) and not run_array.on_an_older_array("T", before)
    rows(1, 3)
    assert run_array.on_an_older_array("T", entry) and not run_array.on_an_older_array("T", before)
    rows(1, 2, 3)
    assert run_array.on_an_older_array("T", entry) and run_array.on_an_older_array("T", before)
    run_array.ARRAYS = committed

# A GenomicsDB fragment is judged by its tiles and by which stream each offset names, whatever wrote
# the streams; another tile, or an offset inside a stream, is another answer.
def fragment_answer(level, last=b"END", moved=0):
    tiles = {"AD": [b"a" * 90, b"b" * 70], "END": [b"e" * 80, last * 20],
             "AD_var": [b"1,2,3;" * 30, b"4;" * 40], "__coords": [b"12345678" * 9, b"87654321" * 7]}
    with tempfile.TemporaryDirectory() as tmp:
        fragment = Path(tmp) / "ws" / "chr20$1$9" / "__uuid1_1700000000000"
        fragment.mkdir(parents=True)
        (Path(tmp) / "ws" / "__tiledb_workspace.tdb").write_bytes(b"")
        offsets = {}
        for name, held in tiles.items():
            streams = [zlib.compress(tile, level) for tile in held]
            offsets[name] = [0, len(streams[0])]
            (fragment / f"{name}.tdb").write_bytes(b"".join(streams))
        offsets["AD"][1] += moved
        tail = [2, *offsets["AD"], 2, *offsets["END"], 2, *offsets["__coords"], 2, *offsets["AD_var"], 0,
                2, *(len(tile) for tile in tiles["AD_var"]), 0, 7]
        plain = b"domain" + b"".join(word.to_bytes(8, "little") for word in tail)
        (fragment / "__book_keeping.tdb.gz").write_bytes(gzip.compress(plain, level, mtime=0))
        return fired(lambda: run_array.read_output(Path(tmp)))


judged, rules = fragment_answer(1)
assert judged == fragment_answer(9)[0] and rules == {"genomicsdb-names", "genomicsdb-tiles"}, (judged, rules)
assert judged != fragment_answer(1, last=b"XND")[0]
assert judged != fragment_answer(1, moved=1)[0]


# Which files are as long as another's second offset is the deflate's doing, and says nothing; what
# a list names does, be it the wrong stream of its file or the starts of another file.
def numbered(b, named=None):
    """`b_var`'s second stream starts at `b`, and `a_var` is 30 long; `named` is what b's list says."""
    tiles = {"a.tdb": ([0, 7], 14), "a_var.tdb": ([0, 10], 30), "b.tdb": ([0, 7], 14),
             "b_var.tdb": ([0, b], b + 5), "__coords.tdb": ([0, 9], 18)}
    lists = [[0, 7], [0, 7], [0, 9], [0, 10], named or [0, b], [50, 60], [70, 80]]
    words = [word for held in lists for word in (len(held), *held)] + [3]
    raw = gzip.compress(b"domain" + b"".join(word.to_bytes(8, "little") for word in words), mtime=0)
    return run_array.book_keeping_numbered(raw, tiles) or raw


assert numbered(30) == numbered(31)
assert all(numbered(31) != numbered(31, named) for named in ([31, 0], [0, 0], [0, 36], [0, 10]))
print(f"{len(declared)} normalisations declared, all noted, none undeclared")
