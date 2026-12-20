#!/usr/bin/env python3
"""Self-check of vcfdiff.py: python3 tools/validation/test_vcfdiff.py"""
import os, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vcfdiff

H = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
A = H + "c\t1\t.\tA\tG\t50.01\tPASS\tDP=10;QD=1.5\tGT:GQ:PL\t0/1:40:40,0,300\n" \
      + "c\t5\t.\tC\tT\t30\tPASS\tDP=8\tGT:GQ:PL\t1/1:20:300,20,0\n" \
      + "c\t9\t.\tG\tA\t10\tPASS\tDP=3\tGT\t0/1\n"
B = H + "c\t1\t.\tA\tG\t50.03\tPASS\tDP=10;QD=1.25\tGT:GQ:PL\t0/1:41:40,0,303\n" \
      + "c\t5\t.\tC\tT\t30\tPASS\tDP=8\tGT:GQ:PL\t0|1:20:300,20,0\n" \
      + "c\t7\t.\tT\tC\t10\tPASS\tDP=3\tGT\t0/1\n"
d = tempfile.mkdtemp()
for name, text in (("a.vcf", A), ("b.vcf", B)):
    open(os.path.join(d, name), "w").write(text)
r = vcfdiff.compare(os.path.join(d, "a.vcf"), os.path.join(d, "b.vcf"))
f = r["fields"]
assert (r["only_in_a"], r["only_in_b"], r["records_with_a_difference"]) == (1, 1, 2), r
assert r["genotypes_differ"] == 1, r
assert abs(f["QUAL"]["max_abs"] - 0.02) < 1e-9 and f["FORMAT/PL"]["max_abs"] == 3.0, f
assert f["FORMAT/GQ"]["max_abs"] == 1.0 and f["INFO/QD"]["max_abs"] == 0.25, f
assert "INFO/DP" not in f, f
print("vcfdiff self-check passed")
