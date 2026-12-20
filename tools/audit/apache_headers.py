#!/usr/bin/env python3
"""Check that every file ported from Apache-2.0 code carries the Apache notice.

The Apache License, section 4, lets a derivative be distributed under other terms (MIT here, or
Apache itself in gatk-rs) only if each modified file keeps the original copyright notice and says
it was changed. The sources this applies to:

- htsjdk's CRAM classes, from EBI's cramtools (Copyright 2013 EMBL-EBI), plus Murmur3 (Guava) and
  BinomialCoefficientUtil: the 76 htsjdk 5.0.0 files whose header is Apache 2.0 rather than MIT.
  The table below was generated from the pinned clone; regenerate it when the pin moves.
- Apache Commons Math, Hipparchus and Apache Commons JEXL.

A file under crates/*/src that cites one of these must start with the notice written by `--fix`.
Over-attribution is harmless; a missing notice is a licence violation, so detection is loose.

    python3 tools/audit/apache_headers.py           # check, exit 1 on a missing notice
    python3 tools/audit/apache_headers.py --fix     # write the missing notices
"""

import re
import sys
from pathlib import Path

ME = "Benjamin Demaille"
MARK = "Licensed under the Apache License, Version 2.0"

# Apache-2.0 libraries cited by name, and the copyright line their files carry.
# Each counts when a class is named with its package, when the library is named on a line saying it
# is ported, or when it is named in the module's first paragraph, which says what the module is.
LIBRARIES = {
    (r"org\.apache\.commons\.math3\.", r"commons-math|Commons Math|math3"): (
        "Apache Commons Math", "Copyright 2001-2015 The Apache Software Foundation"),
    (r"org\.hipparchus\.", r"Hipparchus"): (
        "Hipparchus", "Copyright 2016-2021 The Hipparchus project"),
    (r"org\.apache\.commons\.jexl\d?\b", r"commons-jexl|Commons JEXL"): (
        "Apache Commons JEXL", "Copyright 2001-2011 The Apache Software Foundation"),
}

HTSJDK_APACHE = {
    "htsjdk.samtools.CRAMBAIIndexer": "2013 EMBL-EBI",
    "htsjdk.samtools.CRAMFileReader": "2013-2016 EMBL-EBI",
    "htsjdk.samtools.CRAMFileWriter": "2013 EMBL-EBI",
    "htsjdk.samtools.CRAMIterator": "2013-2016 EMBL-EBI",
    "htsjdk.samtools.cram.build.CompressionHeaderFactory": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.build.ContainerFactory": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.build.CramIO": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.build.Utils": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.common.MutableInt": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.ByteArrayLenEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.CRAMEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.EncodingFactory": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.BetaIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.BetaIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.CanonicalHuffmanByteCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.CanonicalHuffmanByteEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.CanonicalHuffmanIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.CanonicalHuffmanIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.GammaIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.GammaIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.SubexponentialIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.SubexponentialIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombLongCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombLongEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombRiceIntegerCodec": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.experimental.GolombRiceIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.huffmanUtils.HuffmanBitCode": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.huffmanUtils.HuffmanLeaf": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.huffmanUtils.HuffmanNode": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.core.huffmanUtils.HuffmanTree": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.external.ByteArrayStopEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.external.ExternalByteArrayEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.external.ExternalByteEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.external.ExternalIntegerEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.external.ExternalLongEncoding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.reader.CramRecordReader": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.reader.DataSeriesReader": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.BaseQualityScore": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Bases": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Deletion": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.HardClip": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.InsertBase": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Insertion": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Padding": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.ReadBase": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.ReadFeature": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.RefSkip": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Scores": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.SoftClip": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.readfeatures.Substitution": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.writer.CramRecordWriter": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.encoding.writer.DataSeriesWriter": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.BitInputStream": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.BitOutputStream": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.CountingInputStream": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.DefaultBitInputStream": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.DefaultBitOutputStream": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.io.InputStreamUtils": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.ref.ReferenceSource": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.CompressionHeader": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.Container": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.CramHeader": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.DataSeries": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.DataSeriesType": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.EncodingDescriptor": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.EncodingID": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.ReadTag": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.Slice": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.SubstitutionMatrix": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.block.Block": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.block.BlockCompressionMethod": "2013 EMBL-EBI",
    "htsjdk.samtools.cram.structure.block.BlockContentType": "2013 EMBL-EBI",
    "htsjdk.samtools.util.Murmur3": "2011 The Guava Authors",
    "htsjdk.variant.utils.BinomialCoefficientUtil": "2010-2012 CS Systèmes d'Information",
}

# Inside the CRAM crate a bare class name is a citation. Elsewhere it is not ("Insertion" is
# also a GATK type), so it counts only fully qualified. Two simple names are shared with
# MIT-licensed htsjdk classes and need the package everywhere.
AMBIGUOUS = {"Utils", "Block"}
CITE = r"\b{}(?:\.java|`|::|\.[a-z]\w*\b)"
PORT_LINE = r"(?i)^.*\b(?:ported from|port of|ports|translated from)\b.*(?:{}).*$"


def first_paragraph(text):
    """The module doc's first paragraph, and any of its paragraphs that says what it ports."""
    paragraphs, current = [], []
    for line in text.splitlines():
        if not line.startswith("//!"):
            if paragraphs or current:
                break
            continue
        if line.strip() == "//!":
            paragraphs.append(current)
            current = []
        else:
            current.append(line)
    paragraphs.append(current)
    keep = [p for i, p in enumerate(paragraphs)
            if i == 0 or re.search(r"(?i)\b(?:ported from|port of|translated from)\b", " ".join(p))]
    return "\n".join(line for p in keep for line in p)


def cited(path, text):
    """The (source, copyright) pairs this file cites."""
    found = {}
    for (qualified, named), (name, holder) in LIBRARIES.items():
        if (re.search(qualified, text) or re.search(PORT_LINE.format(named), text, re.M)
                or re.search(named, first_paragraph(text))):
            found[name] = holder
    for fq, holder in HTSJDK_APACHE.items():
        pkg, simple = fq.rsplit(".", 1)
        if fq in text or fq.replace(".", "/") in text:
            hit = True
        elif "htsjdk-cram" in path.parts and simple not in AMBIGUOUS:
            hit = re.search(CITE.format(simple), text)
        else:
            hit = False
        if hit:
            found[f"htsjdk {simple}"] = f"Copyright {holder}"
    return found


def notice(found, spdx):
    names = sorted(found)
    holders = sorted(set(found.values()))
    lines = [
        f"SPDX-License-Identifier: {spdx}",
        "",
        "Portions of this file are translated to Rust from code licensed under the Apache",
        "License, Version 2.0: " + ", ".join(names) + ".",
        *holders,
        f"{MARK} (the \"License\"); you may not use",
        "this file except in compliance with the License. You may obtain a copy of the License at",
        "http://www.apache.org/licenses/LICENSE-2.0 or in THIRD-PARTY-NOTICES. Unless required by",
        "applicable law or agreed to in writing, software distributed under the License is",
        "distributed on an \"AS IS\" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.",
        f"Changed: translated from Java to Rust by {ME}, 2026.",
    ]
    wrapped = []
    for line in lines:  # the library list can be long
        while len(line) > 97:
            cut = line.rfind(" ", 0, 97)
            wrapped.append(line[:cut])
            line = line[cut + 1:]
        wrapped.append(line)
    return "".join(f"// {l}".rstrip() + "\n" for l in wrapped) + "\n"


def main(argv):
    fix = "--fix" in argv
    root = Path(".")
    spdx_own = re.search(r'^license = "([^"]+)"', (root / "Cargo.toml").read_text(), re.M).group(1)
    spdx = spdx_own if spdx_own == "Apache-2.0" else f"{spdx_own} AND Apache-2.0"
    missing = []
    for path in sorted(root.glob("crates/*/src/**/*.rs")):
        text = path.read_text()
        found = cited(path, text)
        if not found or MARK in text[:3000]:
            continue
        missing.append((path, found))
        if fix:
            path.write_text(notice(found, spdx) + text)
    for path, found in missing:
        print(f"  {path}: {', '.join(sorted(found))}")
    if missing and not fix:
        print(f"\n{len(missing)} files port Apache-2.0 code without its notice; run with --fix.")
        return 1
    print(f"{'wrote' if fix else 'checked'}: {len(missing)} missing notices")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
