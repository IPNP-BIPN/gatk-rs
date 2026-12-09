#!/usr/bin/env python3
"""Write each zlib tile of the GenomicsDBImport golden's workspaces as N.tile (inflated) and N.ref (as stored)."""
import base64, gzip, os, sys, zlib
golden, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
n = 0
for line in gzip.open(golden, "rt", encoding="utf-8", errors="replace"):
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 4 or parts[0] != "file":
        continue
    name = parts[2]
    if not name.endswith(".tdb") or "__array_schema" in name or name.endswith("__tiledb_fragment.tdb"):
        continue
    rest = base64.b64decode(parts[3])
    while rest:
        d = zlib.decompressobj(15)
        try:
            tile = d.decompress(rest)
        except zlib.error:
            break
        used = len(rest) - len(d.unused_data)
        open(os.path.join(out, f"{n:06d}.tile"), "wb").write(tile)
        open(os.path.join(out, f"{n:06d}.ref"), "wb").write(rest[:used])
        n += 1
        rest = d.unused_data
print("tiles", n)
