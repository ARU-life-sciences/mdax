#!/usr/bin/env python3
"""digest.py fasta|lines < data: order-independent digest of FASTA records or of lines.

Prints "<count>\t<sum of 64-bit blake2b digests mod 2^64>". mdax writes records and report rows in the
order its workers finish, so two runs are compared as multisets, without sorting gigabytes of output.
"""
import hashlib, sys
mode = sys.argv[1]
n = tot = 0
def add(b):
    global n, tot
    n += 1; tot = (tot + int.from_bytes(hashlib.blake2b(b, digest_size=8).digest(), "little")) % (1 << 64)
rec = []
for line in sys.stdin.buffer:
    if mode == "lines":
        add(line)
    elif line.startswith(b">"):
        if rec: add(b"".join(rec))
        rec = [line]
    else:
        rec.append(line)
if rec: add(b"".join(rec))
print(f"{n}\t{tot:016x}")
