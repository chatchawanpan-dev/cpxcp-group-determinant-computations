"""Verify the sufficient minimum criterion on a prefix of the HHO prime table.

Usage: python3 check_minimum_range.py LIMIT CENSUS.csv < indices.txt
The input must include a complete row at or above LIMIT.
"""
import csv
import hashlib
import math
import sys

limit = int(sys.argv[1])
with open(sys.argv[2], newline="") as dataset:
    local = {
        int(row["p"]): tuple(map(int, row["irregular_indices_2i"].split()))
        for row in csv.DictReader(dataset, delimiter=";")
    }

sieve = bytearray(b"\1") * limit
sieve[:2] = b"\0\0"
for prime in range(2, math.isqrt(limit - 1) + 1):
    if sieve[prime]:
        first = prime * prime
        sieve[first::prime] = b"\0" * ((limit - 1 - first) // prime + 1)

prime_rows = (p for p in range(3, limit, 2) if sieve[p])
digest = hashlib.sha256()
checked = irregular = pairs = profiles = odd_profiles = overlaps = 0
minimum_odd_margin = None
failures = []
crossed_cutoff = False

for line in sys.stdin.buffer:
    if not line.endswith(b"\n"):
        raise SystemExit("Incomplete input row before the cutoff")
    p, *indices = map(int, line.split())
    if p >= limit:
        crossed_cutoff = True
        break
    if p != next(prime_rows, None):
        raise SystemExit(f"Unexpected prime row at {p}")
    if any(k < 2 or k > p - 3 or k % 2 for k in indices):
        raise SystemExit(f"Invalid irregular index at {p}: {indices}")
    if any(k >= j for k, j in zip(indices, indices[1:])):
        raise SystemExit(f"Unsorted or repeated index at {p}: {indices}")
    digest.update(line)
    if p in local:
        if tuple(indices) != local[p]:
            raise SystemExit(f"Census disagreement at {p}")
        overlaps += 1
    if p < 11:
        continue
    checked += 1
    irregular += bool(indices)
    pairs += len(indices)
    halves = tuple(k // 2 for k in indices)
    obstruction_degrees = []
    a = 1
    while True:
        degree = min(((2*a+1)*(i//a) for i in halves if i % a == 0), default=p)
        if degree > p - 1:
            break
        obstruction_degrees.append(degree)
        a += 1
    r = a
    for t in range(2, 2*r + 1):
        if t == 2:
            d = 6
        elif t % 2 == 0:
            d = t
        else:
            d = obstruction_degrees[(t-1)//2 - 1]
        margin = (p - d) - (2 + 2*r - t)
        profiles += 1
        if t % 2 == 1:
            odd_profiles += 1
            if minimum_odd_margin is None or margin < minimum_odd_margin[0]:
                minimum_odd_margin = (margin, p, t, d, r, indices)
        if margin < 0:
            failures.append((p, t, d, r, margin, indices))

if not crossed_cutoff or next(prime_rows, None) is not None:
    raise SystemExit("Incomplete prime coverage before the cutoff")
print("cutoff p <", limit)
print("primes checked (p >= 11):", checked)
print("irregular primes checked:", irregular)
print("irregular pairs checked:", pairs)
print("profile checks:", profiles, "odd profile checks:", odd_profiles)
print("agreement with local census:", overlaps, "rows")
print("minimum odd-profile margin (margin, p, t, d, r, indices):", minimum_odd_margin)
print("profiles failing the criterion:", len(failures), failures[:20])
print("sha256 of table rows for p below cutoff:", digest.hexdigest())
if failures:
    raise SystemExit(1)
