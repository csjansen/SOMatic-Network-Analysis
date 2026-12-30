"""Works out the t values of MotifChange again, by solving the normal
equations, and checks that it finds the motifs that make_change.py put in.

Usage: check_change.py <folder of make_change.py> <table> <pairs>
"""
import bisect
import collections
import math
import sys

folder = sys.argv[1]
cells = open(f"{folder}/cells.txt").read().split()
late = [c.startswith("24h") for c in cells]
matrix = {}
for line in open(f"{folder}/matrix.tsv"):
    name, *values = line.split()
    matrix[name] = [int(v) for v in values]
sequence, name = {}, ""
for line in open(f"{folder}/regions.fa"):
    if line[0] == ">":
        name = line[1:].strip()
    else:
        sequence[name] = line.strip()
names = [n for n in matrix if any(matrix[n])]  # regions that are never open are left out
row = [int(n.split(":")[1].split("-")[0]) // 1000 - 1 for n in names]  # as numbered by make_change.py
place = {}
for r, name in enumerate(names):
    chrom, span = name.split(":")
    for at in range(*map(int, span.split("-"))):
        place[chrom, at] = r
hits, sites = collections.defaultdict(set), collections.defaultdict(set)
for line in list(open(f"{folder}/fimo.tsv"))[1:]:
    motif, _, chrom, start, stop, strand, *_ = line.split("\t")
    if (chrom, int(start)) not in place:
        continue
    hits[motif].add(place[chrom, int(start)])
    sites[motif, place[chrom, int(start)]].add(f"{chrom}:{start}-{stop}-{strand}")

depth = [sum(matrix[n][c] for n in names) for c in range(len(cells))]
share = sum(d for d, l in zip(depth, late) if l) / sum(depth)
y = []
for n in names:
    total = sum(matrix[n])
    y.append((sum(v for v, l in zip(matrix[n], late) if l) - total * share) / math.sqrt(max(total, 1) * share * (1 - share)))


def bins(value, count=10):
    ordered = sorted(value)
    return [bisect.bisect_left(ordered, v) * count // len(value) for v in value]


properties = [bins([(sequence[n].count("G") + sequence[n].count("C")) / len(sequence[n]) for n in names]),
              bins([sequence[n].count("CG") / len(sequence[n]) for n in names]),
              bins([len(sequence[n]) for n in names]), bins([sum(matrix[n]) for n in names])]
columns = [[1.0] * len(names)]
for values in properties:
    for b in sorted(set(values) - {min(values)}):
        columns.append([float(v == b) for v in values])


def t_value(motif):
    x = columns + [[float(r in hits[motif]) for r in range(len(names))]]
    size = len(x)
    a = [[sum(p * q for p, q in zip(x[i], x[j])) for j in range(size)] + [sum(p * q for p, q in zip(x[i], y))] + [float(i == size - 1)] for i in range(size)]
    for i in range(size):
        best = max(range(i, size), key=lambda k: abs(a[k][i]))
        a[i], a[best] = a[best], a[i]
        for k in range(size):
            if k != i:
                factor = a[k][i] / a[i][i]
                a[k] = [p - factor * q for p, q in zip(a[k], a[i])]
    beta = [a[i][size] / a[i][i] for i in range(size)]
    variance = sum((v - sum(b * c[r] for b, c in zip(beta, x))) ** 2 for r, v in enumerate(y)) / (len(names) - size)
    return beta[-1] / math.sqrt(variance * a[-1][-1] / a[-1][size - 1])


wrong, rate, direction = 0, {}, {}
for line in list(open(f"{folder}/{sys.argv[2]}"))[1:]:
    motif, regions, _, way, t, spread, p, q, r1, r2 = line.split()
    rate[motif], direction[motif] = float(q), way
    expected = t_value(motif)
    if int(regions) != len(hits[motif]) or abs(float(t) - expected) > 1e-3 * max(1, abs(expected)):
        print("wrong", motif, t, expected)
        wrong += 1
found = {m for m in rate if rate[m] <= .05}
print("found", found, {m: direction[m] for m in found}, len(rate), "motifs")
wrong += found != {"UP", "DOWN"} or direction["UP"] != "opening" or direction["DOWN"] != "closing"

listed = collections.defaultdict(set)
for line in open(f"{folder}/{sys.argv[3]}"):
    motif, i, j, _, q, *here = line.rstrip("\n").split("\t")
    listed[motif, int(i) * 2 + int(j)] |= set(here)
expected = collections.defaultdict(set)
for motif, sign in (("UP", 1), ("DOWN", -1)):
    for r in hits[motif]:
        if row[r] % 2 and y[r] * sign >= 1.645:
            expected[motif, row[r] % 4] |= sites[motif, r]
wrong += listed != expected
print(sum(map(len, listed.values())), "sites in pairs,", wrong, "wrong")
sys.exit(wrong > 0)
