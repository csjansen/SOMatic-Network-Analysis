"""Works out the exact test again, slowly and with whole numbers, and compares.

Usage: check_exact.py <Link folder> <FIMO folder start> <side> <1, 2 or pair> <AllOut> <ZScore_out> <rate>
"""
import collections
import os
import sys
from fractions import Fraction
from math import comb

links, fimo, side, group, all_out, enriched, rate = sys.argv[1:]
side, rate = int(side), float(rate)
key = {"1": lambda i, j: i, "2": lambda i, j: j, "pair": lambda i, j: (i, j)}[group]
members, hits, motifs = collections.defaultdict(set), collections.defaultdict(set), set()
for i in range(side):
    for j in range(side):
        with open(f"{links}/Combo_{i}_{j}") as lines:
            regions = {(c, int(a), int(b)) for c, a, b, _ in (line.rstrip("\n").split("\t") for line in lines)}
        members[key(i, j)] |= regions
        path = f"{fimo}_{i}_{j}_fimo/fimo.tsv"
        if not os.path.exists(path):
            continue
        for line in list(open(path))[1:]:
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            motif, chrom, start, stop = fields[0], fields[2], int(fields[3]), int(fields[4])
            motifs.add(motif)
            hits[motif, key(i, j)] |= {r for r in regions if r[0] == chrom and r[1] <= start and stop <= r[2]}

everything = set().union(*members.values())
total = len(everything)
p = {}
for motif in motifs:
    marked = len(set().union(*(hits[motif, g] for g in members)))
    for g, regions in members.items():
        if regions:
            n, k = len(regions), len(hits[motif, g])
            ways = sum(comb(marked, x) * comb(total - marked, n - x) for x in range(k, min(n, marked) + 1))
            p[motif, g] = float(Fraction(ways, comb(total, n)))
expected, lowest = {}, 1.0
for rank, name in reversed(list(enumerate(sorted(p, key=p.get), 1))):
    lowest = min(lowest, p[name] * len(p) / rank)
    expected[name] = lowest

wrong = compared = 0
kept = set()
for line in open(all_out):
    motif, i, j, share, q, _, size, *sites = line.rstrip("\n").split("\t")
    g = key(int(i), int(j))
    if not members[g]:
        continue
    compared += 1
    n, k = len(members[g]), len(hits[motif, g])
    wrong += int(size) != n or abs(float(share) - k / n) > 1e-5 or abs(float(q) - expected[motif, g]) > 1e-4 * expected[motif, g]
    if sites and expected[motif, g] <= rate:
        kept.add((motif, i, j))
wrong += kept != {tuple(line.split("\t")[:3]) for line in open(enriched)}
print(f"{compared} compared, {len(kept)} enriched, {wrong} wrong")
sys.exit(wrong > 0 or compared == 0 or not kept)
