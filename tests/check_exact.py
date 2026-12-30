"""Works out the exact test again, slowly and with whole numbers, and compares.

Usage: check_exact.py <Link folder> <FIMO folder start> <side> <1, 2 or pair> <AllOut> <ZScore_out> <rate> [fasta]
"""
import bisect
import collections
import os
import sys
from fractions import Fraction
from math import comb

links, fimo, side, group, all_out, enriched, rate = sys.argv[1:8]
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
stratum = dict.fromkeys(everything, 0)
if len(sys.argv) > 8:
    sequences, name = {}, ""
    for line in open(sys.argv[8]):
        if line[0] == ">":
            name = line[1:].strip()
            sequences[name] = ""
        else:
            sequences[name] += line.strip().upper()
    text = {r: sequences[f"{r[0]}:{r[1]}-{r[2]}"] for r in everything}

    def bins(value, count):
        ordered = sorted(value.values())
        return {r: bisect.bisect_left(ordered, v) * count // total for r, v in value.items()}
    gc = bins({r: (s.count("G") + s.count("C")) / len(s) for r, s in text.items()}, max(1, min(10, total // 300)))
    length = bins({r: len(s) for r, s in text.items()}, 3 if total >= 900 else 1)
    stratum = {r: (gc[r], length[r]) for r in everything}
    print(len(set(stratum.values())), "strata")
sizes = collections.Counter(stratum.values())
p, expected_share = {}, {}
for motif in motifs:
    marked = collections.Counter(stratum[r] for r in set().union(*(hits[motif, g] for g in members)))
    for g, regions in members.items():
        if regions:
            n, k = len(regions), len(hits[motif, g])
            ways, all_ways, mean = [1], 1, 0
            for s, drawn in collections.Counter(stratum[r] for r in regions).items():
                here = [comb(marked[s], x) * comb(sizes[s] - marked[s], drawn - x) for x in range(min(drawn, marked[s]) + 1)]
                both = [0] * (len(ways) + len(here) - 1)
                for x, a in enumerate(ways):
                    for y, b in enumerate(here):
                        both[x + y] += a * b
                ways, all_ways, mean = both, all_ways * comb(sizes[s], drawn), mean + drawn * marked[s] / sizes[s]
            p[motif, g] = float(Fraction(sum(ways[k:]), all_ways))
            expected_share[motif, g] = mean / n
expected, lowest = {}, 1.0
for rank, name in reversed(list(enumerate(sorted(p, key=p.get), 1))):
    lowest = min(lowest, p[name] * len(p) / rank)
    expected[name] = lowest

wrong = compared = 0
kept = set()
for line in open(all_out):
    motif, i, j, share, q, average, size, *sites = line.rstrip("\n").split("\t")
    g = key(int(i), int(j))
    if not members[g]:
        continue
    compared += 1
    n, k = len(members[g]), len(hits[motif, g])
    wrong += int(size) != n or abs(float(share) - k / n) > 1e-5 or abs(float(average) - expected_share[motif, g]) > 1e-5 or abs(float(q) - expected[motif, g]) > 1e-4 * expected[motif, g]
    if sites and expected[motif, g] <= rate:
        kept.add((motif, i, j))
wrong += kept != {tuple(line.split("\t")[:3]) for line in open(enriched)}
print(f"{compared} compared, {len(kept)} enriched, {wrong} wrong")
sys.exit(wrong > 0 or compared == 0 or not kept)
