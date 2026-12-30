"""Writes a made-up matrix in which regions with the motif UP open and those
with DOWN close, with GC content, length and replicates that get in the way.

Usage: make_change.py <folder>
"""
import os
import random
import sys

folder = sys.argv[1]
random.seed(8)
os.makedirs(f"{folder}/Link")
cells = [f"{time}.r{1 + (c % 2)}.{c}" for time in ("0h", "24h") for c in range(30)]
with open(f"{folder}/cells.txt", "w") as out:
    out.write("\n".join(cells) + "\n")
depth = [random.uniform(.5, 1.5) * (.8 if c < 30 else 1) for c in range(60)]
motifs = ["UP", "DOWN", "GCRICH"] + [f"NONE{m}" for m in range(20)]
with open(f"{folder}/matrix.tsv", "w") as matrix, open(f"{folder}/regions.fa", "w") as fasta, open(f"{folder}/fimo.tsv", "w") as fimo:
    combos = [open(f"{folder}/Link/Combo_{i}_{j}", "w") for i in range(2) for j in range(2)]
    fimo.write("motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n")
    for r in range(1200):
        start, gc = 1000 * (r + 1), random.uniform(.25, .75)
        stop = start + random.randint(80, 300)
        name = f"chr{1 + r % 3}:{start}-{stop}"
        fasta.write(f">{name}\n" + "".join(random.choice("GC" if random.random() < gc else "AT") for _ in range(stop - start)) + "\n")
        has = [m for m in motifs if random.random() < (gc - .2 if m == "GCRICH" else .15)]
        for motif in has:
            for _ in range(random.choice([1, 1, 2])):
                at = random.randint(start, stop - 12)
                fimo.write(f"{motif}\t\tchr{1 + r % 3}\t{at}\t{at + 10}\t{random.choice('+-')}\t9\t1e-05\t\tACGT\n")
        # Regions rich in GC open too, so GCRICH looks enriched without the adjustment.
        effect = 1.2 * ("UP" in has) - 1.2 * ("DOWN" in has) + 3 * (gc - .5)
        base = random.uniform(.1, .4)
        row = [int(random.random() < min(.95, base * depth[c] * 2 ** (effect / 2 * (1 if c >= 30 else -1)))) for c in range(60)]
        matrix.write(name + "\t" + "\t".join(map(str, row)) + "\n")
        if r % 2:
            combos[r % 4].write(f"chr{1 + r % 3}\t{start}\t{stop}\tGENE{r % 50}\n")
