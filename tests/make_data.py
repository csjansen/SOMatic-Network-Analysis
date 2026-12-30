"""Writes small made-up Link, FIMO, motif name and ChIP files for the tests.

Usage: make_data.py <folder> [pairs per side] [regions per pair] [matches per pair]
"""
import os
import random
import sys

folder = sys.argv[1]
side, region_count, match_count = [int(x) for x in sys.argv[2:5]] or [6, 60, 900]
random.seed(4)
os.makedirs(f"{folder}/Link", exist_ok=True)
chroms = ["chr1", "chr2", "chr10", "chrX", "chrUn_KI270302v1"]
motifs = [f"TF{m}_HUMAN.H11MO.0.{'ABCD'[m % 4]}" for m in range(40)]
header = "motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n"

# The two layouts of the HOCOMOCO table. TF7 is missing: it keeps its ID.
with open(f"{folder}/names.tsv", "w") as names, open(f"{folder}/names_site.tsv", "w") as site:
    names.write("Model\tTranscription factor\tModel length\tQuality\n")
    site.write("Model\tLOGO\tTranscription factor\tModel length\n")
    for m, motif in enumerate(motifs):
        if m != 7:
            names.write(f"{motif}\tTF{m}\t11\t{motif[-1]}\n")
            site.write(f"{motif}\t\tTF{m}\t11\n")
with open(f"{folder}/xeno.tsv", "w") as xeno:
    for g in range(0, 300, 3):
        xeno.write(f"GENE{g}\t1\tXeno{g}\n")

peaks = []
sequence_of = {}
for i in range(side):
    for j in range(side):
        empty = (i, j) in [(1, 2), (4, 4)]
        regions = []
        with open(f"{folder}/Link/Combo_{i}_{j}", "w") as combo:
            for _ in range(0 if empty else random.randint(region_count // 3, region_count)):
                start = random.randint(1000, 400 * region_count)
                region = (random.choice(chroms), start, start + random.randint(150, 900))
                regions.append(region)
                sequence_of[region] = None
                for _ in range(random.choice([1, 1, 1, 2, 3])):
                    combo.write("\t".join(map(str, region)) + f"\tGENE{random.randrange(300)}\n")
            combo_lines = regions[:3]
            for region in combo_lines:  # the same region again, further down
                combo.write("\t".join(map(str, region)) + f"\tGENE{random.randrange(300)}\n")
        if empty or (i, j) == (0, 3):  # one pair whose FIMO job failed
            continue
        os.makedirs(f"{folder}/Motifs_{i}_{j}_fimo", exist_ok=True)
        common = random.sample(motifs, 8)
        lines = []
        for _ in range(random.randint(match_count // 3, match_count)):
            chrom, start, stop = random.choice(regions)
            at = random.randint(start - 8, stop - 6)  # a few hang over the edge
            motif = random.choice(common if random.random() < .6 else motifs)
            lines.append(f"{motif}\t{motif.split('_')[0]}\t{chrom}\t{at}\t{at + 10}\t{random.choice('+-')}\t12.1\t1e-05\t0.01\tACGTACGTACG\n")
        text = header + "".join(lines)
        with open(f"{folder}/Motifs_{i}_{j}_fimo/fimo.tsv", "w") as out:
            out.write(text + "\n# FIMO (Find Individual Motif Occurrences): Version 5.1.1\n")
        with open(f"{folder}/Motifs_{i}_{j}_fimo/fimo.txt", "w") as out:
            out.write(text)
        for chrom, start, stop in random.sample(regions, 5):
            shift = random.randint(-600, 600)
            peaks.append(f"{chrom}\t{start + shift}\t{stop + shift}\tpeak\t1\t.\n")
with open(f"{folder}/peaks.bed", "w") as out:
    out.writelines(peaks)
letters = random.Random(5)  # apart, so that the files above stay the same
with open(f"{folder}/regions.fa", "w") as out:
    for chrom, start, stop in sequence_of:
        gc = letters.uniform(.2, .8)
        out.write(f">{chrom}:{start}-{stop}\n")
        out.write("".join(letters.choice("GC" if letters.random() < gc else "AT") for _ in range(stop - start)) + "\n")
