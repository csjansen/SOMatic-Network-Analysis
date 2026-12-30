# The clean-up of December 2026

Both existing programs were rewritten in C++17 around a small shared folder, and the three motif search scripts became one. The commands from the README still work.

## Mistakes that changed results

If you made networks with the version from August 2024, these are the ones to know about.

- **The first binding site of every motif was left out of the network.** In August 2024 `MotifZScore` stopped writing an empty column, but `MakeNetwork` kept counting it. A motif with one site in a pair of metaclusters disappeared from that pair altogether.
- **Every strand in the network was "-".** `MakeNetwork` read the wrong character, also since August 2024.
- **A very strict p value removed the cutoff.** Below about 3e-8, after dividing by the number of pairs, the cutoff turned into minus infinity and every motif passed. Just above that, it was off in the second decimal of the z score.
- **`MotifEnrichment.sh` found no regions** if `-LinkFolder` had no slash at its end.
- **Sites on contigs such as chrUn_KI270302v1 or chr6_GL000256v2_alt never matched**, because the search scripts put the whole name in capitals.
- **A pair without a Combo file** got a random number of regions.

## New enrichment tests

`MotifZScore` now uses an exact test by default. **This changes results.** `-Test zscore` gives the old ones. The program `MotifChange` is new.

The old z score did not separate signal from chance on the data of Jansen et al. 2019 (107 x 39 metaclusters, 12,185 linked regions, half of the pairs with one or two regions, HOCOMOCO v11 core). Enriched at .05:

| | real regions | regions shuffled, 10 times |
|---|---|---|
| z score, pairs | 7,488 | 7,583 on average |
| exact, pairs | 0 | 0 each time |
| exact, metaclusters of SOM 1 | 66 | 0 nine times, 3 once |
| exact, metaclusters of SOM 2 | 14 | 0 each time |
| `MotifChange`, 0 h to 24 h, all 20,103 regions | 129 | any motif in 4 of 200 shuffles of the cells |

All rows use matches with p below 1e-4, and the z score row uses the share of regions instead of genes. What was wrong with the z score:

- **It assumes a normal distribution**, which is far off for a pair with one or two regions. One match in a pair with one region could be "significant".
- **It was not corrected for the number of motifs.**
- **`-Thresh` gave each pair its own cutoff.** The IKZF1 motif was found in 24% of the regions of pairs with one region and in 0.5% in pairs with more than 30. With one search for all, it is about 10% in both. `MotifSearchLMs.sh -Together` does that, and took 88 seconds instead of 26 minutes.

**GC content matters.** Without comparing like with like, the exact test found 614 instead of 66.

`MotifChange` was made because Ikaros, which was switched on in that experiment, is not enriched in any metacluster. Its motif is more common in regions that close (false discovery rate .024), but clearly so in only one of the two replicates (t = -4.3 and -0.8). It was the fourth way in which that motif was tested, and the rate is not corrected for that.

## Mistakes that stopped things

- The code didn't compile with a current compiler (GCC 13), and the makefile asked for a `main2.cpp` that isn't in the repository.
- The README said `-pval`, but `MotifEnrichment.sh` only knew `-Pval`. Both work now.
- `MotifSearchLMs-aci.sh` wrote a Slurm job and sent it with `qsub`, had a typo (`ecoh`) and ignored `-Thresh`. The aci and riv scripts ignored `-BGFile`. The riv script removed repeated sites only if the analysis was called "Analysis".
- The scripts counted the queued jobs of fixed user names. They now use yours.
- After a failed job, an empty results folder kept that pair from being searched again.

## What is new

- `-MotifFile` finds the names by the column title "Transcription factor". The original always took the third column, which seems to hold the motif length in HOCOMOCO's annotation table (going by a script in MotifDb; the table itself wasn't checked). Without that title, it still takes the third column. An ID without a name is used as it is, where the original left the name empty.
- `MakeNetwork -AllGenes`, see below.
- `MotifSearchLMs.sh` runs on one machine or on a cluster. The cluster settings are in `clusters/`.
- Clear messages for missing files and options. `MotifZScore` warns about pairs whose FIMO results are missing.

## Speed

12 x 12 pairs of metaclusters, about 530 regions in each, 2.9 million made-up FIMO matches, 4 cores:

| | original | now |
|---|---|---|
| MotifZScore | 15.9 s | 0.9 s (2.4 s on one core) |
| MakeNetwork | 28.4 s | 1.6 s |

Most of the total time of an analysis goes into FIMO, which this doesn't change. There is no GPU version of these two programs: they read text and look up regions, so there is nothing for a GPU to do.

## How it was checked

`make test` builds the original with five one-line fixes (`tests/original-fixes.patch`) and compares the results byte for byte: four enrichment runs, two motif networks and one ChIP network. All are the same. The old results are compared with `-Test zscore`; the exact test and `MotifChange` are compared with separate calculations in Python (`tests/check_exact.py`, `tests/check_change.py`). `MotifChange` also has to find the two motifs that were put into made-up data, and no other. It also runs all scripts in a row, with stand-ins for FIMO, bedtools and the queues.

Not checked: a real cluster. The test data is made up; real FIMO, bedtools and SOMatic data were used once, for the table above. That was on Windows with MSYS2.

## Left as it was, for you to decide

- **A site is linked to one gene.** When a region is linked to several genes, `MakeNetwork` uses the first one in the file, though the enrichment counts all of them. `-AllGenes` uses them all.
- **The z score (`-Test zscore`) mixes two counts.** It compares the share of *genes* with a match, but takes the number of *regions* as the sample size.
- **Its p value is corrected for the pairs of metaclusters, not for the number of motifs.** With hundreds of motifs, that lets more through than the p value suggests.
- **There is no licence file.** SOMatic is under the GPL. Without a licence, others formally may not reuse this code.
