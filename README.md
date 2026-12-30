# SOMatic-Network-Analysis

This package is for performing network analysis on Linked Metaclusters from [SOMatic](https://github.com/csjansen/SOMatic).

You need a C++17 compiler (GCC 9 or newer, or clang), bedtools, and FIMO from the MEME suite (5.x, or 4.12).

Download the repo and make it:

```
git clone http://github.com/csjansen/SOMatic-Network-Analysis
cd SOMatic-Network-Analysis
make
```

1.) Build the reference genome background file from the fasta reference genome:

```
fasta-get-markov hg38.fa > hg38_bg
```

2.) Search the linked regions for motifs:

```
./MotifSearchLMs.sh -LinkFolder <Linked Metacluster Folder> -Analysis <Name of this analysis> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -MotifDatabase <MEME file> -ReferenceGenome <Ref genome fasta> -BGFile <location of the ref genome background> -Together
```

`-Together` searches all regions once, so a match means the same in every pair. It keeps matches with a p value below 1e-4, or below the q value you give with `-Thresh`.

Without `-Together`, each pair of metaclusters is searched by itself. Don't combine that with `-Thresh`: FIMO then works out the q values within each pair, and the same site can pass in a small pair and fail in a large one.

This runs on your own machine. On a cluster, add `-Cluster <name>`, where the name is a file in `clusters/` with the lines that go at the top of each job. Copy the one that is closest to your cluster and change it: `aci` and `riv` are for Slurm (`sbatch`), `hpc` is for Grid Engine (`qsub`). `MotifSearchLMs-aci.sh`, `MotifSearchLMs-riv.sh` and `MotifSearchLMs-hpc.sh` still work as shortcuts.

Pairs that already have results are skipped, so run the same command again if some jobs failed.

3.) Run motif enrichment, once all jobs are done:

```
./MotifEnrichment.sh -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -LinkFolder <Location of Linked Metacluster folder> -Analysis <Name of Motif Analysis> -Pval <False discovery rate, such as .05>
```

For every motif and every metacluster of SOM 1, this asks whether more regions have a match than you would expect if the regions were drawn at random from all linked regions (a one-sided hypergeometric test). `-Pval` is the false discovery rate over all motifs and metaclusters. Each pair then gets the enriched motifs of its metacluster of SOM 1, with the sites in its own regions. So a motif listed for a pair is enriched in the whole metacluster, not necessarily in that pair.

`-Group 2` tests the metaclusters of SOM 2, and `-Group pair` tests each pair. Most pairs have too few regions to show anything. `-Test zscore` gives the calculation used until 2026.

If your system only has FIMO v4.12, add `-Fimo 4.12`.

This writes `ZScore_out` (the enriched motifs) and `AllOut` (every motif in every pair) in the analysis folder. The columns are: motif, metacluster 1, metacluster 2, share of the regions with a match in the tested group, false discovery rate, then the binding sites. `AllOut` also has the share among all regions and the number of regions in the group before the sites. With `-Test zscore`, the fourth and fifth columns are the share of the genes and the z score, as before.

4.) Generate the network:

```
./MakeNetwork.sh -Analysis <Name of Motif Analysis> -LinkFolder <Location of Linked Metacluster folder> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -Output <Output File Location>
```

The columns are: motif, TF, `->`, gene, chromosome, start, stop, strand, metacluster 1, metacluster 2, then the share and the false discovery rate (or z score) from step 3.

Add `-MotifFile <tsv>` to turn motif IDs into gene names, as with the annotation table of HOCOMOCO. Add `-AllGenes` to link a binding site to every gene its region is linked to, not only the first one listed.

`make test` compares the programs with the version from before the clean-up. It needs a git clone with the full history. See [CHANGES.md](CHANGES.md) for what changed.
