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

Add `-Regions <training matrix of the DNA SOM>` to search all of its regions, also those that are not linked to a gene. Step 3b needs that. `-Parts <n>` sets how many FIMO programs run at the same time (4).

Without `-Together`, each pair of metaclusters is searched by itself. Don't combine that with `-Thresh`: FIMO then works out the q values within each pair, and the same site can pass in a small pair and fail in a large one.

This runs on your own machine. On a cluster, add `-Cluster <name>`, where the name is a file in `clusters/` with the lines that go at the top of each job. Copy the one that is closest to your cluster and change it: `aci` and `riv` are for Slurm (`sbatch`), `hpc` is for Grid Engine (`qsub`). `MotifSearchLMs-aci.sh`, `MotifSearchLMs-riv.sh` and `MotifSearchLMs-hpc.sh` still work as shortcuts.

Pairs that already have results are skipped, so run the same command again if some jobs failed.

3.) Find the enriched motifs, once all jobs are done. There are two questions you can ask.

**3a.) Which motifs are typical of a metacluster?**

```
./MotifEnrichment.sh -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -LinkFolder <Location of Linked Metacluster folder> -Analysis <Name of Motif Analysis> -Pval <False discovery rate, such as .05>
```

For every motif and every metacluster of SOM 1, this asks whether more regions have a match than you would expect if the regions were drawn at random from all linked regions (a one-sided hypergeometric test). After a search with `-Together`, regions are only compared with regions of about the same GC content and length. `-Pval` is the false discovery rate over all motifs and metaclusters. Each pair then gets the enriched motifs of its metacluster of SOM 1, with the sites in its own regions. So a motif listed for a pair is enriched in the whole metacluster, not necessarily in that pair.

`-Group 2` tests the metaclusters of SOM 2, and `-Group pair` tests each pair. Most pairs have too few regions to show anything. `-Test zscore` gives the calculation used until 2026.

If your system only has FIMO v4.12, add `-Fimo 4.12`.

This writes `ZScore_out` (the enriched motifs) and `AllOut` (every motif in every pair) in the analysis folder. The columns are: motif, metacluster 1, metacluster 2, share of the regions with a match in the tested group, false discovery rate, then the binding sites. `AllOut` also has the share you would expect by chance and the number of regions in the group before the sites. With `-Test zscore`, the fourth and fifth columns are the share of the genes and the z score, as before.

**3b.) Which motifs are typical of regions that open or close?** This needs single cells from two time points or conditions, and a search with `-Together -Regions`:

```
./MotifChange.sh -Analysis <Name of Motif Analysis> -LinkFolder <Location of Linked Metacluster folder> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -Matrix <training matrix of the DNA SOM> -SampleList <names of its cells> -Before <text such as 0h> -After <text such as 24h> -Batches <text such as r1,r2>
```

`-Before`, `-After` and `-Batches` are pieces of text in the names of the cells. For every motif, a linear model asks whether regions with a match change more than others with the same GC content, CpG content, length and openness. Shuffling the cells within each replicate shows how large the differences get by chance, and the result is corrected for that.

`Change_all` lists all motifs: regions with a match, their share, direction, t value, its spread by chance, p value, false discovery rate, and the t value in each replicate. Look at the last ones: a motif that only shows up in one replicate is less certain. `Change_out` has the enriched motifs for step 4, with only the sites in regions that clearly change in the same direction (`-MinChange`).

4.) Generate the network:

```
./MakeNetwork.sh -Analysis <Name of Motif Analysis> -LinkFolder <Location of Linked Metacluster folder> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -Output <Output File Location>
```

The columns are: motif, TF, `->`, gene, chromosome, start, stop, strand, metacluster 1, metacluster 2, then the share and the false discovery rate (or z score) from step 3.

Add `-Change` to use the motifs of step 3b instead of 3a. Add `-MotifFile <tsv>` to turn motif IDs into gene names, as with the annotation table of HOCOMOCO. Add `-AllGenes` to link a binding site to every gene its region is linked to, not only the first one listed.

`make test` compares the programs with the version from before the clean-up. It needs a git clone with the full history. See [CHANGES.md](CHANGES.md) for what changed.
