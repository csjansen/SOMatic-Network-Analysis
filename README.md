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
./MotifSearchLMs.sh -LinkFolder <Linked Metacluster Folder> -Analysis <Name of this analysis> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -MotifDatabase <MEME file> -ReferenceGenome <Ref genome fasta> -Thresh <q value threshold> -BGFile <location of the ref genome background>
```

This runs on your own machine, one pair of metaclusters after the other. On a cluster, add `-Cluster <name>`, where the name is a file in `clusters/` with the lines that go at the top of each job. Copy the one that is closest to your cluster and change it: `aci` and `riv` are for Slurm (`sbatch`), `hpc` is for Grid Engine (`qsub`). `MotifSearchLMs-aci.sh`, `MotifSearchLMs-riv.sh` and `MotifSearchLMs-hpc.sh` still work as shortcuts.

Pairs that already have results are skipped, so run the same command again if some jobs failed.

3.) Run motif enrichment, once all jobs are done:

```
./MotifEnrichment.sh -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -LinkFolder <Location of Linked Metacluster folder> -Analysis <Name of Motif Analysis> -Pval <Desired zscore pvalue>
```

The p value is corrected for the number of pairs of metaclusters. If your system only has FIMO v4.12, add `-Fimo 4.12`.

This writes `ZScore_out` (the enriched motifs) and `AllOut` (every motif in every pair) in the analysis folder. The columns are: motif, metacluster 1, metacluster 2, share of the genes with a match, z score, then the binding sites. `AllOut` also has the average share and the number of regions before the sites.

4.) Generate the network:

```
./MakeNetwork.sh -Analysis <Name of Motif Analysis> -LinkFolder <Location of Linked Metacluster folder> -Metacluster1 <Number of DNA metaclusters> -Metacluster2 <Number of RNA metaclusters> -Output <Output File Location>
```

The columns are: motif, TF, `->`, gene, chromosome, start, stop, strand, metacluster 1, metacluster 2, share of the genes, z score.

Add `-MotifFile <tsv>` to turn motif IDs into gene names, as with the annotation table of HOCOMOCO. Add `-AllGenes` to link a binding site to every gene its region is linked to, not only the first one listed.

`make test` compares the programs with the version from before the clean-up. It needs a git clone with the full history. See [CHANGES.md](CHANGES.md) for what changed.
