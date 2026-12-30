#!/bin/bash
# Finds the motifs that are more common in regions that open or close between
# two groups of cells, after MotifSearchLMs.sh -Together -Regions <matrix>.
set -u

if [ $# -eq 0 ]; then
  cat <<END
Usage: $(basename "$0") [required options]
Required Options:
-Analysis <Name of the analysis, from MotifSearchLMs.sh>
-LinkFolder <Link output folder location>
-Metacluster1 <Number of metaclusters in SOM #1>
-Metacluster2 <Number of metaclusters in SOM #2>
-Matrix <Training matrix of the DNA SOM, one region per line>
-SampleList <Names of its cells, one per line>
-Before <Text in the names of the cells of the first group, such as 0h>
-After <Text in the names of the cells of the second group, such as 24h>
Options: <default>
-Batches <Text that tells replicates apart, such as r1,r2>
-Pval <False discovery rate to accept> <.05>
-MinChange <How clearly a region must change to be in the network, as a z score> <1.645>
-MinShare, -Shuffles, -Seed, -Threads <see MotifChange/MotifChange>
END
  exit
fi

Analysis= Options=()
while (( $# )); do
  case "$1" in
    -Analysis) Analysis=${2:-};;
    -LinkFolder) Options+=(-FusionBreakup "${2:-}");;
    -Pval|-pval) Options+=(-pval "${2:-}");;
    -Metacluster1|-Metacluster2|-Matrix|-SampleList|-Before|-After|-Batches|-MinChange|-MinShare|-Shuffles|-Seed|-Threads)
      Options+=("$1" "${2:-}");;
    *) echo "Error: unknown option $1" >&2; exit 1;;
  esac
  shift; [ $# -gt 0 ] && shift
done
[ -n "$Analysis" ] || { echo "Error: missing required option -Analysis" >&2; exit 1; }
[ -e "$Analysis/Motifs_all_fimo/fimo.tsv" ] ||
  { echo "Error: $Analysis has no search of all regions. Run MotifSearchLMs.sh -Together -Regions <matrix> first" >&2; exit 1; }

"$(dirname "$0")/MotifChange/MotifChange" "${Options[@]}" -Fasta "$Analysis/Regions_all.fa" \
  -FimoFile "$Analysis/Motifs_all_fimo/fimo.tsv" -Output "$Analysis/Change_all" -ZScoreOutput "$Analysis/Change_out"
