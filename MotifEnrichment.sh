#!/bin/bash
#$ -N Zscores
#$ -q sam,bio
# Finds the motifs that are enriched in each pair of linked metaclusters.
set -u

if [ $# -eq 0 ]; then
  cat <<END
Usage: $(basename "$0") [required options]
Required Options:
-Analysis <Name for this Analysis>
-LinkFolder <Link output folder location>
-Metacluster1 <Number of metaclusters in SOM #1>
-Metacluster2 <Number of metaclusters in SOM #2>
-Pval <False discovery rate to accept, such as .05>
Options: <default>
-Group <Look for enrichment in the metaclusters of SOM 1 or 2, or in each pair> <1>
-Test <exact, or zscore for the calculation used until 2026> <exact>
-Fimo <4.12 if that is your version of FIMO>
END
  exit
fi

Analysis= Options=()
while (( $# )); do
  case "$1" in
    -Analysis) Analysis=${2:-};;
    -LinkFolder) Options+=(-FusionBreakup "${2:-}");;
    -Pval|-pval) Options+=(-pval "${2:-}");;
    -Metacluster1|-Metacluster2|-Fimo|-Test|-Group) Options+=("$1" "${2:-}");;
    *) echo "Error: unknown option $1" >&2; exit 1;;
  esac
  shift; [ $# -gt 0 ] && shift
done
[ -n "$Analysis" ] || { echo "Error: missing required option -Analysis" >&2; exit 1; }
[[ " ${Options[*]} " == *" -pval "* ]] || { echo "Error: missing required option -Pval" >&2; exit 1; }

# After a search of all regions together, their sequences are here.
[ -e "$Analysis/Motifs_all_fimo/fimo.tsv" ] && [ -e "$Analysis/Regions_all.fa" ] && Options+=(-Fasta "$Analysis/Regions_all.fa")

"$(dirname "$0")/MotifZscore/MotifZScore" "${Options[@]}" -Analysis "$Analysis/Motifs" \
  -ZScoreOutput "$Analysis/ZScore_out" -AllOutput "$Analysis/AllOut"
