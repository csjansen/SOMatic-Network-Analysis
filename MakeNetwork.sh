#!/bin/bash
# Turns the enriched motifs into a list of TF -> gene links.
set -u

if [ $# -eq 0 ]; then
  cat <<END
Usage: $(basename "$0") [required options]
Required Options:
-Analysis <Name for this Analysis>
-LinkFolder <Link output folder location>
-Metacluster1 <Number of metaclusters in DNA SOM>
-Metacluster2 <Number of metaclusters in RNA SOM>
-Output <Output file location>
Options:
-MotifFile <tsv of motif IDs to proper label>
-Change  Use the motifs of MotifChange.sh instead of those of MotifEnrichment.sh
-AllGenes  Link a binding site to every gene of its region, not only the first
END
  exit
fi

Analysis= Scores=ZScore_out Options=()
while (( $# )); do
  case "$1" in
    -Analysis) Analysis=${2:-};;
    -LinkFolder) Options+=(-FusionBreakup "${2:-}");;
    -Metacluster1|-Metacluster2|-Output|-MotifFile) Options+=("$1" "${2:-}");;
    -Change) Scores=Change_out; shift; continue;;
    -AllGenes) Options+=("$1"); shift; continue;;
    *) echo "Error: unknown option $1" >&2; exit 1;;
  esac
  shift; [ $# -gt 0 ] && shift
done
[ -n "$Analysis" ] || { echo "Error: missing required option -Analysis" >&2; exit 1; }

"$(dirname "$0")/MakeNetwork/MakeNetwork" "${Options[@]}" -ZScoreFile "$Analysis/$Scores"
