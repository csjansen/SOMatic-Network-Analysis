#!/bin/bash
# Searches the regions of every pair of linked metaclusters for motifs with FIMO.
set -u

usage() {
  cat <<END
Usage: $(basename "$0") [required options]
Required Options:
-Analysis <Name for this Analysis>
-LinkFolder <Link output folder location>
-Metacluster1 <Number of metaclusters in SOM #1>
-Metacluster2 <Number of metaclusters in SOM #2>
-MotifDatabase <Motifs in MEME format>
-ReferenceGenome <Reference genome in fa format>
Options: <default>
-BGFile <Background file from fasta-get-markov> <hg38_bg in this folder>
-Thresh <q value threshold> <FIMO's own: p value 1e-4>
-MaxStoredScores <Scores FIMO keeps in memory> <20000000>
-Cluster <Name of a file in clusters/, or local to run here, one after the other> <local>
-MaxQueued <Wait while you have this many jobs in the queue> <200>
Pairs that already have FIMO results are skipped, so run it again after failed jobs.
END
}
[ $# -eq 0 ] && { usage; exit; }
stop() { echo "Error: $*" >&2; exit 1; }

here=$(cd "$(dirname "$0")" && pwd)
Cluster=local MaxQueued=200 MaxStoredScores=20000000
Analysis= LinkFolder= Metacluster1= Metacluster2= MotifDatabase= ReferenceGenome= BGFile= Thresh=
while (( $# )); do
  case "$1" in
    -Analysis|-LinkFolder|-Metacluster1|-Metacluster2|-MotifDatabase|-ReferenceGenome|-BGFile|-Thresh|-MaxStoredScores|-Cluster|-MaxQueued)
      [ $# -ge 2 ] || stop "$1 needs a value"
      printf -v "${1#-}" %s "$2"; shift 2;;
    *) stop "unknown option $1";;
  esac
done
for name in Analysis LinkFolder Metacluster1 Metacluster2 MotifDatabase ReferenceGenome; do
  [ -n "${!name}" ] || stop "missing required option -$name"
done
for name in LinkFolder MotifDatabase ReferenceGenome; do [ -e "${!name}" ] || stop "cannot find ${!name}"; done

if [ -z "$BGFile" ] && [ -e hg38_bg ]; then BGFile=hg38_bg; fi
if [ -n "$BGFile" ]; then
  [ -e "$BGFile" ] || stop "cannot find $BGFile"
else
  echo "No -BGFile and no hg38_bg here: FIMO uses its built-in background" >&2
fi

submit=bash header=
if [ "$Cluster" != local ]; then
  settings=$here/clusters/$Cluster
  [ -e "$settings" ] || stop "no settings for $Cluster. There are: local $(ls "$here/clusters" | tr '\n' ' ')"
  header=$(cat "$settings")
  if grep -q '^#SBATCH' "$settings"; then submit=sbatch; else submit=qsub; fi
  command -v $submit > /dev/null || stop "$submit is not available here"
fi

# Jobs may start in another folder, so they get full paths.
full() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
mkdir -p "$Analysis/jobs" || exit 1
Analysis=$(full "$Analysis") LinkFolder=$(full "$LinkFolder")
MotifDatabase=$(full "$MotifDatabase") ReferenceGenome=$(full "$ReferenceGenome")
fimo=(--parse-genomic-coord --max-stored-scores "$MaxStoredScores")
[ -n "$BGFile" ] && fimo+=(--bgfile "$(full "$BGFile")")
[ -n "$Thresh" ] && fimo+=(--qv-thresh --thresh "$Thresh")

queued() {
  if [ $submit = sbatch ]; then squeue -h -u "$USER"; else qstat -u "$USER" | tail -n +3; fi | wc -l
}

failed=0
for ((i = 0; i < Metacluster1; i++)); do
  for ((j = 0; j < Metacluster2; j++)); do
    combo=$LinkFolder/Combo_${i}_$j
    regions=$Analysis/Regions_${i}_$j
    results=$Analysis/Motifs_${i}_${j}_fimo
    [ -s "$combo" ] || continue
    [ -e "$results/fimo.tsv" ] || [ -e "$results/fimo.txt" ] && continue
    job=$Analysis/jobs/fimo_${i}_$j.sh
    {
      echo "#!/bin/bash"
      [ -n "$header" ] && printf '%s\n' "$header"
      printf 'combo=%q regions=%q results=%q genome=%q\n' "$combo" "$regions" "$results" "$ReferenceGenome"
      cat <<'JOB'
set -eo pipefail
# One copy of each region, in capitals: small letters mark repeats.
cut -f 1,2,3 "$combo" | sort -u > "$regions.bed"
bedtools getfasta -fi "$genome" -bed "$regions.bed" -fo "$regions.small.fa"
awk '/^>/ {print; next} {print toupper($0)}' "$regions.small.fa" > "$regions.fa"
rm "$regions.small.fa"
JOB
      printf 'fimo %s--oc "$results" %q "$regions.fa"\n' "$(printf '%q ' "${fimo[@]}")" "$MotifDatabase"
      cat <<'JOB'
# A site in two overlapping regions is listed twice.
for file in "$results"/fimo.tsv "$results"/fimo.txt; do
  if [ -e "$file" ]; then uniq "$file" > "$file.once" && mv "$file.once" "$file"; fi
done
JOB
    } > "$job"
    if [ $submit != bash ]; then
      while [ "$(queued)" -ge "$MaxQueued" ]; do sleep 60; done
    fi
    echo "Metaclusters $i and $j"
    $submit "$job" || { echo "Error: metaclusters $i and $j failed" >&2; failed=1; }
  done
done
exit $failed
