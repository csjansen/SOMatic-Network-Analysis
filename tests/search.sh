#!/bin/bash
# Runs all the scripts in a row with stand-ins for bedtools, FIMO and the queues.
# Usage: search.sh <empty folder to work in>
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1/tools" "$1/my links" && cd "$1"

cat > tools/bedtools <<'END'
#!/bin/bash
# getfasta -fi genome -bed regions -fo output
awk '{print ">" $1 ":" $2 "-" $3 "\nacgtACGTacgt"}' "$5" > "$7"
END
cat > tools/fimo <<'END'
#!/bin/bash
echo "$*" >> "$FIMO_LOG"
while [ $# -gt 2 ]; do [ "$1" = --oc ] && out=$2; shift; done
grep -q '[acgt]' <(grep -v '>' "$2") && exit 1
mkdir -p "$out"
awk 'BEGIN {OFS = "\t"; print "motif_id", "motif_alt_id", "sequence_name", "start", "stop", "strand", "score", "p-value", "q-value", "matched_sequence"}
  /^>/ {n = split(substr($0, 2), part, /[:-]/); for (k = 0; k < 2; k++) print "TF" (NR + k) % 4, "", part[1], part[2] + 5, part[2] + 15, "+", 9, 1e-5, .01, "ACGT"}' "$2" > "$out/fimo.tsv"
END
printf '#!/bin/bash\necho sbatch >> "$FIMO_LOG.queue"; cd / && bash "$1"\n' > tools/sbatch
printf '#!/bin/bash\necho qsub >> "$FIMO_LOG.queue"; cd / && bash "$1"\n' > tools/qsub
printf '#!/bin/bash\n' > tools/squeue; cp tools/squeue tools/qstat; cp tools/squeue tools/module
chmod +x tools/*
export PATH=$PWD/tools:$PATH FIMO_LOG=$PWD/fimo.log USER=${USER:-tester}

printf 'chrUn_KI270302v1\t100\t300\tMYC\nchrUn_KI270302v1\t100\t300\tFOS\nchr1\t500\t900\tJUN\n' > "my links/Combo_0_0"
: > "my links/Combo_0_1"
printf 'chr2\t10\t90\tMYC\n' > "my links/Combo_1_0"
printf 'chr2\t10\t90\tSPI1\nchr2\t400\t590\tCEBPA\n' > "my links/Combo_1_1"
printf 'MEME version 4\n\nMOTIF A\nw= 1\nMOTIF B\nw= 1\nMOTIF C\nw= 1\n' > motifs.meme
touch genome.fa hg38_bg
size=(-Metacluster1 2 -Metacluster2 2 -LinkFolder "my links")
search=("${size[@]}" -MotifDatabase motifs.meme -ReferenceGenome genome.fa)

"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis run -Thresh .05
[ "$(wc -l < fimo.log)" = 3 ]
grep -q -- '--qv-thresh --thresh .05' fimo.log && grep -q -- '--bgfile' fimo.log
grep -q '^chrUn_KI270302v1' <(cut -f 3 run/Motifs_0_0_fimo/fimo.tsv)
"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis run  # nothing left to do
[ "$(wc -l < fimo.log)" = 3 ]
for cluster in aci riv hpc; do
  "$here/MotifSearchLMs-$cluster.sh" "${search[@]}" -Analysis "run $cluster"
  diff -r -x jobs run "run $cluster"
done
[ "$(sort fimo.log.queue | uniq -c | xargs)" = "3 qsub 6 sbatch" ]

"$here/MotifEnrichment.sh" "${size[@]}" -Analysis run -pval .9 -Test zscore -Group pair
"$here/MakeNetwork.sh" "${size[@]}" -Analysis run -Output network
[ -s network ]

# One search for all pairs, in two parts, then the same steps.
before=$(wc -l < fimo.log)
"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis together -Together -Parts 2
"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis together -Together  # nothing left to do
[ "$(wc -l < fimo.log)" = $((before + 2)) ]
[ "$(grep -c '^motif_id' together/Motifs_all_fimo/fimo.tsv)" = 1 ]
[ "$(grep -c '>' together/Regions_all.fa)" = 4 ]
! "$here/MotifSearchLMs.sh" "${search[@]}" -Analysis run -Together 2> /dev/null
! "$here/MotifSearchLMs.sh" "${search[@]}" -Analysis together 2> /dev/null
"$here/MotifEnrichment.sh" "${size[@]}" -Analysis together -Pval 1
"$here/MakeNetwork.sh" "${size[@]}" -Analysis together -Output network_together
[ -s network_together ]

# More regions than the linked ones: a matrix, or a BED file.
printf 'chr7:50-250\t1\t0\nchr2:10-90\t0\t1\nchr3:9-9\t0\t1\n' > matrix.tsv
printf 'chr7\t50\t250\n' > more.bed
"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis more -Together -Regions matrix.tsv
"$here/MotifSearchLMs.sh" "${search[@]}" -Analysis more_bed -Together -Regions more.bed
[ "$(grep -c '>' more/Regions_all.fa)" = 5 ]
diff more/Regions_all.fa more_bed/Regions_all.fa
