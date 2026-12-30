#!/bin/bash
# Compares both programs with the version from before the clean-up.
#
# The old version comes from this repository's history. It is built with
# tests/original-fixes.patch, which holds the few one-line fixes that change
# results or let it compile, so that all the rest can be compared byte for byte.
set -u
cd "$(dirname "$0")/.."
root=$PWD
original_commit=3bb4c2c
old=$root/build/original
work=$root/build/test

if [ ! -e "$old/ready" ]; then
  rm -rf "$root/build/original" && mkdir -p "$old"
  git cat-file -e $original_commit 2> /dev/null || { echo "make test needs a git clone with its full history"; exit 1; }
  git archive $original_commit MotifZscore MakeNetwork | tar -x -C "$old" || exit 1
  patch -s -d "$old" -p1 < tests/original-fixes.patch || exit 1
  g++ -O3 -w -fpermissive -std=c++11 "$old/MotifZscore/main.cpp" -o "$old/MotifZscore/MotifZScore" || exit 1
  g++ -O3 -w -fpermissive -std=c++11 "$old/MakeNetwork/main.cpp" -o "$old/MakeNetwork/MakeNetwork" || exit 1
  touch "$old/ready"
fi

rm -rf "$root/build/test" && mkdir -p "$work"
data=$work/data
python3 tests/make_data.py "$data" 6 60 900
failures=0

report() {  # report <ok?> <name>
  if [ "$1" = 0 ]; then echo "same       $2"; else echo "DIFFERENT  $2"; failures=$((failures + 1)); fi
}

# both <name> <program> [arguments...]: runs old and new in their own folders
# and compares what they write there.
# The old program gets no -Test, which it doesn't know.
both() {
  local name=$1 program=$2; shift 2
  local folder=$work/${name// /_}
  mkdir -p "$folder/old" "$folder/new"
  (cd "$folder/old" && timeout 120 "$old/$program" "$@" > "$folder/old.log" 2>&1)
  local test=(); [ "$program" = MotifZscore/MotifZScore ] && test=(-Test zscore)
  (cd "$folder/new" && timeout 120 "$root/$program" "$@" ${test[@]+"${test[@]}"} > "$folder/new.log" 2>&1)
  [ -s "$folder/new/out" ] && diff -r "$folder/old" "$folder/new" > "$folder/diff"
  report $? "$name"
}

size="-Metacluster1 6 -Metacluster2 6 -FusionBreakup $data/Link/"
enrich="$size -Analysis $data/Motifs -ZScoreOutput out -AllOutput all"
both "enrichment"             MotifZscore/MotifZScore $enrich -pval .05
both "enrichment strict"      MotifZscore/MotifZScore $enrich -pval .001
both "enrichment no cutoff"   MotifZscore/MotifZScore $enrich
both "enrichment FIMO 4.12"   MotifZscore/MotifZScore $enrich -pval .05 -Fimo 4.12
scores=$work/enrichment/old/out
sed '/^TF7_/d' "$scores" > "$work/named"  # the old one leaves a missing name empty
both "network"                MakeNetwork/MakeNetwork $size -ZScoreFile "$work/named" -Output out -MotifFile "$data/names_site.tsv"
both "network other species"  MakeNetwork/MakeNetwork $size -ZScoreFile "$work/named" -Output out -MotifFile "$data/names_site.tsv" -XenoGene "$data/xeno.tsv"
both "network ChIP"           MakeNetwork/MakeNetwork $size -ZScoreFile "$data/peaks.bed" -Output out -MotifFile sample -ChIP

# What the old version can't do.
network() { ./MakeNetwork/MakeNetwork $size -ZScoreFile "$scores" -Output "$work/$1" "${@:2}" > /dev/null; }
network by_site -MotifFile "$data/names_site.tsv"
network by_name -MotifFile "$data/names.tsv"
cmp -s "$work/by_site" "$work/by_name"
report $? "both HOCOMOCO tables give the same names"
network no_names && awk -F '\t' '$1 != $2 {exit 1}' "$work/no_names"
report $? "motif IDs are used without a table"
network all_genes -AllGenes && awk -F '\t' '
  NR == FNR {first[$0]; next} {delete first[$0]; n++} END {for (x in first) exit 1; exit n <= 0}' "$work/no_names" "$work/all_genes" &&
  [ "$(wc -l < "$work/all_genes")" -gt "$(wc -l < "$work/no_names")" ]
report $? "-AllGenes only adds links"
./MotifZscore/MotifZScore ${enrich//out -AllOutput all/$work/z1 -AllOutput $work/a1} -pval .05 -Threads 1 -Test zscore > /dev/null 2>&1
cmp -s "$work/z1" "$scores"
report $? "one thread"
for group in 1 2 pair; do
  out=$work/exact_$group
  ./MotifZscore/MotifZScore $size -Analysis "$data/Motifs" -ZScoreOutput "$out" -AllOutput "$out.all" -pval .3 -Group $group > /dev/null 2>&1 &&
    python3 tests/check_exact.py "$data/Link" "$data/Motifs" 6 $group "$out.all" "$out" .3 > "$out.log"
  report $? "exact test, group $group"
done
python3 tests/make_change.py "$work/change"
out=$work/exact_gc
./MotifZscore/MotifZScore $size -Analysis "$data/Motifs" -Fasta "$data/regions.fa" -ZScoreOutput "$out" -AllOutput "$out.all" -pval .5 > /dev/null 2>&1 &&
  python3 tests/check_exact.py "$data/Link" "$data/Motifs" 6 1 "$out.all" "$out" .5 "$data/regions.fa" > "$out.log" && ! grep -q '^1 strata' "$out.log"
report $? "exact test, by GC content and length"
change="-Matrix $work/change/matrix.tsv -SampleList $work/change/cells.txt -Before 0h -After 24h -Batches r1,r2
  -Fasta $work/change/regions.fa -FimoFile $work/change/fimo.tsv -Metacluster1 2 -Metacluster2 2 -FusionBreakup $work/change/Link"
for threads in 1 5; do
  ./MotifChange/MotifChange $change -Threads $threads -Output "$work/change/out$threads" -ZScoreOutput "$work/change/pairs$threads" > "$work/change/log$threads" 2>&1
done
cmp -s "$work/change/out1" "$work/change/out5" && cmp -s "$work/change/pairs1" "$work/change/pairs5"
report $? "regions that change, one thread"
python3 tests/check_change.py "$work/change" out1 pairs1 > "$work/change/check.log" 2>&1
report $? "regions that change"
tests/search.sh "$work/search"
report $? "the motif search script"

[ $failures = 0 ] && echo "All the same." || { echo "$failures different. See $work"; exit 1; }
