#!/bin/bash
# MotifSearchLMs.sh with the settings of the hpc cluster (clusters/hpc).
[ $# -eq 0 ] && exec "$(dirname "$0")/MotifSearchLMs.sh"
exec "$(dirname "$0")/MotifSearchLMs.sh" -Cluster hpc -MaxQueued 900 -MaxStoredScores 100000 "$@"
