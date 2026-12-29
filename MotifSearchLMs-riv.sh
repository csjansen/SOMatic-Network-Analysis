#!/bin/bash
# MotifSearchLMs.sh with the settings of the riv cluster (clusters/riv).
[ $# -eq 0 ] && exec "$(dirname "$0")/MotifSearchLMs.sh"
exec "$(dirname "$0")/MotifSearchLMs.sh" -Cluster riv -MaxStoredScores 20000 "$@"
