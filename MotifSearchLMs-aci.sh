#!/bin/bash
# MotifSearchLMs.sh with the settings of the aci cluster (clusters/aci).
[ $# -eq 0 ] && exec "$(dirname "$0")/MotifSearchLMs.sh"
exec "$(dirname "$0")/MotifSearchLMs.sh" -Cluster aci -MaxQueued 99 "$@"
