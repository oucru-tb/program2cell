#!/bin/bash
# Queue (2026-11-26): after the bMIND / ENIGMA lanes on the 4 TOAST/TCA datasets finish, run all four
# cell-type-specific DE tools on the other 9 held-out datasets (Tahoe x4, Parse x5), splits 30-39, 3 lanes.
cd /c/Users/duy.pham/Documents/dev/program2cell
until grep -q DONE benchmarks/dev/heldout_v5_csde2_bmind.log && grep -q DONE benchmarks/dev/heldout_v5_csde2_enigma.log; do sleep 300; done
M=toast,tca,bmind,enigma
METHODS=$M DS="tahoe_enc tahoe_gem tahoe_rmc" LANE=x9a bash scripts/experiments/heldout_v5_csde2.sh &
METHODS=$M DS="tahoe_tram parse_gmcsf parse_ifnb" LANE=x9b bash scripts/experiments/heldout_v5_csde2.sh &
METHODS=$M DS="parse_ifng parse_il4 parse_tnf" LANE=x9c bash scripts/experiments/heldout_v5_csde2.sh &
wait
echo "QUEUE DONE $(date)" >> benchmarks/dev/heldout_v5_csde2_x9a.log
