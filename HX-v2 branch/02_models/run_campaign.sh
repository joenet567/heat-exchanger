#!/bin/bash
# two serial OpenFOAM jobs at a time (2 cores)
cd /home/claude/hxv2
RE="20,60,150,350,700"
PR="3,7"
run() { python3 cfd_tpms.py $1 $2 64 $RE $PR >> cfd/tpms/campaign_$1_$2.log 2>&1; }
mkdir -p cfd/tpms
( run gyroid 0.40; run gyroid 0.50; run diamond 0.30 ) &
( run gyroid 0.30; run diamond 0.40; run diamond 0.50 ) &
wait
echo CAMPAIGN DONE
