#!/bin/bash
# steady regime campaign (Re <= 100), one core; the other core runs the transient Re=150 check
cd /home/claude/hxv2
RE="10,20,35,60"
PR="3,7"
run() { python3 cfd_tpms.py $1 $2 64 $RE $PR >> cfd/tpms/campaign2_$1_$2.log 2>&1; }
run gyroid 0.30; run gyroid 0.50; run diamond 0.40
echo CAMPAIGN2 DONE
