#!/bin/bash
cd /home/claude/hxv2
while pgrep -f "run_campaign2.sh" > /dev/null; do sleep 30; done
for N in 40 96; do python3 cfd_tpms.py gyroid 0.40 $N 35 3,7 >> cfd/tpms/gridstudy.log 2>&1; done
echo GRID DONE >> cfd/tpms/gridstudy.log
