#!/bin/bash
cd /home/claude/hxv2
while pgrep -f "run_gridstudy.sh" > /dev/null; do sleep 30; done
python3 cfd_tpms.py diamond 0.30 64 10,20,35,60 3,7 >> cfd/tpms/campaign2_diamond_0.30.log 2>&1
echo DIAMOND STEADY DONE >> cfd/tpms/campaign2_diamond_0.30.log
