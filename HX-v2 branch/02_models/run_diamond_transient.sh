#!/bin/bash
cd /home/claude/hxv2
while pgrep -f "run_transient_queue.sh" > /dev/null; do sleep 30; done
python3 run_transient.py diamond 0.40 48 150,300 8 > cfd/tpms/transient_diamond_queue.log 2>&1
echo DIAMOND TRANSIENT DONE >> cfd/tpms/transient_diamond_queue.log
