#!/bin/bash
cd /home/claude/hxv2
# wait for the N64 Re150 test to finish
while pgrep -x pimpleFoam > /dev/null; do sleep 20; done
python3 transient_post.py cfd/tpms/test_transient 0.40 0.4 gyroid > cfd/tpms/test_transient_post.log 2>&1
python3 run_transient.py gyroid 0.40 48 100,300,600 > cfd/tpms/transient_queue.log 2>&1
echo QUEUE DONE
