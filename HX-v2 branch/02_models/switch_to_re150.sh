#!/bin/bash
cd /home/claude/hxv2
J=cfd/tpms/transient_gyroid_phi0.40_N48.json
# wait until the Re~300 point has been written
until python3 -c "import json,sys; d=json.load(open('$J')); sys.exit(0 if any(abs(x['Re']-300)<60 for x in d) else 1)" 2>/dev/null; do sleep 20; done
kill 5060 2>/dev/null
sleep 3
for p in $(pgrep -x pimpleFoam); do
  if readlink /proc/$p/cwd | grep -q "Re600"; then kill $p; fi
done
# extend the 64^3 Re150 run into its saturated (chaotic) state
C=cfd/tpms/test_transient
cat > $C/system/controlDict <<'CD'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime 2.6; deltaT 4e-4;
adjustTimeStep yes; maxCo 0.8;
writeControl adjustableRunTime; writeInterval 0.25; purgeWrite 0;
writeFormat ascii; writePrecision 10; writeCompression off; timeFormat general; timePrecision 8; runTimeModifiable true;
CD
bash -c "source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1; cd $C && pimpleFoam > log.pimpleFoam.ext 2>&1"
cp $C/transient_result.json $C/transient_result_window1.json
python3 - <<'PY'
import transient_post, shutil
from pathlib import Path
c = Path("cfd/tpms/test_transient")
log = (c/"log.pimpleFoam").read_text() + (c/"log.pimpleFoam.ext").read_text()
(c/"log.pimpleFoam.full").write_text(log)
shutil.copy(c/"log.pimpleFoam", c/"log.pimpleFoam.part1")
shutil.copy(c/"log.pimpleFoam.full", c/"log.pimpleFoam")
transient_post.main(c, 0.40, 1.35, "gyroid")
PY
echo SWITCH DONE
