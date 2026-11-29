#!/bin/bash
cd /home/claude/hxv2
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
python3 - > cfd/tpms/extend150.log 2>&1 <<'PY'
import transient_post, shutil
from pathlib import Path
c = Path("cfd/tpms/test_transient")
shutil.copy(c/"transient_result.json", c/"transient_result_window1.json")
if not (c/"log.pimpleFoam.part1").exists():
    shutil.copy(c/"log.pimpleFoam", c/"log.pimpleFoam.part1")
(c/"log.pimpleFoam").write_text((c/"log.pimpleFoam.part1").read_text() + (c/"log.pimpleFoam.ext").read_text())
transient_post.main(c, 0.40, 1.35, "gyroid")
PY
echo EXTEND DONE >> cfd/tpms/extend150.log
