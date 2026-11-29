#!/bin/bash
cd /home/claude/hxv2
python3 - > cfd/tpms/repost.log 2>&1 <<'PY'
import json, transient_post
from pathlib import Path
out = Path("cfd/tpms/transient_gyroid_phi0.40_N48.json")
res = []
for case, t0 in (("cfd/tpms/tr_gyroid_phi0.40_N48_Re300", 0.395), ("cfd/tpms/tr_gyroid_phi0.40_N48_Re100", 1.185)):
    r = transient_post.main(Path(case), 0.40, t0, "gyroid")
    res.append(r)
    out.write_text(json.dumps(res, indent=1))
PY
echo REPOST DONE >> cfd/tpms/repost.log
