import time, json, numpy as np, gc
import export_print as ep
from scipy import ndimage
P = json.load(open("deliver/05_cad_print/display_model_params.json"))
t = time.time()
F, grid = ep.sample_full(P, 0.25e-3, cut=None)
print("sampled", F.shape, "%.0fs" % (time.time() - t), flush=True)
fl = F > 0
lab, n = ndimage.label(fl)
del fl; gc.collect()
border = np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(),
                                   lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))
lut = np.ones(n + 1, bool); lut[0] = False; lut[border] = False      # True = enclosed pocket
mask = lut[lab]
npock = int(mask.sum())
F[mask] = -0.125e-3
del lab, mask; gc.collect()
print("enclosed pocket voxels filled:", npock, flush=True)
m, n_raw = ep.slab_mesh_decimated(F, grid, slab=60, ratio=0.065)
del F; gc.collect()
print("raw", n_raw, "faces", len(m.faces), "watertight", m.is_watertight, "%.0fs" % (time.time() - t), flush=True)
m.export("deliver/05_cad_print/HXv2_functional_closed_1to1.stl")
print("volume cm3", m.volume / 1e3 if m.is_watertight else None, "bbox", m.bounds.round(1).tolist(), flush=True)
