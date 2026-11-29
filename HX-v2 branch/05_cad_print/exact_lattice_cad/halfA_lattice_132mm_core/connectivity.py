"""Channel connectivity of the half-A (132 mm core) HX-v2 lattice (design field incl. header skins), h = 0.25 mm voxels."""
import numpy as np, gc
from scipy import ndimage
a, cA, cB = 5.5, 0.3094, -0.7662; k = 2*np.pi/a
R, TS, LH, LC = 37.3, 1.0, 18.75, 132.0; LT = 2*LH + LC; RDES = 37.5
h = 0.25
xs = np.arange(-R + h/2, R, h); zs = np.arange(h/2, LT, h)
nx, nz = len(xs), len(zs)
X, Y = np.meshgrid(xs, xs, indexing='ij'); r = np.hypot(X, Y); inside = r < R
A = np.zeros((nx, nx, nz), bool); B = np.zeros((nx, nx, nz), bool)
for j, zl in enumerate(zs):
    F = np.sin(k*X)*np.cos(k*Y) + np.sin(k*Y)*np.cos(k*zl) + np.sin(k*zl)*np.cos(k*X)
    a_ = (F >= cA) & inside; b_ = (F <= cB) & inside
    end = zl <= TS or zl >= LT - TS
    hdr = zl <= LH or zl >= LH + LC
    if end:
        b_[:] = False                        # end skin closes the clean-water side
    elif hdr:
        a_ &= ~(r >= RDES - TS)                 # side skin closes the wastewater side at the rim
    A[:, :, j] = a_; B[:, :, j] = b_
print('grid', A.shape, 'A frac %.3f  B frac %.3f (of cylinder)' % (A.sum()/(inside.sum()*nz), B.sum()/(inside.sum()*nz)))
# 1) wall separates the streams everywhere (no face-adjacent A/B voxels)
adj = 0
for ax in range(3):
    s0 = [slice(None)]*3; s1 = [slice(None)]*3; s0[ax] = slice(0, -1); s1[ax] = slice(1, None)
    adj += (A[tuple(s0)] & B[tuple(s1)]).sum() + (B[tuple(s0)] & A[tuple(s1)]).sum()
print('face-adjacent wastewater/clean voxels:', adj)
rim = r >= R - 2*h                         # outermost voxel ring (where the ring manifold windows are)
hdr_lo = zs <= LH; hdr_hi = zs >= LH + LC
def report(M, name, in_mask, out_mask):
    lab, n = ndimage.label(M); del M; gc.collect()
    sizes = np.bincount(lab.ravel()); sizes[0] = 0
    ins = np.unique(lab[in_mask]); outs = np.unique(lab[out_mask])
    through = np.intersect1d(ins[ins > 0], outs[outs > 0])
    vol_through = sizes[through].sum(); vol_all = sizes.sum()
    print('%s: %d connected regions; %d of them run inlet->outlet holding %.2f%% of the channel volume; largest region %.2f%%'
          % (name, n, len(through), 100*vol_through/vol_all, 100*sizes.max()/vol_all))
    dead = np.setdiff1d(np.arange(1, n+1), through)
    if len(dead):
        print('   dead-end pockets: %d, total %.3f%% of channel volume, largest pocket %.2f mm3' % (len(dead), 100*sizes[dead].sum()/vol_all, sizes[dead].max()*h**3))
    del lab; gc.collect()
# wastewater: in through the top end face, out through the bottom end face
inA = np.zeros(A.shape, bool); inA[:, :, -1] = True
outA = np.zeros(A.shape, bool); outA[:, :, 0] = True
report(A, 'Wastewater channels', inA, outA); del inA, outA, A; gc.collect()
# clean water: in through the bottom-header rim windows, out through the top-header rim windows
inB = np.zeros(B.shape, bool); inB[rim[:, :, None] & hdr_lo[None, None, :]] = True
outB = np.zeros(B.shape, bool); outB[rim[:, :, None] & hdr_hi[None, None, :]] = True
report(B, 'Clean-water channels', inB, outB)
