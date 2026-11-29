import numpy as np, trimesh
a, cA, cB = 5.5, 0.3094, -0.7662; k = 2*np.pi/a; R = 37.5
L = {n: trimesh.load('HXv2_exact_lattice_%s.stl' % n) for n in ('header_bottom', 'core_segment_22mm', 'core_end_16mm', 'header_top')}
def F_G(p):
    X, Y, Z = k*p[:, 0], k*p[:, 1], k*(p[:, 2] - 37.5)
    F = np.sin(X)*np.cos(Y)+np.sin(Y)*np.cos(Z)+np.sin(Z)*np.cos(X)
    gx = np.cos(X)*np.cos(Y)-np.sin(Z)*np.sin(X); gy = np.cos(Y)*np.cos(Z)-np.sin(X)*np.sin(Y); gz = np.cos(Z)*np.cos(X)-np.sin(Y)*np.sin(Z)
    return F, k*np.maximum(np.sqrt(gx**2+gy**2+gz**2), 0.3)
def analytic_metal_area(z, n=1500):
    s = np.linspace(-R, R, n); x, y = np.meshgrid(s, s); zl = z - 37.5
    F = np.sin(k*x)*np.cos(k*y)+np.sin(k*y)*np.cos(k*zl)+np.sin(k*zl)*np.cos(k*x)
    inside = np.hypot(x, y) < R
    return ((F > cB) & (F < cA) & inside).sum() * (2*R/(n-1))**2
seams = [(56.25, ('header_bottom', 0), ('core_segment_22mm', 0)),
         (78.25, ('core_segment_22mm', 0), ('core_segment_22mm', 22)),
         (320.25, ('core_segment_22mm', 242), ('core_end_16mm', 0)),
         (336.25, ('core_end_16mm', 0), ('header_top', 0))]
for zs, lo, hi in seams:
    res = []
    for (name, dz), side in ((lo, 'below'), (hi, 'above')):
        m = L[name]; v = m.vertices + [0, 0, dz]
        # 1) surface near the seam lies on the global design surface (same phase on both sides)
        sel = (np.abs(v[:, 2] - zs) > 0.1) & (np.abs(v[:, 2] - zs) < 1.5) & (np.hypot(v[:, 0], v[:, 1]) < 36.3)
        F, G = F_G(v[sel]); d = np.minimum(abs(F - cA), abs(F - cB)) / G
        # 2) the cap at the seam covers only the wall (channels stay open)
        c = m.triangles_center + [0, 0, dz]; nz = np.abs(m.face_normals[:, 2])
        cap = (np.abs(c[:, 2] - zs) < 0.08) & (nz > 0.99)
        res.append('%s: surface err mean %.3f max %.3f mm, cap area %.0f mm2' % (side, d.mean(), d.max(), m.area_faces[cap].sum()))
    print('seam z=%.2f  analytic wall area %.0f mm2 | %s | %s' % (zs, analytic_metal_area(zs), res[0], res[1]))
