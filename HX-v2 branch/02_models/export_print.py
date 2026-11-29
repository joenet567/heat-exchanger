"""Mesh export for the TPMS cartridge: marching cubes on the implicit SDF in z-slabs, removal of enclosed
fluid pockets, optional two-colour split (wall half facing the hot labyrinth vs the rest), decimation, STL/3MF."""
import numpy as np, trimesh, fast_simplification
from scipy import ndimage
from skimage import measure
import cartridge_geom as cg

def body_sdfs(P, X, Y, Z, cut=None, split=True):
    s, zz = cg.build_sdf(P, X, Y, Z, cut=cut)
    if not split:
        return {"body": s}, zz
    k = 2 * np.pi / P["a"]
    F, G = cg._F_and_grad(P["kind"], X, Y, Z - zz["z_lat0"], k)
    cmid = 0.5 * (P["cA"] + P["cB"])
    r = np.hypot(X, Y)
    R = P["D_core"] / 2
    # zone (smooth SDFs): lattice core cylinder minus skins, and the two hot plenum/port zones
    core_zone = np.maximum(r - (R - P["t_seal"]), cg.slab(Z, zz["z_lat0"] + P["t_seal"], zz["z_lat1"] - P["t_seal"]))
    plen_zone = np.minimum(np.maximum(r - (R + 2 * P["t_shell"]), cg.slab(Z, -1.0, zz["z_lat0"])),
                           np.maximum(r - (R + 2 * P["t_shell"]), cg.slab(Z, zz["z_lat1"], 1.0)))
    hot_half = (cmid - F) / G                         # <= 0 on the A-side half of the wall
    s_hot = np.minimum(np.maximum(np.maximum(s, hot_half), core_zone), np.maximum(s, plen_zone))
    s_cold = np.maximum(s, -s_hot)                    # everything else (CSG difference)
    return {"hot": s_hot, "cold": s_cold}, zz

def sample(P, h, cut=None, split=True):
    (x0, x1), (y0, y1), (z0, z1) = cg.extents(P)
    xs, ys, zs = np.arange(x0, x1 + h, h), np.arange(y0, y1 + h, h), np.arange(z0, z1 + h, h)
    out = None
    for i0 in range(0, len(zs), 64):
        zz_ = zs[i0:i0 + 64]
        X, Y, Z = np.meshgrid(xs, ys, zz_, indexing="ij")
        b, zz = body_sdfs(P, X, Y, Z, cut=cut, split=split)
        if out is None:
            out = {k: np.empty((len(xs), len(ys), len(zs)), np.float32) for k in b}
        for k, v in b.items():
            out[k][:, :, i0:i0 + len(zz_)] = v
    return out, (xs, ys, zs)

def fill_pockets(fields, P, grid):
    """Fluid cells (outside every body) that are enclosed (not connected to the outside through ports) -> solid."""
    xs, ys, zs = grid
    solid = np.zeros(next(iter(fields.values())).shape, bool)
    for v in fields.values():
        solid |= v <= 0
    lab, n = ndimage.label(~solid)
    # components touching the grid boundary are open (ambient, or fluid reached through the port openings)
    border = set(np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(),
                                           lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])))
    enclosed = ~np.isin(lab, list(border)) & (lab > 0)
    nvox = int(enclosed.sum())
    key = "cold" if "cold" in fields else "body"
    fields[key][enclosed] = -0.5 * (xs[1] - xs[0])
    return nvox

def to_mesh(field, grid, target_faces=None, min_comp_faces=200):
    xs, ys, zs = grid
    f = field.astype(np.float64)
    f[0] = f[-1] = 1.0; f[:, 0] = f[:, -1] = 1.0; f[:, :, 0] = f[:, :, -1] = 1.0
    h = xs[1] - xs[0]
    v, fc, _, _ = measure.marching_cubes(f, level=1e-7, spacing=(h, h, h), allow_degenerate=False)
    v += np.array([xs[0], ys[0], zs[0]])
    m = trimesh.Trimesh(v * 1e3, fc, process=False)        # mm
    m.merge_vertices()
    comps = m.split(only_watertight=False)
    comps = [c for c in comps if len(c.faces) >= min_comp_faces]
    m = trimesh.util.concatenate(comps)
    if target_faces and len(m.faces) > target_faces:
        red = 1 - target_faces / len(m.faces)
        vv, ff = fast_simplification.simplify(m.vertices, m.faces, target_reduction=red)
        m = trimesh.Trimesh(vv, ff, process=False)
        m.merge_vertices()
    trimesh.repair.fix_normals(m)
    return m

def export(P, h, path_base, cut=None, split=True, target_faces=1_500_000):
    fields, grid = sample(P, h, cut=cut, split=split)
    npk = fill_pockets(fields, P, grid)
    meshes = {k: to_mesh(v, grid, target_faces) for k, v in fields.items()}
    info = {k: dict(faces=len(m.faces), watertight=bool(m.is_watertight), volume_cm3=float(m.volume / 1e3)
                    if m.is_watertight else None) for k, m in meshes.items()}
    scene = trimesh.Scene()
    for k, m in meshes.items():
        m.export(f"{path_base}_{k}.stl")
        scene.add_geometry(m, node_name=k, geom_name=k)
    if len(meshes) > 1:
        try:
            scene.export(f"{path_base}.3mf")
        except Exception as e:
            info["3mf_error"] = str(e)
    info["enclosed_pocket_voxels_filled"] = npk
    return info

def to_mesh_slabs(field, grid, slab=160, target_faces=None, min_comp_faces=200):
    """Marching cubes slab-by-slab along z (1-layer overlap) on a stored global field, then merge."""
    xs, ys, zs = grid
    h = xs[1] - xs[0]
    f = field
    nz = f.shape[2]
    V, Fc, off = [], [], 0
    for k0 in range(0, nz - 1, slab):
        k1 = min(k0 + slab + 1, nz)
        sub = f[:, :, k0:k1].astype(np.float64)
        sub[0] = sub[-1] = 1.0; sub[:, 0] = sub[:, -1] = 1.0
        if k0 == 0:
            sub[:, :, 0] = 1.0
        if k1 == nz:
            sub[:, :, -1] = 1.0
        if sub.min() > 1e-7:
            continue
        v, fc, _, _ = measure.marching_cubes(sub, level=1e-7, spacing=(h, h, h), allow_degenerate=False)
        v += np.array([xs[0], ys[0], zs[k0]])
        V.append(v); Fc.append(fc + off); off += len(v)
    m = trimesh.Trimesh(np.concatenate(V) * 1e3, np.concatenate(Fc), process=False)
    m.merge_vertices(digits_vertex=6)
    comps = [c for c in m.split(only_watertight=False) if len(c.faces) >= min_comp_faces]
    m = trimesh.util.concatenate(comps)
    if target_faces and len(m.faces) > target_faces:
        vv, ff = fast_simplification.simplify(m.vertices, m.faces, target_reduction=1 - target_faces / len(m.faces))
        m = trimesh.Trimesh(vv, ff, process=False)
        m.merge_vertices()
    trimesh.repair.fix_normals(m)
    return m

def sample_full(P, h, cut=None, y_min=None):
    """Global float32 SDF of the single solid body (optionally only y >= y_min for a half-section)."""
    (x0, x1), (y0, y1), (z0, z1) = cg.extents(P)
    if y_min is not None:
        y0 = y_min - 2 * h
    xs, ys, zs = np.arange(x0, x1 + h, h), np.arange(y0, y1 + h, h), np.arange(z0, z1 + h, h)
    out = np.empty((len(xs), len(ys), len(zs)), np.float32)
    for i0 in range(0, len(zs), 48):
        zz_ = zs[i0:i0 + 48]
        X, Y, Z = np.meshgrid(xs, ys, zz_, indexing="ij")
        s, _ = cg.build_sdf(P, X, Y, Z, cut=cut)
        out[:, :, i0:i0 + len(zz_)] = s
    return out, (xs, ys, zs)

def demonstrator(kind, a_print, cA, cB, ncell=3, h=0.15e-3, path_base=None, target_faces=600_000):
    """Two-colour lattice block: wall split at its mid-isovalue into the half wetted by the hot fluid (A)
    and the half wetted by the cold fluid (B). a_print = printed cell size (e.g. 2x the real cell)."""
    # ncell: cells per edge, int or (nx, ny, nz)
    nx, ny, nz = (ncell,) * 3 if np.isscalar(ncell) else ncell
    Lx, Ly, Lz = nx * a_print, ny * a_print, nz * a_print
    xs, ys, zs = (np.arange(-h, Lq + 2 * h, h) for Lq in (Lx, Ly, Lz))
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    k = 2 * np.pi / a_print
    F, G = cg._F_and_grad(kind, X, Y, Z, k)
    box = np.maximum.reduce([-X, X - Lx, -Y, Y - Ly, -Z, Z - Lz])
    wall = np.maximum((F - cA) / G, (cB - F) / G)
    cmid = 0.5 * (cA + cB)
    hot = np.maximum.reduce([wall, (cmid - F) / G, box]).astype(np.float32)
    cold = np.maximum.reduce([wall, (F - cmid) / G, box]).astype(np.float32)
    grid = (xs, ys, zs)
    out = {}
    scene = trimesh.Scene()
    for nm, fld in (("hot_side_red", hot), ("cold_side_blue", cold)):
        m = to_mesh(fld, grid, target_faces)
        out[nm] = dict(faces=len(m.faces), watertight=bool(m.is_watertight), bodies=len(m.split(only_watertight=False)))
        if path_base:
            m.export(f"{path_base}_{nm}.stl")
        scene.add_geometry(m, node_name=nm, geom_name=nm)
    if path_base:
        scene.export(f"{path_base}_two_colour.3mf")
    return out

def remove_dust(F, min_vox=2000):
    """Drop tiny disconnected solid islands (voxel level, 26-connectivity)."""
    solid = F <= 0
    lab, n = ndimage.label(solid, structure=np.ones((3, 3, 3), bool))
    del solid
    sizes = np.bincount(lab.ravel())
    small = np.flatnonzero(sizes < min_vox)
    small = small[small > 0]
    if small.size:
        lut = np.zeros(n + 1, bool); lut[small] = True
        mask = lut[lab]
        F[mask] = np.abs(F[mask]) + 1e-4
    del lab
    return int(small.size)

def lean_mesh(F, grid, slab=96, target_faces=1_500_000):
    """Slab-wise marching cubes -> global vertex merge on the grid lattice -> one decimation pass."""
    xs, ys, zs = grid
    h = float(xs[1] - xs[0])
    nz = F.shape[2]
    Vs, Fs, off = [], [], 0
    for k0 in range(0, nz - 1, slab):
        k1 = min(k0 + slab + 1, nz)
        sub = F[:, :, k0:k1].astype(np.float64)
        sub[0] = 1.0; sub[-1] = 1.0; sub[:, 0] = 1.0; sub[:, -1] = 1.0
        if k0 == 0:
            sub[:, :, 0] = 1.0
        if k1 == nz:
            sub[:, :, -1] = 1.0
        if sub.min() > 1e-7:
            continue
        v, fc, _, _ = measure.marching_cubes(sub, level=1e-7, spacing=(h, h, h), allow_degenerate=False)
        v[:, 2] += zs[k0] - zs[0]
        Vs.append(v.astype(np.float64)); Fs.append((fc + off).astype(np.int64)); off += len(v)
        del sub
    V = np.concatenate(Vs); Fc = np.concatenate(Fs); del Vs, Fs
    # merge duplicate vertices from slab overlaps (coordinates identical to round-off)
    key = np.round(V / (h * 1e-4)).astype(np.int64)
    _, idx, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    V = V[idx]; Fc = inv.reshape(-1)[Fc]
    del key, idx, inv
    good = (Fc[:, 0] != Fc[:, 1]) & (Fc[:, 1] != Fc[:, 2]) & (Fc[:, 0] != Fc[:, 2])
    Fc = Fc[good]
    V += np.array([xs[0], ys[0], zs[0]])
    V *= 1e3                                  # mm
    n_raw = len(Fc)
    if target_faces and n_raw > target_faces:
        V, Fc = fast_simplification.simplify(V.astype(np.float32), Fc.astype(np.int32),
                                             target_reduction=1 - target_faces / n_raw)
    m = trimesh.Trimesh(V, Fc, process=False)
    m.merge_vertices()
    m.remove_unreferenced_vertices()
    trimesh.repair.fix_normals(m)
    return m, n_raw

def _pml_decimate_interior(V, Fc, zlo, zhi, band, ratio):
    """Quadric decimation of faces strictly inside (zlo+band, zhi-band); seam bands are kept exactly."""
    import pymeshlab
    ms = pymeshlab.MeshSet()
    ms.add_mesh(pymeshlab.Mesh(vertex_matrix=V, face_matrix=Fc.astype(np.int32)))
    ms.compute_selection_by_condition_per_face(condselect=f"(z0 > {zlo + band}) && (z1 > {zlo + band}) && (z2 > {zlo + band}) && "
                                                         f"(z0 < {zhi - band}) && (z1 < {zhi - band}) && (z2 < {zhi - band})")
    nsel = ms.current_mesh().selected_face_number()
    if nsel > 1000:
        ms.meshing_decimation_quadric_edge_collapse(targetfacenum=max(int(len(Fc) * ratio), 100), selected=True,
                                                    preservetopology=True, preservenormal=True, qualitythr=0.3,
                                                    optimalplacement=True, planarquadric=True)
    m = ms.current_mesh()
    return m.vertex_matrix().copy(), m.face_matrix().copy()

def slab_mesh_decimated(F, grid, slab=96, ratio=0.1, min_comp_faces=200):
    xs, ys, zs = grid
    h = float(xs[1] - xs[0])
    nz = F.shape[2]
    Vs, Fs, off, n_raw = [], [], 0, 0
    for k0 in range(0, nz - 1, slab):
        k1 = min(k0 + slab + 1, nz)
        sub = F[:, :, k0:k1].astype(np.float64)
        sub[0] = 1.0; sub[-1] = 1.0; sub[:, 0] = 1.0; sub[:, -1] = 1.0
        if k0 == 0:
            sub[:, :, 0] = 1.0
        if k1 == nz:
            sub[:, :, -1] = 1.0
        if sub.min() > 1e-7:
            continue
        v, fc, _, _ = measure.marching_cubes(sub, level=1e-7, spacing=(h, h, h), allow_degenerate=False)
        del sub
        v = v + np.array([xs[0], ys[0], zs[k0]])
        n_raw += len(fc)
        zlo, zhi = zs[k0], zs[k1 - 1]
        v, fc = _pml_decimate_interior(v, fc, zlo if k0 > 0 else -1.0, zhi if k1 < nz else 1.0, 2.5 * h, ratio)
        Vs.append(v); Fs.append(fc + off); off += len(v)
    V = np.concatenate(Vs); Fc = np.concatenate(Fs)
    m = trimesh.Trimesh(V * 1e3, Fc, process=False)
    m.merge_vertices(digits_vertex=5)
    m.remove_unreferenced_vertices()
    comps = [c for c in m.split(only_watertight=False) if len(c.faces) >= min_comp_faces]
    m = trimesh.util.concatenate(comps) if len(comps) > 1 else comps[0]
    trimesh.repair.fix_normals(m)
    return m, n_raw
