"""Implicit (signed-distance) geometry of the TPMS counterflow cartridge -> watertight STL.

Layout along z (vertical, hot flows DOWN, cold flows UP):
  [port] [hot plenum, cone] [B-seal skin] [header zone: cold ring, A side-sealed] [core] [header zone] [B-seal] [plenum] [port]
  bottom ring = COLD IN, top ring = COLD OUT, top axial port = HOT IN, bottom axial port = HOT OUT.
Solid = negative SDF. Lattice wall: cB <= F <= cA, with F the TPMS level set (period a).
  * end skins (thickness t_seal) at both lattice faces: labyrinth B filled -> only A (hot) opens to the plenums
  * side skins in header zones (r in [R-t_seal, R]): labyrinth A filled -> only B (cold) opens to the ring
  * shell r in [R, R+t_s] everywhere except the header windows (where the ring manifold encloses the zone)
"""
import numpy as np
from skimage import measure
import tpms

def _F_and_grad(kind, X, Y, Z, k):
    x, y, z = k * X, k * Y, k * Z
    if kind == "gyroid":
        sx, cx, sy, cy, sz, cz = np.sin(x), np.cos(x), np.sin(y), np.cos(y), np.sin(z), np.cos(z)
        F = sx * cy + sy * cz + sz * cx
        gx = cx * cy - sz * sx
        gy = -sx * sy + cy * cz
        gz = -sy * sz + cz * cx
    elif kind == "diamond":
        sx, cx, sy, cy, sz, cz = np.sin(x), np.cos(x), np.sin(y), np.cos(y), np.sin(z), np.cos(z)
        F = sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz
        gx = cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz
        gy = sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz
        gz = sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz
    else:
        raise ValueError(kind)
    G = k * np.sqrt(gx * gx + gy * gy + gz * gz)
    return F, np.maximum(G, 0.35 * k)

def cyl(r, R):                 # solid disc of radius R (infinite in z): SDF
    return r - R

def slab(z, z0, z1):           # solid between z0 and z1
    return np.maximum(z0 - z, z - z1)

def annulus(r, R0, R1):
    return np.maximum(R0 - r, r - R1)

def build_sdf(P, X, Y, Z, cut=None):
    """P: parameter dict (metres). Returns solid SDF (negative = material) on the grid."""
    kind, a, cA, cB = P["kind"], P["a"], P["cA"], P["cB"]
    R, ts, tseal = P["D_core"] / 2, P["t_shell"], P["t_seal"]
    Lc, Lh, Lp = P["L_core"], P["L_hdr"], P["L_plenum"]
    wr, rp, tp, Lport = P["ring_w"], P["d_port"] / 2, P["t_port"], P["L_port"]
    z_lat0 = Lport + Lp
    z_h1 = z_lat0 + Lh              # end of bottom header zone
    z_h2 = z_h1 + Lc                # start of top header zone
    z_lat1 = z_h2 + Lh
    z_top = z_lat1 + Lp + Lport
    r = np.sqrt(X * X + Y * Y)
    k = 2 * np.pi / a
    F, G = _F_and_grad(kind, X, Y, Z - z_lat0, k)
    dA = (F - cA) / G               # >0 inside labyrinth A
    dB = (cB - F) / G               # >0 inside labyrinth B
    wall = np.maximum(dA, dB)       # <=0 in the wall
    # region masks for the lattice
    in_lat = (Z >= z_lat0) & (Z <= z_lat1)
    end_skin = in_lat & ((Z <= z_lat0 + tseal) | (Z >= z_lat1 - tseal))
    in_hdr = ((Z >= z_lat0) & (Z <= z_h1)) | ((Z >= z_h2) & (Z <= z_lat1))
    side_skin = in_hdr & (r >= R - tseal)
    lat = wall.copy()
    lat = np.where(end_skin, dA, lat)                 # fill B at the end faces (solid where not A)
    lat = np.where(side_skin & ~end_skin, dB, lat)    # fill A at the side skin in header zones
    lat = np.maximum(lat, np.maximum(cyl(r, R), slab(Z, z_lat0, z_lat1)))   # clip to lattice cylinder
    solid = lat
    # shell over the lattice length, open (removed) in the header zones
    shell = np.maximum(annulus(r, R, R + ts), slab(Z, z_lat0 - 1e-9, z_lat1))
    window = slab(Z, z_lat0 + ts, z_h1) , slab(Z, z_h2, z_lat1 - ts)
    for w in window:
        shell = np.maximum(shell, -w)   # cut windows
    solid = np.minimum(solid, shell)
    # ring manifolds around the header zones: outer wall + top/bottom annular plates
    for (za, zb) in ((z_lat0, z_h1), (z_h2, z_lat1)):
        outer = np.maximum(annulus(r, R + wr, R + wr + ts), slab(Z, za, zb))
        plates = np.minimum(np.maximum(annulus(r, R, R + wr + ts), slab(Z, za - ts, za)),
                            np.maximum(annulus(r, R, R + wr + ts), slab(Z, zb, zb + ts)))
        solid = np.minimum(solid, np.minimum(outer, plates))
    # hot plenums: conical shells from the lattice face (radius R) to the port (radius rp)
    for (zf, zt) in ((z_lat0, z_lat0 - Lp), (z_lat1, z_lat1 + Lp)):
        s = np.clip((Z - zf) / (zt - zf), 0, 1)       # 0 at lattice face, 1 at port
        Rin = R + (rp - R) * s
        inz = slab(Z, min(zf, zt), max(zf, zt))
        cone_wall = np.maximum(annulus(r, Rin, Rin + ts * 1.15), inz)
        solid = np.minimum(solid, cone_wall)
    # hot ports (axial tubes)
    for (z0, z1) in ((0.0, Lport), (z_top - Lport, z_top)):
        solid = np.minimum(solid, np.maximum(annulus(r, rp, rp + tp), slab(Z, z0, z1)))
    # cold ports (radial tubes along +x on the rings)
    for zc in (0.5 * (z_lat0 + z_h1), 0.5 * (z_h2 + z_lat1)):
        rr = np.sqrt((Y) ** 2 + (Z - zc) ** 2)
        xr0, xr1 = R + wr * 0.5, R + wr + ts + Lport
        tube = np.maximum(annulus(rr, rp, rp + tp), np.maximum(xr0 - X, X - xr1))
        bore = np.maximum(rr - rp, np.maximum(R + wr * 0.5 - X, X - xr1 - 1e-3))
        solid = np.maximum(np.minimum(solid, tube), -bore)
    if cut is not None:                   # cut-away: remove material with y < cut (half section)
        solid = np.maximum(solid, cut - Y)
    return solid, dict(z_lat0=z_lat0, z_h1=z_h1, z_h2=z_h2, z_lat1=z_lat1, z_top=z_top)

def extents(P):
    R = P["D_core"] / 2
    Rout = R + P["ring_w"] + P["t_shell"]
    xmax = Rout + P["L_port"] + 1e-3
    zt = 2 * P["L_port"] + 2 * P["L_plenum"] + 2 * P["L_hdr"] + P["L_core"]
    return (-Rout - 1e-3, xmax), (-Rout - 1e-3, Rout + 1e-3), (-0.5e-3, zt + 0.5e-3)

def mesh_cartridge(P, h=0.3e-3, slab_n=48, cut=None, zrange=None):
    """Marching cubes in z-slabs (memory-friendly). Returns (verts [m], faces)."""
    (x0, x1), (y0, y1), (z0, z1) = extents(P)
    if zrange:
        z0, z1 = zrange
    xs = np.arange(x0, x1 + h, h)
    ys = np.arange(y0, y1 + h, h)
    zs = np.arange(z0, z1 + h, h)
    V, Fc, off = [], [], 0
    for i0 in range(0, len(zs) - 1, slab_n):
        zz = zs[i0:min(i0 + slab_n + 1, len(zs))]
        X, Y, Z = np.meshgrid(xs, ys, zz, indexing="ij")
        s, _ = build_sdf(P, X, Y, Z, cut=cut)
        # close the grid boundary so the mesh is watertight
        s[0, :, :] = s[-1, :, :] = s[:, 0, :] = s[:, -1, :] = np.maximum(s[0, :, :], 1e-4)
        if i0 == 0:
            s[:, :, 0] = np.abs(s[:, :, 0]) + 1e-4
        if i0 + slab_n + 1 >= len(zs):
            s[:, :, -1] = np.abs(s[:, :, -1]) + 1e-4
        if s.min() > 0:
            continue
        v, f, _, _ = measure.marching_cubes(s, level=0.0, spacing=(h, h, h))
        v += np.array([xs[0], ys[0], zz[0]])
        V.append(v); Fc.append(f + off); off += len(v)
    return np.concatenate(V), np.concatenate(Fc)

def leak_check(P, h=0.25e-3):
    """3-D connectivity of the fluid space: hot ports must connect only to each other, cold ports likewise."""
    from scipy import ndimage
    (x0, x1), (y0, y1), (z0, z1) = extents(P)
    xs, ys, zs = np.arange(x0, x1, h), np.arange(y0, y1, h), np.arange(z0, z1, h)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    s, zz = build_sdf(P, X, Y, Z)
    r = np.sqrt(X ** 2 + Y ** 2)
    # cap the four port ends (test only) so fluid spaces are closed volumes
    R = P["D_core"] / 2
    rp = P["d_port"] / 2
    xr1 = R + P["ring_w"] + P["t_shell"] + P["L_port"]
    capw = 1.0e-3
    caps = np.minimum(np.maximum(r - rp - 0.2e-3, slab(Z, 0.0, capw)),
                      np.maximum(r - rp - 0.2e-3, slab(Z, zz["z_top"] - capw, zz["z_top"])))
    for zc in (0.5 * (zz["z_lat0"] + zz["z_h1"]), 0.5 * (zz["z_h2"] + zz["z_lat1"])):
        rr = np.sqrt(Y ** 2 + (Z - zc) ** 2)
        caps = np.minimum(caps, np.maximum(rr - rp - 0.2e-3, np.maximum(xr1 - capw - X, X - xr1)))
    s = np.minimum(s, caps)
    fluid = s > 0
    outside = r > P["D_core"] / 2 + P["ring_w"] + P["t_shell"] + 0.3e-3
    lab, n = ndimage.label(fluid)
    rp = P["d_port"] / 2
    def lab_at(mask):
        vals, cnt = np.unique(lab[mask & fluid], return_counts=True)
        return set(int(v) for v in vals if v > 0)
    hot_in = lab_at((r < 0.6 * rp) & (Z > zz["z_top"] - 3e-3) & (Z < zz["z_top"] - capw))
    hot_out = lab_at((r < 0.6 * rp) & (Z < 3e-3) & (Z > capw))
    zc_in, zc_out = 0.5 * (zz["z_lat0"] + zz["z_h1"]), 0.5 * (zz["z_h2"] + zz["z_lat1"])
    rr_in = np.sqrt(Y ** 2 + (Z - zc_in) ** 2); rr_out = np.sqrt(Y ** 2 + (Z - zc_out) ** 2)
    cold_in = lab_at((rr_in < 0.6 * rp) & (X > xr1 - 3e-3) & (X < xr1 - capw))
    cold_out = lab_at((rr_out < 0.6 * rp) & (X > xr1 - 3e-3) & (X < xr1 - capw))
    amb = lab_at(outside & (np.abs(Z - 0.5 * (z0 + z1)) < 2e-3))
    res = dict(hot_in=hot_in, hot_out=hot_out, cold_in=cold_in, cold_out=cold_out, ambient=amb)
    hot = hot_in | hot_out
    cold = cold_in | cold_out
    res["hot_connected"] = len(hot_in) == 1 and hot_in == hot_out
    res["cold_connected"] = len(cold_in) == 1 and cold_in == cold_out
    res["no_cross_leak"] = len(hot & cold) == 0
    res["no_leak_to_ambient"] = len((hot | cold) & amb) == 0
    res["n_regions"] = int(n)
    return res, lab, (xs, ys, zs)
