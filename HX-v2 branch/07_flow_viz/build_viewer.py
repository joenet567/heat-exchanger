"""Pack the simulation results and build the self-contained viewer HTML."""
import base64, gzip, json, sys
import numpy as np
import macro_model as mm

ZMID = 0.5 * mm.Z_TOP


def b64gz(a):
    a = np.ascontiguousarray(a)
    return dict(d=base64.b64encode(gzip.compress(a.tobytes(), 9)).decode(), t=a.dtype.str.lstrip("<|"), n=int(a.size))


def pack_paths(paths, temps, unit, origin):
    lens = np.array([len(p) for p in paths], np.uint32)
    q = [np.round((p - origin) / unit).astype(np.int32) for p in paths]
    d = []
    for a in q:
        dd = np.diff(a, axis=0, prepend=np.zeros((1, 3), np.int32))
        d.append(dd)
    D = np.concatenate(d)
    assert np.abs(D).max() < 32767, np.abs(D).max()
    T = np.concatenate([np.clip(np.round((t - 20.0) / 40.0 * 255), 0, 255) for t in temps]).astype(np.uint8)
    return dict(pos=b64gz(D.astype(np.int16)), temp=b64gz(T), lens=b64gz(lens), unit=unit, origin=list(map(float, origin)))


def fill(a):
    from scipy import ndimage
    bad = ~np.isfinite(a)
    _, (ii, jj) = ndimage.distance_transform_edt(bad, return_indices=True)
    return a[ii, jj]


def main(template="viewer_template.html", out="HXv2_flow_viewer.html"):
    meta = {}
    # ---- full paths
    full = np.load("paths_full.npy", allow_pickle=True).item()
    dt = 0.02
    data = dict(full={}, close={}, fields={})
    for k in ("hot", "cold"):
        P = full[k]["paths"]
        data["full"][k] = pack_paths(P, full[k]["temps"], 0.02, np.array([0, 0, ZMID]))
        durs = np.array([len(p) * dt for p in P])
        meta[f"res_{k}"] = dict(median=float(np.median(durs)), p10=float(np.percentile(durs, 10)),
                               p90=float(np.percentile(durs, 90)), n=len(P))
    data["full"]["dt"] = dt
    # ---- close-up
    cu = np.load("closeup.npy", allow_pickle=True).item()
    X0, X1, Y0, Y1, Z0, Z1 = cu["box"]
    c = np.array([0.5 * (X0 + X1), 0.5 * (Y0 + Y1), 0.5 * (Z0 + Z1)])
    dtc = 0.004
    for k in ("hot", "cold"):
        P = []
        for p in cu[k]:
            t = p[:, 3]
            tt = np.arange(0, t[-1], dtc)
            P.append(np.column_stack([np.interp(tt, t, p[:, i]) for i in range(3)]))
        lo, hi = cu["T"][k]
        temps = [lo + (hi - lo) * (q[:, 2] - Z0) / (Z1 - Z0) for q in P]
        data["close"][k] = pack_paths(P, temps, 0.002, c)
    data["close"]["dt"] = dtc
    v, n, f = cu["v"], cu["n"], cu["f"]
    assert v.shape[0] < 65536
    data["close"]["mesh"] = dict(v=b64gz(np.round((v - c) / 0.0005).astype(np.int16)),
                                 n=b64gz(np.round(n * 127).astype(np.int8)),
                                 f=b64gz(f.astype(np.uint16)), groups=cu["groups"], unit=0.0005)
    data["close"]["box"] = [float(X1 - X0), float(Y1 - Y0), float(Z1 - Z0)]
    data["close"]["center"] = list(map(float, c))
    data["close"]["T"] = cu["T"]
    # ---- macro fields for the section view
    mf = np.load("macro_fields.npz")
    Th, Tc, Tw = fill(mf["Th"]), fill(mf["Tc"]), fill(mf["Tw"])
    q16 = lambda T: np.round((T - 15.0) * 1000).astype(np.uint16)
    s16 = lambda U: np.round(np.clip(U / 2e-5, -32767, 32767)).astype(np.int16)
    F = data["fields"]
    F.update(nr=int(len(mf["rc"])), nz=int(len(mf["zc"])), h=float(mf["H"]),
             Th=b64gz(q16(Th)), Tc=b64gz(q16(Tc)), Tw=b64gz(q16(Tw)),
             Urh=b64gz(s16(mf["Urh"])), Uzh=b64gz(s16(mf["Uzh"])), Urc=b64gz(s16(mf["Urc"])), Uzc=b64gz(s16(mf["Uzc"])))
    uc = np.load("unitcell_fields.npz")
    nC = int(uc["n"])
    for lab in ("A", "B"):
        W = uc[lab]                                   # (3 forcing, 3 comp, n, n, n)
        sl = 0.5 * (W[:, :, :, 0, :] + W[:, :, :, -1, :])   # y = 0 plane: (3, 3, nx, nz)
        F["W" + lab] = b64gz(sl[[0, 2]].astype(np.float32))  # forcing x and z only
    F["nC"] = nC
    # 1-D profiles (flux-weighted means) for the chart
    rc, zc = mf["rc"], mf["zc"]
    Uzh, Uzc = mf["Uzh"], mf["Uzc"]
    zs, th, tc = [], [], []
    for j in range(0, len(zc), 5):
        z = zc[j]
        if z < mm.Z_LAT0 or z > mm.Z_LAT1:
            continue
        wh = np.abs(Uzh[:, j]) * rc; wc = np.abs(Uzc[:, j]) * rc
        okh = np.isfinite(mf["Th"][:, j]) & (wh > 0); okc = np.isfinite(mf["Tc"][:, j]) & (wc > 0)
        zs.append(round(float(z), 2))
        th.append(round(float((mf["Th"][okh, j] * wh[okh]).sum() / wh[okh].sum()), 3) if okh.any() else None)
        tc.append(round(float((mf["Tc"][okc, j] * wc[okc]).sum() / wc[okc].sum()), 3) if okc.any() else None)
    meta["profile"] = dict(z=zs, Th=th, Tc=tc)
    macro = json.load(open("macro_fields.json"))
    ucj = json.load(open("unitcell_fields.json"))
    meta.update(macro=macro, unitcell=ucj, zmid=ZMID,
                geom=dict(R=mm.R, TS=mm.TS, TSEAL=mm.TSEAL, WR=mm.WR, RP=mm.RP, L_PORT=mm.L_PORT, L_PLEN=mm.L_PLEN,
                          Z_LAT0=mm.Z_LAT0, Z_H1=mm.Z_H1, Z_H2=mm.Z_H2, Z_LAT1=mm.Z_LAT1, Z_TOP=mm.Z_TOP,
                          A=5.5, CA=0.30941653783385165, CB=-0.7661821892289471, X_PORT=62.0, STUB=30.0,
                          ZC_IN=0.5 * (mm.Z_LAT0 + mm.Z_H1), ZC_OUT=0.5 * (mm.Z_H2 + mm.Z_LAT1)),
                duty=dict(Q=mm.Q_TARGET, eps=0.9238250346442826, Th_in=60.0, Tc_in=20.0, Th_out=mm.TH_OUT_SIM,
                          Tc_out=mm.TC_OUT_SIM, Vh=4.0, Vc=3.0, dp_h=426.4, dp_c=791.3, Re_h=198.2, Re_c=151.8))
    data["meta"] = meta
    js = json.dumps(data, separators=(",", ":"))
    html = open(template).read()
    three = open("web/three_bundle.js").read()
    html = html.replace("/*__THREE__*/", three).replace("/*__DATA__*/", "window.HXDATA=" + js + ";")
    open(out, "w").write(html)
    print(f"wrote {out}: {len(html) / 1e6:.2f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
