# HX-v2 flow visualiser

`HXv2_flow_viewer.html` is a self-contained, offline 3D viewer of the flow inside the HX-v2 gyroid cartridge.
Double-click it to open it in Chrome, Edge, Firefox or Safari. No internet connection is needed; three.js and
the data are embedded in the file (about 5 MB).

## Views

| View | Shows |
|---|---|
| Whole cartridge | Cut-away housing (or ghost) with particles traced from each inlet port to its outlet port. Wastewater enters the top spigot, spreads in the cone plenum and runs down labyrinth A. Clean water enters the bottom side port, runs round the ring manifold, enters through the shell window and runs up labyrinth B. Colour = local temperature (shared 20 to 60 °C scale) or stream. Hot particles are solid dots and cold particles are rings, so they stay distinguishable when their temperatures match. |
| Inside the lattice | 2 x 2 x 3 cells (11 x 11 x 16.5 mm) at mid-core. Red glass = wastewater channels, blue glass = clean-water channels, and the gap between them is the 316L wall. Dense particles show the two interwoven networks. Use the Hot / Cold checkboxes to see that each network is continuous on its own. |
| Mid-plane section | The y = 0 plane (axis and both side ports, the plane of the half-section print). Colour by temperature, speed or stream; scroll to zoom, hover for values. |

## Method (two-scale)

1. **Unit cell** (`unitcell_stokes.py`): creeping (Stokes) flow in one periodic 5.5 mm gyroid cell for each
   labyrinth, using lattice Boltzmann D3Q19 with TRT collision and half-way bounce-back on 48³ voxels. The cyclic
   symmetry of the gyroid gives the x and y forcing solutions from the z solution (checked to 1e-11).
   - Permeability: hot (A, φ 0.40) 3.60e-8 m², cold (B, φ 0.25) 1.13e-8 m².
   - Creeping-limit fRe (Darcy, D_h, interstitial velocity): 187 (hot), 181 (cold). Grid: 191 / 187 / 183 at
     32³ / 48³ / 64³. For comparison, the OpenFOAM unit-cell runs give fRe 194 at Re 10 and 224 at Re 20, so
     these values match their low-Re end.
2. **Distribution** (`macro_model.py`): each stream is treated as Darcy flow through its own labyrinth on an
   axisymmetric 0.5 mm grid. Hot: port, cone plenums (open, conductance x1000), lattice end faces; the header side
   skins close labyrinth A at the rim. Cold: shell windows of the ring manifolds (uniform ring pressure) into
   labyrinth B; the end skins close B at both faces. The cold flow is uniform across the core within about 20 mm of
   the bottom header (peak/mean 1.05) and 40 mm (1.006).
3. **Temperatures**: a two-temperature upwind finite-volume model with UA per unit volume in the 280 mm core
   (headers adiabatic, as in `hx_sim.py`). UA is calibrated to the hx_sim duty: 1206 W/K gives Q 7716.9 W and
   outlets 31.84 / 56.98 °C (hx_sim: 1195 W/K; the extra 1 % offsets the cold maldistribution at the core ends).
4. **Particles** (`trace_particles.py`, `closeup.py`): local velocity = Σ U_i(r,z) · W_i(x mod a), i.e. the cartridge-scale
   superficial velocity carried by the unit-cell field. Particles are integrated with RK4 from port to port and
   are kept in their own labyrinth by projection along ∇F. On entering the lattice each particle is re-seated at a
   flux-weighted point of its labyrinth within half a cell of where it arrives. The ring manifolds use a
   uniform-drain model, in which the azimuthal speed falls linearly from the port to the far side. Particles
   trapped in a channel pocket cut by the shell are nudged 1.5 mm inward (43 of 660 hot and 39 of 640 cold
   particles). 15 cold paths that never reached the outlet are dropped.
   - Check: the flux-weighted mean transit time must equal volume / flow. Hot: 9.87 s traced against 9.9 s from
     the fluid volume (lattice A, cones, ports, stubs). Cold: 7.6 s against 8.9 s; the ring-manifold model is
     kinematic, so the cold value is only approximate.
   - Median transit times port to port, including the 30 mm pipe stubs: 7.6 s (hot), 6.9 s (cold).

## Limits (state these if you use it in the report)

- The flow field is the creeping-flow limit. At the design Re of 150 to 200 the gyroid flow is unsteady (onset
  Re 60 to 100 in the unit-cell CFD), so real particles mix more than the smooth paths shown.
- The plenum jet, ring-manifold maldistribution and the shell bypass zone are simplified or left out.
- Use the viewer to show where the fluids go and how they interleave, not to rate the design. The duty numbers
  are hx_sim's.

## Regenerate

Requires Python 3 with numpy, scipy, scikit-image and numba.

```
python unitcell_stokes.py 48 unitcell_fields.npz   # ~1 min
python macro_model.py                              # ~5 s
python trace_particles.py                          # ~4 min
python closeup.py                                  # ~30 s
python build_viewer.py                             # writes HXv2_flow_viewer.html
```

`viewer_template.html` is the viewer source. `web/three_bundle.js` is three.js r169 plus OrbitControls and
RoomEnvironment, bundled with esbuild.
