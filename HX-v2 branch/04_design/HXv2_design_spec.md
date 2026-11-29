# HX-v2 design specification

Gyroid TPMS cartridge heat exchanger for the 41057 wastewater heat-recovery duty (design branch; the main
project's D3 hairpin and coil are unchanged). All values are generated from `results/final_results.json`.

## Duty (same basis as D3)

| | Hot (wastewater) | Cold (clean water) |
|---|---|---|
| Flow | 4 L/min | 3 L/min |
| Inlet | 60 °C | 20 °C |
| Arrangement | counter flow | |

## Geometry

| Item | Value |
|---|---|
| Lattice | gyroid sheet network, cell a = 5.5 mm |
| Porosity | φ_A = 0.40 (wastewater), φ_B = 0.25 (clean); wall fraction 0.35 |
| Hydraulic diameter | 2.90 mm (hot) / 2.02 mm (cold) |
| Smallest throat | 2.05 mm (hot, rule ≥ 2.0) / 1.52 mm (cold, rule ≥ 1.0) |
| Wall | 0.55 mm minimum (rule ≥ 0.5), 0.63 mm mean |
| Core | Ø75 mm × 280 mm, plus two 18.8 mm header zones |
| Heat-transfer area | 0.69 m² (core only) |
| Shell / manifolds | 1.5 mm shell, 8 mm ring manifolds (cold), conical plenums (hot), 15 mm ports |
| Overall | Ø94 mm × 362 mm (392 mm over the port spigots), envelope 2.52 L |
| Material / process | 316L, laser powder-bed fusion; mass 5.4 kg |
| Flow paths | wastewater axial through the cone plenums into labyrinth A (B sealed on both end faces); clean water from the ring manifolds through shell windows into labyrinth B (A sealed at the shell in the header zones) |

## Performance (counter flow, design duty)

| | Design basis (conservative) | Expected | Fouled (R''f 0.0004 + 0.0001) |
|---|---|---|---|
| Effectiveness | 0.924 | 0.946 | 0.815 |
| Heat recovered | 7.72 kW | 7.90 kW | 6.81 kW |
| Wastewater out | 31.8 °C | 31.2 °C | |
| Clean water out | 57.0 °C | 57.9 °C | |
| UA | 1195 W/K | 1443 W/K | |
| Δp hot / cold | 0.43 / 0.79 kPa (limit 10) | | |
| Pumping power | 0.068 W | | |
| Re hot / cold | 198 / 152 (CFD range ≤ 300) | | |

Compared with D3 (hairpin, as built): 5.49 kW, ε 0.657, Δp_c 75.70 kPa, 4.1 W pumping, envelope 6.32 L.

## Variants

| Variant | Core | ε | Q | Envelope | Mass | Note |
|---|---|---|---|---|---|---|
| HX-v2 (selected) | Ø75 × 280 mm | 0.924 | 7.72 kW | 2.52 L | 5.4 kg | needs ~400 mm build height |
| Standard LPBF height | Ø87.5 × 185 mm | 0.902 | 7.54 kW | 2.51 L | 5.2 kg | 311 mm overall, fits a 325 mm build |
| D3 duty only (Th_out ≤ 40 °C) | Ø75 × 80 mm | 0.668 | 5.58 kW | 1.13 L | 2.2 kg | 0.032 W pumping |

## Binding constraints

- Wastewater throat 2.05 mm (≥ 2.0 mm) and minimum wall 0.55 mm (≥ 0.5 mm) fix the cell size; a finer cell would be more effective but breaks one of them.
- Envelope capped at half the coil's (2.57 L).
- Pressure drop is not binding (< 10 % of the 10 kPa budget).

## Operation and maintenance

- Strainer of about 1 mm on the wastewater inlet (smaller than the 2 mm throats).
- Clean in place: back-flush, periodic chemical cleaning. The lattice cannot be brushed.
- Mains pressure on the clean side is no concern for the 1.5 mm shell (hoop stress ≈ 16 MPa at 6 bar).

## Open items (detail design)

1. Top plenum cone 37° → ≥ 45° for support-free printing (+≈ 8 mm height).
2. Chamfered or teardrop ring-manifold roofs and port bores.
3. Hot-side inlet distribution: core Δp is only 5× the port dynamic pressure; check with 3-D plenum CFD, add a perforated distributor if needed.
4. Wall-bypass zone where the shell cuts the lattice (≈ half a cell) not modelled.
5. Cold porosity 0.25 is just below the CFD range (0.30–0.50); estimated effect −0.5 % in ε.
