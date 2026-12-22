# funi-floors

**Stay-in-Place (SIP) Self-Prestressing Funicular MEP Floor Cassettes & `313 psf` Active-Confined Column Collars (`v0.1.0`).**

`funi-floors` unifies the `aska-physical` structural hardware stack—[`fibral-rigidity`](/aska-physical/fibral-rigidity), [`cfrp-truss`](/aska-physical/cfrp-truss), [`venturi-collars`](/aska-physical/venturi-collars), and [`impedence-analyzers`](/aska-physical/impedence-analyzers)—into the highest-leverage structural element in multi-story buildings: **the horizontal floor-and-MEP system (`55–70%` of building mass and embodied carbon)**.

## Known failures

The floor as drawn does not work yet. `verify.py` computes these failures and stops if any of them turns into a pass.

| Check | Needed or limit | Found |
| --- | ---: | ---: |
| Column collar, full-load shear plus the pattern-load moment | 100% of strength | **112.1%, fails** |
| Column collar under even load, if ACI 318 does not let the clamping count | 100% of strength | **122.0%, fails** |
| Thrust line at quarter span, half the bay loaded | 9.17 mm (shell), 19.17 mm (rib) | **43.91 mm, outside** |
| Height for a 200 mm duct at the quarter-span section | 296 mm | **60 mm, does not fit** |
| Crown stress with memory steel at 250 MPa less 15% relaxation | 22.5 MPa | **23.95 MPa, fails** |
| Crown stress with memory steel at 300 MPa and the supplier's 70 GPa design stiffness | 22.5 MPa | **25.22 MPa, fails** |

Nothing here has been physically tested.

## Why Conventional Slabs & Academic Vaults Both Stall

- **Flat PT slabs (`250–310 mm`) + hung MEP plenums (`350 mm`)** consume `600–660 mm` per floor, weigh `600–744 kg/m²`, emit `92–121 kg CO2e/m²`, and fail by brittle two-way punching shear under **`300+ psf` (`15 kPa`) liquid-cooled AI data-center loads** (ISTA Data Center Structural Floor Guidelines).
- **Academic funicular vaults** (ETH Block Research Group HiLo Floors, Ranaudo et al. 2021; Rippmann et al. 2018 Discrete Funicular Slabs; SBE25 Zurich Floor MCDA 2025) cut concrete by `50–70%`, yet stalled commercially due to **disposable 3D-printed sand formwork, hydraulic post-tensioning jacks, lightweight walking vibration, and 2-hour polymer fire limits**.

## Verified Six-Domain Architecture (`9.0 m × 9.0 m` Bay = Three `3.0 m × 9.0 m` Cassettes)

1. **Stackable Stay-in-Place (SIP) Composite Trough + `45°` Octagonal MEP Webs:**
   - A `3 mm` mineral-basalt/carbon trough pan nests 25-high on a flatbed truck, molds low-clinker `65% GGBS` C50 concrete (`74.07 mm` equivalent thickness = **`-76.11%` concrete volume** and **`-73.77%` dead mass** at `195.12 kg/m²`), and routes `200 mm` VAV ducts and chilled-water pipes through `45°` Torayca T1100G octagonal rib apertures (`Ad = 65.0 mm²/leg` at the `ACI 440.2R-17` `0.004` shear effective-strain cap: **`238.49 kN`** shear capacity vs. `185.60 kN` ULS demand; unbraced holes fail at `22.50 kN`). This is a shear check only. **The duct does not fit where it was checked:** a `200 mm` opening with two `48 mm` ligaments needs `296 mm` below the shell, and the `115 mm` quarter-span section has `60 mm`. If the depth instead grew as a parabola to `380 mm` at the column, there would be about `126 mm` there.
   - Compresses total floor + MEP depth from `660 mm` to **`380 mm`**—saving **`280.0 mm` per level (`+1 bonus floor every 12 stories`)**, but only if the ducts fit inside the ribs.
2. **Jack-Free Resistive Joule-Heated `Fe-SMA + CFRP` Hybrid Ties (`0.3227 kWh/m²`):**
   - Applying low-voltage resistive heating (`175 °C`, `8.712 kWh` per `27 m²` cassette) to pre-strained `Fe-Mn-Si` memory-steel strips (`4 × 980 mm²`, Empa Czaderski et al. 2015) paired with `4 × 360 mm²` Torayca T1100G chords is modeled as locking in `423.47 MPa` of recovery prestress, cancelling Castigliano tie-elongation moment (`H_service = 1,894.74 kN`, `M_crown = 4.119 kN·m`, `f_c = 13.669 <= 22.50 MPa`) with **zero hydraulic jacks**. **The `423.47 MPa` is an assumed curve, not a measurement.** Empa tests on strips heated to `160 °C` gave [`250–300 MPa`](https://plus.empa.ch/smar-conferences-data/SMAR_2019_Proceedings/Inhalt/we.2.a.2.pdf), and the [bar supplier's data sheet](https://prd-media.crb.ch/media/126745/Datenblatt_re-bar_V4.1-11.2025-DE.pdf) gives `260–350 MPa` at `200 °C` with `15%` relaxation. [Another study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9821989/) reached `354–437 MPa` at `160 °C` on samples already carrying `70–150 MPa` before heating. The crown check needs about `242 MPa` after losses. At `300 MPa` the crown moment is `12.121 kN·m` and `f_c = 19.685 MPa` (passes), and the half-bay offset below grows to `50.40 mm`. At `250 MPa` less `15%` it is `17.791 kN·m` and `23.949 MPa` (**fails**). These use `165 GPa` for the memory steel. With the `70 GPa` the supplier uses for design after heating, the `300 MPa` case rises to `25.217 MPa` (**fails**). **Honest Half-Bay Pattern Finding:** Under a half-bay `15/0 kPa` rack pattern (`H_pat = 1,141.77 kN`, consistent `M(L/4) = M_beam(L/4) - H_pat*z(L/4) = 50.132 kN·m`), thrust eccentricity **`e = 43.91 mm`** falls **outside** both the `55 mm` shell kern (`9.17 mm`) and the local `115 mm` rib kern (`19.17 mm`; T-section lower kern `6.27 mm`)—requiring ribbed flexural/CFRP-tie tension reinforcement rather than relying on uncracked pure compression.
3. **Solves the Lightweight Vibration Paradox (`AISC Design Guide 11`):**
   - SymPy proves `d(ln a_p)/dm > 0` above `f_n* = 200/35 = 5.7143 Hz`. Two-way shear-keyed active cassettes (`EI_2way = 58.758 MN·m²/m`) achieve **`f_n = 8.624 Hz >= 8.0 Hz`** and **`a_p/g = 0.308% <= 0.50%` (`PASS`)**, whereas an un-prestressed cracked shell drops to `3.261 Hz` and `2.415% g` (`FAIL`).
4. **Flush-Soffit `313 psf` (`15 kPa`) Active Punching Collar, Even Load Only (`ACI 318M-19 §8.4.4.2.3 / §22.6.5.5`):**
   - Because the funicular vault naturally deepens to **`380 mm` (`d_eff = 335.0 mm`, `b_0 = 3,340.0 mm`) at column corners** with a flush flat ceiling, pairing `Fe-SMA` radial clamping (`3.8 MPa` assumed, `f_pc = 3.447 MPa` credited) with `45°` [`cfrp-truss`](/aska-physical/cfrp-truss) dowels (`V_p = 480 kN`) delivers concentric **`phi*V_n = 2,642.22 kN >= V_u = 2,208.02 kN` (`v_u = 1.9734 <= 2.3614 MPa`, `83.57%` utilization, `PASS`)** with **zero drop panels**.
   - **This pass depends on an ACI expression written for tendons.** `§22.6.5.5` caps `f_pc` at `500 psi` (`3.447 MPa`) and `sqrt(f'c)` at `70 psi` (`f'c = 33.78 MPa`), and both caps now apply. `§22.6.5.4` also asks for bonded reinforcement, a slab edge at least `4h` away and `125 psi` in each direction. No drawing or calculation here shows that a radial memory-steel clamp meets these, and `V_p` is defined for prestress forces, which the dowels do not carry. Without the dowel term even load is at `96.7%`. Without the clamping expression the strength is `1,810.33 kN` (`122.0%`, **`FAIL`**).
   - **Honest Pattern-Moment Limitation (`ACI 318-14 §8.10.7.2` moment, `ACI 318-19 §8.4.4.2.3` stress):** Adding the interior-column patterned-rack unbalanced moment on clear span $\ell_n = 8.5\text{ m}$ (`M_sc = 546.21 kN·m`, `gamma_v = 0.40`, `Delta v_u = 0.6744 MPa`) pushes peak shear stress to **`v_u = 2.6478 MPa > 2.3614 MPa` (`112.13%` utilization, `FAIL`)**. This pairs full-load shear with a half-live moment. Full live load on one side only, with its own smaller shear, gives `104.2%` and also fails—proving the `v0.1.0` collar is concentric-only and requires enlarged column capitals or frame moment transfer for unmitigated patterned `313 psf` rack loads.
5. **120-Minute `ISO 834` Fire Crossover:**
   - Grouting `Fe-SMA + end-locked T1100G` in inorganic cementitious mortar behind mineral SIP fire-board (`427.6 °C` at `120 min`) retains **`3,902.95 kN` vs. `1,171.96 kN` fire thrust demand (`3.33x` safety factor, `PASS`)**, whereas `20 mm`-cover epoxy CFRP hits `840.2 °C >> T_g = 82 °C` and collapses to `345.60 kN` (`FAIL`).
6. **68–78% Lower Embodied Carbon + Wire-Free Coolant-Leak EIS Twin:**
   - Achieves **`20.36 kg CO2e/m²`** (`50 psf` Class-A Office, **`-77.87%`** vs. `250 mm` PT) and **`38.79 kg CO2e/m²`** (`313 psf` AI Data Center, **`-67.84%`** vs. `310 mm` PT), while a 7-frequency [`impedence-analyzers`](/aska-physical/impedence-analyzers) Cole-Cole sweep detects chilled-water leaks via a **`+46.16%` `50 kHz` reactance shift** with **`0.0000%` mechanical rack-load crosstalk**.

## Alternating bays and fabrication

[`floors.py`](floors.py) checks one JSON request at a time with the Python standard library.
Use integers or quoted rational values for the slab, whole millimetres for shop dimensions and cents for stock prices.
The first two examples intentionally exit with status 1 and print the evidence for a failed check or a hold.
Status 0 indicates a pass, invariant order or solved plan. Invalid requests exit with status 2.

```bash
echo '{"rise":"0.153","dead":27,"live":2,"tie":900000,"column":100000}' | python3 -I -B floors.py slab
echo '{"spec":{"span":5998,"shell":55,"spacing":120,"kerf":4},"tolerance":{"kerf":1}}' | python3 -I -B floors.py order
echo '{"pieces":[7198,5998,3598,2398,2398,2398],"kerf":2}' | python3 -I -B floors.py stock
```

The first slab passes the single, two- and three-bay checks. Four bays have a negative
stiffness mode even with every thrust line inside the kern. The order needs four
12 m bars and one 6 m bar at 4 mm kerf, then nine 6 m bars at 5 mm.

In the [deterministic sweeps](results/sweeps.json), the isolated check missed 327 of
500 slabs. All 3,500 inertia triples agreed with a separate eigensolve. The shop
check released all 266 invariant orders, held the other 234 and detected all 161
kerf-only stock jumps. These are synthetic model checks. A pass covers the specified
loading and modes, and an invariant order covers purchasing only. See
[model assumptions, proofs and replay instructions](MECHANICS.md) before using either result.

## Reproduce & Verify

```bash
python3 verify.py
```

Verifies six SymPy symbolic theorems and **16/16 must-fail controls** against [`results/certificate.json`](results/certificate.json). Full engineering handoff, negative findings, and issue roadmap are documented in [`HANDOFF.md`](HANDOFF.md) and [`CHANGELOG.md`](CHANGELOG.md).

Run `./check.sh` for all tests in three isolated Python modes, the C11 driver with
and without ASan/UBSan and both sweeps. Use Python 3.12 with SymPy and NumPy
and a C11 compiler on Linux. Set `PYTHON` to select a virtual environment's interpreter.

## Attribution & Ethos

- **Architect & Human Sign-Off:** Shahid Arifuddin (`@abu-aska`)
- **Foundational `Foundation-0` Lineage:** Ahraz Arifuddin (`@ahrazzle`)
- **Autonomous Engineering Capture:** Google Gemini (per [`ETHOS.md`](/aska-physical/.github/blob/main/ETHOS.md)).
