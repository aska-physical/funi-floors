# Changelog

## [Unreleased]
### Fixed
- Column collar: `verify.py` credited `3.8 MPa` of clamping and `f'c = 35 MPa`. `ACI 318-19 §22.6.5.5` stops at `500 psi` (`3.447 MPa`) and `sqrt(f'c) = 70 psi` (`33.78 MPa`). Even-load use goes from `80.11%` to `83.57%` (still passes) and pattern-load use from `107.48%` to `112.13%` (still fails). Below `125 psi` the code now uses the nonprestressed strength, which moves the `250 mm` slab baseline from `339.85%` to `279.37%` (still fails).
- The `0.07` pattern moment was cited to `ACI 318-19 §8.4.2.3.2`, which does not exist. It is the direct design method of `ACI 318-14 §8.10.7.2`. The prestressed punching expression is `§22.6.5.5`, not `§22.6.5.2`. No number changes.
- `HANDOFF.md` quoted the old `373.48 kN` web shear. It is `238.49 kN`.
### Added
- Crown check at published memory-steel recovery stresses. `300 MPa` passes at `19.685 MPa`. `250 MPa` less `15%` relaxation fails at `23.949 MPa` against `22.5 MPa`. `300 MPa` with the supplier's `70 GPa` design stiffness fails at `25.217 MPa`. The `423.47 MPa` curve is kept as an assumption and labeled as one.
- Duct height check at the quarter-span section: `296 mm` needed, `60 mm` available, fails.
- Three must-fail controls (now `16/16`) and a list of known failures at the top of `README.md`.

## [0.1.0] - 2026-11-15
### Added
- Initialized `aska-physical/funi-floors` (`README.md`, `HANDOFF.md`, `CHANGELOG.md`, `verify.py`, `results/certificate.json`) unifying `fibral-rigidity`, `cfrp-truss`, `venturi-collars`, and `impedence-analyzers` into a modular Stay-in-Place (SIP) Self-Prestressing Funicular MEP Floor Cassette and `313 psf` (`15 kPa`) Active-Confined Column-Head Punching Collar.
- Proved three closed-form SymPy theorems (`verify_symbolic_theorems`): funicular zero-moment arch identity, Castigliano elastic arch-tie + `Fe-SMA` compatibility (`H = (H_rigid + chi*P_SMA)/(1 + chi)`), `AISC DG11` mass-stiffness crossover frequency (`f_n* = 5.7143 Hz`), and `45-deg` octagonal MEP rib-aperture shear restoration (`V_oct = sqrt(2)*A_d*f_fd`).
- Machine-verified six coupled engineering domains with `10/10` must-fail controls across `9.0 m x 9.0 m` Class-A Office (`50 psf`, `20.36 kg CO2e/m2` = `-77.87%` vs. PT) and AI Data-Center (`313 psf`, `38.79 kg CO2e/m2` = `-67.84%` vs. PT, `-73.77%` dead mass, `80.11%` flush-corner punching utilization, `3.33x` `120-min` `ISO 834` fire safety factor, `0.323 kWh/m2` Joule prestressing pulse, and `46.16%` `50 kHz` EIS coolant-leak reactance shift with `0.00%` load crosstalk).
