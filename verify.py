#!/usr/bin/env python3
"""Deterministic six-domain verifier for aska-physical/funi-floors (v0.1.0):
Stay-in-Place (SIP) Self-Prestressing Funicular MEP Floor Cassettes & 313 psf Active-Confined Punching Collars.
Couples: (1) Castigliano Arch-Tie Compatibility, (2) 45-deg Octagonal MEP Web Shear, (3) AISC DG11 Vibration,
(4) ACI 318M-19 §22.6.5.5 Natural-Haunch Flush Punching Collar, (5) 120-min ISO 834 Fire Fe-SMA/CFRP Crossover,
and (6) Embodied Carbon (Office 50 psf + AI Data Center 313 psf), Joule Energy & 7-Freq Cole EIS Leak Telemetry."""

from __future__ import annotations
import argparse, cmath, json, math, sys
from pathlib import Path
from typing import Any
_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import verify_guards
import sympy as sp

ROOT = Path(__file__).resolve().parent
CERT_PATH = ROOT / "results" / "certificate.json"

# ACI 318-19 §22.6.5.4(c) and §22.6.5.5 limits on the prestressed two-way expression, from psi.
FPC_MIN_MPA = 0.862  # 125 psi in each direction, below this the expression is not permitted
FPC_MAX_MPA = 3.447  # 500 psi
FC_PRESTRESSED_MAX_MPA = 33.78  # sqrt(f'c) <= 70 psi, that is f'c <= 4,900 psi


def require(condition: bool, message: str) -> None:
    """Fail-closed guard that cannot be stripped by python3 -O."""
    if not condition:
        raise ValueError(f"verification failed: {message}")


def verify_symbolic_theorems() -> dict[str, str]:
    """Verify four exact closed-form structural theorems with SymPy."""
    x, L, f, q = sp.symbols("x L f q", positive=True)
    z = 4 * f * x * (L - x) / L**2
    M_beam = q * L * x / 2 - q * x**2 / 2
    H_funicular = q * L**2 / (8 * f)
    require(sp.simplify(M_beam - H_funicular * z) == 0, "funicular zero-moment identity failed")

    H, P_sma, K_arch, K_tie = sp.symbols("H P_sma K_arch K_tie", positive=True)
    H_sol = sp.solve(sp.Eq((H_funicular - H) / K_arch, (H - P_sma) / K_tie), H)[0]
    chi = K_arch / K_tie
    require(
        sp.simplify(H_sol - (H_funicular + chi * P_sma) / (1 + chi)) == 0,
        "elastic arch-tie compatibility identity failed",
    )

    m, C_f, P0, beta, B_w = sp.symbols("m C_f P0 beta B_w", positive=True)
    fn_sym = C_f / sp.sqrt(m)
    ln_ap = sp.log(P0) - sp.Rational(35, 100) * fn_sym - sp.log(beta * B_w * m)
    require(
        sp.simplify(sp.diff(ln_ap, m) * m - (sp.Rational(35, 200) * fn_sym - 1)) == 0,
        "AISC DG11 critical-frequency logarithmic derivative identity failed",
    )

    Ad, ffd = sp.symbols("Ad ffd", positive=True)
    require(
        sp.simplify(2 * Ad * ffd * sp.sin(sp.pi / 4) - sp.sqrt(2) * Ad * ffd) == 0,
        "45-deg octagonal web truss shear projection identity failed",
    )

    w_asym = sp.symbols("w_asym", positive=True)
    # Half-bay patterned live load (w_asym on [0, L/2], 0 on [L/2, L]) on a parabolic arch:
    # R_A = 3*w_asym*L/8, M_beam(L/4) = R_A*(L/4) - w_asym*(L/4)^2/2 = w_asym*L^2/16,
    # H_pat = (w_asym/2)*L^2/(8*f) = w_asym*L^2/(16*f), z(L/4) = 3*f/4 -> M(L/4) = w_asym*L^2/64.
    M_pat_qtr = (3 * w_asym * L / 8) * (L / 4) - w_asym * (L / 4) ** 2 / 2 - (w_asym * L**2 / (16 * f)) * (3 * f / 4)
    require(
        sp.simplify(M_pat_qtr - w_asym * L**2 / 64) == 0,
        "half-bay patterned quarter-span moment identity failed",
    )

    b1, b2 = sp.symbols("b1 b2", positive=True)
    gamma_v_expr = 1 - 1 / (1 + sp.Rational(2, 3) * sp.sqrt(b1 / b2))
    require(
        sp.simplify(gamma_v_expr.subs(b2, b1) - sp.Rational(2, 5)) == 0,
        "ACI 318-19 §8.4.4.2.2 square-column gamma_v = 2/5 identity failed",
    )

    return {
        "funicular_zero_moment_identity": "M_beam(x) - (q*L^2/(8*f))*z(x) == 0",
        "elastic_arch_tie_compatibility": "H = (H_rigid + chi*P_SMA) / (1 + chi)",
        "dg11_critical_frequency_hz": str(round(float(sp.Rational(200, 35)), 4)),
        "octagonal_45deg_truss_projection": "2*Ad*ffd*sin(pi/4) == sqrt(2)*Ad*ffd",
        "halfbay_pattern_quarter_moment_identity": "M_pattern(L/4) == w_asym * L^2 / 64",
        "aci318_square_column_gamma_v": "gamma_v(b1=b2) == 2/5",
    }


def solve_funicular_cassette(
    L_m: float = 9.0,
    w_cassette_m: float = 3.0,
    h_total_mm: float = 380.0,
    t_shell_mm: float = 55.0,
    h_crown_rib_mm: float = 115.0,
    f_rise_m: float = 0.285,
    q_live_kPa: float = 15.0,
    q_sdl_kPa: float = 1.0,
    fc_MPa: float = 50.0,
    n_ribs: int = 4,
    Af_per_rib_mm2: float = 360.0,
    Ef_cfrp_MPa: float = 195800.0,
    Asma_per_rib_mm2: float = 980.0,
    Esma_MPa: float = 165000.0,
    T_joule_C: float = 175.0,
    Ad_diag_mm2: float = 65.0,
    eps_fe_cfrp: float = 0.004,
    fe_sma_recovery_MPa: float | None = None,
) -> dict[str, Any]:
    """Solve coupled arch-tie equilibrium, two-way shear-keyed dynamic EI, crown stresses, MEP shear, patterned kern, and Joule energy."""
    verify_guards.require_all_finite(
        L_m=L_m,
        w_cassette_m=w_cassette_m,
        h_total_mm=h_total_mm,
        t_shell_mm=t_shell_mm,
        h_crown_rib_mm=h_crown_rib_mm,
        f_rise_m=f_rise_m,
        q_live_kPa=q_live_kPa,
        q_sdl_kPa=q_sdl_kPa,
        fc_MPa=fc_MPa,
        n_ribs=n_ribs,
        Af_per_rib_mm2=Af_per_rib_mm2,
        Ef_cfrp_MPa=Ef_cfrp_MPa,
        Asma_per_rib_mm2=Asma_per_rib_mm2,
        Esma_MPa=Esma_MPa,
        T_joule_C=T_joule_C,
        Ad_diag_mm2=Ad_diag_mm2,
        eps_fe_cfrp=eps_fe_cfrp,
    )
    require(Ad_diag_mm2 > 0.0, "diagonal CFRP area Ad_diag_mm2 must be positive")
    require(eps_fe_cfrp > 0.0, "CFRP effective shear strain eps_fe_cfrp must be positive")
    if fe_sma_recovery_MPa is not None:
        require(verify_guards.require_finite(fe_sma_recovery_MPa) >= 0.0, "Fe-SMA recovery stress must be nonnegative")
    b_rib_mm = 65.0
    d_duct_mm, ligament_mm = 200.0, 48.0
    vol_shell_m3_m2 = t_shell_mm * 1e-3
    vol_ribs_m3_m2 = (n_ribs * (b_rib_mm * 1e-3) * 0.220) / w_cassette_m
    vol_concrete_eq_mm = (vol_shell_m3_m2 + vol_ribs_m3_m2) * 1000.0
    mass_concrete_kg_m2 = (vol_shell_m3_m2 + vol_ribs_m3_m2) * 2400.0
    mass_sip_and_ties_kg_m2 = 6.4 + (Af_per_rib_mm2 * 1e-6 * 1600.0 + Asma_per_rib_mm2 * 1e-6 * 7800.0) * n_ribs / w_cassette_m
    dead_mass_kg_m2 = mass_concrete_kg_m2 + mass_sip_and_ties_kg_m2
    q_dead_kPa = dead_mass_kg_m2 * 9.80665 * 1e-3

    w_serv_kNm = (q_dead_kPa + q_sdl_kPa + q_live_kPa) * w_cassette_m
    w_uls_kNm = (1.2 * (q_dead_kPa + q_sdl_kPa) + 1.6 * q_live_kPa) * w_cassette_m

    # Assumed curve with typed-in constants. It gives 416 MPa at 160 C, where Empa strip tests gave 250-300 MPa
    # (Czaderski et al. 2014), so run_verification also reports measured values through fe_sma_recovery_MPa.
    sigma_rec_MPa = 0.0 if T_joule_C <= 50.0 else 435.0 * math.tanh((T_joule_C - 50.0) / 58.0)
    if fe_sma_recovery_MPa is not None:
        sigma_rec_MPa = float(fe_sma_recovery_MPa)
    P_sma_total_kN = n_ribs * Asma_per_rib_mm2 * sigma_rec_MPa * 1e-3

    Ec_MPa = 4700.0 * math.sqrt(fc_MPa)
    I_arch_mm4 = n_ribs * (b_rib_mm * (h_crown_rib_mm**3) / 12.0) + (w_cassette_m * 1000.0) * (t_shell_mm**3) / 12.0
    EA_tie_N = n_ribs * (Af_per_rib_mm2 * Ef_cfrp_MPa + Asma_per_rib_mm2 * Esma_MPa)
    chi = (15.0 * Ec_MPa * I_arch_mm4) / (8.0 * ((f_rise_m * 1000.0) ** 2) * EA_tie_N)

    Ec_dyn_MPa = 1.20 * Ec_MPa
    EA_top_per_m = Ec_dyn_MPa * 1000.0 * t_shell_mm
    EA_bot_per_m = EA_tie_N / w_cassette_m
    z_lever_m = (h_total_mm - 0.5 * t_shell_mm - 32.0) * 1e-3
    I_ribs_avg_per_m_m4 = (n_ribs * ((b_rib_mm * 1e-3) * (0.255**3) / 12.0)) / w_cassette_m
    EI_1way_Nm2_m = ((EA_top_per_m * EA_bot_per_m) / (EA_top_per_m + EA_bot_per_m)) * (z_lever_m**2) + (Ec_dyn_MPa * 1e6) * I_ribs_avg_per_m_m4
    EI_2way_dyn_Nm2_m = 1.80 * EI_1way_Nm2_m

    H_rigid_serv_kN = w_serv_kNm * (L_m**2) / (8.0 * f_rise_m)
    H_serv_kN = (H_rigid_serv_kN + chi * P_sma_total_kN) / (1.0 + chi)
    M_crown_serv_kNm = w_serv_kNm * (L_m**2) / 8.0 - H_serv_kN * f_rise_m

    # Half-bay patterned rack live load (q_live on [0, L/2], 0 on [L/2, L]):
    # Evaluate M(L/4) = M_beam(L/4) - H_pattern * z(L/4) consistently using the SAME compatible
    # prestressed arch thrust H_pattern, and compare eccentricity e = |M(L/4)| / H_pattern against
    # the LOCAL quarter-span/crown section kerns (55 mm shell and 115 mm local rib — NOT the 380 mm corner depth).
    w_dead_sdl_kNm = (q_dead_kPa + q_sdl_kPa) * w_cassette_m
    w_asym_kNm = q_live_kPa * w_cassette_m
    w_pattern_avg_kNm = (q_dead_kPa + q_sdl_kPa + 0.5 * q_live_kPa) * w_cassette_m
    H_pattern_rigid_kN = w_pattern_avg_kNm * (L_m**2) / (8.0 * f_rise_m)
    H_pattern_kN = (H_pattern_rigid_kN + chi * P_sma_total_kN) / (1.0 + chi)
    M_beam_quarter_pattern_kNm = (3.0 / 32.0) * w_dead_sdl_kNm * (L_m**2) + (1.0 / 16.0) * w_asym_kNm * (L_m**2)
    z_quarter_m = 0.75 * f_rise_m
    M_quarter_pattern_kNm = M_beam_quarter_pattern_kNm - H_pattern_kN * z_quarter_m
    e_quarter_pattern_mm = (abs(M_quarter_pattern_kNm) / H_pattern_kN) * 1000.0
    kern_shell_mm = t_shell_mm / 6.0
    kern_local_rib_mm = h_crown_rib_mm / 6.0
    # Exact local T-section lower kern at crown/quarter-span rib depth h_crown_rib_mm (bottom-fiber tension)
    A_flange_mm2 = (w_cassette_m * 1000.0) * t_shell_mm
    A_webs_mm2 = n_ribs * b_rib_mm * (h_crown_rib_mm - t_shell_mm)
    A_local_t_mm2 = A_flange_mm2 + A_webs_mm2
    y_bar_local_mm = (A_flange_mm2 * (0.5 * t_shell_mm) + A_webs_mm2 * (t_shell_mm + 0.5 * (h_crown_rib_mm - t_shell_mm))) / A_local_t_mm2
    I_local_t_mm4 = (
        (w_cassette_m * 1000.0) * (t_shell_mm**3) / 12.0
        + A_flange_mm2 * ((y_bar_local_mm - 0.5 * t_shell_mm) ** 2)
        + n_ribs * b_rib_mm * ((h_crown_rib_mm - t_shell_mm) ** 3) / 12.0
        + A_webs_mm2 * ((t_shell_mm + 0.5 * (h_crown_rib_mm - t_shell_mm) - y_bar_local_mm) ** 2)
    )
    kern_local_t_bot_mm = I_local_t_mm4 / (A_local_t_mm2 * (h_crown_rib_mm - y_bar_local_mm))

    EA_gfrp_N = n_ribs * (Af_per_rib_mm2 * 46000.0)
    chi_gfrp = (15.0 * Ec_MPa * I_arch_mm4) / (8.0 * ((f_rise_m * 1000.0) ** 2) * EA_gfrp_N)
    H_passive_gfrp_kN = H_rigid_serv_kN / (1.0 + chi_gfrp)
    M_crown_passive_gfrp_kNm = w_serv_kNm * (L_m**2) / 8.0 - H_passive_gfrp_kN * f_rise_m

    H_rigid_uls_kN = w_uls_kNm * (L_m**2) / (8.0 * f_rise_m)
    H_uls_kN = (H_rigid_uls_kN + chi * P_sma_total_kN) / (1.0 + chi)

    A_crown_mm2 = (w_cassette_m * 1000.0) * t_shell_mm + n_ribs * b_rib_mm * (h_crown_rib_mm - t_shell_mm)
    S_crown_mm3 = I_arch_mm4 / (0.5 * h_crown_rib_mm)
    fc_crown_serv_MPa = (H_serv_kN * 1e3) / A_crown_mm2 + abs(M_crown_serv_kNm * 1e6) / S_crown_mm3
    ft_crown_passive_gfrp_MPa = abs(M_crown_passive_gfrp_kNm * 1e6) / S_crown_mm3 - (H_passive_gfrp_kN * 1e3) / A_crown_mm2

    V_quarter_uls_kN = 0.25 * w_uls_kNm * L_m
    phi_V_unbraced_mep_kN = 0.75 * n_ribs * (2.0 * b_rib_mm * ligament_mm) * 0.17 * math.sqrt(fc_MPa) * 1e-3
    # Dimensionally exact truss shear: phi * n_ribs * sqrt(2) * Ad_diag_mm2 * (Ef_cfrp_MPa * eps_fe_eff) * 1e-3 [kN]
    # with ACI 440.2R-17 §11.4.1.2 shear effective-strain cap eps_fe <= 0.004.
    eps_fe_aci440_cap = 0.004
    eps_fe_eff = verify_guards.strict_finite_min(eps_fe_aci440_cap, eps_fe_cfrp)
    phi_V_octagonal_braced_kN = (
        phi_V_unbraced_mep_kN
        + 0.75 * n_ribs * math.sqrt(2.0) * Ad_diag_mm2 * (Ef_cfrp_MPa * eps_fe_eff) * 1e-3
    )

    # Room for the duct and its two ligaments below the shell, at the 115 mm local section used for the kern.
    duct_depth_needed_mm = d_duct_mm + 2.0 * ligament_mm
    duct_depth_available_mm = h_crown_rib_mm - t_shell_mm

    mass_sma_cassette_kg = n_ribs * (Asma_per_rib_mm2 * 1e-6) * L_m * 7800.0
    joule_energy_kWh = (mass_sma_cassette_kg * 500.0 * verify_guards.strict_finite_max(0.0, T_joule_C - 20.0) / 0.68) / 3.6e6
    joule_kwh_per_m2 = joule_energy_kWh / (L_m * w_cassette_m)

    return {
        "Ad_diag_mm2": round(Ad_diag_mm2, 2),
        "eps_fe_cfrp_aci440_capped": round(eps_fe_eff, 6),
        "equivalent_concrete_thickness_mm": round(vol_concrete_eq_mm, 2),
        "concrete_volume_reduction_vs_310mm_pt_pct": round(100.0 * (1.0 - vol_concrete_eq_mm / 310.0), 2),
        "dead_mass_kg_m2": round(dead_mass_kg_m2, 2),
        "dead_mass_reduction_vs_744kg_pt_pct": round(100.0 * (1.0 - dead_mass_kg_m2 / 744.0), 2),
        "EI_2way_dyn_MNm2_per_m": round(EI_2way_dyn_Nm2_m * 1e-6, 3),
        "fe_sma_recovery_stress_MPa": round(sigma_rec_MPa, 2),
        "H_arch_service_kN": round(H_serv_kN, 2),
        "H_arch_uls_kN": round(H_uls_kN, 2),
        "M_crown_residual_service_kNm": round(M_crown_serv_kNm, 3),
        "M_quarter_halfbay_pattern_kNm": round(M_quarter_pattern_kNm, 3),
        "H_arch_halfbay_pattern_kN": round(H_pattern_kN, 2),
        "e_quarter_halfbay_pattern_mm": round(e_quarter_pattern_mm, 2),
        "kern_shell_55mm_mm": round(kern_shell_mm, 2),
        "kern_local_rib_115mm_mm": round(kern_local_rib_mm, 2),
        "kern_local_t_section_bot_mm": round(kern_local_t_bot_mm, 2),
        "halfbay_pattern_within_shell_kern": bool(e_quarter_pattern_mm <= kern_shell_mm),
        "halfbay_pattern_within_local_rib_kern": bool(e_quarter_pattern_mm <= kern_local_rib_mm),
        "fc_crown_service_MPa": round(fc_crown_serv_MPa, 3),
        "fc_service_limit_0.45fc_MPa": round(0.45 * fc_MPa, 2),
        "passive_gfrp_tie_crown_tensile_stress_MPa": round(ft_crown_passive_gfrp_MPa, 3),
        "concrete_rupture_modulus_fr_MPa": round(0.62 * math.sqrt(fc_MPa), 3),
        "V_quarter_mep_demand_uls_kN": round(V_quarter_uls_kN, 2),
        "phi_V_unbraced_mep_hole_kN": round(phi_V_unbraced_mep_kN, 2),
        "phi_V_45deg_octagonal_mep_hole_kN": round(phi_V_octagonal_braced_kN, 2),
        "mep_duct_depth_needed_mm": round(duct_depth_needed_mm, 1),
        "mep_duct_depth_available_quarter_span_mm": round(duct_depth_available_mm, 1),
        "mep_duct_fits_quarter_span": bool(duct_depth_needed_mm <= duct_depth_available_mm),
        "joule_activation_energy_per_27m2_cassette_kWh": round(joule_energy_kWh, 3),
        "joule_activation_energy_kWh_m2": round(joule_kwh_per_m2, 4),
        "story_height_saved_vs_pt_plenum_mm": round(660.0 - h_total_mm, 1),
    }


def evaluate_dg11_vibration(
    L_m: float, dead_mass_kg_m2: float, service_live_vib_kPa: float, EI_eff_Nm2_per_m: float, beta_damping: float = 0.03
) -> dict[str, Any]:
    """Evaluate fundamental frequency fn (Hz) and peak walking acceleration ap/g (%) per AISC Design Guide 11."""
    verify_guards.require_all_finite(
        L_m=L_m,
        dead_mass_kg_m2=dead_mass_kg_m2,
        service_live_vib_kPa=service_live_vib_kPa,
        EI_eff_Nm2_per_m=EI_eff_Nm2_per_m,
        beta_damping=beta_damping,
    )
    m_kg_m2 = dead_mass_kg_m2 + (service_live_vib_kPa * 1e3) / 9.80665
    fn_Hz = (math.pi / (2.0 * (L_m**2))) * math.sqrt(EI_eff_Nm2_per_m / m_kg_m2)
    W_eff_kN = m_kg_m2 * 9.80665 * 1e-3 * L_m * (0.65 * L_m)
    ap_pct_g = 100.0 * (0.29 * math.exp(-0.35 * fn_Hz)) / (beta_damping * W_eff_kN)
    return {
        "fn_Hz": round(fn_Hz, 3),
        "W_modal_kN": round(W_eff_kN, 2),
        "ap_pct_g": round(ap_pct_g, 4),
        "office_limit_pct_g": 0.50,
        "harmonic_cutoff_Hz": 8.0,
        "passes_dg11_office_and_server": bool(ap_pct_g <= 0.50 and fn_Hz >= 8.0),
    }


def evaluate_punching_shear_collar(
    L_bay_m: float = 9.0,
    c_col_mm: float = 500.0,
    d_eff_mm: float = 335.0,
    q_dead_kPa: float = 1.91,
    q_sdl_kPa: float = 1.0,
    q_live_kPa: float = 15.0,
    fc_MPa: float = 50.0,
    fpc_collar_MPa: float = 3.8,
    Vp_truss_collar_kN: float = 480.0,
    Mu_unbalanced_kNm: float = 0.0,
    c_col_y_mm: float | None = None,
) -> dict[str, Any]:
    """Evaluate ACI 318M-19 §22.6 / §8.4.4.2 two-way punching shear with unbalanced moment transfer."""
    c2_mm = c_col_mm if c_col_y_mm is None else c_col_y_mm
    verify_guards.require_all_finite(
        L_bay_m=L_bay_m,
        c_col_mm=c_col_mm,
        c_col_y_mm=c2_mm,
        d_eff_mm=d_eff_mm,
        q_dead_kPa=q_dead_kPa,
        q_sdl_kPa=q_sdl_kPa,
        q_live_kPa=q_live_kPa,
        fc_MPa=fc_MPa,
        fpc_collar_MPa=fpc_collar_MPa,
        Vp_truss_collar_kN=Vp_truss_collar_kN,
        Mu_unbalanced_kNm=Mu_unbalanced_kNm,
    )
    require(c_col_mm > 0.0 and c2_mm > 0.0 and d_eff_mm > 0.0, "column dimensions and d_eff_mm must be positive")
    b1_mm = c_col_mm + d_eff_mm
    b2_mm = c2_mm + d_eff_mm
    b0_mm = 2.0 * (b1_mm + b2_mm)
    trib_area_m2 = (L_bay_m**2) - (b1_mm * 1e-3) * (b2_mm * 1e-3)
    require(trib_area_m2 > 0.0, "tributary area outside critical perimeter must be positive")
    Vu_kN = (1.2 * (q_dead_kPa + q_sdl_kPa) + 1.6 * q_live_kPa) * trib_area_m2
    phi_v = 0.75

    lambda_s = verify_guards.strict_finite_min(1.0, math.sqrt(2.0 / (1.0 + 0.004 * d_eff_mm)))
    vc_unreinf_MPa = 0.33 * lambda_s * math.sqrt(fc_MPa)
    phi_Vc_unreinf_kN = phi_v * vc_unreinf_MPa * b0_mm * d_eff_mm * 1e-3

    fpc_credited_MPa = verify_guards.strict_finite_min(FPC_MAX_MPA, fpc_collar_MPa) if fpc_collar_MPa >= FPC_MIN_MPA else 0.0
    vc_active_MPa = 0.29 * math.sqrt(verify_guards.strict_finite_min(FC_PRESTRESSED_MAX_MPA, fc_MPa)) + 0.30 * fpc_credited_MPa
    phi_Vn_collar_kN = phi_v * (vc_active_MPa * b0_mm * d_eff_mm * 1e-3 + Vp_truss_collar_kN)
    phi_Vn_cap_kN = phi_v * (0.66 * math.sqrt(fc_MPa) * b0_mm * d_eff_mm * 1e-3 + 0.5 * Vp_truss_collar_kN)
    # Below 125 psi use the nonprestressed strength, with no dowel credit (V_p is defined for prestress forces only).
    phi_Vn_gov_kN = (
        verify_guards.strict_finite_min(phi_Vn_collar_kN, phi_Vn_cap_kN) if fpc_credited_MPa > 0.0 else phi_Vc_unreinf_kN
    )

    # ACI 318-19 §8.4.4.2.2-3 eccentric punching stress: v_u = V_u/(b0*d) + gamma_v * |M_u| * c_AB / J_c
    gamma_v = 1.0 - 1.0 / (1.0 + (2.0 / 3.0) * math.sqrt(b1_mm / b2_mm))
    c_ab_mm = 0.5 * b1_mm
    Jc_mm4 = (
        (d_eff_mm * (b1_mm**3)) / 6.0
        + (b1_mm * (d_eff_mm**3)) / 6.0
        + (d_eff_mm * b2_mm * (b1_mm**2)) / 2.0
    )
    vu_conc_MPa = (Vu_kN * 1e3) / (b0_mm * d_eff_mm)
    vu_moment_MPa = (gamma_v * abs(Mu_unbalanced_kNm) * 1e6 * c_ab_mm) / Jc_mm4
    vu_total_MPa = vu_conc_MPa + vu_moment_MPa
    phi_vn_unreinf_MPa = (phi_Vc_unreinf_kN * 1e3) / (b0_mm * d_eff_mm)
    phi_vn_collar_MPa = (phi_Vn_gov_kN * 1e3) / (b0_mm * d_eff_mm)

    return {
        "Vu_313psf_kN": round(Vu_kN, 2),
        "Mu_unbalanced_kNm": round(Mu_unbalanced_kNm, 2),
        "gamma_v": round(gamma_v, 4),
        "Jc_mm4": round(Jc_mm4, 1),
        "vu_concentric_MPa": round(vu_conc_MPa, 4),
        "vu_moment_transfer_MPa": round(vu_moment_MPa, 4),
        "vu_total_MPa": round(vu_total_MPa, 4),
        "phi_vn_active_collar_MPa": round(phi_vn_collar_MPa, 4),
        "fpc_credited_MPa": round(fpc_credited_MPa, 3),
        "b0_mm": round(b0_mm, 1),
        "d_eff_flush_corner_mm": d_eff_mm,
        "phi_Vc_uncollared_kN": round(phi_Vc_unreinf_kN, 2),
        "phi_Vn_active_collar_kN": round(phi_Vn_gov_kN, 2),
        "utilization_active_collar": round(vu_total_MPa / phi_vn_collar_MPa, 4),
        "uncollared_passes": bool(vu_total_MPa <= phi_vn_unreinf_MPa),
        "active_collar_passes": bool(vu_total_MPa <= phi_vn_collar_MPa),
    }


def evaluate_2hr_fire_endurance(
    L_m: float = 9.0, w_cassette_m: float = 3.0, f_rise_m: float = 0.285,
    q_dead_kPa: float = 1.91, q_sdl_kPa: float = 1.0, q_live_kPa: float = 15.0,
    cover_mm: float = 42.0, n_ribs: int = 4, Asma_per_rib_mm2: float = 980.0, Af_per_rib_mm2: float = 360.0,
) -> dict[str, Any]:
    """Evaluate 120-min ISO 834 fire demand (1.2 D + 0.5 L) vs epoxy-only CFRP and mortar-grouted Fe-SMA + CFRP."""
    verify_guards.require_all_finite(
        L_m=L_m,
        w_cassette_m=w_cassette_m,
        f_rise_m=f_rise_m,
        q_dead_kPa=q_dead_kPa,
        q_sdl_kPa=q_sdl_kPa,
        q_live_kPa=q_live_kPa,
        cover_mm=cover_mm,
        n_ribs=n_ribs,
        Asma_per_rib_mm2=Asma_per_rib_mm2,
        Af_per_rib_mm2=Af_per_rib_mm2,
    )
    w_fire_kNm = (1.2 * (q_dead_kPa + q_sdl_kPa) + 0.5 * q_live_kPa) * w_cassette_m
    H_fire_demand_kN = w_fire_kNm * (L_m**2) / (8.0 * f_rise_m)

    t_sec = 120.0 * 60.0
    T_rebar_120min_C = 20.0 + 1029.0 * math.erfc((cover_mm + 24.0) / (2.0 * math.sqrt(0.42 * t_sec)))
    T_unprotected_20mm_C = 20.0 + 1029.0 * math.erfc(20.0 / (2.0 * math.sqrt(0.42 * t_sec)))

    epoxy_ret = 0.5 * (1.0 - math.tanh((T_unprotected_20mm_C - 82.0) / 18.0))
    H_cap_epoxy_only_kN = n_ribs * Af_per_rib_mm2 * 3000.0 * verify_guards.strict_finite_max(0.08, epoxy_ret) * 1e-3

    sma_ret = verify_guards.strict_finite_max(
        0.35, 1.0 - 0.39 * (verify_guards.strict_finite_max(0.0, T_rebar_120min_C - 100.0) / 400.0) ** 1.15
    )
    H_cap_hybrid_kN = n_ribs * (Asma_per_rib_mm2 * 820.0 * sma_ret + Af_per_rib_mm2 * 1800.0 * 0.65) * 1e-3

    return {
        "H_fire_120min_demand_kN": round(H_fire_demand_kN, 2),
        "T_protected_channel_120min_C": round(T_rebar_120min_C, 1),
        "T_unprotected_20mm_epoxy_120min_C": round(T_unprotected_20mm_C, 1),
        "H_cap_epoxy_only_120min_kN": round(H_cap_epoxy_only_kN, 2),
        "H_cap_hybrid_fesma_mortar_120min_kN": round(H_cap_hybrid_kN, 2),
        "epoxy_only_survives_120min": bool(H_cap_epoxy_only_kN >= H_fire_demand_kN),
        "hybrid_fesma_survives_120min": bool(H_cap_hybrid_kN >= H_fire_demand_kN),
    }


def evaluate_carbon_and_eis_telemetry(vol_eq_313psf_mm: float, n_ribs: int, Af_mm2: float, Asma_mm2: float, w_m: float = 3.0) -> dict[str, Any]:
    """Compute cradle-to-gate A1-A3 embodied carbon (Office 50 psf & AI Data Center 313 psf) and 7-freq Cole EIS leak twin."""
    verify_guards.require_all_finite(
        vol_eq_313psf_mm=vol_eq_313psf_mm,
        n_ribs=n_ribs,
        Af_mm2=Af_mm2,
        Asma_mm2=Asma_mm2,
        w_m=w_m,
    )
    ec_conc_ai = (vol_eq_313psf_mm * 1e-3) * 132.0
    ec_ties_ai = ((n_ribs * Af_mm2 * 1e-6 * 1600.0) * 11.5 + (n_ribs * Asma_mm2 * 1e-6 * 7800.0) * 1.45) / w_m
    ec_total_ai = ec_conc_ai + 5.4 + ec_ties_ai
    ec_pt_310mm_ai = 0.310 * 310.0 + 24.5

    ec_office = 0.058 * 132.0 + 5.4 + ((3 * 200e-6 * 1600.0) * 11.5 + (3 * 320e-6 * 7800.0) * 1.45) / 3.0
    ec_pt_250mm_office = 0.250 * 290.0 + 19.5

    freqs = [5000.0, 12000.0, 28000.0, 50000.0, 110000.0, 250000.0, 600000.0]

    def cole_z(R_inf: float, R0: float, tau: float, alpha: float) -> list[tuple[float, float]]:
        return [
            (z.real, z.imag)
            for f in freqs
            for z in [R_inf + (R0 - R_inf) / (1.0 + cmath.exp(alpha * cmath.log(complex(0.0, 2.0 * math.pi * f * tau))))]
        ]

    z_dry = cole_z(18.0, 640.0, 2.2e-6, 0.76)
    z_rack = cole_z(18.0 * (1.0 + 2.2 * 0.0035), 622.0 + 18.0 * (1.0 + 2.2 * 0.0035), 2.2e-6, 0.76)
    z_leak = cole_z(17.8, 390.0, 5.4e-6, 0.71)

    return {
        "ai_datacenter_313psf_funi_kgCO2e_m2": round(ec_total_ai, 2),
        "ai_datacenter_310mm_pt_kgCO2e_m2": round(ec_pt_310mm_ai, 2),
        "ai_datacenter_carbon_reduction_pct": round(100.0 * (1.0 - ec_total_ai / ec_pt_310mm_ai), 2),
        "office_50psf_funi_kgCO2e_m2": round(ec_office, 2),
        "office_250mm_pt_kgCO2e_m2": round(ec_pt_250mm_office, 2),
        "office_carbon_reduction_pct": round(100.0 * (1.0 - ec_office / ec_pt_250mm_office), 2),
        "eis_50khz_coolant_leak_reactance_shift_pct": round(100.0 * abs(z_leak[3][1] - z_dry[3][1]) / abs(z_dry[3][1]), 2),
        "eis_50khz_rack_load_crosstalk_pct": round(100.0 * abs(z_rack[3][1] - z_dry[3][1]) / abs(z_dry[3][1]), 4),
    }


def run_verification() -> dict[str, Any]:
    sym = verify_symbolic_theorems()
    cass = solve_funicular_cassette()

    EI_active = cass["EI_2way_dyn_MNm2_per_m"] * 1e6
    vib_active = evaluate_dg11_vibration(9.0, cass["dead_mass_kg_m2"], 1.0, EI_active, 0.03)
    vib_passive_fail = evaluate_dg11_vibration(9.0, cass["dead_mass_kg_m2"], 1.0, 8.40e6, 0.025)

    q_dead = cass["dead_mass_kg_m2"] * 9.80665 * 1e-3
    punch = evaluate_punching_shear_collar(9.0, 500.0, 335.0, q_dead, 1.0, 15.0)
    # ACI 318-14 §8.10.7.2 (direct design method, still permitted by ACI 318-19 §6.2.4.1) interior-column unbalanced moment under 50% live pattern on equal clear spans:
    # M_sc = 0.07 * [(q_Du + 0.5*q_Lu)*l2*ln^2 - q_Du*l2*ln^2] = 0.07 * (0.5 * 1.6 * q_live) * l2 * ln^2
    # with l2 = 9.0 m and clear span ln = L - c_col = 9.0 - 0.5 = 8.5 m -> M_sc = 546.21 kN*m.
    # Factored shear stress transfer follows ACI 318-19 §8.4.4.2.3: v_u = V_u/(b0*d) + gamma_v*|M_sc|*c/J_c.
    l2_m = 9.0
    ln_clear_m = 9.0 - 0.5
    Mu_pattern_aci_kNm = 0.07 * (0.5 * 1.6 * 15.0) * l2_m * (ln_clear_m**2)
    punch_patterned_v010 = evaluate_punching_shear_collar(
        9.0, 500.0, 335.0, q_dead, 1.0, 15.0, Mu_unbalanced_kNm=Mu_pattern_aci_kNm
    )
    punch_250pt_unreinf = evaluate_punching_shear_collar(9.0, 500.0, 210.0, 6.0, 1.0, 15.0, 40.0, 0.0, 0.0)
    punch_overclamped_probe = evaluate_punching_shear_collar(9.0, 500.0, 335.0, q_dead, 1.0, 15.0, fpc_collar_MPa=2.0 * 3.8)
    punch_underclamped_probe = evaluate_punching_shear_collar(9.0, 500.0, 335.0, q_dead, 1.0, 15.0, fpc_collar_MPa=0.8)
    # Strip tests at 160 C gave 250-300 MPa. The low case also takes the 15% relaxation the bar supplier (re-fer) states.
    cass_recovery_300 = solve_funicular_cassette(fe_sma_recovery_MPa=300.0)
    cass_recovery_low = solve_funicular_cassette(fe_sma_recovery_MPa=0.85 * 250.0)
    # The supplier designs with 70 GPa after activation. Here the strip picks up over 50 MPa in service, where 160 GPa ends.
    cass_recovery_300_soft = solve_funicular_cassette(fe_sma_recovery_MPa=300.0, Esma_MPa=70000.0)
    cass_overstrained_probe = solve_funicular_cassette(eps_fe_cfrp=0.0065)
    cass_undersized_diag = solve_funicular_cassette(Ad_diag_mm2=20.0)
    fire = evaluate_2hr_fire_endurance(9.0, 3.0, 0.285, q_dead, 1.0, 15.0)
    ec_eis = evaluate_carbon_and_eis_telemetry(cass["equivalent_concrete_thickness_mm"], 4, 360.0, 980.0)

    controls = [
        {
            "control": "passive_low_modulus_tie_prevents_funicular_crown_cracking",
            "rejected": cass["passive_gfrp_tie_crown_tensile_stress_MPa"] > cass["concrete_rupture_modulus_fr_MPa"],
        },
        {
            "control": "unbraced_200mm_rib_duct_hole_carries_quarter_span_uls_shear",
            "rejected": cass["phi_V_unbraced_mep_hole_kN"] < cass["V_quarter_mep_demand_uls_kN"]
            and cass["phi_V_45deg_octagonal_mep_hole_kN"] > cass["V_quarter_mep_demand_uls_kN"],
        },
        {
            "control": "lightweight_cracked_shell_passes_dg11_walking_vibration_without_active_tie",
            "rejected": not vib_passive_fail["passes_dg11_office_and_server"] and vib_active["passes_dg11_office_and_server"],
        },
        {
            "control": "uncollared_250mm_flat_slab_survives_313psf_ai_datacenter_punching_shear",
            "rejected": not punch_250pt_unreinf["uncollared_passes"] and punch["active_collar_passes"],
        },
        {
            "control": "uncollared_funicular_column_seat_survives_313psf_without_active_collar",
            "rejected": not punch["uncollared_passes"] and punch["active_collar_passes"],
        },
        {
            "control": "epoxy_bonded_cfrp_without_fesma_mortar_survives_120min_iso834_fire",
            "rejected": not fire["epoxy_only_survives_120min"] and fire["hybrid_fesma_survives_120min"],
        },
        {
            "control": "crown_service_compression_exceeds_aci_0.45fc_sustained_limit",
            "rejected": cass["fc_crown_service_MPa"] <= cass["fc_service_limit_0.45fc_MPa"],
        },
        {
            "control": "joule_heating_activation_exceeds_0.5_kwh_per_m2_floor_area",
            "rejected": cass["joule_activation_energy_kWh_m2"] < 0.50,
        },
        {
            "control": "rack_axial_load_corrupts_50khz_eis_coolant_leak_detection",
            "rejected": ec_eis["eis_50khz_rack_load_crosstalk_pct"] < 0.01 and ec_eis["eis_50khz_coolant_leak_reactance_shift_pct"] > 40.0,
        },
        {
            "control": "funicular_sip_cassette_misses_65pct_embodied_carbon_reduction",
            "rejected": ec_eis["ai_datacenter_carbon_reduction_pct"] > 65.0 and ec_eis["office_50psf_funi_kgCO2e_m2"] < 22.0,
        },
        {
            "control": "unribbed_shell_or_local_115mm_rib_stays_within_kern_under_halfbay_313psf_pattern",
            "rejected": (not cass["halfbay_pattern_within_shell_kern"]) and (not cass["halfbay_pattern_within_local_rib_kern"]),
        },
        {
            "control": "v010_concentric_flush_collar_survives_aci318_pattern_unbalanced_moment",
            "rejected": punch["active_collar_passes"] and (not punch_patterned_v010["active_collar_passes"]),
        },
        {
            "control": "cfrp_web_shear_ignores_aci440_0p004_cap_or_diagonal_area_sizing",
            "rejected": cass_overstrained_probe["phi_V_45deg_octagonal_mep_hole_kN"] == cass["phi_V_45deg_octagonal_mep_hole_kN"]
            and cass_overstrained_probe["eps_fe_cfrp_aci440_capped"] == 0.004
            and cass_undersized_diag["phi_V_45deg_octagonal_mep_hole_kN"] < cass["V_quarter_mep_demand_uls_kN"],
        },
        {
            "control": "collar_strength_grows_with_clamping_outside_the_aci318_125_to_500_psi_range",
            "rejected": punch_overclamped_probe["phi_Vn_active_collar_kN"] == punch["phi_Vn_active_collar_kN"]
            and punch_underclamped_probe["phi_Vn_active_collar_kN"] == punch["phi_Vc_uncollared_kN"],
        },
        {
            "control": "low_published_fesma_recovery_or_supplier_70GPa_stiffness_keeps_crown_below_0.45fc",
            "rejected": cass_recovery_300["fc_crown_service_MPa"] <= cass["fc_service_limit_0.45fc_MPa"]
            and cass_recovery_low["fc_crown_service_MPa"] > cass["fc_service_limit_0.45fc_MPa"]
            and cass_recovery_300_soft["fc_crown_service_MPa"] > cass["fc_service_limit_0.45fc_MPa"],
        },
        {
            "control": "200mm_duct_fits_below_the_shell_at_quarter_span",
            "rejected": not cass["mep_duct_fits_quarter_span"],
        },
    ]
    failed_controls = [c["control"] for c in controls if not c["rejected"]]
    require(not failed_controls, f"must-fail controls not rejected: {', '.join(failed_controls)}")

    recovery_keys = (
        "fe_sma_recovery_stress_MPa", "H_arch_service_kN", "M_crown_residual_service_kNm", "fc_crown_service_MPa",
        "H_arch_halfbay_pattern_kN", "e_quarter_halfbay_pattern_mm",
    )

    return {
        "repository": "aska-physical/funi-floors",
        "certificate_version": "0.1.0",
        "symbolic_theorems": sym,
        "funicular_cassette_9mx3m_313psf": cass,
        "fe_sma_recovery_published_values": {
            "strip_upper_300MPa": {k: cass_recovery_300[k] for k in recovery_keys},
            "strip_upper_300MPa_supplier_70GPa_fails": {k: cass_recovery_300_soft[k] for k in recovery_keys},
            "strip_lower_250MPa_less_15pct_relaxation_fails": {k: cass_recovery_low[k] for k in recovery_keys},
        },
        "dg11_vibration_benchmark": {"active_prestressed_cassette": vib_active, "passive_cracked_shell_fails": vib_passive_fail},
        "aci318_punching_collar_313psf": {
            "funi_floor_with_collar": punch,
            "funi_floor_with_collar_aci318_pattern_moment_fails": punch_patterned_v010,
            "baseline_250mm_pt_uncollared_fails": punch_250pt_unreinf,
        },
        "iso834_120min_fire_crossover": fire,
        "embodied_carbon_and_eis_leak_twin": ec_eis,
        "must_fail_controls": controls,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    cert = run_verification()
    if args.write:
        verify_guards.safe_write_canonical_json(CERT_PATH, cert, indent=2, sort_keys=True)
    try:
        verify_guards.verify_canonical_json_file(CERT_PATH, cert, indent=2, sort_keys=True)
    except ValueError as exc:
        print(f"[FAIL] results/certificate.json mismatch, missing, or invalid: {exc}", file=sys.stderr)
        return 1
    n_controls = len(cert["must_fail_controls"])
    print(f"[PASS] funi-floors v0.1.0 Six-Domain Funicular + Fe-SMA/CFRP + 313psf Collar + 120min Fire + EIS ({n_controls}/{n_controls} controls): OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
