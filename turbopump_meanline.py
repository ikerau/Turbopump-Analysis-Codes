"""
turbopump_meanline.py
=====================
Excel-driven on-design meanline analysis for an open-cycle rocket turbopump.

Workflow:
  1. Open Turbo_Meanline.xlsx and edit parameters in the "Inputs" sheet.
  2. Run this script:  python turbopump_meanline.py
  3. Results are written to three sheets: System, Pump Results, Turbine Results.

Do not modify the dependent library modules:
  BARSKE_NEW.py, forward_design.py, moc_blade.py, off_design.py, units.py
"""

import os
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import cantera as ct
import CoolProp.CoolProp as CP
import openpyxl
from openpyxl.styles import Font
import matplotlib
matplotlib.use('Agg')   # non-interactive backend — no GUI needed
import matplotlib.pyplot as plt

from units import Q_, ureg
from BARSKE_NEW import barske_pump, Ns_to_N
from forward_design import design_point_kinematics_impulse, forward_design_impulse
from moc_blade import blade as _moc_blade_fn
from off_design import thermo_update_quantities, isentropic_p_P0

# =============================================================================
# Physical constants and model parameters (not user-configurable)
# =============================================================================
G0_SI        = 9.81            # m/s^2
P_AMB_PA     = 101325.0        # Pa
RHO_DISK     = 7800.0          # kg/m^3  — 15-5 PH H900
NU_DISK      = 0.28            # Poisson's ratio

SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))

LOX_CP_NAME  = 'Oxygen'

MR_GG_LOW    = 0.01   # thermodynamic search bounds — not design choices
MR_GG_HIGH   = 2.00

def _ethanol_water_heos(mass_frac_ethanol):
    M_eth, M_h2o = 46.07, 18.02
    n_eth = mass_frac_ethanol / M_eth
    n_h2o = (1.0 - mass_frac_ethanol) / M_h2o
    n_tot  = n_eth + n_h2o
    x_eth  = n_eth / n_tot
    return f'HEOS::Ethanol[{x_eth:.4f}]&Water[{1-x_eth:.4f}]'

def _find_cantera_yaml(filename):
    """Locate a Cantera yaml: script directory first, then Cantera data dirs."""
    local = os.path.join(SCRIPT_DIR, filename)
    if os.path.exists(local):
        return local
    for d in ct.get_data_directories():
        candidate = os.path.join(d, filename)
        if os.path.exists(candidate):
            return candidate
    raise FileNotFoundError(
        f"{filename} not found locally or in Cantera data directories.\n"
        f"Download it from the Cantera GitHub repo and place it in:\n"
        f"  {SCRIPT_DIR}"
    )

def resolve_fuel(fuel_name, ethanol_mass_frac=0.98):
    """
    Return (cantera_mech_path, cantera_fuel_type_str, coolprop_name) for the
    given fuel.  All paths are absolute so Cantera finds them regardless of
    the working directory.

    Supported fuel_name values:
      'ethanol', 'ethanol_water', 'etoh'  — ethanol/water mixture
      'dodecane', 'ndodecane', 'n-dodecane', 'rp1', 'rp-1'  — n-dodecane (RP-1 surrogate)
    """
    name = str(fuel_name).strip().lower()

    if name in ('ethanol', 'ethanol_water', 'etoh'):
        mf = float(ethanol_mass_frac)
        return (
            _find_cantera_yaml('ethanol_marinov.yaml'),
            f"C2H5OH:{mf:.4f} H2O:{1.0 - mf:.4f}",
            _ethanol_water_heos(mf),
        )

    if name in ('dodecane', 'ndodecane', 'n-dodecane', 'rp1', 'rp-1'):
        return (
            _find_cantera_yaml('nDodecane_Reitz.yaml'),
            'c12h26:1.0',
            'n-Dodecane',
        )

    raise ValueError(
        f"Unknown fuel_type {fuel_name!r}. "
        f"Supported: 'ethanol', 'dodecane'."
    )


class _GasNoTransport:
    """
    Thin wrapper around a Cantera Solution for mechanisms that lack transport
    data (e.g. nDodecane_Reitz).  forward_design.py calls gas.viscosity; this
    wrapper returns a physically reasonable dummy value so the code path
    completes without error.  mu is stored in inlet_gas but never used in the
    impulse turbine calculations — only gamma, R, Cp matter.
    """
    _DUMMY_MU = 3.0e-5   # ~hot combustion gas at 900 K, Pa·s

    def __init__(self, gas):
        object.__setattr__(self, '_gas', gas)

    @property
    def viscosity(self):
        return self._DUMMY_MU

    def __getattr__(self, name):
        return getattr(object.__getattribute__(self, '_gas'), name)

    def __setattr__(self, name, value):
        setattr(object.__getattribute__(self, '_gas'), name, value)


# =============================================================================
# Excel I/O helpers
# =============================================================================

def read_inputs(wb):
    """
    Read "Inputs" sheet. Column A = param name, Column B = value.
    Rows with blank A or A starting with '#' are skipped.
    Returns a flat {str: value} dict (raw, no unit conversion yet).
    """
    ws = wb["Inputs"]
    inp = {}
    for row in ws.iter_rows(min_row=2, values_only=True):
        name = row[0]
        val  = row[1] if len(row) > 1 else None
        if name is None or str(name).strip().startswith('#'):
            continue
        name = str(name).strip()
        if val is None:
            continue
        inp[name] = val

    # Boolean casts
    for bool_key in ('choked_gg', 'sweep_f_gg'):
        raw = inp.get(bool_key, 0)
        if isinstance(raw, str):
            inp[bool_key] = raw.strip().lower() in ('1', 'true', 'yes')
        else:
            inp[bool_key] = bool(int(raw))

    return inp


def _clear_or_create(wb, sheet_name):
    if sheet_name in wb.sheetnames:
        del wb[sheet_name]
    return wb.create_sheet(sheet_name)


def _mag(q, unit_str):
    """Strip pint units, returning a plain float in the requested unit."""
    if hasattr(q, 'to'):
        return float(q.to(unit_str).magnitude)
    return float(q)


def _write_rows(ws, rows, bold_first=True):
    """Write (name, *values) rows to a sheet. First row gets bold font."""
    bold = Font(bold=True)
    for r_idx, row in enumerate(rows, start=1):
        for c_idx, val in enumerate(row, start=1):
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            if r_idx == 1 and bold_first:
                cell.font = bold


def write_outputs(wb, system, pump_lox, pump_fuel, turbine):
    """
    Write results to three sheets: System, Pump Results, Turbine Results.
    All values are plain Python floats — no formulas.
    """
    # ── System sheet ─────────────────────────────────────────────────────────
    ws_sys = _clear_or_create(wb, "System")
    sweep = system.get('sweep_info', {})
    sweep_rows = []
    if sweep.get('mode') == 'sweep':
        sweep_rows = [
            ("# f_gg SWEEP RESULT",),
            ("sweep_mode",         "enabled",                         "-"),
            ("f_gg_first_feasible", sweep['f_gg_found'],              "-"),
            ("alpha2_best_deg",     sweep.get('alpha2_found', ''),    "deg"),
            ("binding_constraint",  sweep['binding_below'],           "-"),
            ("n_f_gg_evaluated",    sweep['n_evaluated'],             "-"),
        ]

    sys_rows = [
        ("Parameter", "Value", "Units"),
        *sweep_rows,
        ("# ENGINE",),
        ("mdot_total",       system['mdot_total'],       "kg/s"),
        ("mdot_main",        system['mdot_main'],         "kg/s"),
        ("mdot_gg",          system['mdot_gg'],           "kg/s"),
        ("mdot_ox_gg",       system['mdot_ox_gg'],        "kg/s"),
        ("mdot_fuel_gg",     system['mdot_fuel_gg'],      "kg/s"),
        ("f_gg",             system['f_gg'],              "-"),
        ("Pt0",              system['Pt0_MPa'],           "MPa"),
        ("P_d_LOX",          system['P_d_LOX_MPa'],       "MPa"),
        ("P_d_fuel",         system['P_d_fuel_MPa'],      "MPa"),
        ("# GAS GENERATOR",),
        ("MR_gg",            system['MR_gg'],             "-"),
        ("Tt_gg",            system['Tt_gg'],             "K"),
        ("gamma_gg",         system['gamma_gg'],          "-"),
        ("R_gg",             system['R_gg'],              "J/(kg·K)"),
    ]
    for i, (name, x) in enumerate(system['top5']):
        sys_rows.append((f"top_species_{i+1}", f"{name}: {x:.4f}", "mole frac"))
    sys_rows += [
        ("# SHAFT",),
        ("RPM",              system['RPM'],               "rpm"),
        ("omega",            system['omega'],             "rad/s"),
        ("P_shaft_total",    system['P_shaft_total_kW'],  "kW"),
        ("P_shaft_LOX",      system['P_shaft_LOX_kW'],    "kW"),
        ("P_shaft_fuel",     system['P_shaft_fuel_kW'],   "kW"),
        ("# TURBINE PERFORMANCE",),
        ("PR_turbine",       system['PR_turbine'],        "-"),
        ("PR_max",           system['PR_max'],            "-"),
        ("eta_tt",           system['eta_tt_pct'],        "%"),
        ("eta_partial",      system['eta_partial_pct'],   "%"),
        ("dH_actual",        system['dH_actual_kJkg'],    "kJ/kg"),
        ("W_shaft_turbine",  system['W_shaft_turbine_kW'],"kW"),
    ]
    _write_rows(ws_sys, sys_rows)

    # ── Pump Results sheet ────────────────────────────────────────────────────
    ws_pump = _clear_or_create(wb, "Pump Results")
    def pump_row(label, lox_key, fuel_key, unit, lox_d=pump_lox, fuel_d=pump_fuel):
        return (label, lox_d.get(lox_key, ""), fuel_d.get(fuel_key, ""), unit)

    pump_rows = [
        ("Parameter", "LOX", "Fuel", "Units"),
        ("# OPERATING POINT",),
        pump_row("mdot",       "mdot",        "mdot",        "kg/s"),
        pump_row("Q",          "Q_Lmin",      "Q_Lmin",      "L/min"),
        pump_row("H",          "H_m",         "H_m",         "m"),
        pump_row("rho",        "rho",         "rho",         "kg/m^3"),
        ("# IMPELLER GEOMETRY",),
        pump_row("D2",         "D2_mm",       "D2_mm",       "mm"),
        pump_row("D1",         "D1_mm",       "D1_mm",       "mm"),
        pump_row("D1/D2",      "D1_D2",       "D1_D2",       "-"),
        pump_row("b1",         "b1_mm",       "b1_mm",       "mm"),
        pump_row("b2",         "b2_mm",       "b2_mm",       "mm"),
        pump_row("beta1_deg",  "beta1_deg",   "beta1_deg",   "deg"),
        pump_row("beta2_deg",  "beta2_deg",   "beta2_deg",   "deg"),
        ("# VELOCITY TRIANGLES",),
        pump_row("U1",         "U1_ms",       "U1_ms",       "m/s"),
        pump_row("U2",         "U2_ms",       "U2_ms",       "m/s"),
        pump_row("Cm1",        "Cm1_ms",      "Cm1_ms",      "m/s"),
        pump_row("Cm2",        "Cm2_ms",      "Cm2_ms",      "m/s"),
        pump_row("W1",         "W1_ms",       "W1_ms",       "m/s"),
        pump_row("W2",         "W2_ms",       "W2_ms",       "m/s"),
        pump_row("C_theta2",   "Cth2_ms",     "Cth2_ms",     "m/s"),
        ("# LARJOLA COEFFICIENTS",),
        pump_row("k1",         "k1",          "k1",          "-"),
        pump_row("k2",         "k2",          "k2",          "-"),
        pump_row("phi_throat", "phi_throat",  "phi_throat",  "-"),
        ("# HEAD BUDGET",),
        pump_row("H_vortex",    "H_vortex_m",  "H_vortex_m",  "m"),
        pump_row("H_throat",    "H_throat_m",  "H_throat_m",  "m"),
        pump_row("h_incidence", "h_inc_m",     "h_inc_m",     "m"),
        pump_row("h_friction",  "h_fric_m",    "h_fric_m",    "m"),
        pump_row("h_leakage",   "h_lk_m",      "h_lk_m",      "m"),
        ("# POWER",),
        pump_row("P_hydraulic", "P_hyd_kW",    "P_hyd_kW",    "kW"),
        pump_row("P_disk",      "P_disk_kW",   "P_disk_kW",   "kW"),
        pump_row("P_shaft",     "P_shaft_kW",  "P_shaft_kW",  "kW"),
        ("# EFFICIENCY",),
        pump_row("eta_h",       "eta_h_pct",   "eta_h_pct",   "%"),
        pump_row("eta_m",       "eta_m_pct",   "eta_m_pct",   "%"),
        pump_row("eta_v",       "eta_v_pct",   "eta_v_pct",   "%"),
        pump_row("eta_tt",      "eta_tt_pct",  "eta_tt_pct",  "%"),
    ]
    _write_rows(ws_pump, pump_rows)

    # ── Turbine Results sheet ─────────────────────────────────────────────────
    ws_turb = _clear_or_create(wb, "Turbine Results")
    turb_rows = [
        ("Parameter", "Value", "Units"),
        ("# KINEMATICS",),
        ("alpha2 (nozzle exit angle)", turbine['alpha2_deg'], "deg"),
        ("C2 (nozzle exit abs)",  turbine['C2_ms'],       "m/s"),
        ("U (blade speed)",       turbine['U_ms'],        "m/s"),
        ("W2 (rotor inlet rel)",  turbine['W2_ms'],       "m/s"),
        ("W3 (rotor exit rel)",   turbine['W3_ms'],       "m/s"),
        ("beta2",                 turbine['beta2_deg'],   "deg"),
        ("beta3",                 turbine['beta3_deg'],   "deg"),
        ("# PERFORMANCE",),
        ("eta_tt",                turbine['eta_tt_pct'],    "%"),
        ("eta_partial",           turbine['eta_partial_pct'],"%"),
        ("W_shaft",               turbine['W_shaft_kW'],  "kW"),
        ("dH_actual",             turbine['dH_actual_Jkg'],"J/kg"),
        ("PR (total-total)",      turbine['PR'],          "-"),
        ("# GEOMETRY",),
        ("N_rotor_blades",        turbine['N_rotor'],     "-"),
        ("N_nozzle_passages",     turbine['N_nozzle'],    "-"),
        ("chord_ax_rotor",        turbine['chord_ax_mm'], "mm"),
        ("pitch_rotor",           turbine['pitch_mm'],    "mm"),
        ("blade_height",          turbine['blade_height_mm'],"mm"),
        ("R_mean",                turbine['R_mean_mm'],   "mm"),
        ("R_inner_outlet",        turbine['R_inner_mm'],  "mm"),
        ("R_outer_outlet",        turbine['R_outer_mm'],  "mm"),
        ("admission_epsilon",     turbine['epsilon'],     "-"),
        ("# DISK STRESS",),
        ("vm_max_disk",           turbine['vm_max_MPa'],  "MPa"),
        ("MS_yield_disk",         turbine['MS_disk_y'],   "-"),
        ("MS_ult_disk",           turbine['MS_disk_u'],   "-"),
        ("ecf_disk",              turbine['ecf_disk'],    "-"),
        ("# BLADE STRESS",),
        ("sigma_total_blade",     turbine['sigma_blade_MPa'],"MPa"),
        ("MS_yield_blade",        turbine['MS_blade_y'],  "-"),
        ("MS_ult_blade",          turbine['MS_blade_u'],  "-"),
    ]
    _write_rows(ws_turb, turb_rows)


# =============================================================================
# Thermodynamics
# =============================================================================

def make_gas_objects(T_lox_K, T_fuel_K, P_tank_Pa, cantera_mech, fuel_type):
    """Create and return (gas, ox_tank, fuel_tank) Cantera objects."""
    ox_tank   = ct.Solution('gri30.yaml', transport_model='mixture-averaged')
    ox_tank.TPX = T_lox_K, P_tank_Pa, "O2:1.0"

    fuel_tank = ct.Solution(cantera_mech)
    fuel_tank.TPX = T_fuel_K, P_tank_Pa, fuel_type

    try:
        gas = ct.Solution(cantera_mech, transport_model='mixture-averaged')
    except ct.CanteraError:
        # Mechanism lacks transport data (e.g. nDodecane_Reitz) — wrap with
        # dummy viscosity so forward_design.py's gas.viscosity call succeeds.
        gas = _GasNoTransport(ct.Solution(cantera_mech))
    return gas, ox_tank, fuel_tank


def solve_gg_mr(gas, Pt0_pint, T_target_K, T_lox_K, T_fuel_K, fuel_type):
    """
    Find GG mixture ratio that gives Tt = T_target_K via brentq.
    Returns (MR, Tt_K, gamma, R_J_per_kgK, top5, composition_str).
    """
    def _chamber_state(MR):
        Y_fuel = 1.0 / (1.0 + MR)
        gas.set_mixture_fraction(Y_fuel, fuel_type, "O2:1.0")
        T_init = (MR * T_lox_K + T_fuel_K) / (1.0 + MR)
        gas.TP = T_init, _mag(Pt0_pint, 'Pa')
        gas.equilibrate('HP')
        gamma, R = thermo_update_quantities(Q_(gas.T, 'K'), Pt0_pint, gas)
        return float(gas.T), float(gamma), float(R.to('J/(kg*K)').magnitude)

    def residual(MR):
        Tt, _, _ = _chamber_state(MR)
        return Tt - T_target_K

    res_lo = residual(MR_GG_LOW)
    res_hi = residual(MR_GG_HIGH)
    if res_lo * res_hi > 0:
        raise RuntimeError(
            f"GG MR bracket does not enclose T_target={T_target_K:.1f} K. "
            f"T(MR={MR_GG_LOW}) - T_target = {res_lo:.1f} K, "
            f"T(MR={MR_GG_HIGH}) - T_target = {res_hi:.1f} K."
        )

    MR_gg = brentq(residual, MR_GG_LOW, MR_GG_HIGH, xtol=1e-4)
    Tt_K, gamma, R = _chamber_state(MR_gg)

    # Build composition string for Cantera reuse
    composition_str = ', '.join(
        f"{s}:{x:.6g}"
        for s, x in zip(gas.species_names, gas.X)
        if x > 1e-6
    )

    sp_idx = np.argsort(gas.X)[::-1]
    top5 = [(gas.species_names[i], float(gas.X[i])) for i in sp_idx[:5]]

    return MR_gg, Tt_K, gamma, R, top5, composition_str


def fluid_state(fluid_name, T_K, P_Pa):
    """Return (rho, mu, p_vapor) as pint Quantities via CoolProp."""
    rho   = Q_(CP.PropsSI('D', 'T', T_K, 'P', P_Pa, fluid_name), 'kg/m^3')
    mu    = Q_(CP.PropsSI('V', 'T', T_K, 'P', P_Pa, fluid_name), 'Pa*s')
    p_vap = Q_(CP.PropsSI('P', 'T', T_K, 'Q', 0,    fluid_name), 'Pa')
    return rho, mu, p_vap


# =============================================================================
# Pump design
# =============================================================================

def _head_rise_from_dP(P_d_Pa, P_s_Pa, rho_pint):
    """Incompressible head rise from discharge and suction pressures."""
    dP = Q_(float(P_d_Pa - P_s_Pa), 'Pa')
    return (dP / (rho_pint * Q_(G0_SI, 'm/s^2'))).to('m')


def design_dual_pump(inp_si, rho_lox, mu_lox, pv_lox, rho_fuel, mu_fuel, pv_fuel):
    """
    Size both pumps on a shared shaft (LOX-driven specific speed).
    inp_si: dict with SI-unit pint Quantities for all pump geometry keys.
    """
    P_d_LOX  = inp_si['Pt0'] + inp_si['injector_dp_ox']  + inp_si['line_loss']
    P_d_fuel = inp_si['Pt0'] + inp_si['injector_dp_fuel'] + inp_si['regen_dp'] + inp_si['line_loss']
    P_tank   = inp_si['P_tank']

    H_LOX  = _head_rise_from_dP(
        _mag(P_d_LOX, 'Pa'), _mag(P_tank, 'Pa'), rho_lox)
    H_fuel = _head_rise_from_dP(
        _mag(P_d_fuel, 'Pa'), _mag(P_tank, 'Pa'), rho_fuel)

    g = Q_(G0_SI, 'm/s^2')

    common_geom = {
        'tip_clearance':    inp_si['tip_clearance'],
        'back_clearance':   inp_si['back_clearance'],
        'feedline_L_D':     float(inp_si['feedline_L_D']),
        'pipe_roughness':   inp_si['pipe_roughness'],
        'disk_roughness':   Q_(0, 'm'),
        'blade_thickness':  inp_si['blade_thickness'],
        'g':                g,
        'n_blades':         int(inp_si['n_blades']),
        'n_splitters':      int(inp_si['n_splitters']),
        'D1_D2_min':        float(inp_si['D1_D2_min']),
        'diffuser_A_ratio': float(inp_si['diffuser_A_ratio']),
        'Nss_target':       Q_(float(inp_si['Nss_target']),
                               'rpm*(gallon/min)**0.5/ft**0.75'),
        'Cm_inducer':       inp_si['Cm_inducer'],
    }

    def _pump_inputs(mdot, head_rise, rho, mu, p_vapor):
        Q_vol = (mdot / rho).to('m^3/s')
        return {**common_geom,
                'rho': rho, 'mu': mu, 'p_vapor': p_vapor,
                'mdot': mdot, 'Q': Q_vol, 'head_rise': head_rise}

    mdot_LOX  = inp_si['mdot_LOX_total']
    mdot_fuel = inp_si['mdot_fuel_total']

    lox_base  = _pump_inputs(mdot_LOX,  H_LOX,  rho_lox,  mu_lox,  pv_lox)
    fuel_base = _pump_inputs(mdot_fuel, H_fuel, rho_fuel, mu_fuel, pv_fuel)

    Q_LOX_gpm = lox_base['Q'].to('gallon/min')
    H_LOX_ft  = H_LOX.to('ft')

    RPM   = Ns_to_N(float(inp_si['Ns_LOX']), Q_LOX_gpm, H_LOX_ft)
    omega = RPM.to('rad/s')

    lox_in  = {**lox_base,  'RPM': RPM, 'omega': omega}
    fuel_in = {**fuel_base, 'RPM': RPM, 'omega': omega}

    res_LOX  = barske_pump(lox_in)
    res_fuel = barske_pump(fuel_in)

    if not res_LOX['converged'] or not res_fuel['converged']:
        raise RuntimeError(
            f"Pump did not converge. LOX={res_LOX['converged']}, "
            f"fuel={res_fuel['converged']}."
        )

    seal_pw = inp_si['seal_power']
    P_shaft_total = (res_LOX['P_shaft'] + res_fuel['P_shaft'] + seal_pw).to('W')

    return {
        'RPM':           RPM,
        'omega':         omega,
        'res_LOX':       res_LOX,
        'res_fuel':      res_fuel,
        'P_shaft_total': P_shaft_total,
        'P_shaft_LOX':   res_LOX['P_shaft'].to('W'),
        'P_shaft_fuel':  res_fuel['P_shaft'].to('W'),
        'eta_LOX':       res_LOX['eta_tt'],
        'eta_fuel':      res_fuel['eta_tt'],
        'H_LOX':         H_LOX,
        'H_fuel':        H_fuel,
        'rho_LOX':       rho_lox,
        'rho_fuel':      rho_fuel,
        'mdot_LOX':      mdot_LOX,
        'mdot_fuel':     mdot_fuel,
        'P_d_LOX':       P_d_LOX,
        'P_d_fuel':      P_d_fuel,
    }


# =============================================================================
# Structural analysis
# =============================================================================

def ecf_temperature(T_K):
    """Elevated-temperature correction factor for 15-5 PH H900 (MMPDS fit)."""
    return (3.13954e-5 * T_K**2 - 0.101321 * T_K + 127.538) / 100.0


def disk_stress(R_outer, R_inner, omega, T_K, yield_pa, ult_pa, sf_y, sf_u):
    """
    Lamé rotating disk stress with central bore.
    R_outer, R_inner: m (plain floats)
    omega: rad/s, T_K: K
    Returns dict with vm_max (Pa), MS_y, MS_u, ecf, sigma_y, sigma_u.
    """
    rho, nu = RHO_DISK, NU_DISK
    ro2, ri2 = R_outer**2, R_inner**2

    def vm(r):
        sr = ((3.0 + nu) / 8.0) * rho * omega**2 * (
            ro2 + ri2 + (ro2 * ri2) / (r**2) - r**2)
        st = (rho * omega**2 / 8.0) * (
            (3.0 + nu) * (ro2 + ri2 + (ro2 * ri2) / (r**2))
            - (1.0 + 3.0 * nu) * r**2)
        return np.sqrt(st**2 + sr**2 - sr * st)

    res_opt = minimize_scalar(lambda r: -vm(r),
                              bounds=(R_inner, R_outer), method='bounded')
    vm_max = -res_opt.fun
    ecf    = ecf_temperature(T_K)
    sy     = yield_pa * ecf
    su     = ult_pa   * ecf
    return {
        'vm_max':  vm_max,
        'MS_y':    sy / (sf_y * vm_max) - 1.0,
        'MS_u':    su / (sf_u  * vm_max) - 1.0,
        'ecf':     ecf,
        'sigma_y': sy,
        'sigma_u': su,
    }


def polygon_moi(x, y):
    """Area, centroid, and second moments of area of a polygon (SI, m units)."""
    x, y = np.asarray(x), np.asarray(y)
    A = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    if A < 0:
        x, y = x[::-1], y[::-1]
        A = -A
    Cx = (1.0 / (6.0 * A)) * np.sum(
        (x + np.roll(x, -1)) * (x * np.roll(y, -1) - np.roll(x, -1) * y))
    Cy = (1.0 / (6.0 * A)) * np.sum(
        (y + np.roll(y, -1)) * (x * np.roll(y, -1) - np.roll(x, -1) * y))
    xs, ys = x - Cx, y - Cy
    Ix = (1.0 / 12.0) * np.sum(
        (xs * np.roll(ys, -1) - np.roll(xs, -1) * ys)
        * (ys**2 + ys * np.roll(ys, -1) + np.roll(ys, -1)**2))
    Iy = (1.0 / 12.0) * np.sum(
        (xs * np.roll(ys, -1) - np.roll(xs, -1) * ys)
        * (xs**2 + xs * np.roll(xs, -1) + np.roll(xs, -1)**2))
    return abs(Ix), abs(Iy), abs(A), Cx, Cy


def blade_root_stress(moc_x, moc_y, blade_height,
                       mdot, C2_abs, alpha2_deg,
                       R_mean, omega, T_K,
                       *, yield_pa, ult_pa, sf_y, sf_u, kt):
    """
    Combined bending + centrifugal axial stress at the blade root.
    moc_x, moc_y: blade profile coordinates in meters.
    """
    Ix, Iy, area, Cx, Cy = polygon_moi(moc_x, moc_y)
    alpha2 = np.radians(alpha2_deg)
    M_axial      = mdot * C2_abs * np.cos(alpha2) * blade_height
    M_tangential = mdot * C2_abs * np.sin(alpha2) * blade_height
    F_radial     = blade_height * area * RHO_DISK * omega**2 * R_mean

    cx_max = np.max(np.abs(np.asarray(moc_x) - Cx))
    cy_max = np.max(np.abs(np.asarray(moc_y) - Cy))

    sigma_total = (kt * M_axial      * cx_max / Iy
                 + kt * M_tangential * cy_max / Ix
                 + F_radial / area)

    ecf = ecf_temperature(T_K)
    sy  = yield_pa * ecf
    su  = ult_pa   * ecf
    return {
        'sigma_total': sigma_total,
        'MS_y':        sy / (sf_y * sigma_total) - 1.0,
        'MS_u':        su / (sf_u  * sigma_total) - 1.0,
        'ecf':         ecf,
    }


def compute_epsilon(mdot_kg, rho2, Cm, Rm, h_min_m):
    """Admission fraction that yields blade height = h_min. Clipped to [0.05, 1.0]."""
    D   = 2.0 * Rm
    eps = mdot_kg / (rho2 * Cm * h_min_m * np.pi * D)
    return float(np.clip(eps, 0.05, 1.0))


# =============================================================================
# Turbine design
# =============================================================================

def moc_blade_coords(rotor, states):
    """Call the MOC blade solver and return the coordinate dict."""
    return _moc_blade_fn(
        beta_i       = np.radians(float(rotor['Beta_2'].to('deg').magnitude)),
        gamma        = states['gamma2'],
        M_i          = rotor['_M_w1'],
        chord        = float(rotor['Chord_ax'].to('m').magnitude),
        delta_nu_deg = 0.1,
    )


def design_turbine(inp_si, pump_res, gg_res, gas, PR_max, verbose=True):
    """
    Run the single-point turbine design using converged pump + GG results.
    Returns a dict of turbine results for Excel output.
    """
    RPM          = pump_res['RPM']
    P_shaft_pumps = pump_res['P_shaft_total']
    Tt_gg_K      = gg_res['Tt_K']
    Pt0          = inp_si['Pt0']
    Rm           = inp_si['R_MEAN']
    alpha2_deg   = float(inp_si['alpha2_deg'])
    mdot_gg      = inp_si['mdot_gg']
    composition  = gg_res['composition']
    h_min_m      = _mag(inp_si['H_MIN_MM'], 'm')

    turbine_geom = {
        'phi_nozzle':  float(inp_si['phi_nozzle']),
        'AR_rotor':    float(inp_si['AR_rotor']),
        'AR_nozzle':   float(inp_si['AR_nozzle']),
        'Z_rotor':     float(inp_si['Z_rotor']),
        'LE_radius':   Q_(0.005,  'inch'),
        'TE_radius':   Q_(0.0025, 'inch'),
        'tip_percent': float(inp_si['tip_percent']),
    }

    omega_si  = float(RPM.to('rad/s').magnitude)
    Rm_si     = float(Rm.to('m').magnitude)
    mdot_kg   = float(mdot_gg.to('kg/s').magnitude)

    def _run_fdi(epsilon):
        gas.TPX = Tt_gg_K, _mag(Pt0, 'Pa'), composition
        kin = design_point_kinematics_impulse(
            Tt0        = Q_(Tt_gg_K, 'K'),
            Pt0        = Pt0,
            gas        = gas,
            mdot       = mdot_gg,
            RPM        = RPM,
            Rm         = Rm,
            alpha2_deg = alpha2_deg,
            W_t        = P_shaft_pumps,
        )
        gas.TPX = Tt_gg_K, _mag(Pt0, 'Pa'), composition
        res = forward_design_impulse(
            kin         = kin,
            gas         = gas,
            mdot        = mdot_gg,
            RPM         = RPM,
            composition = composition,
            epsilon     = epsilon,
            **turbine_geom,
            verbose     = False,
        )
        return kin, res

    # Determine admission fraction
    eps_input = float(inp_si.get('epsilon', 0))
    if eps_input <= 0:
        # Two-pass: first pass with placeholder epsilon, then auto-compute
        _, res_prelim = _run_fdi(0.5)
        states_prelim = res_prelim['states']
        rho2    = float(states_prelim['rho2'])
        Cm_val  = res_prelim['perf']['Cm_ms']
        epsilon = compute_epsilon(mdot_kg, rho2, Cm_val, Rm_si, h_min_m)
        if verbose:
            print(f"  Auto epsilon = {epsilon:.4f}  (from H_min = {h_min_m*1000:.1f} mm)")
    else:
        epsilon = eps_input
        if verbose:
            print(f"  Using epsilon = {epsilon:.4f}  (from inputs)")

    kin, res = _run_fdi(epsilon)

    if not res['converged'] and verbose:
        print("  WARNING: forward_design_impulse did not converge.")

    perf   = res['perf']
    rotor  = res['rotor']
    states = res['states']

    PR_turbine = float(perf['Pt_ratio'])
    if PR_turbine > PR_max and verbose:
        print(f"  WARNING: turbine PR = {PR_turbine:.3f} exceeds PR_max = {PR_max:.3f}. "
              f"Check design inputs.")

    # Structural analysis
    yield_pa  = float(inp_si['YIELD_RT_Pa'])
    ult_pa    = float(inp_si['ULTIMATE_RT_Pa'])
    sf_y      = float(inp_si['SF_YIELD'])
    sf_u      = float(inp_si['SF_ULT'])
    kt        = float(inp_si['KT_BLADE'])
    R_bore    = float(inp_si['SHAFT_BORE_R'])

    R_outer_disk = Rm_si + 0.5 * float(
        (rotor['R_o_outlet'] - rotor['R_i_outlet']).to('m').magnitude)
    disk = disk_stress(R_outer_disk, R_bore, omega_si, Tt_gg_K,
                       yield_pa, ult_pa, sf_y, sf_u)

    # MOC blade coords
    moc_d      = moc_blade_coords(rotor, states)
    moc_x      = moc_d['x']   # meters
    moc_y      = moc_d['y']

    b_height = float(
        (rotor['R_o_outlet'] - rotor['R_i_outlet']).to('m').magnitude)

    blade = blade_root_stress(
        moc_x, moc_y, b_height,
        mdot_kg, float(kin['C2']), float(kin['alpha2']),
        Rm_si, omega_si, Tt_gg_K,
        yield_pa=yield_pa, ult_pa=ult_pa,
        sf_y=sf_y, sf_u=sf_u, kt=kt,
    )

    # dH from kinematics
    dH_actual_Jkg = float(kin['delta_H'])

    return {
        # kinematics
        'alpha2_deg':    alpha2_deg,
        'C2_ms':         float(kin['C2']),
        'U_ms':          float(kin['U']),
        'W2_ms':         float(kin['W2']),
        'W3_ms':         float(kin['W3']),
        'beta2_deg':     float(kin['beta2']),
        'beta3_deg':     float(kin['beta3']),
        # performance
        'eta_tt_pct':       float(perf['eta_tt']) * 100.0,
        'eta_partial_pct':  float(perf['eta_partial']) * 100.0,
        'W_shaft_kW':       float(P_shaft_pumps.to('kW').magnitude),
        'dH_actual_Jkg':    dH_actual_Jkg,
        'PR':               PR_turbine,
        # geometry
        'N_rotor':          int(rotor['_N']),
        'N_nozzle':         int(res['stator']['_N']),
        'chord_ax_mm':      float(rotor['_Cax_mm']),
        'pitch_mm':         float(rotor['_pitch_mm']),
        'blade_height_mm':  b_height * 1000.0,
        'R_mean_mm':        Rm_si * 1000.0,
        'R_inner_mm':       float(rotor['R_i_outlet'].to('m').magnitude) * 1000.0,
        'R_outer_mm':       float(rotor['R_o_outlet'].to('m').magnitude) * 1000.0,
        'epsilon':          epsilon,
        # disk stress
        'vm_max_MPa':       disk['vm_max'] / 1e6,
        'MS_disk_y':        disk['MS_y'],
        'MS_disk_u':        disk['MS_u'],
        'ecf_disk':         disk['ecf'],
        # blade stress
        'sigma_blade_MPa':  blade['sigma_total'] / 1e6,
        'MS_blade_y':       blade['MS_y'],
        'MS_blade_u':       blade['MS_u'],
        # pass through for blade export
        '_kin':   kin,
        '_res':   res,
        '_moc_d': moc_d,
        '_moc_x': moc_x,
        '_moc_y': moc_y,
        '_rotor': rotor,
    }


# =============================================================================
# Blade perimeter export helpers  (copied from open_cycle_rocket.py)
# =============================================================================

def ordered_blade_perimeter(moc_dict, LE_radius_m=0.0):
    xs = moc_dict['x_segments']
    ys = moc_dict['y_segments']

    def seg(name, rev=False):
        x = np.asarray(xs[name], dtype=float)
        y = np.asarray(ys[name], dtype=float)
        if rev:
            return x[::-1].copy(), y[::-1].copy()
        return x.copy(), y.copy()

    def join(segs):
        xs_out, ys_out = [], []
        for i, (sx, sy) in enumerate(segs):
            if i == 0:
                xs_out.append(sx); ys_out.append(sy)
            else:
                prev_x = xs_out[-1][-1]; prev_y = ys_out[-1][-1]
                gap = np.sqrt((sx[0]-prev_x)**2 + (sy[0]-prev_y)**2)
                if gap > 1e-6:
                    print(f"    WARNING: gap {gap*1000:.4f} mm at segment junction {i}")
                xs_out.append(sx[1:]); ys_out.append(sy[1:])
        return np.concatenate(xs_out), np.concatenate(ys_out)

    suction_segs = [
        seg('wall_lower_in'),
        seg('lower_circle', rev=True),
        seg('wall_lower_out'),
    ]
    pressure_segs = [
        seg('straight_out',   rev=True),
        seg('wall_upper_out', rev=True),
        seg('upper_circle',   rev=True),
        seg('wall_upper_in',  rev=True),
        seg('straight_in',    rev=True),
    ]

    x_s, y_s = join(suction_segs)
    x_p, y_p = join(pressure_segs)
    x_full = np.concatenate([x_s, x_p, [x_s[0]]])
    y_full = np.concatenate([y_s, y_p, [y_s[0]]])

    if LE_radius_m > 0.0:
        dx = np.gradient(x_full); dy = np.gradient(y_full)
        ds = np.sqrt(dx**2 + dy**2); ds[ds < 1e-15] = 1e-15
        nx = -dy / ds; ny = dx / ds
        x_full = x_full + LE_radius_m * nx
        y_full = y_full + LE_radius_m * ny

    return x_full, y_full


def polygon_centroid(x, y):
    x = np.asarray(x); y = np.asarray(y)
    if x[0] != x[-1] or y[0] != y[-1]:
        x = np.append(x, x[0]); y = np.append(y, y[0])
    A  = 0.5 * np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])
    Cx = np.sum((x[:-1] + x[1:]) * (x[:-1] * y[1:] - x[1:] * y[:-1])) / (6 * A)
    Cy = np.sum((y[:-1] + y[1:]) * (x[:-1] * y[1:] - x[1:] * y[:-1])) / (6 * A)
    return Cx, Cy


def export_blade_csvs(moc_d, rotor, script_dir):
    """Write blade_onshape.csv and blade_all_segments.csv, plot blade passage."""
    LE_radius_m = float(rotor['LE_radius'].to('m').magnitude)

    x_perim, y_perim = ordered_blade_perimeter(moc_d, LE_radius_m)
    onshape_path = os.path.join(script_dir, 'blade_onshape.csv')
    with open(onshape_path, 'w') as f:
        for x, y in zip(x_perim, y_perim):
            f.write(f"{x:.8f},{y:.8f}\n")
    print(f"  Blade perimeter   -> {onshape_path}  ({len(x_perim)} pts)")
    print(f"  LE radius offset  : {LE_radius_m*1000:.3f} mm")

    # All segments with snapping
    def get_seg(moc_dict, name, rev=False):
        x = np.asarray(moc_dict['x_segments'][name], dtype=float)
        y = np.asarray(moc_dict['y_segments'][name], dtype=float)
        return (x[::-1].copy(), y[::-1].copy()) if rev else (x.copy(), y.copy())

    def snap_start(x, y, px, py):
        return x + (px - x[0]), y + (py - y[0])

    segments_ordered = [
        ('suction_le_wall',      'wall_lower_in',  False),
        ('suction_arc',          'lower_circle',   True),
        ('suction_te_wall',      'wall_lower_out', False),
        ('pressure_te_straight', 'straight_out',   True),
        ('pressure_te_wall',     'wall_upper_out', True),
        ('pressure_arc',         'upper_circle',   False),
        ('pressure_le_wall',     'wall_upper_in',  True),
        ('pressure_le_straight', 'straight_in',    True),
    ]

    built = []
    for _, seg_name, rev in segments_ordered:
        x, y = get_seg(moc_d, seg_name, rev)
        if built:
            x, y = snap_start(x, y, built[-1][0][-1], built[-1][1][-1])
        built.append((x, y))

    multi_path = os.path.join(script_dir, 'blade_all_segments.csv')
    with open(multi_path, 'w') as f:
        for idx, (x, y) in enumerate(built):
            if idx > 0:
                f.write("\n")
            for xi, yi in zip(x, y):
                f.write(f"{xi:.8f},{yi:.8f}\n")
    total_pts = sum(len(x) for x, _ in built)
    print(f"  All segments      -> {multi_path}  ({total_pts} pts, {len(segments_ordered)} segs)")

    # Blade passage plot
    moc_x = np.asarray(moc_d['x'])
    moc_y = np.asarray(moc_d['y'])
    pitch_m = float(rotor['_pitch_mm']) / 1000.0

    fig, ax = plt.subplots(figsize=(8, 7))
    ax.scatter(moc_x * 1000, moc_y * 1000,         color='C0', label='Blade 1')
    ax.scatter(moc_x * 1000, (moc_y + pitch_m) * 1000, color='C1', label='Blade 2')
    x_left = moc_x.min() * 1000 - 1.0
    ax.annotate('',
                xy=(x_left, moc_y.max() * 1000 + 0.5),
                xytext=(x_left, (moc_y + pitch_m).min() * 1000 - 0.5),
                arrowprops=dict(arrowstyle='<->', color='gray'))
    ax.text(x_left - 0.5,
            0.5 * (moc_y.max() + (moc_y + pitch_m).min()) * 1000,
            f'pitch = {rotor["_pitch_mm"]:.2f} mm',
            rotation=90, va='center', ha='right', color='gray', fontsize=10)
    ax.set_xlabel('Axial [mm]'); ax.set_ylabel('Tangential [mm]')
    ax.set_title(f"Rotor blade passage  (N={rotor['_N']})")
    ax.set_aspect('equal'); ax.grid(True, alpha=0.3); ax.legend()
    plt.tight_layout()
    fig_path = os.path.join(script_dir, 'blade_passage.png')
    plt.savefig(fig_path, dpi=150)
    plt.close(fig)
    print(f"  Blade passage plot -> {fig_path}")

    # Centroid
    x_all = np.concatenate([x for x, _ in built])
    y_all = np.concatenate([y for _, y in built])
    Cx, Cy = polygon_centroid(x_all, y_all)
    print(f"  Blade centroid: Cx={Cx*1000:.4f} mm, Cy={Cy*1000:.4f} mm")
    print(f"  (negate in OnShape X/Y offset to center blade at origin)")


# =============================================================================
# Pump result dict builder (for write_outputs)
# =============================================================================

def _pump_result_dict(res, head, P_shaft, mdot, rho):
    """Extract and convert barske_pump result dict for Excel output."""
    rho_val = float(rho.to('kg/m^3').magnitude)
    Q_m3s   = float((mdot / rho).to('m^3/s').magnitude)

    # Beta angles from velocity triangles
    Cm1_v = float(res['Cm1'].to('m/s').magnitude)
    U1_v  = float(res['U1'].to('m/s').magnitude)
    Cm2_v = float(res['Cm2'].to('m/s').magnitude)
    U2_v  = float(res['U2'].to('m/s').magnitude)
    Cth2_v = float(res['C_theta2'].to('m/s').magnitude)
    W_th2  = abs(Cth2_v - U2_v)
    beta1_deg = float(np.degrees(np.arctan2(Cm1_v, U1_v)))
    beta2_deg = float(np.degrees(np.arctan2(Cm2_v, W_th2)))

    return {
        'mdot':       float(mdot.to('kg/s').magnitude),
        'Q_Lmin':     Q_m3s * 1000.0 * 60.0,   # m^3/s → L/min
        'H_m':        float(head.to('m').magnitude),
        'rho':        rho_val,
        'D2_mm':      float(res['D2'].to('mm').magnitude),
        'D1_mm':      float(res['D1'].to('mm').magnitude),
        'D1_D2':      float(res['D1'].to('m').magnitude) / float(res['D2'].to('m').magnitude),
        'b1_mm':      float(res['b1'].to('mm').magnitude),
        'b2_mm':      float(res['b2'].to('mm').magnitude),
        'beta1_deg':  beta1_deg,
        'beta2_deg':  beta2_deg,
        'U1_ms':      float(res['U1'].to('m/s').magnitude),
        'U2_ms':      float(res['U2'].to('m/s').magnitude),
        'Cm1_ms':     float(res['Cm1'].to('m/s').magnitude),
        'Cm2_ms':     float(res['Cm2'].to('m/s').magnitude),
        'W1_ms':      float(res['W1'].to('m/s').magnitude),
        'W2_ms':      float(res['W2'].to('m/s').magnitude),
        'Cth2_ms':    float(res['C_theta2'].to('m/s').magnitude),
        'k1':         float(res['k1']),
        'k2':         float(res['k2']),
        'phi_throat': float(res['phi_throat']),
        'H_vortex_m': float(res['H_vortex'].to('m').magnitude),
        'H_throat_m': float(res['H_throat'].to('m').magnitude),
        'h_inc_m':    float(res['h_inc'].to('m').magnitude),
        'h_fric_m':   float(res['h_friction'].to('m').magnitude),
        'h_lk_m':     float(res['h_lk'].to('m').magnitude),
        'P_hyd_kW':   float(res['P_hydraulic'].to('kW').magnitude),
        'P_disk_kW':  float(res['P_disk'].to('kW').magnitude),
        'P_shaft_kW': float(P_shaft.to('kW').magnitude),
        'eta_h_pct':  float(res['eta_h']) * 100.0,
        'eta_m_pct':  float(res['eta_m']) * 100.0,
        'eta_v_pct':  float(res['eta_v']) * 100.0,
        'eta_tt_pct': float(res['eta_tt']) * 100.0,
    }


# =============================================================================
# f_gg sweep helper
# =============================================================================

def _evaluate_fgg_point(f_gg_val, inp_si_base, gas, gg_res, PR_max, alpha2_grid,
                         rho_lox, mu_lox, pv_lox, rho_fuel, mu_fuel, pv_fuel):
    """
    Evaluate one f_gg value silently.  For each alpha2 in alpha2_grid, runs the
    full turbine design and collects feasible candidates (PR ok, disk ok, blade ok).
    Returns the highest partial-admission-efficiency feasible design.

    Returns dict with:
      'ok': bool, 'reason': 'ok'|'pump'|'pr'|'disk'|'blade'|'no_alpha2'
    On success also includes 'pump_res', 'turb_res', 'alpha2', 'mdot_gg', etc.
    """
    inp_si = dict(inp_si_base)
    inp_si['f_gg'] = f_gg_val

    mdot_total = inp_si['mdot_ox'] + inp_si['mdot_fuel']
    mdot_kg_gg = f_gg_val * float(mdot_total.to('kg/s').magnitude)
    mdot_gg_q  = Q_(mdot_kg_gg, 'kg/s')
    MR         = gg_res['MR']
    mdot_ox_gg_q   = Q_(mdot_kg_gg * MR / (1.0 + MR), 'kg/s')
    mdot_fuel_gg_q = Q_(mdot_kg_gg / (1.0 + MR),      'kg/s')

    inp_si['mdot_gg']         = mdot_gg_q
    inp_si['mdot_LOX_total']  = inp_si['mdot_ox']   + mdot_ox_gg_q
    inp_si['mdot_fuel_total'] = inp_si['mdot_fuel']  + mdot_fuel_gg_q

    try:
        pump = design_dual_pump(inp_si, rho_lox, mu_lox, pv_lox,
                                 rho_fuel, mu_fuel, pv_fuel)
    except Exception:
        return {'ok': False, 'reason': 'pump'}

    candidates = []
    reject = {'pr': 0, 'disk': 0, 'blade': 0, 'crash': 0}

    for a2 in alpha2_grid:
        inp_si_a2 = dict(inp_si)
        inp_si_a2['alpha2_deg'] = float(a2)
        try:
            turb = design_turbine(inp_si_a2, pump, gg_res, gas, PR_max, verbose=False)
        except Exception:
            reject['crash'] += 1
            continue
        if turb['PR'] > PR_max:
            reject['pr'] += 1
            continue
        if turb['MS_disk_y'] < 0:
            reject['disk'] += 1
            continue
        if turb['MS_blade_y'] < 0:
            reject['blade'] += 1
            continue
        candidates.append({
            'alpha2': float(a2),
            'turb':   turb,
            'inp_si': inp_si_a2,
            'eta':    turb['eta_partial_pct'],
        })

    if not candidates:
        if reject['pr'] > 0:    return {'ok': False, 'reason': 'pr'}
        if reject['disk'] > 0:  return {'ok': False, 'reason': 'disk'}
        if reject['blade'] > 0: return {'ok': False, 'reason': 'blade'}
        return {'ok': False, 'reason': 'no_alpha2'}

    candidates.sort(key=lambda c: c['eta'], reverse=True)
    best = candidates[0]

    return {
        'ok':           True,
        'reason':       'ok',
        'f_gg':         f_gg_val,
        'alpha2':       best['alpha2'],
        'pump_res':     pump,
        'turb_res':     best['turb'],
        'mdot_gg':      mdot_gg_q,
        'mdot_ox_gg':   mdot_ox_gg_q,
        'mdot_fuel_gg': mdot_fuel_gg_q,
        'inp_si':       best['inp_si'],
    }


# =============================================================================
# Top-level on-design runner
# =============================================================================

def run_on_design(inp):
    """
    Execute full on-design analysis from raw inputs dict.
    Returns (system, pump_lox, pump_fuel, turbine) dicts for write_outputs.
    """
    # ── Unit conversion ────────────────────────────────────────────────────────
    psi2pa = 6894.76
    ksi2pa = 6894757.0

    inp_si = {}
    inp_si['Pt0']             = Q_(float(inp['Pt0']) * psi2pa, 'Pa')
    inp_si['P_tank']          = Q_(float(inp['P_tank']) * psi2pa, 'Pa')
    inp_si['injector_dp_ox']  = Q_(float(inp['injector_dp_ox']) * psi2pa, 'Pa')
    inp_si['injector_dp_fuel']= Q_(float(inp['injector_dp_fuel']) * psi2pa, 'Pa')
    inp_si['regen_dp']        = Q_(float(inp['regen_dp']) * psi2pa, 'Pa')
    inp_si['line_loss']       = Q_(float(inp['line_loss']) * psi2pa, 'Pa')
    inp_si['mdot_ox']         = Q_(float(inp['mdot_ox']),    'kg/s')
    inp_si['mdot_fuel']       = Q_(float(inp['mdot_fuel']),  'kg/s')
    inp_si['T_lox']           = float(inp['T_lox'])     # K
    inp_si['T_fuel']          = float(inp['T_fuel'])    # K
    inp_si['T_gg_target']     = float(inp['T_gg_target'])
    inp_si['f_gg']            = float(inp['f_gg'])
    inp_si['K_p']             = float(inp['K_p'])
    inp_si['choked_gg']       = inp['choked_gg']
    inp_si['fuel_type']       = str(inp.get('fuel_type', 'ethanol')).strip()
    inp_si['ethanol_mass_frac'] = float(inp.get('ethanol_mass_frac', 0.98))
    # Pump geometry
    inp_si['Ns_LOX']          = float(inp['Ns_LOX'])
    inp_si['n_blades']        = float(inp['n_blades'])
    inp_si['n_splitters']     = float(inp['n_splitters'])
    inp_si['blade_thickness'] = Q_(float(inp['blade_thickness']) * 1e-3, 'm')
    inp_si['diffuser_A_ratio']= float(inp['diffuser_A_ratio'])
    inp_si['D1_D2_min']       = float(inp['D1_D2_min'])
    inp_si['Nss_target']      = float(inp['Nss_target'])
    inp_si['Cm_inducer']      = Q_(float(inp['Cm_inducer']), 'm/s')
    inp_si['tip_clearance']   = Q_(float(inp['tip_clearance']) * 0.0254, 'm')
    inp_si['back_clearance']  = Q_(float(inp['back_clearance']) * 0.0254, 'm')
    inp_si['pipe_roughness']  = Q_(float(inp['pipe_roughness']), 'm')
    inp_si['feedline_L_D']    = float(inp['feedline_L_D'])
    inp_si['seal_power']      = Q_(float(inp['seal_power']), 'W')
    # Turbine geometry
    inp_si['R_MEAN']          = Q_(float(inp['R_MEAN']) * 0.0254, 'm')
    # alpha2 sweep grid — use explicit start/stop/n if present,
    # or fall back to a legacy single-point from alpha2_deg
    if 'alpha2_start' in inp:
        inp_si['alpha2_start'] = float(inp['alpha2_start'])
        inp_si['alpha2_stop']  = float(inp['alpha2_stop'])
        inp_si['alpha2_n']     = int(float(inp['alpha2_n']))
    else:
        fixed = float(inp.get('alpha2_deg', 70.0))
        inp_si['alpha2_start'] = fixed
        inp_si['alpha2_stop']  = fixed
        inp_si['alpha2_n']     = 1
    inp_si['phi_nozzle']      = float(inp['phi_nozzle'])
    inp_si['AR_rotor']        = float(inp['AR_rotor'])
    inp_si['AR_nozzle']       = float(inp['AR_nozzle'])
    inp_si['Z_rotor']         = float(inp['Z_rotor'])
    inp_si['tip_percent']     = float(inp['tip_percent'])
    inp_si['epsilon']         = float(inp['epsilon'])
    inp_si['H_MIN_MM']        = Q_(float(inp['H_MIN_MM']) * 1e-3, 'm')
    # Materials
    inp_si['YIELD_RT_Pa']     = float(inp['YIELD_RT']) * ksi2pa
    inp_si['ULTIMATE_RT_Pa']  = float(inp['ULTIMATE_RT']) * ksi2pa
    inp_si['SF_YIELD']        = float(inp['SF_YIELD'])
    inp_si['SF_ULT']          = float(inp['SF_ULT'])
    inp_si['KT_BLADE']        = float(inp['KT_BLADE'])
    inp_si['SHAFT_BORE_R']    = float(inp['SHAFT_BORE_R'])
    # Sweep parameters (optional — only used when sweep_f_gg=1)
    inp_si['sweep_f_gg']  = inp.get('sweep_f_gg', False)
    inp_si['f_gg_start']  = float(inp.get('f_gg_start',  0.0375))
    inp_si['f_gg_stop']   = float(inp.get('f_gg_stop',   0.100))
    inp_si['f_gg_step']   = float(inp.get('f_gg_step',   0.0005))

    mdot_total = inp_si['mdot_ox'] + inp_si['mdot_fuel']

    print("\n" + "=" * 60)
    print("  GAS GENERATOR solve")
    print("=" * 60)

    # ── Fuel selection ────────────────────────────────────────────────────────
    cantera_mech, ct_fuel_type, cp_fuel_name = resolve_fuel(
        inp_si['fuel_type'], inp_si['ethanol_mass_frac'])
    print(f"  Fuel: {inp_si['fuel_type']}   CoolProp: {cp_fuel_name}")

    # ── Cantera objects ────────────────────────────────────────────────────────
    T_lox_K   = inp_si['T_lox']
    T_fuel_K  = inp_si['T_fuel']
    P_tank_Pa = float(inp_si['P_tank'].to('Pa').magnitude)
    gas, _, _ = make_gas_objects(T_lox_K, T_fuel_K, P_tank_Pa,
                                  cantera_mech, ct_fuel_type)

    # ── GG solution ───────────────────────────────────────────────────────────
    MR_gg, Tt_gg_K, gamma_gg, R_gg_si, top5, gg_composition = solve_gg_mr(
        gas, inp_si['Pt0'], inp_si['T_gg_target'], T_lox_K, T_fuel_K, ct_fuel_type
    )
    print(f"  MR_gg = {MR_gg:.4f}   Tt_gg = {Tt_gg_K:.1f} K   "
          f"gamma = {gamma_gg:.4f}   R = {R_gg_si:.2f} J/(kg·K)")

    # GG state dict (f_gg-independent)
    gg_res = {
        'MR':          MR_gg,
        'Tt_K':        Tt_gg_K,
        'gamma':       gamma_gg,
        'R_si':        R_gg_si,
        'top5':        top5,
        'composition': gg_composition,
    }

    # ── PR_max limit ──────────────────────────────────────────────────────────
    if inp_si['choked_gg']:
        Pt_exit_min = P_AMB_PA / isentropic_p_P0(1.0, gamma_gg)
        PR_max = float(inp_si['Pt0'].to('Pa').magnitude) * inp_si['K_p'] / Pt_exit_min
    else:
        PR_max = float(inp_si['Pt0'].to('Pa').magnitude) / P_AMB_PA
    print(f"  PR_max = {PR_max:.3f}  (choked_gg={inp_si['choked_gg']})")

    # ── Fluid properties ──────────────────────────────────────────────────────
    rho_lox,  mu_lox,  pv_lox  = fluid_state(LOX_CP_NAME,   T_lox_K,  P_tank_Pa)
    rho_fuel, mu_fuel, pv_fuel = fluid_state(cp_fuel_name,  T_fuel_K, P_tank_Pa)

    # ── alpha2 grid ───────────────────────────────────────────────────────────
    alpha2_grid = np.linspace(
        inp_si['alpha2_start'], inp_si['alpha2_stop'], inp_si['alpha2_n'])
    if inp_si['alpha2_n'] == 1:
        print(f"  alpha2 = {alpha2_grid[0]:.1f} deg  (fixed, no sweep)")
    else:
        print(f"  alpha2 sweep: {inp_si['alpha2_n']} points  "
              f"[{inp_si['alpha2_start']:.1f}, {inp_si['alpha2_stop']:.1f}] deg")

    # ── f_gg sweep or direct evaluation ───────────────────────────────────────
    sweep_info = {}
    if inp_si['sweep_f_gg']:
        f_gg_arr = np.arange(
            inp_si['f_gg_start'],
            inp_si['f_gg_stop'] + 1e-9,
            inp_si['f_gg_step'],
        )
        print("\n" + "=" * 60)
        print(f"  f_gg SWEEP  [{f_gg_arr[0]:.4f}, {f_gg_arr[-1]:.4f}]"
              f"  step={inp_si['f_gg_step']:.4f}  ({len(f_gg_arr)} points)")
        print("=" * 60)
        print(f"  {'f_gg':>8}  {'reason':<10}  {'a2':>5}  {'PR':>7}  {'eta_tt':>8}  "
              f"{'MS_disk_y':>10}  {'MS_blade_y':>11}")
        print("  " + "-" * 68)

        walk_log = []
        winner   = None
        for fval in f_gg_arr:
            r = _evaluate_fgg_point(fval, inp_si, gas, gg_res, PR_max, alpha2_grid,
                                     rho_lox, mu_lox, pv_lox,
                                     rho_fuel, mu_fuel, pv_fuel)
            walk_log.append((round(fval, 6), r['reason']))
            if r['ok']:
                print(f"  {fval:8.5f}  {'ok':<10}  "
                      f"{r['alpha2']:5.1f}  "
                      f"{r['turb_res']['PR']:7.4f}  "
                      f"{r['turb_res']['eta_tt_pct']:7.2f}%  "
                      f"{r['turb_res']['MS_disk_y']:10.3f}  "
                      f"{r['turb_res']['MS_blade_y']:11.3f}  <<< FIRST FEASIBLE")
                winner = r
                break
            else:
                extra = ''
                if 'PR'        in r: extra = f"  PR={r['PR']:.3f}"
                elif 'MS_disk_y'  in r: extra = f"  MS_disk={r['MS_disk_y']:.3f}"
                elif 'MS_blade_y' in r: extra = f"  MS_blade={r['MS_blade_y']:.3f}"
                print(f"  {fval:8.5f}  {r['reason']:<8}{extra}")

        if winner is None:
            raise RuntimeError(
                f"No feasible f_gg in sweep [{f_gg_arr[0]:.4f}, {f_gg_arr[-1]:.4f}]. "
                f"Last reasons: {[r for _, r in walk_log[-5:]]}"
            )

        binding = next((r for _, r in reversed(walk_log[:-1]) if r != 'ok'), 'n/a')
        print(f"\n  Binding constraint just below: {binding}")

        # Unpack winner
        pump_res     = winner['pump_res']
        turb_res     = winner['turb_res']
        mdot_gg      = winner['mdot_gg']
        mdot_ox_gg   = winner['mdot_ox_gg']
        mdot_fuel_gg = winner['mdot_fuel_gg']
        f_gg         = winner['f_gg']
        inp_si       = winner['inp_si']

        sweep_info = {
            'mode':          'sweep',
            'f_gg_found':    f_gg,
            'alpha2_found':  winner['alpha2'],
            'binding_below': binding,
            'n_evaluated':   len(walk_log),
        }
    else:
        # Direct single-point evaluation — still sweeps alpha2 to find best efficiency
        f_gg_val = inp_si['f_gg']
        print(f"\n  f_gg = {f_gg_val:.5f}  (direct, sweeping alpha2 for best eta)")

        r = _evaluate_fgg_point(f_gg_val, inp_si, gas, gg_res, PR_max, alpha2_grid,
                                 rho_lox, mu_lox, pv_lox, rho_fuel, mu_fuel, pv_fuel)
        if not r['ok']:
            raise RuntimeError(
                f"Direct-mode evaluation failed: reason={r['reason']!r} at "
                f"f_gg={f_gg_val:.5f}. Check inputs or use sweep mode."
            )

        pump_res     = r['pump_res']
        turb_res     = r['turb_res']
        mdot_gg      = r['mdot_gg']
        mdot_ox_gg   = r['mdot_ox_gg']
        mdot_fuel_gg = r['mdot_fuel_gg']
        f_gg         = r['f_gg']
        inp_si       = r['inp_si']
        sweep_info   = {'mode': 'direct', 'alpha2_found': r['alpha2']}

    # Final summary (sweep or direct)
    RPM_val    = float(pump_res['RPM'].to('rpm').magnitude)
    omega_val  = float(pump_res['omega'].to('rad/s').magnitude)
    P_total_kW = float(pump_res['P_shaft_total'].to('kW').magnitude)
    mdot_main  = mdot_total - mdot_gg

    alpha2_won = sweep_info.get('alpha2_found', inp_si.get('alpha2_deg', float('nan')))
    print(f"\n  f_gg = {float(f_gg):.5f}  alpha2 = {alpha2_won:.1f} deg  "
          f"RPM = {RPM_val:.0f}  P_shaft = {P_total_kW:.2f} kW")
    print(f"  PR = {turb_res['PR']:.4f}  "
          f"eta_tt = {turb_res['eta_tt_pct']:.2f}%  "
          f"eta_partial = {turb_res['eta_partial_pct']:.2f}%")
    print(f"  Disk  MS_y = {turb_res['MS_disk_y']:.3f}   "
          f"Blade MS_y = {turb_res['MS_blade_y']:.3f}")

    # ── Pack output dicts ─────────────────────────────────────────────────────
    system = {
        'mdot_total':        float(mdot_total.to('kg/s').magnitude),
        'mdot_main':         float(mdot_main.to('kg/s').magnitude),
        'mdot_gg':           float(mdot_gg.to('kg/s').magnitude),
        'mdot_ox_gg':        float(mdot_ox_gg.to('kg/s').magnitude),
        'mdot_fuel_gg':      float(mdot_fuel_gg.to('kg/s').magnitude),
        'f_gg':              float(f_gg),
        'sweep_info':        sweep_info,
        'Pt0_MPa':           float(inp_si['Pt0'].to('MPa').magnitude),
        'P_d_LOX_MPa':       float(pump_res['P_d_LOX'].to('MPa').magnitude),
        'P_d_fuel_MPa':      float(pump_res['P_d_fuel'].to('MPa').magnitude),
        'MR_gg':             MR_gg,
        'Tt_gg':             Tt_gg_K,
        'gamma_gg':          gamma_gg,
        'R_gg':              R_gg_si,
        'top5':              top5,
        'RPM':               RPM_val,
        'omega':             omega_val,
        'P_shaft_total_kW':  P_total_kW,
        'P_shaft_LOX_kW':    float(pump_res['P_shaft_LOX'].to('kW').magnitude),
        'P_shaft_fuel_kW':   float(pump_res['P_shaft_fuel'].to('kW').magnitude),
        'PR_turbine':        turb_res['PR'],
        'PR_max':            PR_max,
        'eta_tt_pct':        turb_res['eta_tt_pct'],
        'eta_partial_pct':   turb_res['eta_partial_pct'],
        'dH_actual_kJkg':    turb_res['dH_actual_Jkg'] / 1000.0,
        'W_shaft_turbine_kW':turb_res['W_shaft_kW'],
    }

    pump_lox = _pump_result_dict(
        pump_res['res_LOX'], pump_res['H_LOX'],
        pump_res['P_shaft_LOX'], pump_res['mdot_LOX'], rho_lox)

    pump_fuel = _pump_result_dict(
        pump_res['res_fuel'], pump_res['H_fuel'],
        pump_res['P_shaft_fuel'], pump_res['mdot_fuel'], rho_fuel)

    return system, pump_lox, pump_fuel, turb_res


# =============================================================================
# Entry point
# =============================================================================

if __name__ == '__main__':
    # Prefer the macro-enabled workbook (.xlsm) if it exists; fall back to .xlsx
    for _ext in ('.xlsm', '.xlsx'):
        _candidate = os.path.join(SCRIPT_DIR, f'Turbo_Meanline{_ext}')
        if os.path.exists(_candidate):
            XLSX_PATH = _candidate
            break
    else:
        XLSX_PATH = os.path.join(SCRIPT_DIR, 'Turbo_Meanline.xlsx')

    print(f"Loading inputs from {XLSX_PATH}")
    wb  = openpyxl.load_workbook(XLSX_PATH, keep_vba=True)
    inp = read_inputs(wb)

    print("\nStarting on-design analysis...")
    system, pump_lox, pump_fuel, turbine = run_on_design(inp)

    print("\nWriting results to Excel...")
    write_outputs(wb, system, pump_lox, pump_fuel, turbine)

    # Blade export (CSVs + passage plot)
    print("\n" + "=" * 60)
    print("  BLADE export")
    print("=" * 60)
    try:
        export_blade_csvs(turbine['_moc_d'], turbine['_rotor'], SCRIPT_DIR)
    except Exception as e:
        print(f"  WARNING: blade export failed: {e}")

    # Save Excel — write to temp first, then replace.
    # Falls back to _out.xlsx if the original is locked (open in Excel / OneDrive sync).
    tmp_path = XLSX_PATH + '.tmp'
    wb.save(tmp_path)
    try:
        os.replace(tmp_path, XLSX_PATH)
        out_path = XLSX_PATH
    except PermissionError:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        _base, _ext = os.path.splitext(XLSX_PATH)
        out_path = _base + '_out' + _ext   # preserves .xlsm or .xlsx
        wb.save(out_path)
        print(f"\nNOTE: {os.path.basename(XLSX_PATH)} is locked (open in Excel or OneDrive sync).")
        print(f"      Results saved to {os.path.basename(out_path)} instead.")
        print(f"      Close the original file and re-run to write back to it directly.")

    print(f"\nDone. Results written to {out_path}")
    print(f"  System sheet    : overview + GG state + shaft + turbine performance")
    print(f"  Pump Results    : detailed pump geometry for LOX and fuel pumps")
    print(f"  Turbine Results : kinematics, performance, geometry, stress margins")
