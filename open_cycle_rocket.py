import pint
import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar, brentq
import cantera as ct
import CoolProp.CoolProp as CP
from scipy.optimize import minimize_scalar
import matplotlib.pyplot as plt
from moc_blade import blade as moc_blade
from off_design import thermo_update_quantities
from forward_design import design_point_kinematics_impulse, forward_design_impulse, _walk_thermo
from off_design import isentropic_p_P0, build_performance_curve_impulse
from BARSKE_NEW import barske_pump, Ns_to_N

from units import Q_, ureg

def clear_terminal():
     _ = os.system('cls')


clear_terminal()

# =============================================================================
# SECTION 1: Engine top-level knowns and main-chamber MR selection
# =============================================================================
# Strategy:
#   - Fix thrust, chamber Pt, ambient P, propellant tank conditions.
#   - Sweep engine mixture ratio (MR = ṁ_ox / ṁ_fuel, mass basis).
#   - At each MR, run Cantera HP equilibrium to get chamber thermo.
#   - Compute ideal Isp assuming perfect expansion to ambient (Pe = P_amb).
#   - Pick MR* that maximizes Isp; that fixes ṁ_total, c*, and chamber state
#     for the rest of the cycle solve.
# -----------------------------------------------------------------------------

# ---- Fixed engine inputs ----------------------------------------------------
Pt0     = Q_(465,    'psi')      # main chamber total pressure
T_lox   = Q_(90,      'K')        # LOX tank temperature
T_fuel  = Q_(288,     'K')        # RP-1 (n-dodecane surrogate) tank temperature
P_tank  = Q_(50,      'psi')      # propellant tank pressure (pre-pump)
P_amb   = Q_(101.325, 'kPa')      # ambient back-pressure
g0      = Q_(9.81,    'm/s^2')
mdot_ox    = Q_(1.001,'kg/s')
mdot_fuel  = Q_(0.8008,'kg/s')
seal_power = Q_(400, 'W')
mdot_total = mdot_fuel + mdot_ox

# CoolProp fluid names
# surrogate (matches the Cantera mech_type choice from Section 1).
LOX_CP_NAME  = 'Oxygen'
def ethanol_water_heos(mass_frac_ethanol):
    """Build a CoolProp HEOS fluid string for ethanol-water by *mass* fraction."""
    M_eth, M_h2o = 46.07, 18.02
    n_eth = mass_frac_ethanol / M_eth
    n_h2o = (1.0 - mass_frac_ethanol) / M_h2o
    n_tot = n_eth + n_h2o
    x_eth = n_eth / n_tot
    return f'HEOS::Ethanol[{x_eth:.4f}]&Water[{1-x_eth:.4f}]'

FUEL_CP_NAME = ethanol_water_heos(0.98)   # XX% ethanol by mass

mech      = "ethanol_marinov.yaml"
fuel_type = "C2H5OH:0.85 H2O:0.15"
n_blades = 8
Ns_LOX = 775
COMMON_GEOM = {
    'tip_clearance':    Q_(0.005, 'inch'),
    'back_clearance':   Q_(0.005, 'inch'),
    'feedline_L_D':     10,
    'pipe_roughness':   Q_(8e-7, 'm'),
    'disk_roughness':   Q_(0,  'm'),
    'blade_thickness':  Q_(2,  'mm'),
    'g':                g0,
    'n_blades':         n_blades,
    'n_splitters':      0,
    'D1_D2_min':  0.10,
    'diffuser_A_ratio': 4.0,
    'Nss_target':       Q_(4500, 'rpm*(gallon/min)**0.5/ft**0.75'),
    'Cm_inducer':       Q_(3.5, 'm/s'),
}

# ---- Pressure schedule ---------------------------
injector_dp_ox = Q_(164.53774,'psi')
injector_dp_fuel = Q_(166.18200,'psi')
regen_dp = Q_(100,'psi')
line_loss = Q_(50,'psi')
P_d_LOX  = Pt0 + (injector_dp_ox + line_loss)             # 1.15 · Pt0
P_d_fuel = Pt0 + (injector_dp_fuel + regen_dp + line_loss)

# ---- Propellant / chemistry setup ------------------------------------------

# Propellant states at tank conditions (used later by the pump model)
ox_tank = ct.Solution('gri30.yaml', transport_model='Mix')
ox_tank.TPX = T_lox.to('K').magnitude, P_tank.to('Pa').magnitude, "O2:1.0"

fuel_tank = ct.Solution(mech)
fuel_tank.TPX = T_fuel.to('K').magnitude, P_tank.to('Pa').magnitude, f"{fuel_type}"

# Working gas object reused for chamber and (later) gas generator equilibria
gas = ct.Solution(mech, transport_model='mixture-averaged')

# ---- Sweep MR and locate the optimum ---------------------------------------
MR_sweep = np.linspace(1.0, 3.0, 25)         # LOX/RP-1 lives in this band

# ---- GG MR root find -------------------------------------------------------
T_gg_target = Q_(900, 'K')
MR_GG_LOW   = 0.01    # very fuel-rich
MR_GG_HIGH  = 2.00    # closer to stoich (= hotter); 900 K sits well below this

# ---- Material: 15-5 PH H900 (room-temperature properties) ------------------
RHO_DISK    = 7800.0                 # kg/m^3
NU_DISK     = 0.28                   # Poisson's ratio
YIELD_RT    = 170e3 * 6894.76        # Pa
ULTIMATE_RT = 190e3 * 6894.76        # Pa
SF_YIELD    = 1.2
SF_ULT      = 1.5
KT_BLADE    = 2.2                    # stress concentration (rectangular bending)
SHAFT_BORE_R = 0.0254                # m, shaft inner radius for disk bore

R_MEAN = Q_(2.0, 'inch')             # design hardware choice
choked_gg = True
K_p         = 0.50

# ---- Run ------------------------------------------------------------------
F_GG_GRID = np.arange(0.0375, 0.100, 0.0005)   

# ---- Inner phi sweep & turbine geometry -----------------------------------
ALPHA2_GRID  = np.linspace(60.0, 80.0, 15)
ETA_TT_SEED = 0.50
H_MIN_MM     = 5.0     # minimum manufacturable blade height [mm]
AR_NOZZLE    = 1.0     # nozzle throat aspect ratio
TURBINE_GEOM = {
    'phi_nozzle':  0.975,
    'AR_rotor':    0.7500,
    'AR_nozzle':   AR_NOZZLE,
    'Z_rotor':     0.800,
    'LE_radius':   Q_(0.0025, 'inch'),
    'TE_radius':   Q_(0.0025, 'inch'),
    'tip_percent': 0.10,
    'epsilon':     0.15,    
}

# ---- Chamber thermo at a given MR ------------------------------------------
def chamber_state(MR, Pc):
    
    # set_mixture_fraction expects ṁ_fuel / (ṁ_fuel + ṁ_ox); equivalently MR -> 1/(1+MR)
    Y_fuel = 1.0 / (1.0 + MR)
    gas.set_mixture_fraction(Y_fuel, f"{fuel_type}", "O2:1.0")
    # Bring reactants in at a representative pre-combustion enthalpy reference.
    # HP equilibrium is insensitive to the initial T as long as enthalpy is conserved
    # consistently; we set initial T from a mass-weighted average of tank temperatures.
    T_init = (MR * T_lox + T_fuel) / (1.0 + MR)
    gas.TP = T_init.to('K').magnitude, Pc.to('Pa').magnitude
    gas.equilibrate('HP')
    gamma, R = thermo_update_quantities(Q_(gas.T, 'K'), Pc, gas)
    return Q_(gas.T, 'K'), gamma, R
"""
def isp_ideal(MR):

    Tc, gamma, R = chamber_state(MR, Pt0)
    term1 = 2.0 * gamma * R * Tc / (gamma - 1.0)
    term2 = 1.0 - (P_amb / Pt0) ** ((gamma - 1.0) / gamma)
    Ve = np.sqrt(term1 * term2).to('m/s')
    print(f"MR={MR:.3f} -> Ve={Ve.to('m/s'):~P}")
    return (Ve / g0).to('s')

# Refine the maximum with a bounded scalar optimizer
res = minimize_scalar(lambda MR: -isp_ideal(MR).magnitude,
                      bounds=(MR_sweep[0], MR_sweep[-1]),
                      method='bounded',
                      options={'xatol': 1e-3})
MR_star  = float(res.x)
Isp_star = isp_ideal(MR_star)
Tc_star, gamma_c, R_c = chamber_state(MR_star, Pt0)
"""

# ---- Pump-side fluid properties --------------------------------------------
# (CoolProp via BARSKE_NEW expects fluid name strings; we set up dicts here)
def fluid_state(fluid_name, T_tank, P_tank):
    """Return (rho, mu, p_vapor) at tank conditions via CoolProp."""
    p_pa = P_tank.to('Pa').magnitude
    t_k  = T_tank.to('K').magnitude
    rho   = Q_(CP.PropsSI('D', 'T', t_k, 'P', p_pa, fluid_name), 'kg/m^3')
    mu    = Q_(CP.PropsSI('V', 'T', t_k, 'P', p_pa, fluid_name), 'Pa*s')
    p_vap = Q_(CP.PropsSI('P', 'T', t_k, 'Q', 0,    fluid_name), 'Pa')
    return rho, mu, p_vap


rho_LOX, mu_LOX, pv_LOX  = fluid_state(LOX_CP_NAME,  T_lox,  P_tank)
rho_fuel, mu_fuel, pv_fuel = fluid_state(FUEL_CP_NAME, T_fuel, P_tank)


def pump_inputs(mdot, head_rise, rho, mu, p_vapor):
    """Build the impeller dict expected by barske_pump()."""
    return {
        **COMMON_GEOM,
        'rho':       rho,
        'mu':        mu,
        'p_vapor':   p_vapor,
        'mdot':      mdot,
        'Q':         (mdot / rho).to('m^3/s'),
        'head_rise': head_rise,
        'RPM':       None,   # filled per Ns trial
        'omega':     None,   # filled per Ns trial
    }

def head_rise_from_dP(P_d, P_s, rho):
    """ΔP / (ρ g) — incompressible head rise."""
    return ((P_d - P_s) / (rho * g0)).to('m')

def design_dual_pump_shaft(mdot_LOX_total, mdot_fuel_total,
                           Ns_LOX,seal_power,
                           verbose=False):
    """
    Size both pumps on a shared shaft with LOX Ns fixed as input.

    Parameters
    ----------
    mdot_LOX_total, mdot_fuel_total : pint.Quantity
        Total flow each pump must deliver (main + GG).
    Ns_LOX : float
        US specific speed for LOX pump (rpm·gpm^0.5/ft^0.75).
    verbose : bool

    Returns
    -------
    dict with keys:
        RPM, omega
        res_LOX, res_fuel        — full barske_pump() outputs
        P_shaft_total            — sum of both pump shaft powers
        eta_LOX, eta_fuel
        H_LOX, H_fuel
        Ns_LOX_star              — echoes input Ns_LOX
    """
    H_LOX  = head_rise_from_dP(P_d_LOX,  P_tank, rho_LOX)
    H_fuel = head_rise_from_dP(P_d_fuel, P_tank, rho_fuel)

    lox_base  = pump_inputs(mdot_LOX_total,  H_LOX,  rho_LOX,  mu_LOX,  pv_LOX)
    fuel_base = pump_inputs(mdot_fuel_total, H_fuel, rho_fuel, mu_fuel, pv_fuel)

    Q_LOX_gpm = lox_base['Q'].to('gallon/min')
    H_LOX_ft  = H_LOX.to('ft')

    # Shaft speed from LOX Ns
    RPM   = Ns_to_N(Ns_LOX, Q_LOX_gpm, H_LOX_ft)
    omega = RPM.to('rad/s')

    lox_i  = {**lox_base,  'RPM': RPM, 'omega': omega}
    fuel_i = {**fuel_base, 'RPM': RPM, 'omega': omega}

    res_LOX  = barske_pump(lox_i)
    res_fuel = barske_pump(fuel_i)

    if not res_LOX['converged'] or not res_fuel['converged']:
        raise RuntimeError(
            f"Pump did not converge at Ns_LOX={Ns_LOX:.1f}. "
            f"LOX converged={res_LOX['converged']}, "
            f"fuel converged={res_fuel['converged']}."
        )

    P_shaft_total = (res_LOX['P_shaft'] + res_fuel['P_shaft'] + seal_power).to('W')

    if verbose:
        print(f"  Ns_LOX          = {Ns_LOX:.1f}")
        print(f"  RPM             = {RPM.to('rpm').magnitude:.0f}")
        print(f"  η_LOX           = {res_LOX['eta_tt']*100:.2f}%")
        print(f"  η_fuel          = {res_fuel['eta_tt']*100:.2f}%")
        print(f"  P_shaft_total   = {P_shaft_total.to('kW'):~P}")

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
        'eta_product':   res_LOX['eta_tt'] * res_fuel['eta_tt'],
        'Ns_LOX_star':   Ns_LOX,
        'H_LOX':         H_LOX,
        'H_fuel':        H_fuel,
    }



def T_gg_residual(MR):
    """Tt(MR) − T_target, in K. Root gives the GG MR that hits the limit."""
    Tt, _, _ = chamber_state(MR, Pt0)
    return (Tt - T_gg_target).to('K').magnitude

# Sanity-check bracket signs before handing to brentq
res_lo = T_gg_residual(MR_GG_LOW)
res_hi = T_gg_residual(MR_GG_HIGH)
if res_lo * res_hi > 0:
    raise RuntimeError(
        f"GG MR bracket does not enclose T_target = {T_gg_target}. "
        f"T(MR={MR_GG_LOW}) - T_target = {res_lo:.1f} K, "
        f"T(MR={MR_GG_HIGH}) - T_target = {res_hi:.1f} K. "
        f"Widen the bracket."
    )

MR_gg = brentq(T_gg_residual, MR_GG_LOW, MR_GG_HIGH, xtol=1e-4)
Tt_gg, gamma_gg, R_gg = chamber_state(MR_gg, Pt0)




# ---- GG gas state (Cantera, equilibrated) ----------------------------------
def gg_gas_state(MR, Pc):
    Y_fuel = 1.0 / (1.0 + MR)
    gas.set_mixture_fraction(Y_fuel, f"{fuel_type}", "O2:1.0")
    T_init = (MR * T_lox + T_fuel) / (1.0 + MR)
    gas.TP = T_init.to('K').magnitude, Pc.to('Pa').magnitude
    gas.equilibrate('HP')
    return gas

gg_gas = gg_gas_state(MR_gg, Pt0)
gg_composition = ', '.join(
    f"{s}:{x:.6g}"
    for s, x in zip(gg_gas.species_names, gg_gas.X)
    if x > 1e-6
)

def ecf_temperature(T_K):
    """
    Elevated-temperature correction factor for 15-5 PH H900.
    Polynomial fit from MMPDS data. Returns yield/ultimate scaling factor.
    """
    return (3.13954e-5 * T_K**2 - 0.101321 * T_K + 127.538) / 100.0

def disk_stress(R_outer, R_inner, omega, T_K):
    """
    Lamé stresses in a rotating thin disk with central hole.
    Find max Von Mises numerically across the radius.

    Parameters
    ----------
    R_outer, R_inner : floats, m
    omega : float, rad/s
    T_K : float, K  (for temperature-derated allowable)

    Returns
    -------
    dict with vm_max, MS_y, MS_u, ecf
    """
    rho   = RHO_DISK
    nu    = NU_DISK
    ro2   = R_outer**2
    ri2   = R_inner**2

    def radial(r):
        return ((3.0 + nu) / 8.0) * rho * omega**2 * (
            ro2 + ri2 + (ro2 * ri2) / (r**2) - r**2
        )
    def tangential(r):
        return (rho * omega**2 / 8.0) * (
            (3.0 + nu) * (ro2 + ri2 + (ro2 * ri2) / (r**2))
            - (1.0 + 3.0 * nu) * r**2
        )
    def vm(r):
        sr = radial(r); st = tangential(r)
        return np.sqrt(st**2 + sr**2 - sr * st)

    # Search for max VM across the disk
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda r: -vm(r), bounds=(R_inner, R_outer),
                          method='bounded')
    vm_max = -res.fun

    ecf  = ecf_temperature(T_K)
    sy   = YIELD_RT * ecf
    su   = ULTIMATE_RT * ecf
    MS_y = sy / (SF_YIELD * vm_max) - 1.0
    MS_u = su / (SF_ULT   * vm_max) - 1.0
    return {'vm_max': vm_max, 'MS_y': MS_y, 'MS_u': MS_u, 'ecf': ecf,
            'sigma_y': sy, 'sigma_u': su}

def polygon_moi(x, y):
    """
    Second moments of area Ix, Iy of a polygon defined by (x, y) vertices,
    about the centroid. Standard shoelace-style formula.
    All inputs/outputs in SI (m, m^4).
    """
    x = np.asarray(x); y = np.asarray(y)
    # Shift to centroid first
    A = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    if A < 0:                                 # ensure counter-clockwise
        x = x[::-1]; y = y[::-1]
        A = -A
    Cx = (1.0 / (6.0 * A)) * np.sum(
        (x + np.roll(x, -1)) * (x * np.roll(y, -1) - np.roll(x, -1) * y)
    )
    Cy = (1.0 / (6.0 * A)) * np.sum(
        (y + np.roll(y, -1)) * (x * np.roll(y, -1) - np.roll(x, -1) * y)
    )
    xs = x - Cx; ys = y - Cy
    Ix = (1.0 / 12.0) * np.sum(
        (xs * np.roll(ys, -1) - np.roll(xs, -1) * ys)
        * (ys**2 + ys * np.roll(ys, -1) + np.roll(ys, -1)**2)
    )
    Iy = (1.0 / 12.0) * np.sum(
        (xs * np.roll(ys, -1) - np.roll(xs, -1) * ys)
        * (xs**2 + xs * np.roll(xs, -1) + np.roll(xs, -1)**2)
    )
    return abs(Ix), abs(Iy), abs(A), Cx, Cy

def blade_root_stress(moc_x, moc_y, blade_height, mdot, C2_abs, alpha2_deg,
                       R_mean, omega, T_K):
    """
    Combined bending + axial stress at the blade root.
    Bending from gas loads (axial + tangential). Axial pull from centrifugal.

    moc_x, moc_y : np.ndarray, blade coordinates [m]
    blade_height : float, m
    mdot         : float, kg/s
    C2_abs       : float, m/s, stator exit absolute velocity
    alpha2_deg   : float, stator exit absolute angle
    R_mean       : float, m
    omega        : float, rad/s
    T_K          : float, K
    """
    Ix, Iy, area, Cx, Cy = polygon_moi(moc_x, moc_y)

    alpha2 = np.radians(alpha2_deg)
    M_axial      = mdot * C2_abs * np.cos(alpha2) * blade_height
    M_tangential = mdot * C2_abs * np.sin(alpha2) * blade_height

    F_radial = blade_height * area * RHO_DISK * omega**2 * R_mean

    # Max fiber distance from the centroid in each direction
    cx_max = np.max(np.abs(moc_x - Cx))
    cy_max = np.max(np.abs(moc_y - Cy))

    sigma_bend_axial = KT_BLADE * M_axial      * cx_max / Iy
    sigma_bend_tang  = KT_BLADE * M_tangential * cy_max / Ix
    sigma_axial      = F_radial / area

    sigma_total = sigma_bend_axial + sigma_bend_tang + sigma_axial

    ecf  = ecf_temperature(T_K)
    sy   = YIELD_RT * ecf
    su   = ULTIMATE_RT * ecf
    MS_y = sy / (SF_YIELD * sigma_total) - 1.0
    MS_u = su / (SF_ULT   * sigma_total) - 1.0
    return {'sigma_total': sigma_total, 'MS_y': MS_y, 'MS_u': MS_u, 'ecf': ecf,
            'F_radial': F_radial, 'M_axial': M_axial, 'M_tangential': M_tangential}


# ---- Standalone MOC + blade root stress (post-design check, per cell) -----
# In the inner loop, _build_rotor_geometry_impulse runs without MOC (returns
# rotor['moc_x'] = None). We call MOC here, just once per cell at the chosen
# phi, to get the blade coordinates needed for the bending stress.
def moc_blade_coords(rotor, states):
    return moc_blade(
        beta_i       = np.radians(float(rotor['Beta_2'].to('deg').magnitude)),
        gamma        = states['gamma2'],
        M_i          = rotor['_M_w1'],
        chord        = float(rotor['Chord_ax'].to('m').magnitude),
        delta_nu_deg = 0.1,
    )

# ---- Snapshot GG inlet state ----------------------------------------------
GG_X_REF = gg_gas.X.copy()
GG_T_REF = float(gg_gas.T)
GG_P_REF = float(gg_gas.P)

def reset_gg_gas():
    gg_gas.X  = GG_X_REF
    gg_gas.TP = GG_T_REF, GG_P_REF

# ---- Choked-dump PR limit (operational mask) ------------------------------
if choked_gg:
    Pt_exit_min     = (P_amb / isentropic_p_P0(1.0, gamma_gg)).to('Pa')
    PR_max          = float((Pt0*K_p / Pt_exit_min).to('').magnitude)
else:
    PR_max          = float((Pt0 / P_amb).to('').magnitude)

def ecf_temperature(T_K):
    return (3.13954e-5 * T_K**2 - 0.101321 * T_K + 127.538) / 100.0

def disk_stress(R_outer, R_inner, omega, T_K):
    rho, nu = RHO_DISK, NU_DISK
    ro2, ri2 = R_outer**2, R_inner**2

    def vm(r):
        sr = ((3.0 + nu) / 8.0) * rho * omega**2 * (
            ro2 + ri2 + (ro2 * ri2) / (r**2) - r**2)
        st = (rho * omega**2 / 8.0) * (
            (3.0 + nu) * (ro2 + ri2 + (ro2 * ri2) / (r**2))
            - (1.0 + 3.0 * nu) * r**2)
        return np.sqrt(st**2 + sr**2 - sr * st)

    res    = minimize_scalar(lambda r: -vm(r),
                             bounds=(R_inner, R_outer), method='bounded')
    vm_max = -res.fun
    ecf    = ecf_temperature(T_K)
    sy, su = YIELD_RT * ecf, ULTIMATE_RT * ecf
    return {
        'vm_max': vm_max,
        'MS_y':   sy / (SF_YIELD * vm_max) - 1.0,
        'MS_u':   su / (SF_ULT   * vm_max) - 1.0,
    }

def polygon_moi(x, y):
    """Polygon area, centroid, moments of inertia about centroid (SI)."""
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
                       R_mean, omega, T_K):
    Ix, Iy, area, Cx, Cy = polygon_moi(moc_x, moc_y)
    alpha2 = np.radians(alpha2_deg)
    M_axial      = mdot * C2_abs * np.cos(alpha2) * blade_height
    M_tangential = mdot * C2_abs * np.sin(alpha2) * blade_height
    F_radial     = blade_height * area * RHO_DISK * omega**2 * R_mean
    cx_max = np.max(np.abs(np.asarray(moc_x) - Cx))
    cy_max = np.max(np.abs(np.asarray(moc_y) - Cy))
    sigma_total = (KT_BLADE * M_axial      * cx_max / Iy
                 + KT_BLADE * M_tangential * cy_max / Ix
                 + F_radial / area)
    ecf = ecf_temperature(T_K)
    sy, su = YIELD_RT * ecf, ULTIMATE_RT * ecf
    return {
        'sigma_total': sigma_total,
        'MS_y':        sy / (SF_YIELD * sigma_total) - 1.0,
        'MS_u':        su / (SF_ULT   * sigma_total) - 1.0,
    }

def fdi(mdot_gg_, RPM_, R_mean_q, alpha2_deg_, W_t_):
    reset_gg_gas()
    kin = design_point_kinematics_impulse(
        Tt0        = Q_(GG_T_REF, 'K'),
        Pt0        = Pt0,
        gas        = gg_gas,
        mdot       = mdot_gg_,
        RPM        = RPM_,
        Rm         = R_mean_q,
        alpha2_deg = alpha2_deg_,
        W_t        = W_t_,
    )

    return forward_design_impulse(
        kin         = kin,
        gas         = gg_gas,
        mdot        = mdot_gg_,
        RPM         = RPM_,
        composition = gg_composition,
        **TURBINE_GEOM,
        verbose     = False,
    ), kin, TURBINE_GEOM['epsilon']


def compute_epsilon(mdot_kg, rho2, Cm, Rm, h_min_m):
    """
    Admission fraction that produces blade height = h_min.
    epsilon = mdot / (rho * Cm * h_min * pi * D)
    Clipped to [0.05, 1.0].
    """
    D = 2.0 * Rm
    eps = mdot_kg / (rho2 * Cm * h_min_m * np.pi * D)
    return float(np.clip(eps, 0.05, 1.0))

def evaluate_cell_diagnostic(f_gg_val, R_mean_q, Ns_LOX, seal_power):
    """
    Same as evaluate_cell but returns ('reason' = 'ok' | 'pr' | 'disk' |
    'moc' | 'blade' | 'no_alpha2') instead of None on failure.
    
    Sweeps alpha2 (nozzle exit angle). epsilon is derived automatically
    from H_MIN_MM manufacturability constraint via compute_epsilon().
    """
    mdot_gg_     = f_gg_val * mdot_total
    mdot_ox_gg_  = mdot_gg_ * MR_gg / (1.0 + MR_gg)
    mdot_fl_gg_  = mdot_gg_ * 1.0   / (1.0 + MR_gg)

    pumps = design_dual_pump_shaft(
        mdot_LOX_total  = mdot_ox  + mdot_ox_gg_,
        mdot_fuel_total = mdot_fuel + mdot_fl_gg_,
        Ns_LOX          = Ns_LOX,
        seal_power      = seal_power,
        verbose         = False,
    )
    P_pumps_   = pumps['P_shaft_total']
    
    RPM_       = pumps['RPM']
    omega_     = RPM_.to('rad/s')
    omega_si   = float(omega_.magnitude)
    U_         = (R_mean_q * omega_).to('m/s')
    dH_req     = (P_pumps_ / mdot_gg_).to('J/kg')
    R_mean_si  = float(R_mean_q.to('m').magnitude)
    

    cp_gg_ = (gamma_gg * R_gg / (gamma_gg - 1.0)).to('J/(kg*K)')
    Tt_K   = GG_T_REF

    candidates = []
    reject_counts = {'pr': 0, 'disk': 0, 'crash': 0, 'no_conv': 0}

    for alpha2_deg_ in ALPHA2_GRID:
        try:
            res, kin, epsilon_ = fdi(mdot_gg_, RPM_, R_mean_q,
                                      alpha2_deg_, P_pumps_)
        except Exception:
            reject_counts['crash'] += 1
            continue
        if not res.get('converged', False):
            reject_counts['no_conv'] += 1
            continue

        perf = res['perf']
        eta  = perf['eta_partial']
        PR   = perf['Pt_ratio']
  

        if PR > PR_max:
            reject_counts['pr'] += 1
            continue

        rotor        = res['rotor']
        R_outer_disk = float(rotor['R_o_outlet'].to('m').magnitude)
        disk         = disk_stress(R_outer_disk, SHAFT_BORE_R, omega_si, Tt_K)
        if disk['MS_y'] < 0 or disk['MS_u'] < 0:
            reject_counts['disk'] += 1
            continue

        dH_act = float((eta * cp_gg_ * Q_(Tt_K, 'K')
                        * (1.0 - PR**((1.0 - gamma_gg) / gamma_gg))
                       ).to('J/kg').magnitude)
        candidates.append({
            'alpha2':  alpha2_deg_,
            'epsilon': epsilon_,
            'eta':     eta,
            'PR':      PR,
            'dH_act':  dH_act,
            'res':     res,
            'kin':     kin,
            'rotor':   rotor,
            'disk':    disk,
        })

    if not candidates:
        if reject_counts['pr'] > 0:
            return {'reason': 'pr',       'rejects': reject_counts}
        if reject_counts['disk'] > 0:
            return {'reason': 'disk',     'rejects': reject_counts}
        return {'reason': 'no_alpha2',    'rejects': reject_counts}

    candidates.sort(key=lambda c: c['eta'], reverse=True)

    moc_fail_count, blade_fail_count = 0, 0
    for cand in candidates:
        try:
            moc_dict_cand = moc_blade_coords(cand['rotor'], cand['res']['states'])
            
        except Exception:
            moc_fail_count += 1
            continue

        b_height = (float(cand['rotor']['R_o_outlet'].to('m').magnitude)
                  - float(cand['rotor']['R_i_outlet'].to('m').magnitude))
        try:
            blade = blade_root_stress(
                moc_x = moc_dict_cand['x'],
                moc_y = moc_dict_cand['y'],
                blade_height = b_height,
                mdot       = float(mdot_gg_.to('kg/s').magnitude),
                C2_abs     = cand['kin']['C2'],
                alpha2_deg = cand['kin']['alpha2'],
                R_mean     = R_mean_si,
                omega      = omega_si,
                T_K        = Tt_K,
            )
        except Exception:
            blade_fail_count += 1
            continue

        if blade['MS_y'] < 0 or blade['MS_u'] < 0:
            blade_fail_count += 1
            continue

        return {
            'reason':     'ok',
            'f_gg':       f_gg_val,
            'R_mean_in':  R_mean_q.to('inch').magnitude,
            'alpha2':     cand['alpha2'],
            'epsilon':    cand['epsilon'],
            'U':          U_.to('m/s').magnitude,
            'mdot_gg':    mdot_gg_.to('kg/s').magnitude,
            'P_pumps':    P_pumps_.to('kW').magnitude,
            'RPM':        RPM_.to('rpm').magnitude,
            'dH_req':     dH_req.to('kJ/kg').magnitude,
            'dH_act':     cand['dH_act'] / 1000.0,
            'eta':        cand['eta'],
            'PR':         cand['PR'],
            'MS_disk_y':  cand['disk']['MS_y'],
            'MS_blade_y': blade['MS_y'],
            'res':        cand['res'],
            'moc_x': moc_dict_cand['x'],
            'moc_y': moc_dict_cand['y'],
            'moc':   moc_dict_cand,
            'kin':        cand['kin'],
        }

    if moc_fail_count >= blade_fail_count:
        return {'reason': 'moc'}
    return {'reason': 'blade'}


def find_smallest_feasible_fgg_linear(R_mean_q, F_GG_GRID, Ns_LOX, seal_power, verbose=True):
    """
    Walk f_gg low → high, return the first f_gg whose evaluate_cell_diagnostic
    returns reason='ok'. Logs the binding constraint at each rejection so
    the report shows what was governing just before feasibility.
    """
    walk_log = []
    for f_gg_val in F_GG_GRID:
        out = evaluate_cell_diagnostic(f_gg_val, R_mean_q, Ns_LOX, seal_power)
        walk_log.append((f_gg_val, out['reason']))
        if verbose:
            print(f"    f_gg={f_gg_val:.5f}  → {out['reason']}"
                  + (f"  α2={out['alpha2']:.1f}°  ε={out['epsilon']:.3f}"
                     f"  η={out['eta']*100:.1f}%  PR={out['PR']:.2f}"
                     if out['reason'] == 'ok' else ''))
        if out['reason'] == 'ok':
            return f_gg_val, out, walk_log

    raise RuntimeError(
        f"No feasible f_gg in walk [{F_GG_GRID[0]:.4f}, {F_GG_GRID[-1]:.4f}] "
        f"at R_mean={R_mean_q.to('inch'):~P}. "
        f"Reasons: {[r for _, r in walk_log]}"
    )


print("\n" + "=" * 78)
print(f"SECTION 3 — Smallest feasible f_gg at R_mean = {R_MEAN.to('inch'):~P}")
print("=" * 78)
print(f"  Constraints:")
print(f"    PR_consumed ≤ PR_max = {PR_max:.3f}")
print(f"    MS_disk_yield ≥ 0    (15-5 PH H900, T = {GG_T_REF:.0f} K)")
print(f"    MOC convergent at chosen phi")
print(f"    MS_blade_yield ≥ 0")
print("-" * 78)
print(f"  Linear walk f_gg ∈ [{F_GG_GRID[0]:.4f}, {F_GG_GRID[-1]:.4f}], "
      f"step {F_GG_GRID[1]-F_GG_GRID[0]:.4f}:")

f_gg_min, design, walk_log = find_smallest_feasible_fgg_linear(
    R_MEAN, F_GG_GRID, Ns_LOX, seal_power, verbose=True
)

# Identify the dominant binding constraint just before feasibility
binding_just_below = None
for f, r in walk_log[::-1]:
    if r != 'ok':
        binding_just_below = r
        break
print(f"  → first feasible at f_gg = {f_gg_min:.5f}")
print(f"    binding constraint just below: {binding_just_below}")
print("=" * 78)

# ---- Pull all reportable quantities ---------------------------------------
mdot_main_     = mdot_total - design['f_gg'] * mdot_total   # using design f_gg
mdot_gg_q      = design['f_gg'] * mdot_total
gamma_gg_f = float(gamma_gg)
cp_gg_f    = (gamma_gg * R_gg / (gamma_gg - 1.0)).to('J/(kg*K)').magnitude

dH_act_J   = design['dH_act'] * 1000.0                  # was reported in kJ/kg
Tt_exit    = GG_T_REF - dH_act_J / cp_gg_f              # K
Pt_exit_Pa = float(Pt0.to('Pa').magnitude) / design['PR']
P_amb_Pa   = float(P_amb.to('Pa').magnitude)


# Re-run the pump solve at converged f_gg to get full pump dict
mdot_ox_gg_   = mdot_gg_q * MR_gg / (1.0 + MR_gg)
mdot_fl_gg_   = mdot_gg_q * 1.0   / (1.0 + MR_gg)
pump_design   = design_dual_pump_shaft(
    mdot_LOX_total  = mdot_ox  + mdot_ox_gg_,
    mdot_fuel_total = mdot_fuel + mdot_fl_gg_,
    Ns_LOX=Ns_LOX,
    seal_power=seal_power,
    verbose         = False,
)

# Top-5 GG species by mole fraction for reporting
sp_idx_sorted = np.argsort(gg_gas.X)[::-1]
top5 = [(gg_gas.species_names[i], float(gg_gas.X[i]))
        for i in sp_idx_sorted[:5]]

U_ms  = design['U']
dH    = design['dH_req'] * 1000.0   # back to J/kg
psi   = dH / U_ms**2


# ---- Reports --------------------------------------------------------------
print("=" * 78)
print(f"  ENGINE")
print("=" * 78)
print(f"(open-cycle penalty {design['f_gg']*100:.2f}%)")
print(f"    Chamber Pt          : {Pt0.to('MPa'):~P}")
print(f"    ṁ_total             : {mdot_total.to('kg/s'):~P}")
print(f"    ṁ_main              : {mdot_main_.to('kg/s'):~P}")

print("=" * 78)
print(f"  GAS GENERATOR")
print("=" * 78)
print(f"    MR_GG               : {MR_gg:.4f}")
print(f"    Tt_GG               : {GG_T_REF:.1f} K")
print(f"    Pt_GG               : {Pt0.to('MPa'):~P}")
print(f"    γ_GG                : {gamma_gg:.4f}")
print(f"    R_GG                : {R_gg.to('J/(kg*K)'):~P}")
print(f"    ṁ_GG                : {mdot_gg_q.to('kg/s'):~P}")
print(f"    ṁ_LOX_GG            : {mdot_ox_gg_.to('kg/s'):~P}")
print(f"    ṁ_fuel_GG           : {mdot_fl_gg_.to('kg/s'):~P}")
print(f"    f_gg                : {design['f_gg']:.5f}")
print(f"    Top species (mole fraction):")
for name, x in top5:
    print(f"      {name:<10s}        : {x:.4f}")

# ============================================================================
# PUMPS — detailed geometry and performance for each pump
# ============================================================================
def report_pump(label, res, head, P_shaft, eta_overall, mdot, rho):
    """
    Print a detailed report for one Barske pump.
    res: the dict returned by barske_pump() for this pump
    """
    sep  = '─' * 70
    Q    = (mdot / rho).to('m^3/s')

    # Geometry
    D2   = res['D2'].to('mm')
    D1   = res['D1'].to('mm')
    b1   = res['b1'].to('mm')
    b2   = res['b2'].to('mm')
    d_th = res['d1'].to('mm')
    A_th = res['A_throat'].to('mm^2')
    Dhyd = res['D_hyd'].to('mm')

    # Velocity triangles
    U1   = res['U1'].to('m/s')
    U2   = res['U2'].to('m/s')
    Cm1  = res['Cm1'].to('m/s')
    Cm2  = res['Cm2'].to('m/s')
    W1   = res['W1'].to('m/s')
    W2   = res['W2'].to('m/s')
    Cth2 = res['C_theta2'].to('m/s')
    vth  = res['v_throat'].to('m/s')
    v_fl = res['v_fluid'].to('m/s')

    # Larjola coefficients
    k1   = res['k1']
    k2   = res['k2']
    phi_throat = res['phi_throat']

    # Head budget
    H_v   = res['H_vortex'].to('m')
    H_th  = res['H_throat'].to('m')
    h_inc = res['h_inc'].to('m')
    h_fr  = res['h_friction'].to('m')
    h_lk  = res['h_lk'].to('m')
    h_disk = res['h_disk'].to('m')

    # Power & efficiency split
    P_hyd  = res['P_hydraulic'].to('W')
    P_disk = res['P_disk'].to('W')
    P_sh   = res['P_shaft'].to('W')
    eta_h  = res['eta_h']
    eta_m  = res['eta_m']
    eta_v  = res['eta_v']
    eta_tt = res['eta_tt']

    # Flow angles (deg)
    beta1_deg = np.degrees(np.arctan2(Cm1.magnitude,  U1.magnitude))
    W_th2_mag = abs((Cth2 - U2).to('m/s').magnitude)
    beta2_deg = np.degrees(np.arctan2(Cm2.magnitude, W_th2_mag))
    alpha2_deg = np.degrees(np.arctan2(Cm2.magnitude, Cth2.magnitude))

    # Leakage
    Q_lk = res['Q_leak'].to('m^3/s')

    print(f"\n  {label}")
    print(f"  {sep}")
    print(f"    OPERATING POINT")
    print(f"      ṁ                 = {mdot.to('kg/s'):~P}")
    print(f"      Q                 = {Q.to('L/min'):~P}  ({Q.to('gallon/min'):~P})")
    print(f"      H                 = {head.to('m'):~P}  ({head.to('ft'):~P})")
    print(f"      ρ                 = {rho.to('kg/m^3'):~P}")
    print()
    print(f"    IMPELLER GEOMETRY")
    print(f"      D2 (outer)        = {D2:~P}")
    print(f"      D1 (inner)        = {D1:~P}")
    print(f"      D1/D2             = {(D1/D2).magnitude:.3f}")
    print(f"      b1 (inlet height) = {b1:~P}")
    print(f"      b2 (exit height)  = {b2:~P}")
    print(f"      b2/D2             = {(b2/D2).magnitude:.4f}")
    print(f"      n_blades          = {res.get('_n_blades_total', 'N/A')}")
    print(f"      β1 (inlet rel)    = {beta1_deg:.1f}°")
    print(f"      β2 (exit rel)     = {beta2_deg:.1f}°")
    print(f"      α2 (exit abs)     = {alpha2_deg:.1f}°")
    print()
    print(f"    THROAT / DIFFUSER")
    print(f"      d_throat          = {d_th:~P}")
    print(f"      A_throat          = {A_th:~P}")
    print(f"      D_hyd (passage)   = {Dhyd:~P}")
    print(f"      v_throat          = {vth:~P}")
    print()
    print(f"    VELOCITY TRIANGLES")
    print(f"      U1                = {U1:~P}")
    print(f"      U2                = {U2:~P}")
    print(f"      Cm1               = {Cm1:~P}")
    print(f"      Cm2               = {Cm2:~P}")
    print(f"      W1                = {W1:~P}")
    print(f"      W2                = {W2:~P}")
    print(f"      C_theta2          = {Cth2:~P}")
    print(f"      v_fluid (k1·U2)   = {v_fl:~P}")
    print()
    print(f"    LARJOLA COEFFICIENTS")
    print(f"      k1                = {k1:.4f}  (ω₂/ω, Eq. 9)")
    print(f"      k2                = {k2:.4f}  (throat coeff, Eq. 10)")
    print(f"      ψ = gH/U2²        = {(g0 * head / U2**2).to('').magnitude:.4f}")
    print(f"      φ = k1·k2         = {phi_throat:.4f}")
    print()
    print(f"    HEAD BUDGET  [m]")
    H_target = head.to('m').magnitude
    print(f"      2·H_vortex (ideal)= {2*H_v.magnitude:7.2f}  (Larjola full recovery)")
    print(f"      − H_throat        = {H_th.magnitude:7.2f}  ({H_th.magnitude/H_target*100:5.1f}% of H)")
    print(f"      − h_incidence     = {h_inc.magnitude:7.2f}  ({h_inc.magnitude/H_target*100:5.1f}% of H)")
    print(f"      − h_friction      = {h_fr.magnitude:7.2f}  ({h_fr.magnitude/H_target*100:5.1f}% of H)")
    print(f"      − h_leakage       = {h_lk.magnitude:7.2f}  ({h_lk.magnitude/H_target*100:5.1f}% of H)")
    print(f"      = H_delivered     = {H_target:7.2f}")
    print()
    print(f"    LEAKAGE")
    print(f"      Q_leak            = {Q_lk:~P}")
    print(f"      Q_leak / Q        = {(Q_lk/Q).magnitude*100:.2f}%")
    print()
    print(f"    POWER")
    print(f"      P_hydraulic       = {P_hyd.to('kW'):~P}  (delivered)")
    print(f"      P_disk            = {P_disk.to('kW'):~P}  ({P_disk.magnitude/P_sh.magnitude*100:.1f}% of shaft)")
    print(f"      P_shaft           = {P_sh.to('kW'):~P}")
    print()
    print(f"    EFFICIENCY")
    print(f"      η_hydraulic       = {eta_h*100:5.2f}%   (P_hyd / P_euler)")
    print(f"      η_mechanical      = {eta_m*100:5.2f}%   (P_euler / P_shaft)")
    print(f"      η_volumetric      = {eta_v*100:5.2f}%   (Q / Q_total)")
    print(f"      η_overall         = {eta_tt*100:5.2f}%   (P_hyd / P_shaft)")


# ---- Driver: emit the section header and call report_pump for both --------
print("\n" + "=" * 78)
print("PUMPS  (shared shaft, LOX-driven Ns)")
print("=" * 78)
print(f"  Shared shaft RPM    = {pump_design['RPM'].to('rpm'):~P}")
print(f"  Shared ω            = {pump_design['omega'].to('rad/s'):~P}")
print(f"  Ns_LOX (sweep var)  = {pump_design['Ns_LOX_star']:.2f}")
print(f"  η_LOX · η_fuel      = {pump_design['eta_product']*100:.2f}%")
print(f"  P_shaft_total       = {pump_design['P_shaft_total'].to('kW'):~P}")

report_pump(
    label       = "LOX PUMP",
    res         = pump_design['res_LOX'],
    head        = pump_design['H_LOX'],
    P_shaft     = pump_design['P_shaft_LOX'],
    eta_overall = pump_design['eta_LOX'],
    mdot        = mdot_ox + mdot_ox_gg_,
    rho         = rho_LOX,
)

report_pump(
    label       = "FUEL PUMP",
    res         = pump_design['res_fuel'],
    head        = pump_design['H_fuel'],
    P_shaft     = pump_design['P_shaft_fuel'],
    eta_overall = pump_design['eta_fuel'],
    mdot        = mdot_fuel + mdot_fl_gg_,
    rho         = rho_fuel,
)

print()

print("=" * 78)
print(f"  TURBINE  (partial-admission impulse, single stage)")
print("=" * 78)
rotor    = design['res']['rotor']
states   = design['res']['states']
admit    = design['res'].get('admission', {})
# ── Verbose design run at optimum ─────────────────────────────────────────
print("\nRunning verbose design at optimum point...")
reset_gg_gas()
kin_opt = design['kin']
design_t = forward_design_impulse(
    kin         = kin_opt,
    gas         = gg_gas,
    mdot        = design['mdot_gg'] * ureg('kg/s'),
    RPM         = design['RPM'] * ureg('rpm'),
    composition = gg_composition,
    **TURBINE_GEOM,
    verbose     = True,
)

# ---- Plot: 1 panel — blade passage (one blade + adjacent showing pitch) ---
moc_x = np.asarray(design['moc_x'])
moc_y = np.asarray(design['moc_y'])
pitch = float(rotor['_pitch_mm']) / 1000.0      # m

fig, ax = plt.subplots(figsize=(8, 7))
# Reference blade
ax.scatter(moc_x * 1000, moc_y * 1000, color='C0')
# Adjacent blade (translated by one pitch in y, the tangential direction)
ax.scatter(moc_x * 1000, (moc_y + pitch) * 1000, color='C1')

# Pitch annotation
y_min, y_max = (moc_y).min() * 1000, (moc_y + pitch).max() * 1000
x_left       = (moc_x).min() * 1000 - 1.0
ax.annotate('',
            xy=(x_left, (moc_y).max() * 1000 + 0.5),
            xytext=(x_left, (moc_y + pitch).min() * 1000 - 0.5),
            arrowprops=dict(arrowstyle='<->', color='gray'))
ax.text(x_left - 0.5,
        0.5 * ((moc_y).max() + (moc_y + pitch).min()) * 1000,
        f'pitch = {rotor["_pitch_mm"]:.2f} mm',
        rotation=90, va='center', ha='right', color='gray', fontsize=10)

ax.set_xlabel('Axial [mm]')
ax.set_ylabel('Tangential [mm]')
ax.set_title(
    f"Rotor blade passage  "
    f"(N={rotor['_N']}, R_mean={R_MEAN.to('inch').magnitude:.2f}\", "
    f"f_gg={design['f_gg']:.4f})"
)
ax.set_aspect('equal')
ax.grid(True, alpha=0.3)
ax.legend(loc='upper right')
plt.tight_layout()
plt.savefig('blade_passage.png', dpi=150)

# ---- Ordered blade perimeter + LE thickness shift -------------------------
import os

def ordered_blade_perimeter(moc_dict, LE_radius_m=0.0):
    """
    Correct perimeter order derived from segment endpoint analysis:

    Suction side LE → TE:
        wall_lower_in → lower_circle(rev) → wall_lower_out

    Pressure side TE → LE:
        straight_out(rev) → wall_upper_out(rev) → upper_circle(rev)
        → wall_upper_in(rev) → straight_in(rev)
    """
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
                xs_out.append(sx)
                ys_out.append(sy)
            else:
                prev_x = xs_out[-1][-1]
                prev_y = ys_out[-1][-1]
                # Check continuity — warn if gap is large
                gap = np.sqrt((sx[0]-prev_x)**2 + (sy[0]-prev_y)**2)
                if gap > 1e-6:
                    print(f"    WARNING: gap of {gap*1000:.4f} mm at segment junction {i}")
                xs_out.append(sx[1:])
                ys_out.append(sy[1:])
        return np.concatenate(xs_out), np.concatenate(ys_out)

    # Suction side: LE → TE along lower wall
    # wall_lower_in: (-4.548,0.526) → (-3.785,2.257)
    # lower_circle reversed: (-3.785,2.257) → ... → (3.785,2.257)  [NOTE: reversed]
    # wall_lower_out: (3.785,2.257) → (4.548,0.526)
    suction_segs = [
        seg('wall_lower_in'),
        seg('lower_circle', rev=True),
        seg('wall_lower_out'),
    ]

    # Pressure side: TE → LE along upper wall
    # straight_out reversed: (4.548,0.526) → (2.437,7.476)
    # wall_upper_out reversed: (2.444,7.451) → (2.289,7.755)  [close to straight_out rev end]
    # upper_circle reversed: (2.289,7.755) → ... → (-2.289,7.755)
    # wall_upper_in reversed: (-2.289,7.755) → (-2.444,7.451)
    # straight_in reversed: (-2.437,7.476) → (-4.548,0.526)  [back to LE]
    pressure_segs = [
        seg('straight_out',   rev=True),
        seg('wall_upper_out', rev=True),
        seg('upper_circle',   rev=True),
        seg('wall_upper_in',  rev=True),
        seg('straight_in',    rev=True),
    ]

    x_s, y_s = join(suction_segs)
    x_p, y_p = join(pressure_segs)

    # Full perimeter: suction LE→TE, then pressure TE→LE, then close
    x_full = np.concatenate([x_s, x_p, [x_s[0]]])
    y_full = np.concatenate([y_s, y_p, [y_s[0]]])

    if LE_radius_m > 0.0:
        dx = np.gradient(x_full)
        dy = np.gradient(y_full)
        ds = np.sqrt(dx**2 + dy**2)
        ds[ds < 1e-15] = 1e-15
        # CW polygon: outward normal = (-dy/ds, dx/ds)
        nx = -dy / ds
        ny =  dx / ds
        x_full = x_full + LE_radius_m * nx
        y_full = y_full + LE_radius_m * ny

    return x_full, y_full


# ---- Export for OnShape ---------------------------------------------------
script_dir   = os.path.dirname(os.path.abspath(__file__))
LE_radius_m  = float(rotor['LE_radius'].to('m').magnitude)

x_perim, y_perim = ordered_blade_perimeter(
    design['moc'],
    LE_radius_m = LE_radius_m,
)

# Single closed polygon — OnShape Import Curve traces points in file order
onshape_path = os.path.join(script_dir, 'blade_onshape.csv')
with open(onshape_path, 'w') as f:
    for x, y in zip(x_perim, y_perim):
        f.write(f"{x:.8f},{y:.8f}\n")
print(f"  Blade perimeter  → {onshape_path}")
print(f"  Points           : {len(x_perim)}")
print(f"  LE radius offset : {LE_radius_m*1000:.3f} mm")

# Also export un-shifted version so you can compare
raw_path = os.path.join(script_dir, 'blade_raw.csv')
x_raw, y_raw = ordered_blade_perimeter(
    design['moc'],
    LE_radius_m = 0.0,
)
# Thin the perimeter to ~80 points before export
N_target = 80
thin = max(1, len(x_perim) // N_target)
x_thin = x_perim[::thin]
y_thin = y_perim[::thin]
# Make sure last point closes back to first
if abs(x_thin[-1] - x_thin[0]) > 1e-10 or abs(y_thin[-1] - y_thin[0]) > 1e-10:
    x_thin = np.append(x_thin, x_thin[0])
    y_thin = np.append(y_thin, y_thin[0])


# ---- Export all segments as one CSV with blank-row separators ------------
import os

script_dir = os.path.dirname(os.path.abspath(__file__))

def get_seg(name, rev=False):
    x = np.asarray(moc_d['x_segments'][name], dtype=float)
    y = np.asarray(moc_d['y_segments'][name], dtype=float)
    if rev:
        return x[::-1].copy(), y[::-1].copy()
    return x.copy(), y.copy()

def snap_start(x, y, prev_x_end, prev_y_end):
    dx = prev_x_end - x[0]
    dy = prev_y_end - y[0]
    return x + dx, y + dy

moc_d = design['moc']

segments_ordered = [
    # Suction side LE → TE
    ('suction_le_wall',      'wall_lower_in',  False),
    ('suction_arc',          'lower_circle',   True),
    ('suction_te_wall',      'wall_lower_out', False),

    # Pressure side TE → LE
    ('pressure_te_straight', 'straight_out',   True),
    ('pressure_te_wall',     'wall_upper_out', True),
    ('pressure_arc',         'upper_circle',   False),
    ('pressure_le_wall',     'wall_upper_in',  True),
    ('pressure_le_straight', 'straight_in',    True),
]

# Build with snapped endpoints
built = []
for export_name, seg_name, rev in segments_ordered:
    x, y = get_seg(seg_name, rev)
    if built:
        x, y = snap_start(x, y, built[-1][0][-1], built[-1][1][-1])
    built.append((x, y))

# Write single CSV with blank row separators between segments
multi_path = os.path.join(script_dir, 'blade_all_segments.csv')
with open(multi_path, 'w') as f:
    for idx, ((export_name, seg_name, rev), (x, y)) in enumerate(zip(segments_ordered, built)):
        if idx > 0:
            f.write("\n")   # blank row separator
        for xi, yi in zip(x, y):
            f.write(f"{xi:.8f},{yi:.8f}\n")

print(f"  All segments → {multi_path}  "
      f"({sum(len(x) for x,y in built)} points, "
      f"{len(segments_ordered)} segments)")

# ---- Blade centroid for OnShape placement reference ---------------------
x_all_segs = np.concatenate([x for x, y in built])
y_all_segs = np.concatenate([y for x, y in built])

# Centroid of the closed polygon (shoelace formula)
def polygon_centroid(x, y):
    x = np.asarray(x)
    y = np.asarray(y)
    # Close polygon if not already closed
    if x[0] != x[-1] or y[0] != y[-1]:
        x = np.append(x, x[0])
        y = np.append(y, y[0])
    A = 0.5 * np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])
    Cx = np.sum((x[:-1] + x[1:]) * (x[:-1] * y[1:] - x[1:] * y[:-1])) / (6 * A)
    Cy = np.sum((y[:-1] + y[1:]) * (x[:-1] * y[1:] - x[1:] * y[:-1])) / (6 * A)
    return Cx, Cy

Cx, Cy = polygon_centroid(x_all_segs, y_all_segs)

print(f"\n  Blade centroid:")
print(f"    Cx = {Cx*1000:.4f} mm")
print(f"    Cy = {Cy*1000:.4f} mm")
print(f"    (negate these as X/Y offset in OnShape to center blade at origin)")


# ---- Off - Design ---------------------
stator = design_t['stator']
rotor  = design_t['rotor']
N_pts = 20
inlet = {"Pt": Pt0, "Tt": Tt_gg}
 
# Speed lines: 70% to 110%
speed_fracs = [0.40,0.50,0.60,0.70,0.80,0.90,1.00,1.10]
p2_hi = design_t['states']['Ps3']*2.5
p2_lo = design_t['states']['Ps3']*0.25
p2_vals  = np.linspace(p2_hi, p2_lo, N_pts)
all_curves = {}

for frac in speed_fracs:
        N_actual = design['RPM'] * frac
        RPM_frac = Q_(N_actual, 'rpm')
        print(f"\n{'='*55}")
        print(f"  {frac*100:.0f}% speed({N_actual:.0f} rpm)")
        print(f"{'='*55}")
        gas.TPX = Tt_gg.to('K').magnitude, Pt0.to('Pa').magnitude, gg_composition
        all_curves[(frac)] = build_performance_curve_impulse(
            stator, rotor, inlet, gg_gas, gg_composition,
            RPM_frac, p2_vals, N_pts
        )
        

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import numpy as np

fig, ax = plt.subplots(figsize=(9, 6))

colors = cm.tab10(np.linspace(0, 1, len(all_curves)))

for (frac, curve), color in zip(all_curves.items(), colors):
    if not curve:
        continue
    vr  = [pt["VR"]      for pt in curve]
    eta = [pt["eta"]*100 for pt in curve]
    ax.scatter(vr, eta, color=color, s=30, label=f"{frac*100:.0f}% speed", zorder=3)

ax.set_xlabel("Velocity ratio  U/C₂  (VR)", fontsize=12)
ax.set_ylabel("Total-to-static efficiency  η  (%)", fontsize=12)
ax.set_title("Off-design performance — η vs VR", fontsize=13)
ax.legend(title="Speed line", fontsize=10, title_fontsize=10)
ax.grid(True, linestyle="--", alpha=0.4)

plt.tight_layout()
plt.show()