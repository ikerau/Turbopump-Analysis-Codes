import pint
import numpy as np
import os
import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
from scipy.optimize import fsolve, brentq, least_squares
def clear_terminal():
    if os.name == 'nt':
        _ = os.system('cls')
# ---------------- Pint setup ----------------
from units import Q_, ureg
clear_terminal()

# --- Hydrodynamic Functions --- #

def colebrook_white(Re, epsilon, D):
    fun = lambda f: (
        1 / np.sqrt(f)
        + 2.0 * np.log10((epsilon / (3.7 * D)) + (2.51 / (Re*np.sqrt(f))))
    )
    f_initial = 0.02
    f_solution = fsolve(fun, f_initial)[0]
    return f_solution

def darcy_weisbach(L, D, V, rho, mu, roughness=0):
    Re = (rho * V * D) / mu
    f = colebrook_white(Re, roughness, D)
    delta_P = f * (L / D) * (0.5 * rho * V**2)
    return delta_P

def Ns_to_N(Ns, Q, NPSH):
    N = Ns * (NPSH.to('ft')**0.75) / (Q.to('gallon/minute')**0.5)
    return Q_(N.magnitude,'rpm')

# ═══════════════════════════════════════════════════════════════════════════════
#  INPUTS
# ═══════════════════════════════════════════════════════════════════════════════

fluid_name      = 'Oxygen'
T_tank          = Q_(90,  'K')
P_tank          = Q_(50,      'psi')
mdot            = Q_(1.802,   'kg/s')
head_rise       = Q_(517.181, 'm')
tip_clearance   =Q_(0.005, 'inch')
back_clearance  =Q_(0.005, 'inch') 
feedline_L_D    = 10
pipe_roughness  = Q_(8e-7,    'm')         # drawn tubing
disk_roughness = Q_(0.0, 'm')
blade_thickness = Q_(1.5,  'mm')
g               = Q_(9.81,    'm/s^2')
n_blades        = 8
n_splitters     = 0
n_blades_total = n_blades + n_splitters
Cm_inducer      = Q_(5,      'm/s')
diffuser_A_ratio = 4.0
Nss =            Q_(7500,'rpm*(gallon/min)**0.5/ft**0.75')

# ═══════════════════════════════════════════════════════════════════════════════
#  FLUID PROPERTIES
# ═══════════════════════════════════════════════════════════════════════════════

p_tank_pa  = float(P_tank.to('Pa').magnitude)
t_tank_k   = float(T_tank.to('K').magnitude)

rho        = Q_(CP.PropsSI('D', 'T', t_tank_k, 'P', p_tank_pa, fluid_name), 'kg/m^3')
mu         = Q_(CP.PropsSI('V', 'T', t_tank_k, 'P', p_tank_pa, fluid_name), 'Pa*s')
p_vapor    = Q_(CP.PropsSI('P', 'T', t_tank_k, 'Q', 0,         fluid_name), 'Pa')

# ═══════════════════════════════════════════════════════════════════════════════
#  VOLUME FLOW AND UNIT CONVERSIONS
# ═══════════════════════════════════════════════════════════════════════════════

Q      = (mdot / rho).to('m^3/s')
Q_gpm  = Q.to('gallon/min')
H_ft   = head_rise.to('ft')


impeller = {
    'rho':              rho,
    'mu':               mu,
    'p_vapor':          p_vapor,
    'mdot':             mdot,
    'Q':                Q,
    'head_rise':        head_rise,
    'g':                g,
    'RPM':              None,
    'omega':            None,
    'tip_clearance':    tip_clearance,
    'blade_thickness':  blade_thickness,
    'n_blades':         n_blades,
    'n_splitters':      n_splitters,
    'Cm_inducer':       Cm_inducer,
    'Nss_target':       Nss,
    'feedline_L_D':     feedline_L_D,
    'pipe_roughness':   pipe_roughness,
    'diffuser_A_ratio': diffuser_A_ratio,
    'back_clearance' : back_clearance,
    'disk_roughness' : disk_roughness,
}

def brumfield_criterion(Nss, hub_to_tip, Q, N):
    Nss_prime = Nss / np.sqrt(1 - hub_to_tip**2)
    
    def K(phi):
        return (2*phi**2)/(1 - 2*phi**2)
    
    def phi_opt_func(phi):
        return 5055 / (np.sqrt(K(phi))*(1 + K(phi))**0.25) - Nss_prime.magnitude
    
    phi_guess = 0.1
    phi_opt = fsolve(phi_opt_func, phi_guess)[0]
    D = 0.37843 * ((Q.to('gallon/minute'))/(N.to('rpm')*phi_opt*(1 - hub_to_tip**2)))**(1/3)
    return phi_opt, Q_(D.magnitude, 'ft')


def barske_pump(impeller):
    """
    Barske partial emission pump forward design.
    Iterates U2 until H_hydraulic == head_rise.

    Head model: Larjola et al. (1993) / Lobanoff & Ross (1992)
      H_vortex  = (k1*U2)²/2g              forced vortex static head
      H_net     = 2*H_vortex - k_loss*(v_throat)²/2g - losses
      k1        = Larjola Eq. 9             fluid angular velocity ratio
      k2        = Larjola Eq. 10            throat velocity coefficient
      k_loss    = 1 - η_d*(1-1/AR²)        net throat + diffuser term

    Geometry:
      b2 = d1   (exit blade height = throat diameter)
      b1 sized from fixed Cm_inducer (axial inlet velocity)
    """
    # ── Unpack ────────────────────────────────────────────────────────────────
    rho             = impeller['rho']
    mu              = impeller['mu']
    Q               = impeller['Q']
    head_rise       = impeller['head_rise']
    blade_thickness = impeller['blade_thickness'].to('m')
    g               = impeller['g']
    omega           = impeller['omega']
    n_blades        = impeller['n_blades']
    n_splitters     = impeller['n_splitters']
    pipe_roughness  = impeller['pipe_roughness']
    tip_clearance   = impeller['tip_clearance'].to('m')
    back_clearance  = impeller['back_clearance'].to('m')
    n_blades_total  = n_blades + n_splitters
    eta_d           = impeller.get('eta_d', 0.8)
    AR              = impeller['diffuser_A_ratio']
    disk_roughness  = impeller['disk_roughness']
    mdot            = impeller['mdot']
    Cm_in           = impeller['Cm_inducer'].to('m/s')   # fixed axial inlet velocity

    k_loss = 1.0 - eta_d * (1.0 - 1.0 / AR**2)

    # ── Seed U2 ───────────────────────────────────────────────────────────────
    U2 = ((g * head_rise / 0.75) ** 0.5).to('m/s')

    converged  = False
    head_error = float('nan')

    # Safe defaults
    D1 = D2 = b1 = b2 = d1 = A_throat = D_hyd = None
    U1 = Cm1 = Cm2 = W1 = W2 = C_theta2 = v_fluid = v_throat = None
    k1 = k2 = phi_throat = None
    H_vortex = H_throat = H_losses = H_hydraulic = None
    h_inc = h_friction = h_rec = h_lk = h_disk = None
    P_disk_W = passage_pitch = kRR = mdot_lk = Q_lk = None

    for outer in range(200):

        D2 = (2 * U2 / omega).to('m')
        R2 = (D2 / 2).to('m')

        # ── k1/k2 convergence — iterate on r_ratio ────────────────────────
        # Seed r_ratio from D1/D2 = 0.5 guess
        r_ratio = 0.5
        inner_ok = False

        for _ in range(50):
            k1 = 1.055 * (1.0 - 1.0/n_blades**0.903) \
                       * (1.0 - r_ratio**4.401)
            k2 = 1.42  * (1.0 - 1.0/n_blades**0.49)

            if not np.isfinite(k1) or k1 <= 0:
                break

            phi_throat = k2 * k1
            v_fluid    = (k1 * U2).to('m/s')
            H_vortex   = (v_fluid**2 / (2 * g)).to('m')

            H_vortex_val = float(H_vortex.to('m').magnitude)
            if not np.isfinite(H_vortex_val) or H_vortex_val <= 0:
                break

            # ── Throat from Larjola Eq. 8 ─────────────────────────────────
            # q_v = k2 * n_dif * pi * (d1/2)^2 * k1 * U2
            # → d1 = 2 * sqrt(Q / (k2 * n_dif * pi * k1 * U2))
            d1_sq  = (Q / (k2 * 1 * np.pi * k1 * U2)).to('m^2')
            if float(d1_sq.to('m^2').magnitude) <= 0:
                break
            d1       = (2 * d1_sq ** 0.5).to('m')
            A_throat = (np.pi * (d1/2)**2).to('m^2')

            # ── b2 = d1 (throat matching) → Cm2 ──────────────────────────────────
            b2    = d1
            denom = (np.pi * D2 - n_blades_total * blade_thickness)
            if float(denom.to('m').magnitude) <= 0:
                break
            Cm2 = (Q / (b2 * denom)).to('m/s')

            # ── Inlet: Cm1 = Cm2, D1 from circular area ──────────────────────────
            Cm1 = Cm2
            Ainducer  = (Q / Cm_in).to('m^2')
            D1  = (2 * (Ainducer / np.pi) ** 0.5).to('m')

            # ── D1/D2 floor — clamp D1 if it falls below minimum ratio ───────────
            D1_D2_min = impeller.get('D1_D2_min', 0.35)
            D1_floor  = (D1_D2_min * D2).to('m')
            if float(D1.to('m').magnitude) < float(D1_floor.to('m').magnitude):
                D1  = D1_floor

            # ── b1 from annular continuity at D1 ─────────────────────────────────
            b1_denom = (np.pi * D1 - n_blades * blade_thickness)
            A1  = (Q / Cm1).to('m^2')
            if float(b1_denom.to('m').magnitude) <= 0:
                break
            b1 = (A1 / b1_denom).to('m')

            # Guard
            D1_val = float(D1.to('m').magnitude)
            D2_val = float(D2.to('m').magnitude)
            b1_val = float(b1.to('m').magnitude)
            b2_val = float(b2.to('m').magnitude)

            if (not np.isfinite(D1_val) or D1_val <= 0 or
                not np.isfinite(b1_val) or b1_val <= 0 or
                D1_val >= D2_val):
                break

            R1 = D1 / 2
            U1 = (omega * R1).to('m/s')
            W1 = ((Cm1**2 + U1**2) ** 0.5).to('m/s')

            # ── Update r_ratio ────────────────────────────────────────────
            r_ratio_new = float(np.clip(
                (R1 / R2).to('').magnitude, 0.0, 0.95))
            if abs(r_ratio_new - r_ratio) < 1e-6:
                inner_ok = True
                break
            r_ratio = r_ratio_new

        if not inner_ok:
            break

        # ── Final derived quantities ──────────────────────────────────────
        phi_throat    = k2 * k1
        sigma         = k1
        v_fluid       = (k1 * U2).to('m/s')
        H_vortex      = (v_fluid**2 / (2 * g)).to('m')
        v_throat      = (Q / A_throat).to('m/s')
        passage_pitch = (np.pi * D2 / n_blades_total).to('m')
        C_theta2      = (sigma * U2).to('m/s')
        W_theta2      = (C_theta2 - U2).to('m/s')
        W2            = ((Cm2**2 + W_theta2**2) ** 0.5).to('m/s')
        W_mean        = ((W1 + W2) / 2).to('m/s')

        # ── Incidence loss ────────────────────────────────────────────────
        f_inc = 0.7
        h_inc = (f_inc * U1**2 / (2 * g)).to('m')

        # ── Surface friction — Castro Owusu-Manu Eq. 3-4 ──────────────────
        D_hyd     = (2 * b2 * passage_pitch / (b2 + passage_pitch)).to('m')
        L_passage = (np.pi * (D2 - D1) / 4).to('m')
        Re_sch    = float((W_mean * L_passage / (mu/rho)).to('').magnitude)
        eps_r     = float((pipe_roughness / L_passage).to('').magnitude)
        if not np.isfinite(Re_sch) or Re_sch <= 0:
            break
        cf         = 1.0 / (0.136 - 2.0*np.log10(eps_r + 5.12/Re_sch))**2.15
        b2_star    = float((b2 / D2).to('').magnitude)
        cd         = (cf + 0.0015) * (1.1 + 4.0 * b2_star)
        h_friction = (cd * (L_passage / D_hyd) * W_mean**2 / (2 * g)).to('m')

        # ── Recirculation (zero at design point) ──────────────────────────
        h_rec = Q_(0.0, 'm')

        # ── Disk friction — Gülich §3.6 ───────────────────────────────────
        nu_val   = float((mu / rho).to('m^2/s').magnitude)
        omega_si = float(omega.to('rad/s').magnitude)
        R2_m     = float(R2.to('m').magnitude)
        R1_m     = float(R1.to('m').magnitude)
        S        = float(back_clearance.to('m').magnitude)
        ka       = float(disk_roughness.to('m').magnitude)
        rho_val  = float(rho.to('kg/m^3').magnitude)

        Re_disk  = omega_si * R2_m**2 / nu_val
        S_over_R = S / R2_m

        if Re_disk < 1e5:
            Re_lam = 1.87 * (R2_m / S)**7.8
            if Re_disk <= Re_lam:
                kRR_smooth = np.pi * S / (2 * Re_disk * R2_m)
            else:
                kRR_smooth = 0.925 * S_over_R**0.5 / Re_disk**0.1
        else:
            kRR_smooth = 0.0255 * S_over_R**0.1 / Re_disk**0.2

        log_smooth = np.log10(5.12 / Re_disk)
        log_rough  = np.log10(5.12 / Re_disk + ka / R2_m)
        fR         = (log_smooth / log_rough)**2.15
        kRR        = kRR_smooth * fR

        P_disk_val = kRR * rho_val * omega_si**3 * R2_m**5 \
                   * (1.0 - (R1_m/R2_m)**5)
        if not np.isfinite(P_disk_val):
            break
        P_disk_W = Q_(P_disk_val, 'W')
        h_disk   = (P_disk_W / (rho * Q * g)).to('m')

        # ── Leakage ───────────────────────────────────────────────────────
        z_eff    = n_blades + n_splitters * 0.7
        b_bar    = ((b1 + b2) / 2).to('m')
        r_bar    = ((R1 + R2) / 2).to('m')
        L_mer    = (R2 - R1).to('m')
        mdot_val = (rho * Q).to('kg/s')

        dP_lk   = (mdot_val * (R2 * C_theta2)
                 / (z_eff * r_bar * b_bar * L_mer)).to('Pa')
        U_lk    = (0.8 * (2 * dP_lk / rho) ** 0.5).to('m/s')
        mdot_lk = (rho * z_eff * tip_clearance * L_mer * U_lk).to('kg/s')
        h_lk    = (mdot_lk * U_lk * U2 / (2 * mdot * g)).to('m')

        # ── Head budget ───────────────────────────────────────────────────
        H_throat    = (k_loss * v_throat**2 / (2 * g)).to('m')
        H_losses    = (h_inc + h_friction + h_rec + h_lk).to('m')
        H_hydraulic = (2 * H_vortex - H_throat - H_losses).to('m')

        H_hyd_val = float(H_hydraulic.to('m').magnitude)
        if not np.isfinite(H_hyd_val) or H_hyd_val <= 0:
            break

        head_error = float(
            ((H_hydraulic - head_rise) / head_rise).to('').magnitude)
        if not np.isfinite(head_error):
            break

        if abs(head_error) < 1e-6:
            converged = True
            break

        U2 = (U2 * (float(head_rise.to('m').magnitude)
                  / H_hyd_val) ** 0.5).to('m/s')

    # ── Early exit guard ──────────────────────────────────────────────────────
    if not converged or any(v is None for v in [D1, D2, b1, b2, d1, U1, U2,
                                                 Cm1, Cm2, W1, W2, C_theta2,
                                                 H_hydraulic, P_disk_W]):
        return {k: Q_(float('nan'), 'm') for k in [
            'U1','U2','Cm1','Cm2','W1','W2','C_theta2','v_fluid','v_throat',
            'D1','D2','b1','b2','d1','A_throat','D_hyd','H_vortex','H_throat',
            'h_inc','h_friction','h_rec','h_lk','h_disk','H_losses',
            'H_hydraulic','P_hydraulic','P_disk','P_shaft','Q_leak',
        ]} | {
            'k1': float('nan'), 'k2': float('nan'),
            'phi_throat': float('nan'), 'kRR': float('nan'),
            'eta_h': float('nan'), 'eta_v': float('nan'),
            'eta_m': float('nan'), 'eta_tt': float('nan'),
            'head_error': float('nan'), 'converged': False,
            'k_loss': float(k_loss), 'eta_d': float(eta_d),
        }

    # ── Volumetric efficiency and power ───────────────────────────────────────
    Q_lk  = (mdot_lk / rho).to('m^3/s')
    Q_t   = (Q + Q_lk).to('m^3/s')
    eta_v = float((Q / Q_t).to('').magnitude)

    P_hydraulic = (rho * g * Q * H_hydraulic).to('W')
    P_euler     = (rho * Q_t * k1 * U2**2).to('W')
    P_shaft     = (P_euler + P_disk_W).to('W')

    eta_h  = float((P_hydraulic / P_euler).to('').magnitude)
    eta_m  = float((P_euler / P_shaft).to('').magnitude)
    eta_tt = float((P_hydraulic / P_shaft).to('').magnitude)

    return {
        'U1':           U1,
        'U2':           U2,
        'Cm1':          Cm1,
        'Cm2':          Cm2,
        'W1':           W1,
        'W2':           W2,
        'C_theta2':     C_theta2,
        'v_fluid':      v_fluid,
        'v_throat':     v_throat,
        'k1':           k1,
        'k2':           k2,
        'phi_throat':   phi_throat,
        'D1':           D1,
        'D2':           D2,
        'b1':           b1,
        'b2':           b2,
        'd1':           d1,
        'A_throat':     A_throat,
        'D_hyd':        D_hyd,
        'H_vortex':     H_vortex,
        'H_throat':     H_throat,
        'h_inc':        h_inc,
        'h_friction':   h_friction,
        'kRR':          kRR,
        'h_rec':        h_rec,
        'h_disk':       h_disk,
        'H_losses':     H_losses,
        'H_hydraulic':  H_hydraulic,
        'head_error':   head_error,
        'converged':    converged,
        'h_lk':         h_lk,
        'eta_h':        eta_h,
        'eta_v':        eta_v,
        'eta_m':        eta_m,
        'eta_tt':       eta_tt,
        'P_hydraulic':  P_hydraulic,
        'P_disk':       P_disk_W,
        'P_shaft':      P_shaft,
        'Q_leak':       Q_lk,
        'k_loss':       k_loss,
        'eta_d':        eta_d,
        'b2_d1_ratio':  float((b2/d1).to('').magnitude),
    }


