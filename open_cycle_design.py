import numpy as np
from scipy.optimize import fsolve
import cantera as ct
from pint import UnitRegistry
import os
import matplotlib.pyplot as plt
def clear_terminal():
    if os.name == 'nt':
        _ = os.system('cls')
# ---------------- Pint setup ----------------

ureg = UnitRegistry()
Q_ = ureg.Quantity
clear_terminal()

def thermo_update_quantities(T_q, P_q, gas_solution):
    """
    Accepts T_q (Quantity), P_q (Quantity) or magnitudes.
    Updates Cantera gas (using magnitudes in K and Pa) and returns (gamma, R) as magnitudes.
    """
    # Ensure magnitudes for Cantera (Pa, K)
    T = (T_q.to('K').magnitude)
    P = (P_q.to('Pa').magnitude)

    # Update Cantera state
    gas_solution.TP = T, P

    cp = gas_solution.cp_mass   # J/kg/K (magnitude)
    cv = gas_solution.cv_mass
    gamma = float(cp / cv)
    R = float(ct.gas_constant / gas_solution.mean_molecular_weight)  # J/kg/K
    return gamma, Q_(R,'J/kg/K')

def Ae_Astar(Me):
    return (
        (1 / Me)
        * ((2 / (gamma + 1)) * (1 + (gamma - 1) / 2 * Me**2))
        ** ((gamma + 1) / (2 * (gamma - 1)))
        - e_e
    )

def cstar_func(gamma, R, T0):
    return np.sqrt(gamma * R.magnitude * T0.magnitude) / (
        gamma * np.sqrt((2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))
    ) * ureg("m/s")

# === Engine Input Parameters ===
target_thrust = Q_(845000, "newton")
OF = 2.35
P0c = Q_(1410, "psi").to("pascal")  # Chamber Pressure
Pa = Q_(101352.9, "pascal")
cstar_eff = 0.95
cf_eff = 0.95

Lstar = Q_(35, "inch").to("meter")  # L* (converted to meters)
e_c = 4  # contraction ratio
e_e = 16  # expansion ratio

Injector_Pressure = P0c / 0.85
Regen_Pressure = Injector_Pressure / 0.75
Tank_Pressure = Q_(50, "psi").to("pascal")

# === Fuel/Oxidizer Setup ===
fuel_type = "c12h26"  # RP-1 surrogate
oxidizer = "O2"       # LOX (idealized as gaseous)

# Cantera initialization
gas = ct.Solution("nDodecane_Reitz.yaml")
gas.set_equivalence_ratio(phi=1,
                                fuel=f"{fuel_type}:1.0",
                                oxidizer=f"{oxidizer}:1.0")
gas.TP = 300, P0c.magnitude
Y_fuel = gas.mass_fraction_dict().get(fuel_type, 0.0)
gas.equilibrate("HP")
OF_st = (1.0 - Y_fuel) / Y_fuel if Y_fuel > 0 else np.inf

gas.set_equivalence_ratio(phi=(OF_st/OF),
                                fuel=f"{fuel_type}:1.0",
                                oxidizer=f"{oxidizer}:1.0")
gas.TP = 300, P0c.magnitude
# Equilibrium at constant pressure (HP)
gas.equilibrate("HP")

# Extract properties from Cantera
T0c = Q_(gas.T, "kelvin")
gamma, R = thermo_update_quantities(T0c, P0c, gas)


cstar = cstar_eff * cstar_func(gamma, R, T0c)

Me = fsolve(Ae_Astar, 3)[0]

Pe = P0c * (1 + (gamma - 1) / 2 * Me**2) ** (-gamma / (gamma - 1))

cf = cf_eff * Q_(
    np.sqrt(
        ((2 * gamma ** 2) / (gamma - 1))
        * ((2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))
        * (1 - (Pe / P0c) ** ((gamma - 1) / gamma))
    ) + e_e * ((Pe - Pa) / P0c),
    "",
)

Nozzle_Cd = 0.94
A_throat = (1 / Nozzle_Cd) * (target_thrust / (cf * P0c))
mdot = (P0c * A_throat / cstar).to("kg/s")

# Geometry
D_throat = Q_(2 * np.sqrt(A_throat / np.pi), "meter")
A_exit = A_throat * e_e
D_exit = Q_(2 * np.sqrt(A_exit / np.pi), "meter")

# Mass Flow Rate Splits
fuel_mdot = mdot / (OF + 1)
ox_mdot = mdot - fuel_mdot

# === Print Output ===
print(f"Chamber Temperature (HP): {T0c:.2f}")
print(f"γ (gamma): {gamma:.4f}")
print(f"R: {R:.2f}")
print(f"c*: {cstar:.2f}")
print(f"Throat Diameter: {D_throat.to('mm'):.2f}")
print(f"Exit Diameter: {D_exit.to('mm'):.2f}")
print(f"Total Mass Flow: {mdot:.3f}")
print(f"Fuel Mass Flow: {fuel_mdot:.3f}")
print(f"Ox Mass Flow: {ox_mdot:.3f}")

# === Nozzle Geometry Parameters ===
# Using magnitudes for geometric calculations
Rt = (D_throat / 2).to("meter").magnitude  # throat radius [m]
Re = (D_exit / 2).to("meter").magnitude    # exit radius [m]
Rc = (np.sqrt(e_c) * Rt)                   # chamber radius ~ sqrt(contraction)*Rt
theta_contr = np.radians(45)               # inlet contraction angle [rad]

# Derived lengths and angles
Lnozz = 0.8 * Rt * (np.sqrt(e_e) - 1) / np.tan(np.radians(15))  # nozzle length [m]
theta_e = np.radians(6)       # exit angle [rad]
Upstream_Curve = 1.5 * Rt     # upstream circular radius [m]
Downstream_Curve = 0.382 * Rt # downstream circular radius [m]
theta_n = np.radians(26)      # nozzle divergence angle [rad]

# === Nozzle Contour Construction ===
# Upstream Arc
theta = np.linspace(-np.pi/2, -np.pi/2 - theta_contr, 100)
x1 = Upstream_Curve * np.cos(theta)
y1 = Upstream_Curve * np.sin(theta) + Upstream_Curve + Rt

# Downstream Arc
theta2 = np.linspace(-np.pi/2, -np.pi/2 + theta_n, 100)
x2 = Downstream_Curve * np.cos(theta2)
y2 = Downstream_Curve * np.sin(theta2) + Downstream_Curve + Rt

# Parabolic Nozzle Section (Rao-like)
m1 = np.tan(theta_n)
m2 = np.tan(theta_e)
C1 = y2[-1] - m1 * x2[-1]
C2 = Re - m2 * Lnozz
Qx = (C2 - C1) / (m1 - m2)
Qy = (m1 * C2 - m2 * C1) / (m1 - m2)
t = np.linspace(0, 1, 100)
x3 = ((1 - t)**2) * x2[-1] + 2 * (1 - t) * t * Qx + (t**2) * Lnozz
y3 = ((1 - t)**2) * y2[-1] + 2 * (1 - t) * t * Qy + (t**2) * Re

# Straight Contraction to Chamber
x4 = np.array([x1[-1], x1[-1] - (Rc - y1[-1]) / np.tan(theta_contr)])
y4 = np.array([y1[-1], Rc])

# Chamber Cylindrical Section
Vc = (Lstar.to('meter').magnitude) * (np.pi * Rt**2)  # simplified
Lc = 0.3 * Lnozz  # placeholder; should be computed from chamber volume if needed
x5 = np.array([x4[-1], x4[-1] - Lc])
y5 = np.array([y4[-1], y4[-1]])

# === Plot the Nozzle Contour ===
plt.figure(figsize=(8, 5))
plt.plot(x1, y1, 'k')
plt.plot(x2, y2, 'k')
plt.plot(x3, y3, 'k')
plt.plot(x4, y4, 'k')
plt.plot(x5, y5, 'k')
plt.xlabel("X (meters)")
plt.ylabel("Y (meters)")
plt.title("Nozzle Contour")
plt.xlim([-Lc, Lnozz])
plt.ylim([0, Re*1.1])
plt.gca().set_aspect('equal', 'box')
plt.grid(True)
plt.show()
