# Turbopump Meanline Design Tool

Excel-driven open-cycle rocket turbopump sizing tool. Edit parameters in
`Turbo_Meanline.xlsm`, click **Run Design**, and results appear in three
output sheets automatically.

---

## What it does

Given propellant flow rates and pressures, the tool sizes:

- **LOX and fuel pumps** — Barske partial-emission centrifugal design
- **Gas generator** — Cantera equilibrium thermodynamics (HP equilibration)
- **Impulse turbine** — partial-admission meanline with MOC blade profiling
- **Structural margins** — rotating disk (Lamé) and blade root bending/centrifugal stress

---

## Prerequisites

Python 3.11+ with the following packages:

```
cantera    3.1
CoolProp   7.2
pint       0.25
openpyxl   3.1
numpy      2.3
scipy      1.16
matplotlib 3.10
pywin32            # one-time setup only
```

Install with:

```
pip install cantera CoolProp pint openpyxl numpy scipy matplotlib pywin32
```

> **Cantera mechanism files** — `ethanol_marinov.yaml` must be in this folder
> (already included).  For dodecane fuel, `nDodecane_Reitz.yaml` must also be
> present — download it from the
> [Cantera GitHub data directory](https://github.com/Cantera/cantera/tree/main/data)
> and place it here.

---

## One-time setup

Run once to embed the **Run Design** button inside the Excel workbook:

```
python setup_macro.py
```

Before running, enable VBA project access in Excel:

> File → Options → Trust Center → Trust Center Settings →
> Macro Settings → check **"Trust access to the VBA project object model"**

This creates `Turbo_Meanline.xlsm`. Open it, click **Enable Macros** when
prompted, and you are ready to use the tool.

---

## Daily use

1. Open `Turbo_Meanline.xlsm`
2. Edit values in the **Inputs** sheet
3. Click **Run Design**
4. Results appear in **System**, **Pump Results**, and **Turbine Results**

The script also writes two blade profile CSV files to this folder:
`blade_onshape.csv` and `blade_all_segments.csv`.

A run log is saved to `turbopump_run.log` — open it if anything goes wrong.

---

## Input parameters

All inputs live in the **Inputs** sheet, column B. Section headers (grey rows
starting with `#`) are comments and are ignored by the script.

### Engine

| Parameter | Units | Description |
|---|---|---|
| `Pt0` | psi | Main chamber total pressure |
| `mdot_ox` | kg/s | LOX mass flow rate |
| `mdot_fuel` | kg/s | Fuel mass flow rate |
| `T_lox` | K | LOX tank temperature |
| `T_fuel` | K | Fuel tank temperature |
| `P_tank` | psi | Tank pressure (pre-pump) |

### Pressure schedule

| Parameter | Units | Description |
|---|---|---|
| `injector_dp_ox` | psi | LOX injector ΔP |
| `injector_dp_fuel` | psi | Fuel injector ΔP |
| `regen_dp` | psi | Regenerative cooling ΔP |
| `line_loss` | psi | Feed-line pressure loss |

### Gas generator

| Parameter | Units | Description |
|---|---|---|
| `T_gg_target` | K | GG combustion temperature target |
| `f_gg` | — | GG flow fraction of total propellant flow |
| `K_p` | — | GG inlet pressure ratio (P_GG = K_p × Pt0) |
| `choked_gg` | 0/1 | 1 = choked dump nozzle, 0 = unchoked |
| `fuel_type` | — | `ethanol` or `dodecane` |
| `ethanol_mass_frac` | — | Ethanol mass fraction (ethanol fuel only, e.g. 0.98) |

### f_gg sweep (optional)

Set `sweep_f_gg = 1` to scan a range of GG flow fractions and find the
minimum feasible value. The script sweeps from `f_gg_start` to `f_gg_stop`
in steps of `f_gg_step`, stopping at the first point that satisfies all
pressure ratio, disk stress, and blade stress constraints.

| Parameter | Units | Description |
|---|---|---|
| `sweep_f_gg` | 0/1 | Enable sweep (overrides `f_gg` above) |
| `f_gg_start` | — | Sweep lower bound |
| `f_gg_stop` | — | Sweep upper bound |
| `f_gg_step` | — | Sweep step size |

### Pump geometry

| Parameter | Units | Description |
|---|---|---|
| `Ns_LOX` | rpm·gpm⁰·⁵/ft⁰·⁷⁵ | LOX pump specific speed (US units) |
| `n_blades` | — | Impeller blade count |
| `n_splitters` | — | Splitter blade count |
| `blade_thickness` | mm | Blade thickness |
| `diffuser_A_ratio` | — | Diffuser area ratio |
| `D1_D2_min` | — | Minimum inlet/outlet diameter ratio |
| `Nss_target` | rpm·gpm⁰·⁵/ft⁰·⁷⁵ | Suction specific speed target |
| `Cm_inducer` | m/s | Inducer meridional velocity |
| `tip_clearance` | inch | Impeller tip clearance |
| `back_clearance` | inch | Back-face clearance |
| `pipe_roughness` | m | Feed-line wall roughness |
| `feedline_L_D` | — | Feed-line L/D ratio |
| `seal_power` | W | Shaft seal mechanical power loss |

### Turbine geometry

| Parameter | Units | Description |
|---|---|---|
| `R_MEAN` | inch | Turbine mean radius |
| `alpha2_start` | deg | Nozzle exit angle sweep start |
| `alpha2_stop` | deg | Nozzle exit angle sweep stop |
| `alpha2_n` | — | Number of alpha2 grid points (set to 1 for fixed angle) |
| `phi_nozzle` | — | Nozzle velocity coefficient |
| `AR_rotor` | — | Rotor aspect ratio (span/axial chord) |
| `AR_nozzle` | — | Nozzle throat aspect ratio |
| `Z_rotor` | — | Rotor Zweifel number target |
| `tip_percent` | — | Tip clearance as fraction of blade span |
| `epsilon` | — | Admission fraction (0 = auto from `H_MIN_MM`) |
| `H_MIN_MM` | mm | Minimum manufacturable blade height (used when epsilon = 0) |

At each f_gg point the script sweeps alpha2 from `alpha2_start` to
`alpha2_stop` and selects the nozzle angle with the highest partial-admission
efficiency that passes all constraints. Set `alpha2_n = 1` and
`alpha2_start = alpha2_stop` to fix the angle instead.

### Materials (15-5 PH H900)

| Parameter | Units | Description |
|---|---|---|
| `YIELD_RT` | ksi | Yield strength at room temperature |
| `ULTIMATE_RT` | ksi | Ultimate strength at room temperature |
| `SF_YIELD` | — | Safety factor on yield |
| `SF_ULT` | — | Safety factor on ultimate |
| `KT_BLADE` | — | Blade root stress concentration factor |
| `SHAFT_BORE_R` | m | Shaft bore radius (inner disk radius) |

---

## Output sheets

### System
Overview of the design point: total flow splits, GG thermodynamic state
(MR, temperature, gamma, top species), shaft speed and power, and turbine
performance (PR, efficiency, specific work).

### Pump Results
Full Barske pump geometry for both LOX and fuel pumps: impeller diameters,
blade angles, velocity triangles, head budget, power breakdown, and
efficiency components.

### Turbine Results
Impulse turbine kinematics (velocity triangles), performance (eta_tt,
eta_partial, PR), annulus geometry (blade count, chord, pitch, admission
fraction), and structural margins for both the rotating disk and blade root.

---

## Switching fuels

Change the `fuel_type` cell in the Inputs sheet:

| Value | Propellant | CoolProp fluid | Cantera mechanism |
|---|---|---|---|
| `ethanol` | Ethanol/water mix | HEOS mixture | `ethanol_marinov.yaml` |
| `dodecane` | n-Dodecane (RP-1 surrogate) | `n-Dodecane` | `nDodecane_Reitz.yaml` |

For ethanol, `ethanol_mass_frac` sets the mass fraction (e.g. 0.98 = 98 % ethanol / 2 % water).

---

## Files in this folder

| File | Purpose |
|---|---|
| `turbopump_meanline.py` | Main design script |
| `Turbo_Meanline.xlsm` | Working Excel file (inputs + results + button) |
| `Turbo_Meanline.xlsx` | Backup inputs-only workbook (no macros) |
| `setup_macro.py` | One-time tool to embed VBA button in the workbook |
| `turbopump_macro.bas` | VBA source for the Run Design button |
| `BARSKE_NEW.py` | Barske partial-emission pump library |
| `forward_design.py` | Impulse turbine meanline library |
| `moc_blade.py` | Method-of-characteristics blade profiler |
| `off_design.py` | Off-design turbine library (not used here) |
| `units.py` | Pint unit registry |
| `ethanol_marinov.yaml` | Cantera ethanol combustion mechanism |
| `blade_onshape.csv` | Blade profile export for CAD (written each run) |
| `blade_all_segments.csv` | Full blade perimeter export (written each run) |
| `turbopump_run.log` | Console output from the last macro run |
