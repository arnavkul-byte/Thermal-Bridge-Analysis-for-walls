# 🌡️ 2D Thermal Bridge Analyser

> **A high-fidelity, interactive finite-difference simulation of heat conduction through composite wall assemblies — with real-time visualisation, parametric control, and quantitative thermal-performance metrics.**

---

## Table of Contents

- [Overview](#overview)
- [Physical Model](#physical-model)
  - [Wall Stratigraphy](#wall-stratigraphy)
  - [Governing Equations](#governing-equations)
  - [Boundary Conditions](#boundary-conditions)
  - [Material Properties](#material-properties)
- [Numerical Methods](#numerical-methods)
  - [Spatial Discretisation](#spatial-discretisation)
  - [Steady-State Solver — SOR](#steady-state-solver--successive-over-relaxation-sor)
  - [Transient Solver — Explicit FTCS](#transient-solver--explicit-ftcs)
  - [Harmonic Interface Conductance](#harmonic-interface-conductance)
  - [Heat Flux Computation](#heat-flux-computation)
- [Thermal Metrics](#thermal-metrics)
  - [Effective U- and R-Values](#effective-u--and-r-values)
  - [1-D Reference Models](#1-d-reference-models)
  - [Thermal Bridge Penalty](#thermal-bridge-penalty)
  - [Dew-Point and Condensation Risk](#dew-point-and-condensation-risk)
- [Features](#features)
- [Installation](#installation)
- [Usage](#usage)
- [Interactive Controls](#interactive-controls)
- [Visualisation Panels](#visualisation-panels)
- [Export Report](#export-report)
- [Project Structure](#project-structure)
- [Scientific Background](#scientific-background)
- [Limitations and Assumptions](#limitations-and-assumptions)
- [Contributing](#contributing)
- [License](#license)

---

## Overview

Thermal bridges — localised regions of elevated thermal conductance in a building envelope — are responsible for disproportionate heat loss, surface condensation, and structural moisture damage. Accurately resolving their impact requires full **two-dimensional heat-transfer analysis** rather than the simplified 1-D series/parallel resistance methods found in most energy-code compliance tools.

This simulator models a representative cross-section of a North-American light-frame wall assembly. It solves the 2-D steady-state (and optionally transient) heat equation on a structured finite-difference grid, renders live colour maps of temperature and heat flux, and computes quantitative performance indicators including effective U-value, R-value, and the percentage penalty attributable to the thermal bridge.

The tool is intended for **building science researchers, thermal engineers, architecture students,** and anyone interested in the physics of heat flow through heterogeneous construction assemblies.

---

## Physical Model

### Wall Stratigraphy

The wall is modelled as a 1-D sequence of homogeneous layers traversed left-to-right (interior → exterior), with the stud running perpendicular to the heat-flow direction:

```
Interior air          h_in (convective resistance)
│
├── Gypsum board       12.7 mm   k = 0.160 W/(m·K)
│
├── Cavity             88.9 mm   filled with selectable insulation
│   └── Stud           41.3 mm   steel (k = 50) or wood (k = 0.12)
│
├── OSB sheathing      11.1 mm   k = 0.130 W/(m·K)
│
├── XPS continuous     0–75 mm   k = 0.029 W/(m·K)   [optional]
│
└── Vinyl cladding      9.5 mm   k = 0.160 W/(m·K)
│
Exterior air          h_out (convective resistance)
```

The stud is modelled as an **I-section** (flanges + web) centred within the cavity bay, capturing the 3-D nature of modern structural steel studs with thin flanges and a slotted web, all within the 2-D cross-sectional slice.

### Governing Equations

For a heterogeneous, isotropic medium the steady-state heat equation is:

$$\nabla \cdot \left[ k(\mathbf{x})\, \nabla T(\mathbf{x}) \right] = 0 \quad \text{in } \Omega$$

where $k(\mathbf{x})\ [\text{W m}^{-1}\text{K}^{-1}]$ is the spatially varying thermal conductivity and $T(\mathbf{x})\ [\text{°C}]$ is the temperature field.

The transient generalisation is:

$$\rho(\mathbf{x})\, c_p(\mathbf{x})\, \frac{\partial T}{\partial t} = \nabla \cdot \left[ k(\mathbf{x})\, \nabla T \right]$$

where $\rho\ [\text{kg m}^{-3}]$ is density and $c_p\ [\text{J kg}^{-1}\text{K}^{-1}]$ is specific heat capacity.

### Boundary Conditions

| Boundary | Type | Expression |
|---|---|---|
| Left face (interior) | Robin (convective) | $-k\,\partial T/\partial x = h_\text{in}(T_\text{in} - T)$ |
| Right face (exterior) | Robin (convective) | $-k\,\partial T/\partial x = h_\text{out}(T - T_\text{out})$ |
| Top / Bottom edges | Neumann (adiabatic) | $\partial T/\partial y = 0$ |

The Robin boundary condition is implemented via a **ghost-node finite-difference approximation**, yielding:

$$T_\text{boundary} = \frac{h\,\Delta x\,T_\infty + k\,T_\text{interior}}{h\,\Delta x + k}$$

This avoids the need for explicit surface-node special-casing and allows the same vectorised SOR kernel to operate on the full interior.

### Material Properties

All nine materials stored in the `MAT` dictionary carry three properties: `(k [W/(m·K)],  ρ [kg/m³],  c_p [J/(kg·K)])`.

| Material | k (W/m·K) | ρ (kg/m³) | c_p (J/kg·K) |
|---|---|---|---|
| Gypsum board | 0.160 | 784 | 1090 |
| Glass-fibre batt | 0.040 | 15 | 840 |
| Spray polyurethane foam | 0.026 | 30 | 1400 |
| Mineral wool | 0.033 | 100 | 840 |
| Steel (stud) | 50.0 | 7800 | 502 |
| Wood (stud) | 0.120 | 550 | 2300 |
| OSB sheathing | 0.130 | 600 | 1700 |
| XPS rigid foam | 0.029 | 35 | 1450 |
| Vinyl cladding | 0.160 | 1400 | 900 |

---

## Numerical Methods

### Spatial Discretisation

The domain $\Omega = [0, L_x] \times [0, L_y]$ is discretised on a **uniform Cartesian grid** with $N_x = 100$ columns and $N_y = 80$ rows, giving cell spacings:

$$\Delta x = \frac{L_x}{N_x - 1}, \quad \Delta y = \frac{L_y}{N_y - 1}$$

The total horizontal extent $L_x$ is computed from the sum of all active layer thicknesses and updates automatically when parameters change.

### Steady-State Solver — Successive Over-Relaxation (SOR)

The discretised steady-state equation at interior node $(j,\,i)$ is:

$$\frac{k_e\,(T_{j,\,i+1} - T_{j,\,i}) - k_w\,(T_{j,\,i} - T_{j,\,i-1})}{\Delta x^2} + \frac{k_n\,(T_{j+1,\,i} - T_{j,\,i}) - k_s\,(T_{j,\,i} - T_{j-1,\,i})}{\Delta y^2} = 0$$

Rearranging for the Gauss-Seidel update and applying the SOR relaxation factor $\omega = 1.5$:

$$T_{j,i}^{\,(k+1)} = T_{j,i}^{\,(k)} + \omega\!\left(\frac{k_e\,T_{j,i+1} + k_w\,T_{j,i-1}}{\Delta x^2} + \frac{k_n\,T_{j+1,i} + k_s\,T_{j-1,i}}{\Delta y^2} \cdot \frac{1}{D} - T_{j,i}^{\,(k)}\right)$$

where $D = (k_e + k_w)/\Delta x^2 + (k_n + k_s)/\Delta y^2$.

The solver uses a **red-black (checkerboard) colouring** scheme to enable full vectorisation of each half-sweep in NumPy without data-race conditions. Convergence is declared when the maximum absolute change across all interior nodes falls below $\epsilon = 10^{-4}$ K, or after 50 000 iterations.

### Transient Solver — Explicit FTCS

The Forward-Time Centred-Space (FTCS) scheme integrates the transient equation:

$$T_{j,i}^{n+1} = T_{j,i}^{n} + \frac{\Delta t}{\rho c_p}\left[
\frac{k_e(T_{j,i+1}^n - T_{j,i}^n) - k_w(T_{j,i}^n - T_{j,i-1}^n)}{\Delta x^2} +
\frac{k_n(T_{j+1,i}^n - T_{j,i}^n) - k_s(T_{j,i}^n - T_{j-1,i}^n)}{\Delta y^2}
\right]$$

The time step is set automatically by the **von Neumann stability criterion**:

$$\Delta t = 0.9\;\frac{\min(\Delta x^2, \Delta y^2)\,(\rho c_p)_\text{min}}{4\,k_\text{max}}$$

The safety factor of 0.9 provides a comfortable margin below the stability limit.

### Harmonic Interface Conductance

At material interfaces, the effective inter-nodal conductance is evaluated using the **harmonic mean** of adjacent cell conductivities, which is the analytically correct result for series resistors in contact:

$$k_{e,\,(j,i\to i+1)} = \frac{2\,k_{j,i}\,k_{j,i+1}}{k_{j,i} + k_{j,i+1}}$$

This avoids the artificial smearing of interface temperatures that arises from arithmetic averaging, and is critical for accurately capturing the sharp thermal gradient at the steel-stud/insulation boundary where conductivities differ by a factor of ~1250.

### Heat Flux Computation

The local heat-flux vector $\mathbf{q} = -k\,\nabla T$ is computed by **central finite differences** at all interior nodes and one-sided differences at boundaries:

$$q_x^{(j,i)} = -k_{j,i}\,\frac{T_{j,i+1} - T_{j,i-1}}{2\,\Delta x}, \qquad
q_y^{(j,i)} = -k_{j,i}\,\frac{T_{j+1,i} - T_{j-1,i}}{2\,\Delta y}$$

The magnitude $|\mathbf{q}| = \sqrt{q_x^2 + q_y^2}$ is used for colour mapping and peak-flux annotation.

---

## Thermal Metrics

### Effective U- and R-Values

The **area-averaged heat flux** entering through the interior surface is integrated across the wall height:

$$\bar{Q} = \frac{1}{L_y}\sum_{j=0}^{N_y - 1} h_\text{in}\,(T_\text{in} - T_{j,0})\,\delta y_j \quad [\text{W/m}^2]$$

where $\delta y_j$ is the trapezoidal integration weight. The effective U-value and R-value follow as:

$$U_\text{eff} = \frac{\bar{Q}}{T_\text{in} - T_\text{out}}, \qquad R_\text{eff} = \frac{1}{U_\text{eff}}$$

The IP (imperial) R-value is obtained via $R_\text{IP} = R_\text{SI} \times 5.678$.

### 1-D Reference Models

Two classical 1-D approximations bracket the true 2-D result:

**Parallel-path method** (upper bound on U, lower bound on R) — treats stud and insulation paths as independent:

$$R_\text{parallel} = \left(\frac{f_s}{R_\text{stud}} + \frac{1-f_s}{R_\text{ins}}\right)^{-1}$$

**Series/mixed method** (lower bound on U, upper bound on R) — uses an area-weighted effective conductivity in the cavity:

$$k_\text{eff} = f_s\,k_s + (1-f_s)\,k_i, \qquad R_\text{series} = R_i + R_\text{gypsum} + \frac{L_\text{cav}}{k_\text{eff}} + R_\text{OSB} + R_\text{XPS} + R_\text{vinyl} + R_o$$

### Thermal Bridge Penalty

The thermal-bridge penalty expresses the fractional degradation of the true wall R-value relative to the parallel-path 1-D estimate:

$$\text{Penalty} = \frac{R_\text{parallel} - R_\text{eff}}{R_\text{parallel}} \times 100\;\%$$

Values above 15 % are flagged amber; values above 30 % are flagged red in the dashboard.

### Dew-Point and Condensation Risk

The simplified Magnus-equation dew point for indoor air at relative humidity $\phi_\text{RH} = 35\,\%$ is approximated as:

$$T_\text{dew} \approx T_\text{in} - \frac{100 - \phi_\text{RH}}{5}$$

Zones where the computed temperature field falls below $T_\text{dew}$ are highlighted with a hatched overlay on the temperature map, indicating condensation risk.

---

## Features

- **Real-time 2-D temperature and heat-flux colour maps** with Gouraud shading and isothermal contour lines
- **Interactive parameter control** — temperature, convection coefficients, XPS thickness, insulation type, stud material
- **Dual simulation modes** — steady-state SOR iteration and explicit transient time-stepping
- **Quantitative dashboard** — U-value, R-value (SI and IP), bridge penalty, total flux, peak local flux
- **Comparative charts** — temperature profile T(x), heat-flux profile |q(x)|, solver convergence history, and R-value bar chart with 1-D references
- **Heat-flux vector overlay** (quiver plot) in "Both" display mode
- **Condensation risk highlighting** — hatched region wherever T < T_dew
- **Mouse-over probe** — live readout of T and |q| at cursor position
- **Structured text export** — full simulation report printed to stdout
- **Dark-mode UI** — carefully tuned colour palette optimised for extended analytical sessions

---

## Installation

### Prerequisites

| Package | Minimum version |
|---|---|
| Python | 3.9+ |
| NumPy | 1.22+ |
| Matplotlib | 3.6+ |

### Steps

```bash
# 1. Clone the repository
git clone https://github.com/your-username/thermal-bridge.git
cd thermal-bridge

# 2. (Recommended) create a virtual environment
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

# 3. Install dependencies
pip install numpy matplotlib

# 4. Run
python thermal_bridge.py
```

No compiled extensions or additional dependencies are required.

---

## Usage

```bash
python thermal_bridge.py
```

The application opens a full-screen Matplotlib window. The solver begins iterating immediately in steady-state mode. Live updates are rendered every 80 ms.

---

## Interactive Controls

All controls are located in the left panel of the window.

| Control | Type | Range | Description |
|---|---|---|---|
| **T indoor (°C)** | Slider | 15 – 25 | Interior ambient temperature |
| **T outdoor (°C)** | Slider | −30 – 10 | Exterior ambient temperature |
| **h indoor (W/m²·K)** | Slider | 5 – 15 | Interior convection coefficient |
| **h outdoor (W/m²·K)** | Slider | 10 – 50 | Exterior convection coefficient |
| **XPS thickness (mm)** | Slider | 0 – 75 | Continuous exterior rigid insulation |
| **Solver speed (it/fr)** | Slider | 10 – 500 | Iterations computed per animation frame |
| **Insulation Type** | Radio | Batt / Spray Foam / Min Wool | Cavity insulation material |
| **Stud Type** | Radio | Steel / Wood | Structural stud material |
| **Display Mode** | Radio | Temperature / Heat Flux / Both | Quantity rendered on colour map |
| **▶ Run Transient** | Button | — | Switch to transient mode from uniform initial condition |
| **↻ Reset Steady** | Button | — | Reset to steady-state solver |
| **[=] Export Report** | Button | — | Print full report to console |

Any change to a temperature, coefficient, or geometry slider immediately resets and restarts the solver.

---

## Visualisation Panels

| Panel | Location | Content |
|---|---|---|
| **Field map** | Centre | 2-D pcolormesh of T or \|q\|, with isotherms, layer boundaries, stud outline, and condensation overlay |
| **Colour bar** | Right of field map | Dynamic scale bar; switches label between °C and W/m² |
| **T(x) profile** | Top right | Temperature along stud path and insulation path vs. wall depth; 1-D reference curve; dew-point line |
| **\|q(x)\| profile** | Middle right | Heat-flux magnitude along both paths; peak-flux annotation |
| **Convergence** | Lower right | Semi-log plot of maximum residual vs. iteration number |
| **R-value comparison** | Bottom right | Horizontal bar chart: 1-D series, 1-D parallel, 2-D FDM — in both SI and IP units |
| **Metrics strip** | Bottom | Seven KPI tiles: U_eff, R_eff (SI), R_eff (IP), R_1D ref, Bridge %, Q_total, Max \|q\| |

---

## Export Report

Clicking **[=] Export Report** prints a structured ASCII report to `stdout`, for example:

```
╔══════════════════════════════════════════════════════════╗
║       THERMAL BRIDGE ANALYSIS — SIMULATION REPORT       ║
╚══════════════════════════════════════════════════════════╝
  Date / Time       : 2025-08-14 10:23:47
  Grid              : 100 × 80  (8000 nodes)
  Δx = 1.476 mm,   Δy = 5.063 mm

  ─── WALL CONFIGURATION ───
    Indoor temp       : 21.0 °C
    Outdoor temp      : -18.0 °C
    h_indoor          : 8.3 W/m²·K
    h_outdoor         : 34.0 W/m²·K
    Insulation type   : batt  (k = 0.04 W/m·K)
    XPS thickness     : 25.4 mm
    Stud type         : steel  (k = 50.0 W/m·K)
    Total wall depth  : 147.6 mm

  ─── THERMAL PERFORMANCE ───
    Effective U-value : 0.2831 W/m²·K
    Effective R-value : 3.5326 m²·K/W   (R-20.05 IP)
    1D Parallel R     : 4.0123 m²·K/W   (R-22.77 IP)
    1D Series R       : 4.7891 m²·K/W   (R-27.18 IP)
    Bridge penalty    : 11.96 %
    Total heat flux   : 11.05 W/m²
    Peak local flux   : 87.4 W/m²  at (x=27 mm, y=200 mm)
    Stud area frac.   : 10.3 %

  ─── CONVERGENCE ───
    Iterations        : 4382
    Final residual    : 8.234e-05 K
    Status            : Converged
    SOR ω             : 1.5
```

Redirect to a file using standard shell output redirection: `python thermal_bridge.py > report.txt`

---

## Project Structure

```
thermal-bridge/
├── thermal_bridge.py      # Single-file application (all physics, numerics, UI)
└── README.md              # This document
```

### Class Architecture

```
ThermalBridgeApp
│
├── _build()        — Constructs the material grid, conductivity arrays,
│                     harmonic interface conductances, and red-black index arrays
│
├── _bc()           — Applies Robin boundary conditions at interior/exterior faces
│                     and adiabatic conditions at top/bottom edges
│
├── _sor()          — Red-black SOR steady-state solver
├── _transient()    — Explicit FTCS transient solver
├── _flux()         — Central-difference heat-flux computation
├── _metrics()      — U-value, R-values, bridge penalty, dew point
├── _dew()          — Dew-point temperature estimate
│
├── _fig()          — Constructs Matplotlib axes layout and KPI tile strip
├── _ctrl()         — Sliders, radio buttons, action buttons
├── _frame()        — Animation callback (solver → flux → draw)
│
├── _draw_field()   — Renders pcolormesh, isotherms, quiver, overlays
├── _draw_charts()  — Updates T(x), |q(x)|, convergence, R-value charts
├── _draw_metrics() — Updates KPI tile values with colour-coded thresholds
├── _draw_colorbar()— Rebuilds the colour bar when display mode changes
│
├── _mouse()        — Hover probe: updates on-canvas T and |q| readout
└── _export()       — Generates and prints the ASCII simulation report
```

---

## Scientific Background

The thermal bridge problem is a canonical topic in building physics (ISO 10211, ASHRAE HOF Chapter 4). The steel stud presents a particularly severe case: its thermal conductivity (~50 W/(m·K)) exceeds that of glass-fibre batt insulation (~0.04 W/(m·K)) by a factor of **1250**, channelling a disproportionate fraction of the conductive heat flux through a narrow cross-sectional area.

The two-dimensional nature of this flow means that simple 1-D series or parallel resistance approximations are thermodynamically inconsistent — the parallel-path method over-predicts the R-value (and is non-conservative for energy compliance), while the series method under-predicts it. The 2-D finite-difference solution sits between these bounds and represents the physically correct result under the assumed boundary conditions.

Continuous exterior insulation (XPS layer) is effective at mitigating steel-stud thermal bridges precisely because it places the dominant resistance *outside* the plane of the stud, forcing the heat flux to traverse a uniformly high-resistance layer before reaching the cladding — an effect that cannot be captured in a 1-D model.

---

## Limitations and Assumptions

- **2-D plane strain**: the model assumes the wall is infinite in the out-of-plane direction; no account is taken of corner effects, window jambs, or top/bottom plates.
- **Steady-state conditions**: the SOR solver finds the equilibrium temperature field; transient mode uses a spatially uniform initial condition and does not simulate diurnal temperature cycling.
- **Simplified stud geometry**: the I-section geometry is an approximation; actual cold-formed steel studs have punch-outs and complex flange profiles not represented here.
- **No radiation**: inter-surface radiation within the cavity is neglected; only conduction is modelled.
- **No moisture transport**: the simulation tracks only sensible heat; latent heat and vapour diffusion are outside scope.
- **Uniform grid**: the fixed 100 × 80 uniform grid does not employ adaptive refinement near material interfaces, which may slightly underestimate peak flux at sharp conductivity discontinuities.
- **Dew-point approximation**: the Magnus-equation approximation used is accurate to ±0.5 °C for RH in the range 20–80 %.

---

## Contributing

Contributions are welcome. Suggested areas for improvement include:

- Adaptive mesh refinement at material interfaces
- Radiation heat transfer within the air cavity (view-factor model)
- Moisture transport coupling (Glaser / WUFI-style vapour diffusion)
- Export to CSV / JSON for post-processing
- Unit tests for solver convergence and metric calculations
- Support for user-defined custom wall assemblies via a config file

Please open an issue to discuss major changes before submitting a pull request.

---

## License

This project is released under the **MIT License**. See `LICENSE` for details.

---

*Built with Python · NumPy · Matplotlib*
