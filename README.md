# Theory of Predictive Modeling Class Project

# How to use
1. Edit and run `setup/config.m` to set initial guesses, fixed parameters and load the data. See `config.m` section 
2. Run nonlinear least squares optimization script `lsq_fit_log.m` to learn parameters
3. Analyze the optimized fit with the FIM by running `analyze_fit.m`
4. Visualize slices of the cost function with `plot_cost.m`

# Thermal Conductivity Inference from Lock-In Thermography

MATLAB script that fits a thermal diffusion model to lock-in thermography phase data using nonlinear least squares (`lsqnonlin`, Levenberg-Marquardt). It infers the thermal conductivities of a film and substrate, the film thickness, the laser spot radii, and a phase offset. It then reports uncertainty estimates (Fisher information analysis) and produces diagnostic plots.

- **Author:** Isaac Parker
- **Date:** 12/04/2026
- **Runtime:** about 5 minutes
- **Companion script:** `config.m` (creates the input file `config.mat`)

> Replace the script name in the usage section below with your actual file name.

## Requirements

- MATLAB with the **Optimization Toolbox** (`lsqnonlin`, `optimoptions`)
- `config.mat`, produced by running `config.m` (contains `free`, `fixed`, `data`)

## Usage

1. Edit and run `config.m` to set initial guesses, fixed parameters and load the data.
2. Run the fit script from the project root.


## What the script does

1. **Load configuration** from `config.mat`
2. **Build the initial guess** `q0` in optimization space.
3. **Fit** with `lsq_fit`, which calls `lsqnonlin` using the residual function `res`.

## Parameterization

The optimizer works on a vector `q`. All parameters except the offset are optimized in log space, which keeps them positive and handles their very different magnitudes.

| Index | Optimized variable `q` | Physical parameter `x` | Units |
|---|---|---|---|
| 1 | ln Kf | Kf, film thermal conductivity | W/m/K |
| 2 | ln Ks | Ks, substrate thermal conductivity | W/m/K |
| 3 | ln hf | hf, film thickness | m |
| 4 | ln r1 | r1, laser radius in x | m |
| 5 | ln r2 | r2, laser radius in y | m |
| 6 | offset | offset, phase offset | deg |

`to_physical(q)` returns `x = [exp(q(1:5)), q(6)]`.

### Bounds

| Parameter | Lower | Upper |
|---|---|---|
| Kf, Ks | 1e-2 W/m/K | 400 W/m/K |
| hf, r1, r2 | 1e-7 m | 1e-3 m |
| offset | -180 deg | 180 deg |

(The lower bound on K cannot be 0 in log space.)

## Inputs from `config.mat`

| Struct | Fields used | Role |
|---|---|---|
| `free` | `K`, `tc`, `r`, `offset` | Initial guesses. `K(1,1)` is the film conductivity and `K(1,2)` the substrate conductivity. |
| `fixed` | `C`, `a`, `R`, `tsub`, `Rth`, `P`, `f` | Held constant during the fit |
| `data` | `X`, `Y`, `phase` | Measured phase (deg) at positions `X`, `Y` (m) |

## Functions

| Function | Purpose |
|---|---|
| `to_physical(q)` | Map optimization variables to physical parameters |
| `lsq_fit(fixed, data, q0)` | Run `lsqnonlin`, return the solution, Jacobian, residual norm, residual and bounds |
| `res(q, fixed, data)` | Residual function: runs `Calc_T0`, interpolates the model phase onto the data points with `scatteredInterpolant`, adds the offset, and returns `data.phase - phase_pred` |
| `fim_analysis(...)` | Covariance, standard errors, correlation matrix, 95% intervals, conditioning, and weakest/strongest parameter directions |
| `diagnose(...)` | Forward model at the optimum plus four diagnostic figures |

## Outputs

### Console

- Initial and best-fit substrate conductivity
- Table of optimized parameters

### Saved file: `results/results.mat`

Contains `q_crit`, `J`, `resnorm`, `residual`, `fixed` and `data`. The converted physical values and the updated `free` struct are not saved, but they can be recovered with `to_physical(q_crit)`.

## Things to be aware of

- **Fixed heat capacities depend on the initial guess.** In `config.m`, `C` is computed from the initial conductivity guesses and then held fixed during the fit.
- **Axis units differ.** Figure 1 is in µm, while Figure 2 is in meters.
- **Jacobian units.** Columns 1-5 are degrees per unit ln(parameter), and column 6 is degrees per degree of offset.


# `config.m` — Fit Configuration Script

Configuration script for a frequency-domain thermal model of a **graphite-coated nickel sample** heated by a modulated laser. It sets the initial guesses for the parameters learned by `lsqnonlin`, defines the parameters held fixed during optimization, loads the experimental data, and saves everything to `config.mat`.

- **Author:** Isaac Parker
- **Date:** 12/7/2026

## Usage

1. Edit the parameter values in the script (see tables below).
2. Run the script: 


## Inputs and outputs

| | File | Description |
|---|---|---|
| Input | `data.mat` | Experimental data, loaded with `load("data.mat")` |
| Output | `config.mat` | Contains the structs `free`, `fixed` and `data` |

## Model parameters

### Graphite coating

| Variable | Value | Units | Status | Description |
|---|---|---|---|---|
| `Kc` | 24 | W/m/K | **Free** | Thermal conductivity |
| `tc` | 2e-6 | m | **Free** | Thickness |
| `Dc` | 15.1e-6 | m²/s | Fixed | Thermal diffusivity |
| `Cc` | `Kc/Dc` | J/m³/K | Fixed | Volumetric heat capacity |
| `ac` | 3.4385e7 | 1/m | Fixed | Optical absorption coefficient |
| `Rc` | 0.32 | – | Fixed | Optical reflectivity, in [0, 1] |

### Nickel substrate

| Variable | Value | Units | Status | Description |
|---|---|---|---|---|
| `Ksub` | 60.7 | W/m/K | **Free** | Thermal conductivity |
| `tsub` | 1.5e-3 | m | Fixed | Thickness |
| `Dsub` | 14.9e-6 | m²/s | Fixed | Thermal diffusivity |
| `Csub` | `Ksub/Dsub` | J/m³/K | Fixed | Volumetric heat capacity |
| `asub` | 8.2547e7 | 1/m | Fixed | Optical absorption coefficient |
| `Rsub` | 0.63 | – | Fixed | Optical reflectivity |

### Heat source

| Variable | Value | Units | Status | Description |
|---|---|---|---|---|
| `rx` | 122e-6 | m | **Free** | Laser radius in x (accounts for the laser angle) |
| `ry` | 100e-6 | m | **Free** | Laser radius in y |
| `P` | 150e-3 | W | Fixed | Laser power |
| `f` | 19 | Hz | Fixed | Modulation frequency |

### Other

| Variable | Value | Units | Status | Description |
|---|---|---|---|---|
| `Rth` | 0 | – | Fixed | Thermal contact resistance between film and substrate |
| `offset` | -50 | deg | **Free** | Phase offset |

## Array layouts

**Thermal conductivity `K`** is a 6×2 array: one column per layer (`[film, substrate]`) and one row per unique component of a symmetric conductivity tensor. Here the configuration is isotropic, so only the diagonal rows are populated and the off-diagonal rows are zero:

| Row | Tensor component | Value |
|---|---|---|
| 1 | xx | `Kc`, `Ksub` |
| 2 | xy | 0, 0 |
| 3 | xz | 0, 0 |
| 4 | yy | `Kc`, `Ksub` |
| 5 | yz | 0, 0 |
| 6 | zz | `Kc`, `Ksub` |


**Other arrays** (all ordered `[film, substrate]`):

| Array | Contents |
|---|---|
| `C` | `[Cc, Csub]` |
| `a` | `[ac, asub]` |
| `R` | `[Rc, Rsub]` |
| `h` | `[tc, tsub]` |
| `r` | `[rx, ry]` (laser radii) |

## Contents of `config.mat`

### `free` — learned during optimization (initial guesses)

| Field | Source | Description |
|---|---|---|
| `free.K` | `K` | 6×2 conductivity array (film and substrate) |
| `free.tc` | `tc` | Film thickness |
| `free.r` | `r` | Laser radii `[rx, ry]` |
| `free.offset` | `offset` | Phase offset (deg) |

### `fixed` — held constant during optimization

| Field | Source | Description |
|---|---|---|
| `fixed.C` | `C` | Volumetric heat capacities |
| `fixed.tsub` | `tsub` | Substrate thickness |
| `fixed.a` | `a` | Optical absorption coefficients |
| `fixed.R` | `R` | Optical reflectivities |
| `fixed.P` | `P` | Laser power |
| `fixed.f` | `f` | Modulation frequency |
| `fixed.Rth` | `Rth` | Thermal contact resistance |

### `data`

The struct returned by `load("data.mat")`.

## Things to be aware of

- **Heat capacity depends on the initial guess.** `Cc` and `Csub` are computed from the *initial* `Kc` and `Ksub` and then stored as fixed values. They will not update as `K` changes during the fit. If you change `Kc` or `Ksub`, `C` changes with it.

# Cost Surface Plot for Two Fit Parameters

MATLAB script that visualizes the least-squares cost (sum of squared phase residuals) over a 2D grid of two parameters, with all other parameters held at their optimized values. It is a companion to the lock-in thermography fitting script and is used to see how well constrained a pair of parameters is, for example the valley shape and correlation between `r1` and `r2`.

## Requirements

- MATLAB (local functions inside scripts require R2016b or later; `fontsize` requires R2022a or later)
- `results/results.mat`, written by the fitting script, containing `q_crit`, `fixed` and `data`
- The forward model `Calc_T0` on the MATLAB path (see the note below)

> **Path note:** this script does not call `addpath`. `Calc_T0` lives in the `fm/` folder used by the fitting script, so run `addpath("fm")` and `addpath("setup")` first, or the grid evaluation will fail. Because failures are caught silently (see below), the symptom is a surface of all `NaN` rather than an error.

## Usage

1. Run the fitting script so that `results/results.mat` exists.
2. Add the model folders to the path.
3. Edit the settings at the top of this script and run it.

```matlab
addpath("fm"); addpath("setup")
<cost_surface_script>     % replace with the script's name
```

> The script begins with `clear`, which wipes the MATLAB workspace.

## Settings

| Variable | Default | Description |
|---|---|---|
| `idx` | `[4 5]` | Indices of the two parameters to vary (see table below) |
| `span` | `[0.5 0.5]` | Half-width of the grid around the optimum for each parameter |
| `npts` | `3` | Grid is `npts × npts`, so it costs `npts^2` calls to `Calc_T0` |

### Parameter indices

| `idx` | Parameter | Axis label | Space |
|---|---|---|---|
| 1 | Kf, film thermal conductivity | `ln(K_c)` | log |
| 2 | Ks, substrate thermal conductivity | `ln(K_{Ni})` | log |
| 3 | hf, film thickness | `ln(t_c)` | log |
| 4 | r1, laser radius in x | `ln(r1)` | log |
| 5 | r2, laser radius in y | `ln(r2)` | log |
| 6 | phase offset | `offset (deg)` | linear |

### Choosing `span`

For log parameters, `span` is in natural-log units, so a span of 0.5 covers roughly -40% to +65% of the optimum (`exp(-0.5) ≈ 0.61`, `exp(0.5) ≈ 1.65`). For the offset, `span` is in degrees.

## What it does

1. **Load** `q_crit`, `fixed` and `data` from `results/results.mat`.
2. **Build the grid** with `linspace` around the optimum in optimization space, one axis per chosen parameter.
3. **Evaluate** each grid point by copying `q_crit`, overwriting the two chosen entries, calling `res`, and storing `sum(r.^2)`.
4. **Plot** the result as a filled contour in Figure 5, with the optimum marked by a red dot.

If `res` throws an error at a grid point (for example when the model fails), that point is stored as `NaN` and skipped.

## Output

**Figure 5** is a filled contour plot of the sum of squared residuals (deg²) with a colorbar. Axes are in optimization space (natural log of the parameter, or degrees for the offset), with equal axis scaling. The red marker is the optimum from the fit.

The script does not save anything.

## Functions

| Function | Purpose |
|---|---|
| `cost_surface(...)` | Builds the grid, evaluates the cost and plots it |
| `res(q, fixed, data)` | Residual function: runs `Calc_T0`, interpolates the model phase onto the data points, adds the offset, and returns `data.phase - phase_pred` |
| `to_physical(q)` | Maps `q` to physical parameters: `exp` for entries 1-5, raw offset for entry 6 |

`res` and `to_physical` are copies of the functions in the fitting script. If you change the model there, update them here too so the surface matches the fit.

## Things to be aware of

- **Default grid is very coarse.** With `npts = 3` the contour is built from only 9 points and will look blocky. Increase it (for example 15 to 25) for a meaningful surface, keeping in mind the cost of `npts^2` forward-model runs.
- **Plotted in log space, not physical units.** The conversion to physical units (`exp` of the grid, log axis scales) is commented out in the script, so axes show `ln(parameter)`.
- **`axis equal` can distort.** It is useful when both axes are in log units, but if one parameter is the offset (degrees) and the other is a log parameter, the equal scaling mixes unlike units. Remove it in that case.
- **Errors are hidden.** The `try/catch` converts every failure to `NaN`, including a missing `Calc_T0`. If the plot is empty, test `res(q_crit, fixed, data)` directly.
- **Unused variables.** `isLog`, `S_opt` and the `xopt = to_physical(q_crit)` line (commented out) are defined or left over but not used by the plot.


