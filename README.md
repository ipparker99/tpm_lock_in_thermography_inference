# Thermal Property Inference from Lock-In Thermography

MATLAB code that fits a thermal diffusion model to lock-in thermography phase data for a **graphite-coated nickel sample** heated by a modulated laser. Nonlinear least squares (`lsqnonlin`, Levenberg-Marquardt) infers the film and substrate thermal conductivities, the film thickness, the laser spot radii, and a phase offset. A Fisher information analysis then estimates uncertainties, and diagnostic plots are produced.

- **Author:** Isaac Parker
- **Date:** 12/7/2026

## Requirements

- MATLAB with the **Optimization Toolbox**

## Usage

Open `thermal_prop_inference.m` and run it.

1. Changes the working directory to the script's own folder.
2. Runs `config`, which writes `setup/config.mat`.
3. Loads `free`, `fixed`, `data` and `q0` from that file.
4. Fits, saves, reports, analyzes uncertainty and plots.

The fit can sometimes take a few minutes. To change inputs, edit `config.m`, not the main script.

## Files documented here

| File | Type | Role |
|---|---|---|
| `thermal_prop_inference.m` | Script | Main driver: sets up, runs the fit, saves results, runs UQ and plots |
| `config.m` | Script | Sets initial guesses and fixed parameters, loads data, writes `setup/config.mat` |
| `lsq_fit.m` | Function | Runs `lsqnonlin` and returns the optimum and Jacobian; also contains the residual function `res` |

> The uploaded configuration file is named `config_1.m`, but the main script calls `config`, so it must be saved as `config.m`.

### Additional files used

| File | Used by | Purpose |
|---|---|---|
| `Calc_T0` | `lsq_fit.m` (`res`) | Forward model returning model phase on a grid |
| `to_physical` | main script, `lsq_fit.m` | Maps optimization variables `q` to physical parameters (`exp` for entries 1-5, raw offset for entry 6) |
| `to_log` | `config.m` | Inverse mapping, physical parameters to `q` |
| `fim_analysis` | main script | Fisher information analysis and uncertainty estimates |
| `diagnostic_plots` | main script | Data, residual and parity plots |
| `data.mat` | `config.m` | Experimental data (`X`, `Y`, `phase`) |


## Workflow

### 1. Configuration (`config.m`)

Defines parameters, then builds three outputs:

- `free`: initial guesses for the learned parameters
- `fixed`: parameters held constant
- `q0`: initial guess in optimization space, built from `free` with `to_log`

It also loads `data.mat`, saves everything to `setup/config.mat`, and adds the project root and all subfolders to the MATLAB path with `addpath(genpath(pwd))`. It begins and ends with `clear`, so it wipes the workspace each time it runs.

### 2. Fitting (`lsq_fit.m`)

`lsq_fit(fixed, data, q0)` minimizes the phase residual using Levenberg-Marquardt, with no bounds, and returns the Jacobian for later analysis. The residual function `res` does the following:

1. Convert `q` to physical values.
2. Build the isotropic conductivity arrays `[K, 0, 0, K, 0, K]` for film and substrate.
3. Call `Calc_T0` to get the model phase.
4. Interpolate the model onto the measured points with `scatteredInterpolant`.
5. Add the offset and return `data.phase - phase_pred`.

### 3. Analysis and plots

The main script prints the optimized parameters, then calls `fim_analysis(q_crit, J, resnorm, residual)` and `diagnostic_plots(q_crit, fixed, data, residual)`.

## Parameterization

The optimizer works on `q`. All parameters except the offset are in log space, which keeps them positive.

| Index | `q` | Physical parameter `x` | Units |
|---|---|---|---|
| 1 | ln Kf | Film thermal conductivity | W/m/K |
| 2 | ln Ks | Substrate thermal conductivity | W/m/K |
| 3 | ln hf | Film thickness | m |
| 4 | ln r1 | Laser radius in x | m |
| 5 | ln r2 | Laser radius in y | m |
| 6 | offset | Phase offset | deg |

## Parameters set in `config.m`

### Free (initial guesses)

| Variable | Value | Units | Description |
|---|---|---|---|
| `Kc` | 24 | W/m/K | Graphite thermal conductivity |
| `tc` | 2e-6 | m | Graphite thickness |
| `Ksub` | 60.7 | W/m/K | Nickel thermal conductivity |
| `rx` | 122e-6 | m | Laser radius in x |
| `ry` | 100e-6 | m | Laser radius in y |
| `offset` | -50 | deg | Phase offset |

### Fixed

| Variable | Value | Units | Description |
|---|---|---|---|
| `Dc`, `Dsub` | 15.1e-6, 14.9e-6 | m²/s | Thermal diffusivities (film, substrate) |
| `Cc`, `Csub` | `Kc/Dc`, `Ksub/Dsub` | J/m³/K | Volumetric heat capacities |
| `ac`, `asub` | 3.4385e7, 8.2547e7 | 1/m | Optical absorption coefficients |
| `Rc`, `Rsub` | 0.32, 0.63 | – | Optical reflectivities |
| `tsub` | 1.5e-3 | m | Substrate thickness |
| `P` | 150e-3 | W | Laser power |
| `f` | 19 | Hz | Modulation frequency |
| `Rth` | 0 | – | Thermal contact resistance |

Array layouts follow `[film, substrate]`. `K` is a 6×2 array holding six tensor components per layer; here only the diagonal rows are nonzero (isotropic).

## Outputs

| File | Location | Contents |
|---|---|---|
| `config.mat` | `setup/` | `free`, `fixed`, `data`, `q0` |
| `fit_results.mat` | `results/` | `q_crit`, `J`, `residual`, `resnorm`, `fixed`, `data` |

The console shows the initial and best-fit substrate conductivity from `lsq_fit`, then a table of optimized parameters (thickness and radii in µm). Physical values can be recovered from the saved file with `to_physical(q_crit)`.

## Things to be aware of
- **Heat capacities depend on the initial guess.** `Cc` and `Csub` are computed from the initial conductivities and stay fixed during the fit.
- **Jacobian units.** Columns 1-5 are degrees per unit ln(parameter), and column 6 is degrees per degree of offset.
