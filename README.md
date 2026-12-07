# Thermal Property Inference from Lock-In Thermography

MATLAB code that fits a thermal diffusion model to lock-in thermography phase data for a **graphite-coated nickel sample** heated by a modulated laser. Nonlinear least squares (`lsqnonlin`, Levenberg-Marquardt) infers the film and substrate thermal conductivities, the film thickness, the laser spot radii, and a phase offset. A Fisher information analysis then estimates uncertainties, and diagnostic plots are produced.

- **Author:** Isaac Parker
- **Date:** 12/7/2026

## Requirements

- MATLAB with the **Optimization Toolbox**

## Usage

Open `thermal_prop_inference.m` and run it to perform optimization and UQ analysis with 
default settings. The fit can sometimes take a few minutes.

## Outputs

| File | Location | Contents |
|---|---|---|
| `fit_results.mat` | `results/` | `q_crit`, `J`, `residual`, `resnorm`, `fixed`, `data` |

The console shows the initial and best-fit substrate conductivity from `lsq_fit`, then a table of optimized parameters (thickness and radii in µm). Physical values can be recovered from the saved file with `to_physical(q_crit)`.



## Workflow

### 1. Configuration (`config.m`)

Edit `config.m` to change the intial parameters guesses and fixed parameter values

- `free`: initial guesses for the learned parameters
- `fixed`: parameters held constant
- `q0`: initial guess in optimization space
- It also loads `data.mat`, saves everything to `setup/config.mat`, and adds the project root and all subfolders to the MATLAB path with `addpath(genpath(pwd))`. It begins and ends with `clear`, so it wipes the workspace each time it runs.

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

## Things to be aware of
- **Heat capacities depend on the initial guess.** `Cc` and `Csub` are computed from the initial conductivities and stay fixed during the fit.
- **Jacobian units.** Columns 1-5 are degrees per unit ln(parameter), and column 6 is degrees per degree of offset.
