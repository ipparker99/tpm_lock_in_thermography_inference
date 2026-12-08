# Thermal Property Inference from Lock-In Thermography

MATLAB code that fits a thermal diffusion model to lock-in thermography phase data for a **graphite-coated nickel sample** heated by a modulated laser. Nonlinear least squares (`lsqnonlin`, Levenberg-Marquardt) infers the film and substrate thermal conductivities, the film thickness, the laser spot radii, and a phase offset. A Fisher information analysis then estimates uncertainties, and diagnostic plots are produced.

- **Author:** Isaac Parker
- **Date:** 12/7/2026

## Requirements

- MATLAB with the **Optimization Toolbox**

## Usage

Open `thermal_prop_inference.m` and run it to perform optimization and UQ analysis with 
default settings. The fit can sometimes take a few minutes. Edit the default parameter values in `config.m`.

## Outputs

| File | Location | Contents |
|---|---|---|
| `fit_results.mat` | `results/` | `q_crit`, `J`, `residual`, `resnorm`, `fixed`, `data` |

The console shows the initial and best-fit substrate conductivity from `lsq_fit`, then a table of optimized parameters (thickness and radii in µm). Physical values can be recovered from the saved file with `to_physical(q_crit)`.

# Fitting Functions

These functions fit a thermal model to measured phase data, then check the quality of the fit.

The fitted parameter vector `q` is:

| Index | Parameter | Description |
|-------|-----------|-------------|
| 1 | `ln Kf` | Log of film thermal conductivity |
| 2 | `ln Ks` | Log of substrate thermal conductivity |
| 3 | `ln h` | Log of film thickness |
| 4 | `ln r1` | Log of first radius parameter |
| 5 | `ln r2` | Log of second radius parameter |
| 6 | `offset` | Phase offset in degrees (not log) |

`to_physical(q)` converts `q` to physical values.

## lsq_fit

Fits the model parameters to the measured phase data using `lsqnonlin` (Levenberg-Marquardt). The residual is the observed phase minus the model phase, where the model phase is interpolated onto the measurement points and shifted by the offset.

```matlab
[q_crit, J, resnorm, residual] = lsq_fit(fixed, data, q0)
```

**Inputs**

- `fixed`: struct of fixed (non-fitted) values: `C`, `a`, `R`, `tsub`, `Rth`, `P`, `f`
- `data`: struct of measurements: `X`, `Y` (positions) and `phase` (degrees)
- `q0`: initial guess for the parameter vector `q`

**Outputs**

- `q_crit`: best-fit parameter vector `q`
- `J`: Jacobian at the solution (degrees per unit `ln(parameter)`; degrees per degree for the offset)
- `resnorm`: sum of squared residuals
- `residual`: residual phase at each measurement point (degrees)

## fim_analysis

Estimates parameter uncertainty and identifiability from the fit. Results are printed to the command window: condition numbers, standard errors, approximate 95% intervals, the correlation matrix, and the weakest and strongest determined parameter directions from the Fisher information matrix.

```matlab
fim_analysis(q_crit, J, resnorm, residual)
```

**Inputs**

- `q_crit`: best-fit parameter vector from `lsq_fit`
- `J`: Jacobian from `lsq_fit`
- `resnorm`: sum of squared residuals from `lsq_fit`
- `residual`: residual vector from `lsq_fit`

**Outputs**

- None (prints to the command window)

## diagnostic_plots

Runs the forward model at the best-fit parameters and plots the fit quality in four figures: observed phase, residual phase, a parity plot (observed vs. predicted), and residual vs. predicted phase.

```matlab
diagnostic_plots(q_crit, fixed, data, residual)
```

**Inputs**

- `q_crit`: best-fit parameter vector from `lsq_fit`
- `fixed`: struct of fixed values (same as passed to `lsq_fit`)
- `data`: struct of measurements (same as passed to `lsq_fit`)
- `residual`: residual vector from `lsq_fit`

**Outputs**

- None (creates figures 1-4)



## Configuration file `config.m`

Edit `config.m` to change the intial parameters guesses and fixed parameter values

- `free`: initial guesses for the learned parameters
- `fixed`: parameters held constant
- `q0`: initial guess in optimization space
- It also loads `data.mat`, saves everything to `setup/config.mat`, and adds the project root and all subfolders to the MATLAB path with `addpath(genpath(pwd))`.


### Parameters set in `config.m`

#### Free (initial guesses)

| Variable | Value | Units | Description |
|---|---|---|---|
| `Kc` | 24 | W/m/K | Graphite thermal conductivity |
| `tc` | 2e-6 | m | Graphite thickness |
| `Ksub` | 60.7 | W/m/K | Nickel thermal conductivity |
| `rx` | 122e-6 | m | Laser radius in x |
| `ry` | 100e-6 | m | Laser radius in y |
| `offset` | -50 | deg | Phase offset |

#### Fixed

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

Array layouts follow `[film, substrate]`. `K` is a 6×2 array holding six tensor components per layer.

## Things to be aware of
- **Heat capacities depend on the initial guess.** `Cc` and `Csub` are computed from the initial conductivities and stay fixed during the fit.
- **Jacobian units.** Columns 1-5 are degrees per unit ln(parameter), and column 6 is degrees per degree of offset.
