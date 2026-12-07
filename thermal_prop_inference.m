% Run this script to perform thermal property inference on lock-in
% thermography data. 
% Isaac Parker 
% 12/7/2026 
% 1. Script set up ensures
% correct working directory and loads config file 2. Nonlinear least
% squares learns the optimal parameters of the model 3. Find uncertainties
% in the estimated parameters with the FIM 4. Display data, residual and
% parity plots

% Script set up
% Ensure working directory is script directory
scriptDir = fileparts(mfilename("fullpath"));
cd(scriptDir)
addpath(genpath(pwd))

% Run configuration script and load config file
config
load(fullfile("setup", "config.mat"), "free", "fixed", "data", "q0")

% Nonlinear least squares optimization
[q_crit, J, resnorm, residual] = lsq_fit(fixed, data, q0);
x_crit = to_physical(q_crit);
save(fullfile("results", "fit_results.mat"), "q_crit", "J",...
    "residual", "resnorm", "fixed", "data")


% Display optimized parameters (physical units)
names = ["Kf (W/m/K)", "Ks (W/m/K)", "hf (um)", "r1 (um)", "r2 (um)", "offset (deg)"];
scale = [1, 1, 1e6, 1e6, 1e6, 1];   % convert meters to micrometers for display
fprintf("\nOptimized parameters:\n")
for k = 1:numel(x_crit)
    fprintf("  %-14s %10.4g\n", names(k), x_crit(k)*scale(k));
end

% Analyze UQ with the FIM
fim_analysis(q_crit, J, resnorm, residual)

% Diagnostic plots
diagnostic_plots(q_crit, fixed, data, residual)