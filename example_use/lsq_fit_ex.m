% Inference of thermal conductivity from lock-in thermography data
% Isaac Parker
% 12/04/2026
% Description: This MATLAB script performs nonlinear least squares applied
% using Levenberg-Marquardt to fit thermal diffusion model to lock-in
% thermography data. The optimized vector is
% q = [ln Kf, ln Ks, ln hf, ln r1, ln r2, offset]. The physical
% properties vector I am interested in is x = [Kf,    Ks,    hf,    r1,
% r2,    offset]. It can take about 5 minutes to run
% Dependencies: MATLAB Optimization Toolbox
% config.mat contains initial guesses for the free (learned) parameters, 
% fixed parameter values that are not optimized and temperature phase data.
% This data file can be modified by editing config.m and running it.

% Clear workspace variables
clear

% add paths
addpath(genpath(pwd))

% Load config file
load("config.mat", "fixed", "free", "data", "q0");


% Perform nonlinear least squares optimization
[q_crit, J, resnorm, residual] = lsq_fit(fixed, data, q0);


% Convert the solution back to physical values
x_crit = to_physical(q_crit);


% Display optimized parameters (physical units)
names = ["Kf (W/m/K)", "Ks (W/m/K)", "hf (um)", "r1 (um)", "r2 (um)", "offset (deg)"];
scale = [1, 1, 1e6, 1e6, 1e6, 1];   % convert meters to micrometers for display
fprintf("\nOptimized parameters:\n")
for k = 1:numel(x_crit)
    fprintf("  %-14s %10.4g\n", names(k), x_crit(k)*scale(k));
end