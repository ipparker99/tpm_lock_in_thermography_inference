% Nonlinear least squares applied in series, optimizing log parameters
% Optimized vector: q = [ln Kf, ln Ks, ln hf, ln r1, ln r2, offset]
% Physical vector:  x = [Kf,    Ks,    hf,    r1,    r2,    offset]
clear

% configuration script
addpath("fm")
addpath("lsq_functions")

% Load config file
vars = load("config.mat");
data = vars.data;

% Initial guesses (physical units)
Kf_0 = vars.K(1, 1);   % W/m/K
Ks_0 = vars.K(1, 2);   % W/m/K
hf_0 = vars.h(1);      % m
r_0 = vars.r;          % m
offset_0 = vars.offset; % deg

% Initial guess in optimization space (logs for all but offset)
q0 = [log(Kf_0), log(Ks_0), log(hf_0), log(r_0(1)), log(r_0(2)), offset_0];

[q_crit, J, resnorm, residual, lb, ub] = lsq_fit(vars, data, q0);

% Convert the solution back to physical values
x_crit = to_physical(q_crit);
Kf_crit = x_crit(1);
Ks_crit = x_crit(2);
hf_crit = x_crit(3);
r_crit = x_crit(4:5);
offset_crit = x_crit(6);

% Update vars
vars.K(:,1) = [Kf_crit, 0, 0, Kf_crit, 0, Kf_crit].';
vars.K(:,2) = [Ks_crit, 0, 0, Ks_crit, 0, Ks_crit].';
vars.h(1) = hf_crit;
vars.r = r_crit;
vars.offset = offset_crit;

fim_analysis(q_crit, x_crit, J, resnorm, residual, lb, ub)
diagnose(vars, data, residual)

% Display optimized parameters (physical units)
names = ["Kf (W/m/K)", "Ks (W/m/K)", "hf (um)", "r1 (um)", "r2 (um)", "offset (deg)"];
scale = [1, 1, 1e6, 1e6, 1e6, 1];   % convert meters to micrometers for display
fprintf("\nOptimized parameters:\n")
for k = 1:numel(x_crit)
    fprintf("  %-14s %10.4g\n", names(k), x_crit(k)*scale(k));
end



function x = to_physical(q)
    % Map optimization variables to physical parameters
    q = q(:).';
    x = [exp(q(1:5)), q(6)];
end

function [q_crit, J, resnorm, residual, lb, ub] = lsq_fit(vars, data, q0)
% q(1) is ln Kf
% q(2) is ln Ks
% q(3) is ln h(1)
% q(4) is ln r(1)
% q(5) is ln r(2)
% q(6) is offset (raw, deg)

x0 = to_physical(q0);
disp("Fit several parameters together (log parameters)")
disp("Initial substrate thermal conductivity: " + x0(2) + " W/m/K")

% Residual as a function of the optimization variables
fun = @(q) res(q, vars, data);

% Bounds in optimization space (same physical limits as before, except the
% lower bound on K, which cannot be 0 in log space)
lb = [log(1e-2), log(1e-2), log(1e-7), log(1e-7), log(1e-7), -180];
ub = [log(400),  log(400),  log(1e-3), log(1e-3), log(1e-3),  180];

% call lsqnonlin
options = optimoptions(@lsqnonlin, Algorithm='levenberg-marquardt');
% Optional: larger finite-difference step if the interpolated model is noisy
% options.FiniteDifferenceStepSize = 1e-4;
[q_crit, resnorm, residual, ~, ~, ~, Jsparse] = lsqnonlin(fun, q0, lb, ub, options);

% Jacobian with respect to q: columns 1-5 are degrees per unit ln(parameter),
% column 6 is degrees per degree of offset
J = full(Jsparse);

x_crit = to_physical(q_crit);
disp("Best fit substrate thermal conductivity: " + x_crit(2)...
    + " W/m/K" + newline)
end

function f = res(q, vars, data)
    % Convert from log space to physical values
    x = to_physical(q);
    Kf = x(1);
    Ks = x(2);
    h = [x(3), vars.h(2)];
    r = x(4:5);
    offset = x(6);
    C = vars.C; a = vars.a; R = vars.R;
    Rth = vars.Rth; P = vars.P; freq = vars.f;

    % Organize thermal conductivity array
    Kf = [Kf, 0, 0, Kf, 0, Kf].';
    Ks = [Ks, 0, 0, Ks, 0, Ks].'; % (6,1)
    K = [Kf,Ks]; % (6,2)

    % Compute T0hat(U,V)
    [X,Y,phase_model,~] = Calc_T0(K(1,1),K(2,1),K(3,1),K(4,1),K(5,1),K(6,1),...
        C(1),a(1),R(1),h(1),K(1,2),K(2,2),K(3,2),K(4,2),K(5,2),K(6,2),...
        C(2),a(2),R(2),h(2),Rth,r(1),r(2),P,freq);

    % Scattered interpolant
    phase_model_interp = scatteredInterpolant(X, Y, phase_model);
    phase_pred = phase_model_interp(data.X, data.Y) + offset;

    if isempty(phase_pred)
        warning("fm returned empty array")
    end

    % difference between model and data
    f = data.phase - phase_pred;
end

function fim_analysis(q_crit, x_crit, J, resnorm, residual, lb, ub)
    names = ["Kf","Ks","hf","r1","r2","offset"];
    q_crit = q_crit(:); x_crit = x_crit(:);
    n = numel(residual);       % number of phase measurements
    p = numel(q_crit);         % number of fitted parameters

    % Parameters sitting on a bound invalidate the Gaussian analysis
    atBound = (q_crit(:).' <= lb + 1e-6) | (q_crit(:).' >= ub - 1e-6);
    if any(atBound)
        warning("Parameters at bounds: " + strjoin(names(atBound), ", "))
    end

    sigma2 = resnorm/(n - p);  % noise variance estimate (deg^2)

    % Covariance from QR of J (avoids squaring the condition number)
    [~, Rq] = qr(J, 0);
    Rinv = Rq \ eye(p);
    Cov = sigma2 * (Rinv * Rinv.');

    % Fisher information in the optimization variables (all columns are in
    % degrees of phase, so no extra scaling is needed)
    FIM = (J.'*J)/sigma2;
    disp("cond(J) = " + cond(J) + ",  cond(FIM) = " + cond(FIM))

    se = sqrt(diag(Cov));
    Corr = Cov ./ (se*se.');

    % For log parameters, se is the fractional (relative) standard error.
    % The offset is raw, so its se is in degrees.
    isLog = [true true true true true false].';
    absErr = se;
    absErr(isLog) = se(isLog) .* x_crit(isLog);
    pctErr = nan(p,1);
    pctErr(isLog) = 100*se(isLog);

    % Approximate 95% intervals (always positive for the log parameters)
    lo = x_crit - 1.96*se;
    hi = x_crit + 1.96*se;
    lo(isLog) = exp(log(x_crit(isLog)) - 1.96*se(isLog));
    hi(isLog) = exp(log(x_crit(isLog)) + 1.96*se(isLog));

    disp(table(names(:), x_crit, absErr, pctErr, lo, hi, ...
        'VariableNames', {'Param','Value','StdErr','PctErr','Lo95','Hi95'}))
    disp("Correlation matrix:"); disp(array2table(Corr, ...
        'VariableNames', names, 'RowNames', names))

    % Weakest-determined direction and strongest-determined direction
    [V, D] = eig((FIM + FIM.')/2, 'vector');
    [D, i] = sort(D); V = V(:, i);
    disp("Smallest / largest FIM eigenvalue: " + D(1) + " / " + D(end))
    disp(table(names(:), V(:,1), V(:,end),'VariableNames', {'Param','WeakestDirection','StrongestDirection'}))
end

function [] = diagnose(vars, data, residual)
    % run forward model
    [X,Y,phase_model,~] = Calc_T0(vars.K(1,1), vars.K(2,1), vars.K(3,1),...
        vars.K(4,1), vars.K(5,1), vars.K(6,1), vars.C(1),vars.a(1),vars.R(1),...
        vars.h(1),vars.K(1,2),vars.K(2,2),vars.K(3,2),vars.K(4,2),...
        vars.K(5,2),vars.K(6,2),vars.C(2),vars.a(2),vars.R(2),vars.h(2),...
        vars.Rth,vars.r(1),vars.r(2),vars.P,vars.f);

    % Display observed phase
    figure(1)
    clf
    hold on
    scatter3(data.X*1E+06, data.Y*1E+06, data.phase, 35, data.phase, 'filled')
    xlabel("X (um)")
    ylabel("Y (um)")
    zlabel("Phase (deg)")
    colorbar
    fontsize(16,"points")

    % Scattered interpolant
    phase_model_interp = scatteredInterpolant(X, Y, phase_model);
    phase_pred = phase_model_interp(data.X, data.Y) + vars.offset;

    % Display residual phase
    figure(2)
    clf
    hold on
    scatter3(data.X, data.Y, residual, 20, residual,'filled')
    xlabel("X (m)")
    ylabel("Y (m)")
    zlabel("Residual observed minus predicted")
    colorbar
    fontsize(18,"points")

    % Display parity
    figure(3)
    clf
    hold on
    plot(data.phase, phase_pred, '.')
    plot([-200,-120],[-200,-120])
    xlabel("Observed Phase")
    ylabel("Predicted Phase")
    fontsize(18, "points")

    % Display residual phase
    figure(4)
    clf
    hold on
    plot(phase_pred, residual,'.')
    xlabel("Predicted phase (deg)")
    ylabel("Residual (deg), observed minus predicted")
    fontsize(18,"points")
    yline(0)
end

