function [q_crit, J, resnorm, residual] = lsq_fit(fixed, data, q0)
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
fun = @(q) res(q, fixed, data);


% call lsqnonlin
options = optimoptions(@lsqnonlin, Algorithm='levenberg-marquardt');
% Optional: larger finite-difference step if the interpolated model is noisy
% options.FiniteDifferenceStepSize = 1e-4;
[q_crit, resnorm, residual, ~, ~, ~, Jsparse] = lsqnonlin(fun, q0, [], [], options);

% Jacobian with respect to q: columns 1-5 are degrees per unit ln(parameter),
% column 6 is degrees per degree of offset
J = full(Jsparse);

x_crit = to_physical(q_crit);
disp("Best fit substrate thermal conductivity: " + x_crit(2)...
    + " W/m/K" + newline)
end

function f = res(q, fixed, data)
    % Convert from log space to physical values
    x = to_physical(q);
    Kf = x(1);
    Ks = x(2);
    h = [x(3), fixed.tsub];
    r = x(4:5);
    offset = x(6);
    C = fixed.C; a = fixed.a; R = fixed.R;
    Rth = fixed.Rth; P = fixed.P; freq = fixed.f;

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
