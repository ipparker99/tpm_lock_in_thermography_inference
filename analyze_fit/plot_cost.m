clear
load(fullfile("results","fit_results.mat"), "q_crit", "fixed", "data")

scriptDir = fileparts(mfilename("fullpath"));
parentDir = fileparts(scriptDir);
cd(parentDir)
addpath(genpath(pwd))

% Cost surface for two parameters of interest
% idx: 1=Kf, 2=Ks, 3=hf, 4=r1, 5=r2, 6=offset
% span: half-width of the grid around the optimum, in ln units for the log
%       parameters (0.5 is about -40% to +65%) or degrees for the offset
idx = [4 5];
span = [0.5 0.5];
npts = 4;    % grid is npts x npts, so npts^2 calls to Calc_T0
cost_surface(fixed, data, q_crit, idx, span, npts)

function cost_surface(fixed, data, q_crit, idx, span, npts)
    % Sum of squared residuals over a grid of two parameters. The other
    % parameters are held at their optimized values.
    names = ["ln(K_c)", "ln(K_{Ni})", "ln(t_c)", "ln(r1)", "ln(r2)", "offset (deg)"];
    isLog = [true true true true true false];
    q_crit = q_crit(:).';

    % Grid in optimization space
    g1 = linspace(q_crit(idx(1)) - span(1), q_crit(idx(1)) + span(1), npts);
    g2 = linspace(q_crit(idx(2)) - span(2), q_crit(idx(2)) + span(2), npts);
    [G1, G2] = meshgrid(g1, g2);

    % Run the forward model at each grid point and sum the squared residuals
    S = nan(size(G1));
    for k = 1:numel(G1)
        q = q_crit;
        q(idx) = [G1(k), G2(k)];
        try
            r = res(q, fixed, data);   % calls Calc_T0 internally
            S(k) = sum(r.^2);
        catch
            S(k) = NaN;               % skip points where the model fails
        end
    end

    % Plot in physical units (exp for the log parameters)
    X = G1; Y = G2;
    % if isLog(idx(1)), X = exp(G1); end
    % if isLog(idx(2)), Y = exp(G2); end
    %xopt = to_physical(q_crit);
    xopt = q_crit;
    S_opt = sum(res(q_crit, fixed, data).^2);

    figure(5)
    clf
    contourf(X, Y, S, 'EdgeColor', 'none')
    hold on
    plot(xopt(idx(1)), xopt(idx(2)), 'r.', 'MarkerSize', 25)
    xlabel(names(idx(1)))
    ylabel(names(idx(2)))
    axis equal
    % if isLog(idx(1)), set(gca, 'XScale', 'log'); end
    % if isLog(idx(2)), set(gca, 'YScale', 'log'); end
    colorbar
    fontsize(16, "points")
end

% function f = res(q, fixed, data)
%     % Convert from log space to physical values
%     x = to_physical(q);
%     Kf = x(1);
%     Ks = x(2);
%     h = [x(3), fixed.tsub];
%     r = x(4:5);
%     offset = x(6);
%     C = fixed.C; a = fixed.a; R = fixed.R;
%     Rth = fixed.Rth; P = fixed.P; freq = fixed.f;
% 
%     % Organize thermal conductivity array
%     Kf = [Kf, 0, 0, Kf, 0, Kf].';
%     Ks = [Ks, 0, 0, Ks, 0, Ks].'; % (6,1)
%     K = [Kf,Ks]; % (6,2)
% 
%     % Compute T0hat(U,V)
%     [X,Y,phase_model,~] = Calc_T0(K(1,1),K(2,1),K(3,1),K(4,1),K(5,1),K(6,1),...
%         C(1),a(1),R(1),h(1),K(1,2),K(2,2),K(3,2),K(4,2),K(5,2),K(6,2),...
%         C(2),a(2),R(2),h(2),Rth,r(1),r(2),P,freq);
% 
%     % Scattered interpolant
%     phase_model_interp = scatteredInterpolant(X, Y, phase_model);
%     phase_pred = phase_model_interp(data.X, data.Y) + offset;
% 
%     if isempty(phase_pred)
%         warning("fm returned empty array")
%     end
% 
%     % difference between model and data
%     f = data.phase - phase_pred;
% end