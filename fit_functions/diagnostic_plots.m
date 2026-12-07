function [] = diagnostic_plots(q_crit, fixed, data, residual)
    x_crit = to_physical(q_crit);
    Kc = x_crit(1);
    Ksub = x_crit(2);
    free.K(:,1) = [Kc, 0, 0, Kc, 0, Kc].';
    free.K(:,2) = [Ksub, 0, 0, Ksub, 0, Ksub];
    free.tc = x_crit(3);
    free.r = x_crit(4:5);
    free.offset = x_crit(6);
    
    % run forward model
    [X,Y,phase_model,~] = Calc_T0(free.K(1,1), free.K(2,1), free.K(3,1),...
        free.K(4,1), free.K(5,1), free.K(6,1), fixed.C(1), fixed.a(1), fixed.R(1),...
        free.tc, free.K(1,2), free.K(2,2), free.K(3,2), free.K(4,2),...
        free.K(5,2),free.K(6,2), fixed.C(2), fixed.a(2), fixed.R(2), fixed.tsub,...
        fixed.Rth, free.r(1), free.r(2), fixed.P, fixed.f);

    % Display observed phase
    figure(1)
    clf
    hold on
    scatter3(data.X*1E+06, data.Y*1E+06, data.phase, 35, data.phase, 'filled')
    xlabel("X (um)")
    ylabel("Y (um)")
    zlabel("Phase (deg)")
    title("Observed Phase (deg)")
    colorbar
    fontsize(16,"points")

    % Scattered interpolant
    phase_model_interp = scatteredInterpolant(X, Y, phase_model);
    phase_pred = phase_model_interp(data.X, data.Y) + free.offset;

    % Display residual phase
    figure(2)
    clf
    hold on
    scatter3(data.X, data.Y, residual, 20, residual,'filled')
    xlabel("X (m)")
    ylabel("Y (m)")
    title("Residual Phase (deg)")
    colorbar
    fontsize(18,"points")

    % Display parity
    figure(3)
    clf
    hold on
    plot(data.phase, phase_pred, '.')
    lb = min(data.phase, [], "all");
    ub = max(data.phase, [], "all");
    plot([lb, ub],[lb, ub])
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