load(fullfile("results","results.mat"), "q_crit", "J", "resnorm",...
    "residual", "fixed", "data")

fim_analysis(q_crit, J, resnorm, residual)

diagnose(q_crit, fixed, data, residual)

% function fim_analysis(q_crit, J, resnorm, residual)
% 
%     x_crit = to_physical(q_crit);
% 
%     names = ["Kf","Ks","hf","r1","r2","offset"];
%     q_crit = q_crit(:); x_crit = x_crit(:);
%     n = numel(residual);       % number of phase measurements
%     p = numel(q_crit);         % number of fitted parameters
% 
%     sigma2 = resnorm/(n - p);  % noise variance estimate (deg^2)
% 
%     % Covariance from QR of J (avoids squaring the condition number)
%     [~, Rq] = qr(J, 0);
%     Rinv = Rq \ eye(p);
%     Cov = sigma2 * (Rinv * Rinv.');
% 
%     % Fisher information in the optimization variables (all columns are in
%     % degrees of phase, so no extra scaling is needed)
%     FIM = (J.'*J)/sigma2;
%     disp("cond(J) = " + cond(J) + ",  cond(FIM) = " + cond(FIM))
% 
%     se = sqrt(diag(Cov));
%     Corr = Cov ./ (se*se.');
% 
%     % For log parameters, se is the fractional (relative) standard error.
%     % The offset is raw, so its se is in degrees.
%     isLog = [true true true true true false].';
%     absErr = se;
%     absErr(isLog) = se(isLog) .* x_crit(isLog);
%     pctErr = nan(p,1);
%     pctErr(isLog) = 100*se(isLog);
% 
%     % Approximate 95% intervals (always positive for the log parameters)
%     lo = x_crit - 1.96*se;
%     hi = x_crit + 1.96*se;
%     lo(isLog) = exp(log(x_crit(isLog)) - 1.96*se(isLog));
%     hi(isLog) = exp(log(x_crit(isLog)) + 1.96*se(isLog));
% 
%     disp(table(names(:), x_crit, absErr, pctErr, lo, hi, ...
%         'VariableNames', {'Param','Value','StdErr','PctErr','Lo95','Hi95'}))
%     disp("Correlation matrix:"); disp(array2table(Corr, ...
%         'VariableNames', names, 'RowNames', names))
% 
%     % Weakest-determined direction and strongest-determined direction
%     [V, D] = eig((FIM + FIM.')/2, 'vector');
%     [D, i] = sort(D); V = V(:, i);
%     disp("Smallest / largest FIM eigenvalue: " + D(1) + " / " + D(end))
%     disp(table(names(:), V(:,1), V(:,end),'VariableNames', {'Param','WeakestDirection','StrongestDirection'}))
% end

% function [] = diagnose(q_crit, fixed, data, residual)
%     x_crit = to_physical(q_crit);
%     Kc = x_crit(1);
%     Ksub = x_crit(2);
%     free.K(:,1) = [Kc, 0, 0, Kc, 0, Kc].';
%     free.K(:,2) = [Ksub, 0, 0, Ksub, 0, Ksub];
%     free.tc = x_crit(3);
%     free.r = x_crit(4:5);
%     free.offset = x_crit(6);
% 
%     % run forward model
%     [X,Y,phase_model,~] = Calc_T0(free.K(1,1), free.K(2,1), free.K(3,1),...
%         free.K(4,1), free.K(5,1), free.K(6,1), fixed.C(1), fixed.a(1), fixed.R(1),...
%         free.tc, free.K(1,2), free.K(2,2), free.K(3,2), free.K(4,2),...
%         free.K(5,2),free.K(6,2), fixed.C(2), fixed.a(2), fixed.R(2), fixed.tsub,...
%         fixed.Rth, free.r(1), free.r(2), fixed.P, fixed.f);
% 
%     % Display observed phase
%     figure(1)
%     clf
%     hold on
%     scatter3(data.X*1E+06, data.Y*1E+06, data.phase, 35, data.phase, 'filled')
%     xlabel("X (um)")
%     ylabel("Y (um)")
%     zlabel("Phase (deg)")
%     colorbar
%     fontsize(16,"points")
% 
%     % Scattered interpolant
%     phase_model_interp = scatteredInterpolant(X, Y, phase_model);
%     phase_pred = phase_model_interp(data.X, data.Y) + free.offset;
% 
%     % Display residual phase
%     figure(2)
%     clf
%     hold on
%     scatter3(data.X, data.Y, residual, 20, residual,'filled')
%     xlabel("X (m)")
%     ylabel("Y (m)")
%     zlabel("Residual observed minus predicted")
%     colorbar
%     fontsize(18,"points")
% 
%     % Display parity
%     figure(3)
%     clf
%     hold on
%     plot(data.phase, phase_pred, '.')
%     plot([-200,-120],[-200,-120])
%     xlabel("Observed Phase")
%     ylabel("Predicted Phase")
%     fontsize(18, "points")
% 
%     % Display residual phase
%     figure(4)
%     clf
%     hold on
%     plot(phase_pred, residual,'.')
%     xlabel("Predicted phase (deg)")
%     ylabel("Residual (deg), observed minus predicted")
%     fontsize(18,"points")
%     yline(0)
% end