function fim_analysis(q_crit, J, resnorm, residual)
    
    x_crit = to_physical(q_crit);
    
    names = ["Kf","Ks","hf","r1","r2","offset"];
    q_crit = q_crit(:); x_crit = x_crit(:);
    n = numel(residual);       % number of phase measurements
    p = numel(q_crit);         % number of fitted parameters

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