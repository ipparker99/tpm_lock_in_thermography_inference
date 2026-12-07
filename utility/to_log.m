function x = to_log(x)
    % Map optimization variables to physical parameters
    q = x(:).';
    x = [log(q(1:5)), q(6)];
end