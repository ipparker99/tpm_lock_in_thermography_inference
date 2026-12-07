function x = to_physical(q)
    % Map optimization variables to physical parameters
    q = q(:).';
    x = [exp(q(1:5)), q(6)];
end