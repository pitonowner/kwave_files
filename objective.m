function val = objective(phi, g)
    w = exp(1j * phi);
    p = sum(g .* w);
    val = -abs(p);   % maximize |p|
end