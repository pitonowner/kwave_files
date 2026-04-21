function g = compute_g(rn, r0, k, m, numEl)

g = zeros(1, numEl); % Number of antenna elements
nNorm = [0;0;1];

    for n = 1:numEl
        Rvec = r0 - rn(:, n);
        Rabs = norm( Rvec );
        Rnorm = Rvec / Rabs;
        cosTheta = max( dot( nNorm, Rnorm ), 0 );
        cosmTheta = cosTheta ^ m;
    
        g( n ) = cosmTheta * exp( -1j * k * Rabs ) / Rabs;
    end
    disp(cosmTheta);
end