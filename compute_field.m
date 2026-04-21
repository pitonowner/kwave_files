function pField = compute_field(X, Y, Z, rnVector, phContr, k, m, numEl)

    pField = zeros(size(X));
    nUnit = [0;0;1];

    for n = 1:numEl
        rx = X - rnVector(1,n);
        ry = Y - rnVector(2,n);
        rz = Z - rnVector(3,n);
    
        rnAbs = sqrt( rx .^ 2 + ry .^ 2 + rz .^ 2);
        cosTheta = max( ( nUnit( 1 ) * rx + nUnit( 2 ) * ry + nUnit( 3 ) * rz ) ./ rnAbs , 0);
        pressLev = cosTheta .^ m;           % Angular component
        prop = exp(-1j*k*rnAbs) ./ rnAbs;   % Propagation
        pField = pField + phContr(n) * pressLev .* prop;
    end
end