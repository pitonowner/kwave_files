function pField = compute_field(X,Y,Z, r_n, phContr, k, m, numEl)

    pField = zeros(size(X));
    nUnit = [0;0;1];

    for n = 1:numEl
        rx = X - r_n(1,n);
        ry = Y - r_n(2,n);
        rz = Z - r_n(3,n);
    
        rnAbs = sqrt(rx.^2 + ry.^2 + rz.^2);
        cosTheta = max((nUnit(1)*rx + nUnit(2)*ry + nUnit(3)*rz) ./ rnAbs , 0);
        pressLev = cosTheta .^ m; % Directionality 
        prop = exp(-1j*k*rnAbs) ./ rnAbs; % Propagation
        pField = pField + phContr(n) * pressLev .* prop;
    end
end