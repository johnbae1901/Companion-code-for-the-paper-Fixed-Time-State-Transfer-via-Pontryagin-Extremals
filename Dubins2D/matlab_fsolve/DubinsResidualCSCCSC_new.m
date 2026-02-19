

function output = DubinsResidualCSCCSC_new(r, l, xf, yf, thetaf, a, b, c, d, e, mode1, mode2)

    [x1, y1, theta1] = getCSCendpoint_new(r, a, b, c, mode1);
    [x2, y2, theta2] = getCSCendpoint_new(r, d, e, l - a - b - c - d - e, mode2);

    chi1Endpoint = [x1, y1, theta1];
    X2Endpoint = [x2, y2] * [cos(thetaf), -sin(thetaf); sin(thetaf), cos(thetaf)]';
    chi2Endpoint = [-X2Endpoint, theta2] + [xf, yf, thetaf];
    
    output = chi1Endpoint - chi2Endpoint;
end