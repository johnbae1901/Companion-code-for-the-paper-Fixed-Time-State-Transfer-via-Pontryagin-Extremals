function p = utils_circlePoint(vx, vy, vz, theta)
% UTILS_CIRCLEPOINT Returns a point on the circle perpendicular to v at angle theta.

    v = [vx; vy; vz];
    n_v = norm(v);
    if n_v < 1e-9, v = [1;0;0]; else, v = v / n_v; end

    % Pick auxiliary vector not parallel to v
    if abs(v(1)) < 0.9
        a = [1; 0; 0];
    else
        a = [0; 1; 0];
    end

    % Orthonormal basis
    e1 = cross(v, a);
    e1 = e1 / norm(e1);
    e2 = cross(v, e1);
    e2 = e2 / norm(e2);

    % Point on circle
    p = cos(theta)*e1 + sin(theta)*e2;
    % Ensure normalization (though mathematically it should be unit)
    p = p / norm(p);
end