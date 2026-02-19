function v = rand_unit_vec()
%rand_unit_vec  Random unit vector in R^3 (approximately uniform on S^2).
%
% Uses the standard normal trick: normalize a 3D Gaussian.

v = randn(1,3);
if all(abs(v) < 1e-12)
    v = [1, 0, 0];
else
    v = v / norm(v);
end
end
