function v_rot = applyRodrigues(v, k, theta)
%applyRodrigues  Rotate vector(s) v around axis k by angle theta (radians).
%
% v can be 1x3 or Nx3. k must be 1x3.

k = k(:)';
kn = norm(k);
if kn < 1e-12
    v_rot = v;
    return;
end
k = k / kn;

c = cos(theta);
s = sin(theta);

if size(v,2) ~= 3
    error('applyRodrigues: v must have 3 columns');
end

% Ensure v is Nx3
v_in = v;
if isvector(v_in)
    v_in = reshape(v_in, 1, 3);
end

% Rodrigues formula
v_rot = v_in * c + cross(repmat(k, size(v_in,1), 1), v_in, 2) * s + repmat(k, size(v_in,1), 1) .* (v_in * k') * (1-c);

% Preserve input shape
if isvector(v)
    v_rot = v_rot(1,:);
end
end
