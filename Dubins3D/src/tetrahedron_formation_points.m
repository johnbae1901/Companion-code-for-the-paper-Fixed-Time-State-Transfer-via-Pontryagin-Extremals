function [pos, dir] = tetrahedron_formation_points(mode, side_length, center, dir_mode)
% pos: Mx3, dir: Mx3  (goal position + goal unit direction)
%
% mode:
%   'vertices'
%   'edge_midpoints'
%   'vertices_and_edges' (or 'all')
%
% dir_mode:
%   'fixed_x'  : all goals have direction [1 0 0]
%   'outward'  : direction points outward from center

if nargin < 3 || isempty(center)
    center = [0 0 0];
end
if nargin < 4 || isempty(dir_mode)
    dir_mode = 'fixed_x';
end

s = side_length;

% Regular tetrahedron vertices: scaled so that edge length becomes s.
% Base vertices at (+/-1,+/-1,+/-1) with even number of minus signs:
% Distance between any two is 2*sqrt(2). So scale by s/(2*sqrt(2)).
k = s/(2*sqrt(2));
V = k * [ 1  1  1;
          1 -1 -1;
         -1  1 -1;
         -1 -1  1] + center;

% Edge midpoints (6 edges)
E = nchoosek(1:4, 2);                 % 6x2 index pairs
M = 0.5*(V(E(:,1),:) + V(E(:,2),:));  % 6x3

switch lower(mode)
    case 'vertices'
        pos = V;
    case 'edge_midpoints'
        pos = M;
    case {'vertices_and_edges','vertices_edges','all'}
        pos = [V; M];                 % 10x3
    otherwise
        error('Unknown formation mode: %s', mode);
end

switch lower(dir_mode)
    case 'fixed_x'
        dir = repmat([1 0 0], size(pos,1), 1);
    case 'fixed_dir'
        u = V(1,:) - center;
        u = u / norm(u);
        dir = repmat(u, size(pos,1), 1);
    case 'outward'
        dir = pos - center;
        dir = dir ./ vecnorm(dir,2,2);
    otherwise
        error('Unknown dir_mode: %s', dir_mode);
end
end
