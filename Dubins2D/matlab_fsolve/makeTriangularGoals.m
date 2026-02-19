% makeTriangularGoals.m
% Build equilateral-triangular formation goals with m columns (1+2+...+m vehicles).
% side = inter-vehicle distance along edges (default 2).
% thetag = common heading (default 0).
%
% Column counts: 1,2,...,m (right to left). For m=4 => 10 vehicles.
% Coordinates match the pattern used in your python script when side=2:
%   x step = sqrt(3), y step between adjacent columns = 1, and within column = 2.
%
% Order:
%   Keep Chen/Table2-style order for the first 6 vehicles when m>=3,
%   then append the new leftmost column from top to bottom.
%
% If you don't care about legacy ordering, you can generate your own ordering easily.

function goals = makeTriangularGoals(m, side, thetag)

    if nargin < 1 || isempty(m), m = 3; end
    if nargin < 2 || isempty(side), side = 2; end
    if nargin < 3 || isempty(thetag), thetag = 0; end

    % spacing for equilateral grid with edge length = side
    dx = sqrt(3)/2 * side;   % for side=2 => dx=sqrt(3)
    dy = side/2;             % for side=2 => dy=1

    % build columns
    cols = cell(m,1);
    for col = 0:(m-1)
        x = (1 - col) * dx;
        ys = zeros(col+1,1);
        for k = 0:col
            ys(k+1) = (col - 2*k) * dy;   % col=2 => 2,0,-2 (when dy=1)
        end
        cols{col+1} = [repmat(x, col+1, 1), ys, repmat(thetag, col+1, 1)];
    end

    % legacy order for m>=3 (matches your earlier 6-goal list):
    % [ (dx,0), (0,dy), (-dx,2dy), (-dx,0), (-dx,-2dy), (0,-dy) ]
    if m >= 3
        g1 = [ dx,   0*dy, thetag];
        g2 = [ 0*dx, 1*dy, thetag];
        g3 = [-dx,   2*dy, thetag];
        g4 = [-dx,   0*dy, thetag];
        g5 = [-dx,  -2*dy, thetag];
        g6 = [ 0*dx,-1*dy, thetag];
        goals = [g1; g2; g3; g4; g5; g6];
    else
        goals = vertcat(cols{:});
        return;
    end

    % append any extra columns beyond the first 3
    for col = 3:(m-1)
        block = cols{col+1};
        % sort top->bottom by y
        [~, idx] = sort(block(:,2), 'descend');
        goals = [goals; block(idx,:)]; %#ok<AGROW>
    end
end
