% getCSCendpoint_new.m
% Robust CSC endpoint (local frame).
% Initial pose: (0,0,0), heading along +x.
% a,b,c are arc/straight/arc LENGTHS (not angles). Radius r.
%
% MODE in {"RSR","RSL","LSR","LSL"}.
%
% Returns:
%   (x,y,theta) at the end of the 3-segment path.

function [x, y, theta] = getCSCendpoint_new(r, a, b, c, MODE)

    turn1 = char(MODE); turn1 = turn1(1);
    turn3 = char(MODE); turn3 = turn3(3);

    % after first arc
    [p1, th1] = arc_disp(r, a, turn1);

    % after straight
    R1 = [cos(th1) -sin(th1); sin(th1) cos(th1)];
    p2 = p1 + R1 * [b; 0];

    % after last arc (expressed in frame aligned with th1)
    [p3_local, dth3] = arc_disp(r, c, turn3);
    p3 = p2 + R1 * p3_local;

    x = p3(1);
    y = p3(2);
    theta = wrapToPi_local(th1 + dth3);
end

function [p, dth] = arc_disp(r, s, turnLR)
    if s == 0
        p = [0;0]; dth = 0; return;
    end
    ang = s/r; % positive magnitude
    if turnLR == 'L'
        dth = +ang;
        p = r * [sin(ang); (1 - cos(ang))];
    else
        dth = -ang;
        p = r * [sin(ang); -(1 - cos(ang))];
    end
end

function ang = wrapToPi_local(ang)
    ang = mod(ang + pi, 2*pi) - pi;
end
