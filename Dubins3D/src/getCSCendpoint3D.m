function [output_x, output_y, output_z, output_vx, output_vy, output_vz] = getCSCendpoint3D(r, a, b, c, phi1, phi2, x0, y0, z0, vx0, vy0, vz0, direction)
    % initial location = (0, 0, 0) and initial velocity = (1, 0, 0)

    [x, y, theta] = getCSCendpoint(r, a, b, c, "LSL");
    loc = [x, y, 0];
    vel = [cos(theta), sin(theta), 0];
    
    [xCS, yCS, thetaCS] = getCSCendpoint(r, a, b, 0, "LSL");
    locCS = [xCS, yCS, 0];
    velCS = [cos(thetaCS), sin(thetaCS), 0];
    
    % 1. Apply phi1
    loc1 = applyRodrigues(loc(1), loc(2), loc(3), 1, 0, 0, phi1);
    vel1 = applyRodrigues(vel(1), vel(2), vel(3), 1, 0, 0, phi1);
    loc1CS = applyRodrigues(locCS(1), locCS(2), locCS(3), 1, 0, 0, phi1);
    vel1CS = applyRodrigues(velCS(1), velCS(2), velCS(3), 1, 0, 0, phi1);
    
    % 2. Apply phi2
    loc2temp = loc1 - loc1CS;
    loc2 = loc1CS + applyRodrigues(loc2temp(1), loc2temp(2), loc2temp(3), vel1CS(1), vel1CS(2), vel1CS(3), phi2);
    vel2 = applyRodrigues(vel1(1), vel1(2), vel1(3), vel1CS(1), vel1CS(2), vel1CS(3), phi2);
    

    % Meet initial conditions
    % if vx0 == 1
    %     if direction == "forward"
    %         loc3 = loc2;
    %         vel3 = vel2;
    %     elseif direction == "backward"
    %         loc3 = -loc2;
    %         vel3 = -vel2;
    %     end        
    %     % R = eye(3);
    %     % if (direction == "backward") R = [-1 0 0; 0 1 0; 0 0 -1];, end;
    % elseif vx0 == -1
    %     if direction == "forward"
    %         loc3 = -loc2;
    %         vel3 = -vel2;
    %     elseif direction == "backward"
    %         loc3 = loc2;
    %         vel3 = vel2;
    %     end
    %     % R = [-1 0 0; 0 1 0; 0 0 -1];
    %     % if (direction == "backward") R = eye(3);, end;
    % elseif direction == "forward"
    %     k = 1/sqrt(vy0^2+vz0^2) * [0, -vz0, vy0];
    %     loc3 = applyRodrigues(loc2(1), loc2(2), loc2(3), )
    %     % R = vx0 * eye(3) + sqrt(1-vx0^2)/sqrt(vy0^2+vz0^2) * [0 -vy0 -vz0; vy0 0 0; vz0 0 0];
    %     % disp('R called during forward');
    % elseif direction == "backward"
    % 
    %     % R = -vx0 * eye(3) + sqrt(1-vx0^2)/sqrt(vy0^2+vz0^2) * [0 vy0 vz0; -vy0 0 0; -vz0 0 0];
    %     % disp('R called during backward');
    % end

    % Robustly build a rotation R that maps the x-axis to the initial velocity
    % direction v0 = (vx0,vy0,vz0). The original code handled vx0==±1 as exact
    % special cases; for random initial conditions vx0 will almost never be
    % exactly ±1, so we use a numerically-stable tolerance-based formula.
    v0 = [vx0, vy0, vz0];
    nv0 = norm(v0);
    if nv0 < 1e-12
        % Degenerate (should not happen): default to x-axis.
        v0 = [1, 0, 0];
        nv0 = 1;
    end
    v0 = v0 / nv0;

    ex = [1, 0, 0];
    c = dot(ex, v0);            % cos(angle)
    ax = cross(ex, v0);
    s = norm(ax);               % sin(angle)

    tol = 1e-10;
    if s < tol
        % v0 almost parallel/anti-parallel to x-axis
        if c > 0
            R = eye(3);
        else
            % 180-deg rotation about y-axis (one valid choice)
            R = [-1 0 0; 0 1 0; 0 0 -1];
        end
    else
        ax = ax / s;
        K = [    0   -ax(3)  ax(2);
              ax(3)    0   -ax(1);
             -ax(2)  ax(1)    0  ];
        % Rodrigues: R = I + sinθ K + (1-cosθ) K^2, with sinθ=s and cosθ=c
        R = eye(3) + s * K + (1 - c) * (K*K);
    end

    % Backward segment uses the same kinematic construction but traversed
    % in reverse; the original implementation applied an additional sign.
    if (direction == "backward"), R = -R; end

    % det(R)
        

    loc3 = R * loc2;
    vel3 = R * vel2;
    loc3 = loc3 + [x0, y0, z0]';

    output_x = loc3(1);
    output_y = loc3(2);
    output_z = loc3(3);
    output_vx = vel3(1);
    output_vy = vel3(2);
    output_vz = vel3(3);

    % if abs(output_vx^2 + output_vy^2 + output_vz^2 - 1) > 0.03, disp(direction), end
end


function output = applyRodrigues(vx, vy, vz, axisX, axisY, axisZ, phi)    
    output = [vx, vy, vz]' * cos(phi) + cross([axisX, axisY, axisZ], [vx, vy, vz])' * sin(phi)...
                + [axisX, axisY, axisZ] * [vx, vy, vz]' * (1-cos(phi)) * [axisX, axisY, axisZ]';

end