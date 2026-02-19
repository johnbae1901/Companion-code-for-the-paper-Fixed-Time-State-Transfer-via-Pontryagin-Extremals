function [residuals, data] = calcResidual_HH(X, params)
% calcResidual_HH Computes the mismatch between two H-curves at connection point.

    % 1. Parse Optimization Variables
    theta1  = X(1);
    taui    = X(2);
    taudoti = X(3);
    zeta1   = X(4);
    theta2  = X(5);
    tauf    = X(6);
    taudotf = X(7);
    zeta2   = X(8);
    tau_connect = X(9); % The connection time

    % Initial Conditions
    xi = params.initialState(1); yi = params.initialState(2); zi = params.initialState(3);
    vxi = params.initialState(4); vyi = params.initialState(5); vzi = params.initialState(6);
    
    % Terminal Conditions
    xf = params.terminalState(1); yf = params.terminalState(2); zf = params.terminalState(3);
    
    if params.isFree
        % Extract Variable Terminal Velocity
        vxf = X(10); vyf = X(11); vzf = X(12);
        % Normalize immediately
        v_norm = norm([vxf, vyf, vzf]);
        if v_norm < 1e-9, v_norm = 1; end % Safety
        vxf = vxf/v_norm; vyf = vyf/v_norm; vzf = vzf/v_norm;
    else
        % Use Fixed Terminal Velocity
        vxf = params.terminalState(4); vyf = params.terminalState(5); vzf = params.terminalState(6);
    end

    % 2. Compute Initial Accelerations (Auxiliary Points)
    % Uses utils function (appended below or in separate file)
    ai = utils_circlePoint(vxi, vyi, vzi, theta1);
    af = utils_circlePoint(vxf, vyf, vzf, theta2);

    % 3. Integrate Forward Segment (0 to tau_connect)
    % Direction = +1
    [end1, traj1] = integrate_helicoidal(tau_connect, ...
        xi, yi, zi, vxi, vyi, vzi, ai, zeta1, taui, taudoti, 1, params);

    % 4. Integrate Backward Segment (0 to L - tau_connect)
    % Direction = -1 (Starts at xf, goes backwards)
    [end2, traj2] = integrate_helicoidal(params.l - tau_connect, ...
        xf, yf, zf, vxf, vyf, vzf, af, zeta2, tauf, taudotf, -1, params);

    % 5. Compute Residuals
    % Difference in position and velocity at the meeting point
    diff_pos = [end1.x - end2.x; end1.y - end2.y; end1.z - end2.z];
    diff_vel = [end1.vx - end2.vx; end1.vy - end2.vy; end1.vz - end2.vz];
    
    % Penalty to keep connection time within [0, L]
    time_penalty = max(0, -tau_connect) + max(0, tau_connect - params.l);
    
    residuals = [diff_pos; diff_vel; time_penalty];

    % 6. Store Data (for visualization/debugging)
    if nargout > 1
        data.traj1 = traj1;
        data.traj2 = traj2;
        data.tau_sol = tau_connect;
        data.vf_sol = [vxf, vyf, vzf];
    end
end