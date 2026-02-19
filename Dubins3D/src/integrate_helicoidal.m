function [endpoint, traj] = integrate_helicoidal(integration_time, x0, y0, z0, vx0, vy0, vz0, a_vec, zeta, tau_val, taudot_val, direction, params)
% INTEGRATE_HELICOIDAL Unified integrator for H-curves.
% direction: +1 for Forward, -1 for Backward.

    if integration_time <= 1e-9
        % If time is zero, return initial state
        endpoint.x = x0; endpoint.y = y0; endpoint.z = z0;
        endpoint.vx = vx0; endpoint.vy = vy0; endpoint.vz = vz0;
        traj.x = x0; traj.y = y0; traj.z = z0;
        traj.vx = vx0; traj.vy = vy0; traj.vz = vz0;
        return;
    end

    % Initial state vector: [tau; tau_dot; x; y; z; vx; vy; vz; ax; ay; az]
    % Note: acceleration state is part of the auxiliary frame dynamics
    Y0 = [tau_val;
          taudot_val;
          x0; y0; z0;
          vx0; vy0; vz0;
          a_vec(1); a_vec(2); a_vec(3)];

    % ODE Options
    ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-8);

    % Integrate
    % For backward, we integrate over [0, T] but use reversed dynamics.
    [t_out, Y_out] = ode45(@(t, y) ode_dynamics(t, y, zeta, direction, params.epsilon), [0, integration_time], Y0, ode_opts);

    % Extract Results
    endpoint.x  = Y_out(end, 3);
    endpoint.y  = Y_out(end, 4);
    endpoint.z  = Y_out(end, 5);
    endpoint.vx = Y_out(end, 6);
    endpoint.vy = Y_out(end, 7);
    endpoint.vz = Y_out(end, 8);
    
    traj.x = Y_out(:, 3); traj.y = Y_out(:, 4); traj.z = Y_out(:, 5);
    traj.vx = Y_out(:, 6); traj.vy = Y_out(:, 7); traj.vz = Y_out(:, 8);
    traj.t = t_out;
end

function dydt = ode_dynamics(~, y, zeta, dir, eps_val)
    % Unpack
    tau     = y(1);
    tau_dot = y(2);
    % x_vec   = y(3:5);
    v_vec   = y(6:8);
    a_vec   = y(9:11); % This 'a' is the auxiliary vector, not coordinate accel

    v1 = v_vec(1); v2 = v_vec(2); v3 = v_vec(3);
    a1 = a_vec(1); a2 = a_vec(2); a3 = a_vec(3);

    dydt = zeros(11,1);

    % --- Tau Dynamics (The Helicoidal Parameter) ---
    % Original: (3*td^2)/(2*t) ...
    % Singularity Fix: Add epsilon to denominator
    % dir: Forward (+1) means tau evolves normally. Backward (-1) means we reverse time.
    
    % Note on Backward Integration:
    % Ideally, for backward trajectory matching, we want:
    % dx/dt = -v, dv/dt = -a, etc.
    % The user's original code had:
    % Forward: d_tau = tau_dot, d_x = v, d_v = a
    % Backward: d_tau = -tau_dot, d_x = -v, d_v = -a
    % This is consistent with dt -> -dt.
    
    term_singular = (3 * tau_dot^2) / (2 * max(abs(tau), eps_val)); 
    % Note: max(abs(tau), eps) prevents division by zero.
    
    dd_tau = term_singular - 2*tau^3 + 2*tau - zeta*tau*sqrt(abs(tau));

    dydt(1) = dir * tau_dot;
    dydt(2) = dir * dd_tau;

    % --- Spatial Dynamics ---
    % dx/dt = v
    dydt(3) = dir * v1;
    dydt(4) = dir * v2;
    dydt(5) = dir * v3;

    % dv/dt = a (curvature vector)
    dydt(6) = dir * a1;
    dydt(7) = dir * a2;
    dydt(8) = dir * a3;

    % --- Frame Dynamics (da/dt) ---
    % From paper/code: da/dt = -v + tau * (v x a)
    % Cross product v x a:
    cross_v_a_1 = v2*a3 - v3*a2;
    cross_v_a_2 = v3*a1 - v1*a3;
    cross_v_a_3 = v1*a2 - v2*a1;

    dydt(9)  = dir * (-v1 + tau * cross_v_a_1);
    dydt(10) = dir * (-v2 + tau * cross_v_a_2);
    dydt(11) = dir * (-v3 + tau * cross_v_a_3);
end