function res = Unified3DSolve(start6, goal6, L, r, varargin)
% Unified3DSolve  Solves 3D trajectory using combinations of {CSC, CCC, H}.
% [MODIFIED]: TerminalDirFree uses Spherical Coordinates (2 vars) for stability.

    %% 1. Parse Options
    p = inputParser;
    p.addParameter('DeltaT', 0.005, @isnumeric); 
    p.addParameter('Display', 'off', @(x)ischar(x) || isstring(x));
    p.addParameter('Algorithm', 'levenberg-marquardt', @(x)ischar(x) || isstring(x));
    p.addParameter('TerminalDirFree', true, @islogical);

    defaultSegTypes = {'CSC', 'CCC', 'H'};
    p.addParameter('SegmentTypes', defaultSegTypes, @iscell);

    p.parse(varargin{:});
    opt = p.Results;

    %% 2. Problem Setup within Params
    params.l = L;
    params.r = r;
    params.thickness = 2.0; 
    params.epsilon = 1e-10;
    
    params.initialState = start6;
    params.terminalState = goal6;
    params.isFree = opt.TerminalDirFree;

    %% 3. Iterate All Combinations
    segment_types = opt.SegmentTypes;
    best_res_norm = inf;
    best_sol_struct = [];
    best_dir_vec = [];
    
    fsolve_opts = optimoptions('fsolve', ...
        'Display', 'none', ...
        'Algorithm', char(opt.Algorithm), ...
        'FunctionTolerance', 1e-6, ...
        'StepTolerance', 1e-6, ...
        'MaxFunctionEvaluations', 2000);

    found_any = false;

    for i = 1:length(segment_types)
        for j = 1:length(segment_types)
            type1 = segment_types{i};
            type2 = segment_types{j};
            
            % --- Initial Guess with Dynamic Length ---
            tau_guess = L / 2;
            x0_seg1 = get_initial_guess(type1, tau_guess);
            x0_seg2 = get_initial_guess(type2, L - tau_guess);
            
            x0 = [x0_seg1; x0_seg2; tau_guess];
            
            % [MODIFIED] Initial Guess for Free Direction (Spherical Coords)
            if params.isFree
                % 1. Start에서 Goal을 바라보는 벡터 계산
                diff_P = -goal6(1:3) + start6(1:3);
                dist_P = norm(diff_P);
                
                if dist_P < 1e-4
                    % 시작점과 끝점이 거의 같으면 Goal 방향 사용
                    target_dir = goal6(4:6) / norm(goal6(4:6));
                else
                    target_dir = diff_P / dist_P;
                end
                
                % 2. Cartesian -> Spherical (Azimuth, Elevation) 변환
                init_az = atan2(target_dir(2), target_dir(1));
                init_el = asin(max(-1, min(1, target_dir(3)))); % Numerical safety
                
                % 3. 변수 2개만 추가 (vx, vy, vz 대신 az, el)
                x0 = [x0; init_az; init_el]; 
            end
            
            % --- Run Solver ---
            params.type1 = type1;
            params.type2 = type2;
            
            % Helper to know how many vars belong to seg1 vs seg2
            params.n_vars1 = length(x0_seg1);
            params.n_vars2 = length(x0_seg2);
            
            objFun = @(X) calcResidual_Unified_Local(X, params);
            
            try
                [sol, fval, exitflag] = fsolve(objFun, x0, fsolve_opts);
            catch
                exitflag = -1;
            end
            
            if exitflag > 0
                res_norm = norm(fval);
                
                % Keep the best solution (lowest residual)
                if res_norm < 1e-4 && res_norm < best_res_norm
                    best_res_norm = res_norm;
                    
                    % Generate Trajectories for Output
                    [~, data] = calcResidual_Unified_Local(sol, params);
                    
                    res_struct.success = true;
                    res_struct.exitflag = exitflag;
                    res_struct.type1 = type1;
                    res_struct.type2 = type2;
                    res_struct.tau = data.tau_sol;
                    res_struct.residual = res_norm;
                    res_struct.terminalDirFree = params.isFree;
                    
                    if params.isFree
                         v_final = data.vf_sol;
                         v_goal_input = goal6(4:6) / norm(goal6(4:6));
                         res_struct.dir_alignment = dot(v_final, v_goal_input);
                    else
                         res_struct.dir_alignment = 1.0;
                    end

                    res_struct.trajForward = [data.traj1.x(:), data.traj1.y(:), data.traj1.z(:), ...
                                              data.traj1.vx(:), data.traj1.vy(:), data.traj1.vz(:)];
                    res_struct.trajBackward = [data.traj2.x(:), data.traj2.y(:), data.traj2.z(:), ...
                                               data.traj2.vx(:), data.traj2.vy(:), data.traj2.vz(:)];
                    
                    if params.isFree
                         theta_opt = sol(end-1);
                         phi_opt   = sol(end);
                         best_dir_vec = [cos(phi_opt) * cos(theta_opt), ...
                                         cos(phi_opt) * sin(theta_opt), ...
                                         sin(phi_opt)];
                    end

                    best_sol_struct = res_struct;
                    found_any = true;
                end
            end
        end
    end
    
    %% 4. Final Output Construction
    if found_any
        res = best_sol_struct;
        if params.isFree && ~isempty(best_dir_vec)
            fprintf('[Unified3DSolve] Optimized Terminal Direction (Best): [%.2f, %.2f, %.2f]\n', ...
                     best_dir_vec(1), best_dir_vec(2), best_dir_vec(3));
        end
    else
        res.success = false;
        res.exitflag = -2;
        res.trajForward = [];
        res.trajBackward = [];
    end
end

%% --- Local Helper Functions ---

function x0_seg = get_initial_guess(type, duration)
    if strcmp(type, 'H')
        % H: 4 vars [theta, tau_init, taudot_init, zeta]
        x0_seg = [0.0; 0.5; 0.0; 0.0];
    elseif strcmp(type, 'CCC')
        L_guess = duration / 3;
        x0_seg = [L_guess; L_guess; 0.0]; 
    else 
        L_guess = duration / 3;
        x0_seg = [L_guess; L_guess; 0.0; 0.0];
    end
end

function p_full = restore_params(type, p_opt)
    if strcmp(type, 'CCC')
        p_full = [p_opt(1); p_opt(2); p_opt(3); 0.0];
    else
        p_full = p_opt;
    end
end

function [residuals, data] = calcResidual_Unified_Local(X, params)
    n1 = params.n_vars1;
    n2 = params.n_vars2;
    
    p1_opt = X(1:n1);
    p2_opt = X(n1+1 : n1+n2);
    tau_connect = X(n1+n2+1);
    
    params1_full = restore_params(params.type1, p1_opt);
    params2_full = restore_params(params.type2, p2_opt);
    
    % --- [MODIFIED] Terminal Direction Handling ---
    idx_start_term = n1 + n2 + 2;
    
    if params.isFree
        % 변수 2개 (Azimuth, Elevation) 추출
        az = X(idx_start_term);
        el = X(idx_start_term+1);
        
        % Spherical -> Cartesian 변환 (항상 크기 1인 단위 벡터 보장)
        c_el = cos(el);
        vxf = c_el * cos(az);
        vyf = c_el * sin(az);
        vzf = sin(el);
        
        vf = [vxf, vyf, vzf];
        % unit_err 계산 불필요 (항상 0임)
    else
        vf = params.terminalState(4:6);
    end
    
    state_i = params.initialState; 
    state_f = [params.terminalState(1:3), -vf];
    
    % [Hybrid Execution]
    if nargout > 1
        % Plotting Mode
        [end1, traj1] = compute_segment_numerical(params.type1, params1_full, tau_connect, state_i, 1, params);
        [end2, traj2] = compute_segment_numerical(params.type2, params2_full, params.l - tau_connect, state_f, -1, params);
        data.traj1 = traj1; data.traj2 = traj2;
        data.tau_sol = tau_connect; data.vf_sol = vf;
    else
        % Solver Mode
        end1 = compute_segment_analytic(params.type1, params1_full, tau_connect, state_i, 1, params);
        end2 = compute_segment_analytic(params.type2, params2_full, params.l - tau_connect, state_f, -1, params);
    end
    
    diff_pos = [end1.x - end2.x; end1.y - end2.y; end1.z - end2.z];
    diff_vel = [end1.vx - end2.vx; end1.vy - end2.vy; end1.vz - end2.vz];
    
    time_penalty = max(0, -tau_connect) + max(0, tau_connect - params.l);
    
    geom_penalty = 0;
    
    % Segment 1 Checks
    if ~strcmp(params.type1, 'H')
        t1 = params1_full(1); t2 = params1_full(2); t3 = tau_connect - t1 - t2;
        geom_penalty = geom_penalty + sum(max(0, -[t1, t2, t3]));
    end
    
    % Segment 2 Checks
    if ~strcmp(params.type2, 'H')
        t1 = params2_full(1); t2 = params2_full(2); t3 = (params.l - tau_connect) - t1 - t2;
        geom_penalty = geom_penalty + sum(max(0, -[t1, t2, t3]));
    end
    
    % [MODIFIED] Residual Construction
    % unit_err 제거됨. 변수 개수(2개 추가)와 Residual 구성이 더 균형 잡힘.
    residuals = [diff_pos; diff_vel; time_penalty * 10; geom_penalty * 10];
end

%% --- 1. Analytic Computation (Fast) ---
function endpoint = compute_segment_analytic(type, p_vec, duration, state0, direction, params)
    if strcmp(type, 'H')
        [endpoint, ~] = compute_segment_numerical(type, p_vec, duration, state0, direction, params);
    else
        t1 = p_vec(1); t2 = p_vec(2); 
        phi1 = p_vec(3); phi2 = p_vec(4);
        t3 = duration - t1 - t2;
        endpoint = compute_endpoint_analytic_core(type, [t1, t2, t3], [phi1, phi2], state0, direction, params.r);
    end
end

function endpoint = compute_endpoint_analytic_core(type, lengths, phis, state0, direction, r)
    pos = state0(1:3)';
    vel = state0(4:6)';
    if direction == -1, vel = -vel; end
    
    T = vel / norm(vel);
    if abs(T(1)) < 0.9, aux = [1; 0; 0]; else, aux = [0; 1; 0]; end
    B = cross(T, aux); B = B / norm(B);
    N = cross(B, T);
    
    if abs(phis(1)) > 1e-9
        N = apply_rodrigues(N, T, phis(1));
    end
    
    if strcmp(type, 'CSC')
        ks = [1/r, 0, 1/r]; 
    else % CCC
        ks = [1/r, -1/r, 1/r]; 
    end
    
    for k = 1:3
        len = lengths(k);
        kappa = ks(k);
        
        if k == 3
            if strcmp(type, 'CSC')
                if abs(phis(2)) > 1e-9, N = apply_rodrigues(N, T, phis(2)); end
            end
        end
        
        if abs(len) < 1e-9, continue; end
        
        if abs(kappa) < 1e-9 
            pos = pos + T * len;
        else 
            theta = kappa * len;
            sin_t = sin(theta); cos_t = cos(theta);
            d_pos = (sin_t / kappa) * T + ((1 - cos_t) / kappa) * N;
            pos = pos + d_pos;
            
            T_next = T * cos_t + N * sin_t;
            N_next = -T * sin_t + N * cos_t;
            T = T_next; N = N_next;
        end
    end
    
    endpoint.x = pos(1); endpoint.y = pos(2); endpoint.z = pos(3);
    if direction == -1
        endpoint.vx = -T(1); endpoint.vy = -T(2); endpoint.vz = -T(3);
    else
        endpoint.vx = T(1); endpoint.vy = T(2); endpoint.vz = T(3);
    end
end

%% --- 2. Numerical Computation (Detailed for Plotting) ---
function [endpoint, traj] = compute_segment_numerical(type, p_vec, duration, state0, direction, params)
    if strcmp(type, 'H')
        theta = p_vec(1); tau_val = p_vec(2); taudot_val = p_vec(3); zeta = p_vec(4);
        avec = utils_circlePoint(state0(4), state0(5), state0(6), theta);
        [endpoint, traj] = integrate_helicoidal(duration, state0(1), state0(2), state0(3), ...
            state0(4), state0(5), state0(6), avec, zeta, tau_val, taudot_val, direction, params);
    else
        t1 = p_vec(1); t2 = p_vec(2); 
        phi1 = p_vec(3); phi2 = p_vec(4);
        t3 = duration - t1 - t2;
        [endpoint, traj] = compute_geometric_segment_analytic_plot(type, [t1, t2, t3], [phi1, phi2], ...
            state0, direction, params.r);
    end
end

function [endpoint, traj] = compute_geometric_segment_analytic_plot(type, lengths, phis, state0, direction, r)
    t_seg = lengths; 
    if strcmp(type, 'CSC'), ks = [1/r, 0, 1/r]; else, ks = [1/r, -1/r, 1/r]; end
    if direction == -1, state0(4:6) = -state0(4:6); end
    
    base_pos = state0(1:3)';
    base_vel = state0(4:6)'; 
    
    T = base_vel / norm(base_vel);
    if abs(T(1)) < 0.9, aux = [1; 0; 0]; else, aux = [0; 1; 0]; end
    B = cross(T, aux); B = B / norm(B);
    N = cross(B, T); 
    
    if abs(phis(1)) > 1e-9
        N = apply_rodrigues(N, T, phis(1));
    end
    
    traj_x = []; traj_y = []; traj_z = [];
    traj_vx = []; traj_vy = []; traj_vz = [];
    time_pts = [];
    
    current_time_accum = 0;
    dt = 0.02; 
    
    for k = 1:3
        len = t_seg(k); kappa = ks(k);
        
        if k == 3 && strcmp(type, 'CSC')
             if abs(phis(2)) > 1e-9, N = apply_rodrigues(N, T, phis(2)); end
        end
        
        if len < 1e-9
            continue; 
        end
        
        s_values = 0:dt:len;
        if s_values(end) ~= len
            s_values = [s_values, len];
        end
        
        for s = s_values
            if abs(kappa) < 1e-9 
                pos_s = base_pos + T * s;
                vel_s = T;
            else 
                theta = kappa * s;
                sin_t = sin(theta); cos_t = cos(theta);
                
                d_pos = (sin_t / kappa) * T + ((1 - cos_t) / kappa) * N;
                pos_s = base_pos + d_pos;
                vel_s = T * cos_t + N * sin_t;
            end
            
            traj_x(end+1) = pos_s(1); traj_y(end+1) = pos_s(2); traj_z(end+1) = pos_s(3); 
            traj_vx(end+1) = vel_s(1); traj_vy(end+1) = vel_s(2); traj_vz(end+1) = vel_s(3);
            time_pts(end+1) = current_time_accum + s;
        end
        
        if abs(kappa) < 1e-9
            base_pos = base_pos + T * len;
        else
            theta = kappa * len;
            sin_t = sin(theta); cos_t = cos(theta);
            d_pos = (sin_t / kappa) * T + ((1 - cos_t) / kappa) * N;
            base_pos = base_pos + d_pos;
            
            T_next = T * cos_t + N * sin_t;
            N_next = -T * sin_t + N * cos_t;
            T = T_next; N = N_next;
        end
        
        current_time_accum = current_time_accum + len;
    end
    
    endpoint.x = base_pos(1); endpoint.y = base_pos(2); endpoint.z = base_pos(3);
    
    if direction == -1
        endpoint.vx = -T(1); endpoint.vy = -T(2); endpoint.vz = -T(3);
        
        traj.x = traj_x; traj.y = traj_y; traj.z = traj_z;
        traj.vx = -traj_vx; traj.vy = -traj_vy; traj.vz = -traj_vz;
        traj.t = time_pts; 
    else
        endpoint.vx = T(1); endpoint.vy = T(2); endpoint.vz = T(3);
        
        traj.x = traj_x; traj.y = traj_y; traj.z = traj_z;
        traj.vx = traj_vx; traj.vy = traj_vy; traj.vz = traj_vz;
        traj.t = time_pts;
    end
end

%% --- Common Helpers ---
function v_rot = apply_rodrigues(v, k, theta)
    k = k / norm(k);
    v_rot = v * cos(theta) + cross(k, v) * sin(theta) + k * dot(k, v) * (1 - cos(theta));
end

function avec = utils_circlePoint(vx, vy, vz, theta)
    v = [vx; vy; vz]; v = v / norm(v);
    if abs(v(1)) < 0.9, aux = [1;0;0]; else, aux = [0;1;0]; end
    b = cross(v, aux); b = b/norm(b);
    n = cross(b, v);
    avec = (n * cos(theta) + b * sin(theta))';
end