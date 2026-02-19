% DubinsFsolveMultiVehicle_new.m
% Multi-vehicle CSCCSC solver + plotter (fsolve with penalty, optional fmincon fallback)
% Supports 'TerminalDirFree' to optimize goal heading.

function results = DubinsFsolveMultiVehicle_new(starts, goals, L, r, res_thresh, varargin)
    if nargin < 4 || isempty(r)
        r = 1.0;
    end
    if nargin < 5 || isempty(res_thresh)
        res_thresh = 1e-4;
    end

    % --- basic checks ---
    assert(size(starts,2) == 3, 'starts must be N x 3');
    assert(size(goals,2)  == 3, 'goals must be N x 3');
    N = size(starts,1);
    if isscalar(L)
        L = repmat(L, N, 1);
    else
        assert(numel(L) == N, 'L must be scalar or N-vector');
        L = L(:);
    end

    % --- optional behavior ---
    ip = inputParser;
    ip.KeepUnmatched = false;
    addParameter(ip, 'do_plot', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'save_mat', "", @(s) isstring(s) || ischar(s));
    addParameter(ip, 'case_name', "", @(s) isstring(s) || ischar(s));
    addParameter(ip, 'ds', 0.02, @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(ip, 'plot_xlim', [], @(v) isempty(v) || (isnumeric(v) && numel(v) == 2));
    addParameter(ip, 'plot_ylim', [], @(v) isempty(v) || (isnumeric(v) && numel(v) == 2));
    addParameter(ip, 'plot_ticks', [], @(v) isempty(v) || (isnumeric(v) && (numel(v) == 1 || numel(v) == 2)));
    addParameter(ip, 'TerminalDirFree', false, @(x) islogical(x) || (isnumeric(x) && isscalar(x)));
    parse(ip, varargin{:});
    opt = ip.Results;

    do_plot = logical(opt.do_plot);
    ds = opt.ds;
    is_free = logical(opt.TerminalDirFree);

    % --- solver options ---
    opts_fsolve = optimoptions('fsolve', ...
        'Display','off', ...
        'Algorithm','levenberg-marquardt', ...
        'MaxFunctionEvaluations', 5000, ...
        'MaxIterations', 800);

    have_fmincon = (exist('fmincon','file') == 2);
    if have_fmincon
        opts_fmincon = optimoptions('fmincon', ...
            'Display','off', ...
            'Algorithm','interior-point', ...
            'MaxFunctionEvaluations', 6000, ...
            'MaxIterations', 500);
    end

    % --- mode sets (CSC only) ---
    modes = ["RSR","RSL","LSR","LSL"];

    % --- plotting setup ---
    if do_plot
        figure; hold on; axis equal; grid on;
        title(sprintf('CSCCSC multi (N=%d, Free=%d)', N, is_free), 'FontSize', 14);
        xlabel('x'); ylabel('y');
        plot(starts(:,1), starts(:,2), 'ko', 'MarkerSize', 5, 'DisplayName','starts');
        plot(goals(:,1),  goals(:,2),  'k*', 'MarkerSize', 7, 'DisplayName','goals');
        if ~isempty(opt.plot_xlim), xlim(opt.plot_xlim); end
        if ~isempty(opt.plot_ylim), ylim(opt.plot_ylim); end
    end

    paths_long = cell(N,1);
    paths_short = cell(N,1);

    results = repmat(struct( ...
        'mode1', "", 'mode2', "", 'x', nan, 'f', nan, ...
        'resnorm', inf, 'exitflag', 0, 'solver', "", 'theta_f_opt', nan), N, 1);

    for i = 1:N
        x0 = starts(i,1); y0 = starts(i,2); th0 = starts(i,3);
        xg = goals(i,1);  yg = goals(i,2);  thg = goals(i,3);
        Li = L(i);

        % Goal in start-local frame (fixed reference)
        [xf, yf, thetaf_fixed] = goal_in_start_frame(x0, y0, th0, xg, yg, thg);

        best = struct('mode1',"", 'mode2',"", 'x',nan, 'f',nan, ...
                      'resnorm',inf, 'exitflag',0, 'solver',"", 'theta_f_opt', thg);

        % Deterministic initial guesses for segment lengths
        X0_seg = [
            0.15*Li, 0.20*Li, 0.15*Li, 0.20*Li, 0.10*Li;
            0.25*Li, 0.10*Li, 0.10*Li, 0.25*Li, 0.10*Li;
            0.10*Li, 0.30*Li, 0.10*Li, 0.30*Li, 0.10*Li
        ];

        % If Free, append the local theta goal as initial guess for 6th var
        if is_free
            X0 = [X0_seg, repmat(thetaf_fixed, 3, 1)];
            % perturb_dir = rand(3, 1) * 2 * pi - pi; % Random perturbation in [-pi, pi]
            % X0 = [X0_seg, perturb_dir];
        else
            X0 = X0_seg;
        end

        for m1 = modes
            for m2 = modes
                for k = 1:size(X0,1)
                    x_init = X0(k,:);
                    
                    % Objective Function
                    F = @(x) Fct_penalty_expanded(x, r, Li, xf, yf, thetaf_fixed, m1, m2, is_free);

                    try
                        [x_sol, fval, exitflag] = fsolve(F, x_init, opts_fsolve);
                    catch
                        continue;
                    end

                    % Residual check (first 3 elements are pose error)
                    pose_res = fval(1:3);
                    resnorm = norm(pose_res);

                    % Handle solution variables
                    if is_free
                        segs = x_sol(1:5);
                        thetaf_sol = x_sol(6); % This is local theta
                    else
                        segs = x_sol(1:5);
                        thetaf_sol = thetaf_fixed;
                    end
                    
                    f_last = Li - sum(segs);

                    if exitflag > 0 && f_last >= -1e-6 && all(segs >= -1e-6)
                        if resnorm < best.resnorm
                            best.mode1 = m1; best.mode2 = m2;
                            best.x = x_sol(:).';
                            best.f = f_last;
                            best.resnorm = resnorm;
                            best.exitflag = exitflag;
                            best.solver = "fsolve";
                            % Store global optimized theta (Start Heading + Local Relative)
                            best.theta_f_opt = wrapToPi(th0 + thetaf_sol);
                        end
                    end
                end
            end
        end

        % --- fmincon fallback ---
        if have_fmincon && (~isfinite(best.resnorm) || best.resnorm > res_thresh)
            for m1 = modes
                for m2 = modes
                    x_init = X0(1,:); % Use first guess
                    
                    obj = @(x) obj_fmincon(x, r, Li, xf, yf, thetaf_fixed, m1, m2, is_free);
                    
                    % Constraints: sum(segments) <= L
                    if is_free
                        % vars: [a b c d e theta]
                        % A*x <= b. Only first 5 matter for length.
                        A = [1 1 1 1 1 0]; 
                        b = Li;
                        lb = [0 0 0 0 0 -inf];
                        ub = [Li Li Li Li Li inf];
                    else
                        A = ones(1,5); 
                        b = Li;
                        lb = zeros(1,5); 
                        ub = Li*ones(1,5);
                    end

                    try
                        [x_sol, ~, exitflag] = fmincon(obj, x_init, A, b, [], [], lb, ub, [], opts_fmincon);
                    catch
                        continue;
                    end

                    if is_free
                        segs = x_sol(1:5);
                        thetaf_sol = x_sol(6);
                    else
                        segs = x_sol(1:5);
                        thetaf_sol = thetaf_fixed;
                    end
                    f_last = Li - sum(segs);
                    
                    res = DubinsResidualCSCCSC_new(r, Li, xf, yf, thetaf_sol, segs(1),segs(2),segs(3),segs(4),segs(5), m1, m2);
                    resnorm = norm(res);

                    if exitflag > 0 && resnorm < best.resnorm
                        best.mode1 = m1; best.mode2 = m2;
                        best.x = x_sol(:).';
                        best.f = f_last;
                        best.resnorm = resnorm;
                        best.exitflag = exitflag;
                        best.solver = "fmincon";
                        best.theta_f_opt = wrapToPi(th0 + thetaf_sol);
                    end
                end
            end
        end

        results(i) = best;

        % --- Reconstruct Trajectory ---
        if isfinite(best.resnorm) && best.resnorm <= res_thresh
            if is_free
                segs = best.x(1:5);
                th_local_used = best.x(6);
                fprintf('[Vehicle %d] Optimized Terminal Heading: %.2f rad (%.2f deg)\n', ...
                    i, best.theta_f_opt, rad2deg(best.theta_f_opt));
            else
                segs = best.x(1:5);
                th_local_used = thetaf_fixed;
            end
            
            a = segs(1); b1 = segs(2); c = segs(3);
            d = segs(4); e = segs(5); f = best.f;

            % 1. Forward part in Start Frame
            P1 = sample_csc_local(r, a, b1, c, best.mode1, ds);
            
            % 2. Backward part: Generated in Goal Frame, then transformed to Start Frame.
            % Important: If Free, "Goal Frame" is defined by the OPTIMIZED heading.
            P2g = sample_csc_local(r, d, e, f, best.mode2, ds); 
            P2 = goalpath_to_startframe(P2g, xf, yf, th_local_used);
            P2 = flipud(P2);

            P = [P1; P2(2:end,:)];
            Pworld = startframe_to_world(P, x0, y0, th0);

            paths_long{i} = Pworld(:,1:2);
            paths_short{i} = [];

            if do_plot
                plot(Pworld(:,1), Pworld(:,2), '-', 'LineWidth', 1.6);
                % Show orientation vector at end
                end_x = Pworld(end,1); end_y = Pworld(end,2);
                quiver(end_x, end_y, cos(best.theta_f_opt), sin(best.theta_f_opt), 0.5, 'r', 'LineWidth', 1.5);
            end
        else
            fprintf('[veh %d] FAIL (res=%.3e)\n', i, best.resnorm);
            paths_long{i} = [];
        end
    end

    if do_plot
        legend('off');
    end

    if strlength(string(opt.save_mat)) > 0
        out_path = char(opt.save_mat);
        case_ = char(string(opt.case_name));
        tm = L(1);
        plot_xlim = opt.plot_xlim;
        plot_ylim = opt.plot_ylim;
        plot_ticks = opt.plot_ticks;
        source = 'matlab';
        save(out_path, 'case_', 'tm', 'starts', 'goals', 'paths_long', 'paths_short', ...
             'plot_xlim', 'plot_ylim', 'plot_ticks', 'ds', 'r', 'res_thresh', 'source', 'results');
    end
end


% ----------------- helpers -----------------

function out = Fct_penalty_expanded(x, r, L, xf, yf, thetaf_fixed, mode1, mode2, is_free)
    % Decouple variables
    if is_free
        segs = x(1:5);
        theta_val = x(6);
    else
        segs = x(1:5);
        theta_val = thetaf_fixed;
    end
    
    % Core residual (Pose Error: x, y, theta) - 3 elements
    res = DubinsResidualCSCCSC_new(r, L, xf, yf, theta_val, segs(1),segs(2),segs(3),segs(4),segs(5), mode1, mode2);
    
    % Individual Inequality constraints (Soft)
    % Enforce each segment >= 0
    neg = @(v) min(0, v);
    ineq_segs = [neg(segs(1)); neg(segs(2)); neg(segs(3)); neg(segs(4)); neg(segs(5))];
    
    % Enforce sum(segs) <= L  => f >= 0
    ineq_len = max(0, sum(segs) - L);
    
    % Output vector:
    % Free Case: 6 vars. Output 9 equations (3 pose + 5 segs + 1 len).
    % Fixed Case: 5 vars. Output 9 equations.
    out = [res(:); ineq_segs; ineq_len];
end

function val = obj_fmincon(x, r, L, xf, yf, thetaf_fixed, mode1, mode2, is_free)
    if is_free
        segs = x(1:5);
        theta_val = x(6);
    else
        segs = x(1:5);
        theta_val = thetaf_fixed;
    end
    
    res = DubinsResidualCSCCSC_new(r, L, xf, yf, theta_val, segs(1),segs(2),segs(3),segs(4),segs(5), mode1, mode2);
    
    pen1 = sum(max(0, -segs));       % Segments non-negative
    pen2 = max(0, sum(segs) - L);    % Total length constraint
    
    val = norm(res)^2 + 1e3*(pen1^2 + pen2^2);
end

% ... (Keep goal_in_start_frame, goalpath_to_startframe, etc. SAME as original) ...
function [xf, yf, thetaf] = goal_in_start_frame(x0, y0, th0, xg, yg, thg)
    dx = xg - x0;
    dy = yg - y0;
    R = [cos(th0) sin(th0); -sin(th0) cos(th0)];
    p = R * [dx; dy];
    xf = p(1); yf = p(2);
    thetaf = wrapToPi(thg - th0);
end

function Pstart = goalpath_to_startframe(Pgoal, xf, yf, thetaf)
    R = [cos(thetaf) -sin(thetaf); sin(thetaf) cos(thetaf)];
    Pstart = zeros(size(Pgoal));
    for k=1:size(Pgoal,1)
        p = [xf; yf] - R * [Pgoal(k,1); Pgoal(k,2)];
        Pstart(k,:) = p.';
    end
end

function Pworld = startframe_to_world(Pstart, x0, y0, th0)
    R = [cos(th0) -sin(th0); sin(th0) cos(th0)];
    Pworld = zeros(size(Pstart));
    for k=1:size(Pstart,1)
        p = [x0; y0] + R * [Pstart(k,1); Pstart(k,2)];
        Pworld(k,:) = p.';
    end
end

function P = sample_csc_local(r, a, b, c, MODE, ds)
    if nargin < 6 || isempty(ds), ds = 0.01; end
    P = zeros(1,2);
    x=0; y=0; th=0;
    P(1,:) = [x,y];
    turn1 = char(MODE); turn1 = turn1(1);
    turn3 = char(MODE); turn3 = turn3(3);
    [x,y,th,P] = propagate_segment(x,y,th,P,'C',a,r,turn1,ds);
    [x,y,th,P] = propagate_segment(x,y,th,P,'S',b,r,' ',ds);
    [x,y,th,P] = propagate_segment(x,y,th,P,'C',c,r,turn3,ds);
end

function [x,y,th,P] = propagate_segment(x,y,th,P,segType,len,r,turnLR,ds)
    if len <= 0, return; end
    n = max(1, ceil(len/ds));
    step = len/n;
    for i=1:n
        if segType == 'S'
            x = x + step*cos(th);
            y = y + step*sin(th);
        else
            sgn = +1;
            if turnLR == 'R', sgn = -1; end
            th0 = th;
            th1 = th0 + sgn*(step/r);
            x = x + sgn*r*(sin(th1) - sin(th0));
            y = y - sgn*r*(cos(th1) - cos(th0));
            th = th1;
        end
        P(end+1,:) = [x,y]; %#ok<AGROW>
    end
end

function ang = wrapToPi(ang)
    ang = mod(ang + pi, 2*pi) - pi;
end