% main_Unified_3D.m
% Unified 3D Trajectory Solver Driver
% Uses Unified3DSolve function to compute optimal trajectories
% Covers combinations of extremals: {CSC, CCC, H} x {CSC, CCC, H}
%
% Dependencies: 
%   - Unified3DSolve.m (Must be in path)
%   - integrate_helicoidal.m (Existing)
%   - utils_circlePoint.m (Existing)

close all; clear; clc;
warning('off', 'MATLAB:ode45:IntegrationTolNotMet');

%% 1. Problem Setup
L = 6 * pi;                 % Total length (T)
thickness = 3.0;            % Matched to reference file
r = 1.0;                    % Radius for CSC/CCC curves

% Terminal Condition Flag
TerminalDirFree = true;     % true: Optimize vf, false: Fixed vf
SegmentTypes = {'H'};

% Initial State [x, y, z, vx, vy, vz]
xi = 0.0; yi = 0.0; zi = 0.0;
vxi = 1.0; vyi = 0.0; vzi = 0.0;
start6 = [xi, yi, zi, vxi, vyi, vzi];

% Terminal State [x, y, z, vx, vy, vz]
xf = 3.0; yf = 2.0; zf = 1.0;
% xf = 4.0; yf = 1.0; zf = 0.0;
% Target Velocity (Reference if Free, Hard constraint if Fixed)
vxf_ref = 1/sqrt(6); vyf_ref = 1/sqrt(3); vzf_ref = 1/sqrt(2);
% vxf_ref = 1/sqrt(3); vyf_ref = 1/sqrt(3); vzf_ref = 1/sqrt(3);
goal6 = [xf, yf, zf, vxf_ref, vyf_ref, vzf_ref];

fprintf('======================================================\n');
fprintf('Running Unified Solver for T = %.4f\n', L);
if TerminalDirFree, disp('Mode: Terminal Velocity FREE'); else, disp('Mode: Terminal Velocity FIXED'); end
fprintf('======================================================\n');

%% 2. Run Solver (Call Unified3DSolve)
tic;
result = Unified3DSolve(start6, goal6, L, r, ...
                        'TerminalDirFree', TerminalDirFree, ...
                        'Display', 'none', 'SegmentTypes', SegmentTypes);
solveTime = toc;

%% 3. Visualization
if ~result.success
    fprintf('\nNo solution found within tolerance (ExitFlag: %d).\n', result.exitflag);
else
    fprintf('SUCCESS in %.4f sec\n', solveTime);
    fprintf("Solution Type: [%s] -> [%s]\n", result.type1, result.type2);
    fprintf("Connection tau = %.4f (Total L=%.4f)\n", result.tau, L);
    fprintf("Residual Norm  = %.2e\n", result.residual);
    
    % --- Extract Data for Plotting ---
    traj1 = result.trajForward;
    traj2 = result.trajBackward;
    
    % Combine trajectory for continuous tube
    % Note: traj2 is backward, so we flip it to connect smoothly
    full_traj = [traj1; flipud(traj2)]; 
    x_traj = full_traj(:,1);
    y_traj = full_traj(:,2);
    z_traj = full_traj(:,3);

    % Get computed terminal velocity
    vxf_sol = traj2(1,4); vyf_sol = traj2(1,5); vzf_sol = traj2(1,6);
    fprintf("Terminal velocity : %.2f, %.2f, %.2f\n", vxf_sol, vyf_sol, vzf_sol);

    %% --- Visualization Setup ---
    c_path  = [0.20, 0.35, 0.55];  % Slate Blue
    c_start = [0.20, 0.65, 0.35];  % Sage Green
    c_goal  = [0.85, 0.30, 0.30];  % Soft Red
    
    arrow_scale = 1.0; 
    
    % [중요] 튜브 두께 설정 (축 스케일에 따라 변하지 않는 물리적 두께)
    tube_radius = 0.04; 
    if ~TerminalDirFree && isequal(SegmentTypes, {'CSC'}) 
        tube_radius = 0.06;
    elseif TerminalDirFree && isequal(SegmentTypes, {'CSC'}) 
        tube_radius = 0.03;
    end

    %% --- Figure 1: Position Trajectory (Tube Render) ---
    figure(1); clf; set(gcf, 'Color', 'w');
    hold on;
    
    % 1. Plot Trajectory as 3D Tube (Solves thickness consistency issue)
    drawTrajectoryTube(x_traj, y_traj, z_traj, tube_radius, c_path);
      
    % 2. Start Condition
    plot3(xi, yi, zi, 'o', 'Color', c_start, 'MarkerFaceColor', c_start, 'MarkerSize', 8);
    drawArrow3D([xi, yi, zi], [vxi, vyi, vzi], arrow_scale, ...
                'Color', c_start, 'BodyRadius', tube_radius * 1.0, 'HeadRadius', tube_radius*2.5);
    
    % 3. Goal Condition
    plot3(xf, yf, zf, 'o', 'Color', c_goal, 'MarkerFaceColor', c_goal, 'MarkerSize', 8);
    drawArrow3D([xf, yf, zf], [vxf_sol, vyf_sol, vzf_sol], arrow_scale, ...
                'Color', c_goal, 'BodyRadius', tube_radius * 1.0, 'HeadRadius', tube_radius*2.5);

    % 4. Decorate Plot
    ax = gca;

    % Keep true geometry (equal data-unit scaling). NOTE: axis equal can adjust limits,
    % so we set cube-limits AFTER calling it.
    axis(ax, 'equal');

    grid on; box off; % 박스 제거 (큐브 모양 확인하려면 box on 으로 잠깐 바꿔도 됨)
    view(42, 30);

    % % [중요] 조명 설정 (튜브의 입체감을 위해 필수)
    % light('Position', [1 1 1], 'Style', 'infinite');
    % light('Position', [-1 -1 1], 'Style', 'infinite');
    % lighting gouraud;
    material dull; % 번들거림 방지

    % Reduce perspective distortion (optional but usually looks more "uniform" across panels)
    camproj('orthographic');

    % 5. Cube Axis Limits (same span for x/y/z; per-panel tight cube so plots don't become tiny)
    % Include trajectory + start/goal + arrow endpoints so nothing gets clipped.
    pts_lim = [full_traj(:,1:3); ...
               xi, yi, zi; ...
               xf, yf, zf; ...
               (xi + arrow_scale*vxi), (yi + arrow_scale*vyi), (zi + arrow_scale*vzi); ...
               (xf + arrow_scale*vxf_sol), (yf + arrow_scale*vyf_sol), (zf + arrow_scale*vzf_sol)];
    setCubeAxes(ax, pts_lim, 0.12);   % 12% padding (tune if needed)

    ax.XTick = ceil(ax.XLim(1)/2)*2 : 2 : floor(ax.XLim(2));
    ax.YTick = ceil(ax.YLim(1)/2)*2 : 2 : floor(ax.YLim(2));
    ax.ZTick = ceil(ax.ZLim(1)/2)*2 : 2 : floor(ax.ZLim(2));

    % 6. Lock aspect settings so MATLAB doesn't "helpfully" re-stretch the box later
    ax.DataAspectRatio = [1 1 1];
    ax.DataAspectRatioMode = 'manual';
    ax.PlotBoxAspectRatio = [1 1 1];
    ax.PlotBoxAspectRatioMode = 'manual';
    axis(ax, 'vis3d');
% 6. 라벨 위치 재조정
    ax = gca;
    xl = ax.XLim; yl = ax.YLim; zl = ax.ZLim;
    off_x = diff(xl)*0.1; off_y = diff(yl)*0.1; off_z = diff(zl)*0.1;
    
    xlabel(''); ylabel(''); zlabel('');
    text(mean(xl), yl(1)-3*off_y, zl(1), 'x', 'FontSize', 24, 'FontWeight', 'bold', 'Horiz','center');
    text(xl(2)+2.5*off_x, mean(yl)-0.2*off_y, zl(1), 'y', 'FontSize', 24, 'FontWeight', 'bold', 'Horiz','left');
    text(xl(1)-1.5*off_x, yl(1)-1.5*off_y, mean(zl), 'z', 'FontSize', 24, 'FontWeight', 'bold', 'Horiz','left');
    
    % xlh = xlabel('x', 'FontWeight', 'bold'); ylh = ylabel('y', 'FontWeight', 'bold'); zlh = zlabel('z', 'FontWeight', 'bold');
    % % 1. 현재 설정된 축의 범위를 가져옵니다.
    % xl = xlim; 
    % yl = ylim; 
    % zl = zlim;

    % % 2. 축의 길이를 계산합니다.
    % x_range = diff(xl);
    % y_range = diff(yl);
    % z_range = diff(zl);

    % % 3. 띄울 간격을 설정합니다 (예: 전체 축 길이의 8~10%)
    % gapX = 0.25; 
    % gapY = 0.18;

    % % 4. X라벨 위치 설정: X축의 중앙, Y축의 최소값보다 약간 아래
    % xlh.Position = [mean(xl), yl(1) - y_range*gapX, zl(1)];
    % xlh.VerticalAlignment = 'top';       % 글자 위쪽이 기준점 (글자가 아래로 내려감)
    % xlh.HorizontalAlignment = 'center';  % 글자 가운데 정렬

    % % 5. Y라벨 위치 설정: Y축의 중앙, X축의 최소값보다 약간 왼쪽
    % ylh.Position = [xl(2) + x_range*gapY, mean(yl), zl(1)];
    % ylh.VerticalAlignment = 'middle';
    % ylh.HorizontalAlignment = 'right';   % 글자 오른쪽이 기준점 (글자가 왼쪽으로 이동)

    % % 6. Z라벨 (필요시 주석 해제하여 사용)
    % % zlh.Position = [xl(1), yl(2) + y_range*gap, mean(zl)];
    
    ax.FontSize = 20;
    ax.GridAlpha = 0.3; 
    ax.LineWidth = 1.0;
    
    % Legend (튜브용 더미 객체 생성)
    [X_dum, Y_dum, Z_dum] = cylinder(0.1);
    h_tube = plot3(nan, nan, nan, '-', 'Color', c_path, 'LineWidth', 3);
    h_start = plot3(nan, nan, nan, 'o-', 'Color', c_start, 'MarkerFaceColor', c_start, 'LineWidth', 2);
    h_goal = plot3(nan, nan, nan, 'o-', 'Color', c_goal, 'MarkerFaceColor', c_goal, 'LineWidth', 2);
    
    if ~TerminalDirFree && isequal(SegmentTypes, {'CSC'})
        legend([h_tube, h_start, h_goal], ...
            {'Trajectory', 'Initial position & direction', 'Terminal position & direction'}, ...
            'Location', 'northwest', 'FontSize', 14, 'FontWeight', 'bold', 'Box', 'on');
    end
    
    if TerminalDirFree
        const_str = 'Free';
    else
        const_str = 'Fixed';
    end
    hold off;

    %% --- 4. Save Figure to PDF ---
    filename = sprintf('Traj_%s_%s_%s.pdf', result.type1, result.type2, const_str);
    try
        exportgraphics(gcf, filename, 'ContentType', 'vector');
        fprintf('Figure saved to: %s\n', filename);
    catch
        print(gcf, filename, '-dpdf', '-r300', '-bestfit');
        fprintf('Figure saved (legacy mode) to: %s\n', filename);
    end
end

%% --- Helper Functions ---

function drawTrajectoryTube(x, y, z, r, col)
    % Generate a tube along the 3D trajectory
    % Creates cross-section circles and extrudes them along the path
    
    n_pts = length(x);
    n_circ = 16; % Resolution of the tube cross-section
    theta = linspace(0, 2*pi, n_circ);
    
    X = zeros(n_circ, n_pts);
    Y = zeros(n_circ, n_pts);
    Z = zeros(n_circ, n_pts);
    
    % Pre-calculate tangents for frame
    dx = gradient(x); dy = gradient(y); dz = gradient(z);
    
    for i = 1:n_pts
        % Tangent vector
        T = [dx(i), dy(i), dz(i)];
        if norm(T) < 1e-9, T = [1, 0, 0]; else, T = T/norm(T); end
        
        % Arbitrary Normal vector (Frame generation)
        if abs(T(1)) < 0.9, aux = [1, 0, 0]; else, aux = [0, 1, 0]; end
        B = cross(T, aux); B = B/norm(B);
        N = cross(B, T);
        
        % Circle in the normal plane
        circ_y = r * cos(theta);
        circ_z = r * sin(theta);
        
        % Transform circle to 3D position
        % R = [N', B', T'] (but we only need N and B for the circle plane)
        for j = 1:n_circ
            pt_vec = N * circ_y(j) + B * circ_z(j);
            X(j, i) = x(i) + pt_vec(1);
            Y(j, i) = y(i) + pt_vec(2);
            Z(j, i) = z(i) + pt_vec(3);
        end
    end
    
    surf(X, Y, Z, 'FaceColor', col, 'EdgeColor', 'none', ...
         'AmbientStrength', 0.5, 'DiffuseStrength', 0.6, 'SpecularStrength', 0.1);
end

function hg = drawArrow3D(p0, dir_unit, len, varargin)
    % (기존 drawArrow3D 함수 내용 그대로 유지)
    pp = inputParser;
    pp.addParameter('Color', [0 0 0], @(c)isnumeric(c)&&numel(c)==3);
    pp.addParameter('BodyRadius', [], @(x)isnumeric(x)&&isscalar(x)&&x>0);
    pp.addParameter('HeadRadius', [], @(x)isnumeric(x)&&isscalar(x)&&x>0);
    pp.addParameter('HeadLengthFrac', 0.3, @(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1); 
    pp.addParameter('Resolution', 20, @(x)isnumeric(x)&&isscalar(x)&&x>=8);
    pp.addParameter('HandleVisibility', 'off', @(s)ischar(s)||isstring(s));
    pp.addParameter('DisplayName', '', @(s)ischar(s)||isstring(s));
    pp.addParameter('Parent', [], @(h)isempty(h) || ishghandle(h));
    pp.parse(varargin{:});
    optA = pp.Results;

    ax = optA.Parent;
    if isempty(ax), ax = gca; end

    p0 = double(p0(:)).';
    d  = double(dir_unit(:)).';
    if ~all(isfinite(p0)) || ~all(isfinite(d)) || len<=0
        hg = gobjects(0); return;
    end

    nd = norm(d);
    if nd < 1e-12
        hg = gobjects(0); return;
    end
    d = d / nd;

    if isempty(optA.BodyRadius), optA.BodyRadius = 0.035 * len; end
    if isempty(optA.HeadRadius), optA.HeadRadius = 0.09 * len; end

    headLen = optA.HeadLengthFrac * len;
    headLen = min(headLen, 0.95*len);
    bodyLen = len - headLen;

    n = round(optA.Resolution);

    [Xb, Yb, Zb] = cylinder(optA.BodyRadius, n);
    Zb = Zb * bodyLen;
    [Fb, Vb] = surf2patch(Xb, Yb, Zb, 'triangles');

    [Xh, Yh, Zh] = cylinder([optA.HeadRadius 0], n);
    Zh = Zh * headLen + bodyLen;
    [Fh, Vh] = surf2patch(Xh, Yh, Zh, 'triangles');

    z = [0 0 1];
    c = dot(z, d);
    c = max(min(c, 1), -1);

    if abs(1 - c) < 1e-12
        R = eye(3);
    elseif abs(1 + c) < 1e-12
        R = [1 0 0; 0 -1 0; 0 0 -1];
    else
        v = cross(z, d);
        s = norm(v);        
        u = v / s;          
        K = [  0   -u(3)  u(2);
              u(3)  0   -u(1);
             -u(2) u(1)   0  ];
        R = eye(3) + K*s + (K*K)*(1 - c);
    end

    Vb = (R * Vb.').';  Vb = Vb + p0;
    Vh = (R * Vh.').';  Vh = Vh + p0;

    hg = hggroup('Parent', ax, ...
        'HandleVisibility', char(optA.HandleVisibility), ...
        'DisplayName', char(optA.DisplayName));

    patch('Faces', Fb, 'Vertices', Vb, 'Parent', hg, 'FaceColor', optA.Color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    patch('Faces', Fh, 'Vertices', Vh, 'Parent', hg, 'FaceColor', optA.Color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function setCubeAxes(ax, pts, padFrac)
    % setCubeAxes  Set xlim/ylim/zlim to a cube that tightly encloses pts.
    %   ax: axes handle
    %   pts: Nx3 array of points to be enclosed
    %   padFrac: fractional padding relative to cube span (e.g., 0.1 = 10%)
    if nargin < 3 || isempty(padFrac), padFrac = 0.1; end
    if isempty(ax) || ~ishghandle(ax), ax = gca; end

    pts = double(pts);
    pts = pts(all(isfinite(pts),2), :);
    if isempty(pts)
        return;
    end

    mins = min(pts, [], 1);
    maxs = max(pts, [], 1);
    ctr  = (mins + maxs) / 2;
    span = max(maxs - mins);
    if span < 1e-9
        span = 1.0; % fallback
    end
    span = span * (1 + padFrac);
    half = span / 2;

    xlim(ax, ctr(1) + [-half, half]);
    ylim(ax, ctr(2) + [-half, half]);
    zlim(ax, ctr(3) + [-half, half]);
end
