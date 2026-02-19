function plotter(case_path, fig_path, varargin)
%PLOTTER  Plot 3D CSCSC multi-agent results saved by demo_run_csccsc_3d_*.
%
%   plotter(case_path, fig_path, 'Name', value, ...)

p = inputParser;
p.addRequired('case_path', @(s)ischar(s) || isstring(s));
p.addRequired('fig_path', @(s)ischar(s) || isstring(s));

p.addParameter('ShowTetrahedron', true,  @(x)islogical(x) || isnumeric(x));
p.addParameter('ShowVectors',     true,  @(x)islogical(x) || isnumeric(x));
p.addParameter('VectorLen',       1.2,   @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('TickStep',        2.0,   @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('Stride',          1,     @(x)isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('View',            [45 25], @(x)isnumeric(x) && numel(x)==2);
p.addParameter('LineWidth',       1.8,   @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('EdgeLineWidth',   1.2,   @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('Title',           "",    @(s)ischar(s) || isstring(s));
p.addParameter('Verbose',         true,  @(x)islogical(x) || isnumeric(x));
p.addParameter('dispFig',         false, @(x)islogical(x) || isnumeric(x));
p.addParameter('Setup',           false, @(x)islogical(x) || isnumeric(x));

p.parse(case_path, fig_path, varargin{:});
opt = p.Results;

S = load(case_path);

% ---- validate required fields ----
if ~isfield(S,'results') && ~opt.Setup
    % results needed unless in setup mode
end
if ~isfield(S,'starts6') || ~isfield(S,'goals6')
    error('MAT file must contain starts6 and goals6');
end

results  = [];
if isfield(S, 'results'), results = S.results; end

starts6  = S.starts6;
goals6   = S.goals6;

% Check for TerminalDirFree flag
terminal_dir_free = false;
if isfield(S, 'TerminalDirFree')
    terminal_dir_free = S.TerminalDirFree;
end

% starts/goals positions (Nx3) and velocities (Nx3)
starts_pos = starts6(:,1:3);
goals_pos  = goals6(:,1:3);

has_vel = size(starts6,2) >= 6 && size(goals6,2) >= 6;
starts_vel = [];
goals_vel  = [];
if has_vel
    starts_vel = starts6(:,4:6);
    goals_vel  = goals6(:,4:6);
end

N = size(starts_pos,1);

% ---- tetrahedron vertices ----
tetra_vertices = [];
if isfield(S,'tetra_vertices') && ~isempty(S.tetra_vertices) && size(S.tetra_vertices,2) >= 3
    tetra_vertices = S.tetra_vertices(:,1:3);
else
    if size(goals_pos,1) >= 4
        ctr = mean(goals_pos,1);
        [~, idx] = sort(vecnorm(goals_pos - ctr, 2, 2), 'descend');
        idx = idx(1:4);
        tetra_vertices = goals_pos(idx,:);
    end
end

% --- qualitative palette ---
cmap = [ ...
    0.1216 0.4667 0.7059;  % blue
    1.0000 0.4980 0.0549;  % orange
    0.1725 0.6275 0.1725;  % green
    0.8392 0.1529 0.1569;  % red
    0.5804 0.4039 0.7412;  % purple
    0.5490 0.3373 0.2941;  % brown
    0.8902 0.4667 0.7608;  % pink
    0.4980 0.4980 0.4980;  % gray
    0.7373 0.7412 0.1333;  % olive
    0.0902 0.7451 0.8118]; % cyan

% ---- figure ----
if opt.dispFig, vis_str = 'on'; else, vis_str = 'off'; end
fig = figure('Visible', vis_str, 'Color', 'w', 'Renderer', 'painters');
hold on; grid on; axis equal; axis vis3d;
xlh = xlabel('x'); ylh = ylabel('y'); zlh = zlabel('z');
% if opt.Setup 
%     xlh.Position(1) = xlh.Position(1) - 5.3;
%     xlh.Position(2) = xlh.Position(2) - 10.5;
%     ylh.Position(1) = ylh.Position(1) - 10.0;
%     ylh.Position(2) = ylh.Position(2) - 5.5;
% else
    
% end
if strlength(string(opt.Title)) > 0, title(opt.Title, 'FontSize', 12); end

% 1. Tetra edges (Common)
if opt.ShowTetrahedron && ~isempty(tetra_vertices) && size(tetra_vertices,1) >= 4
    pairs = nchoosek(1:4,2);
    for k = 1:size(pairs,1)
        a = pairs(k,1); b = pairs(k,2);
        pa = tetra_vertices(a,:); pb = tetra_vertices(b,:);
        plot3([pa(1) pb(1)], [pa(2) pb(2)], [pa(3) pb(3)], '-', ...
            'Color', [0.58 0.58 0.58], 'LineWidth', opt.EdgeLineWidth, 'HandleVisibility','off');
    end
end

% 2. Marker
plot3(goals_pos(:,1),  goals_pos(:,2),  goals_pos(:,3),  'p', ...
    'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'none', 'MarkerSize', 14, ...
    'DisplayName', 'Terminal positions');

% [MODIFIED] Removed global Start Position plotting here.
% Instead, it will be plotted inside the loop to match trajectory colors.

% 3. Trajectories or Setup Vectors
if opt.Setup
    % ... (Setup Mode Code remains same) ...
    if opt.ShowVectors && has_vel
        vlen = opt.VectorLen;
        is_first_arrow = true; 
        
        for i = 1:N
             % Goal Vector (Prescribed)
             gv = -goals_vel(i, :); 
             
             if any(isfinite(gv))
                gv = gv ./ max(norm(gv), 1e-12);
                
                % if is_first_arrow
                %     h_vis = 'on';
                %     disp_name = 'Target directions';
                %     is_first_arrow = false;
                % else
                %     h_vis = 'off';
                %     disp_name = '';
                % end
                h_vis = 'off';
                disp_name = '';
                drawArrow3D(goals_pos(i,:), gv, vlen, ...
                    'Color', [1 0 0], ...
                    'HandleVisibility', h_vis, ...
                    'DisplayName', disp_name);
                
                hTargets = plot3(goals_pos(:,1), goals_pos(:,2), goals_pos(:,3), 'p', ...
                    'MarkerFaceColor','k','MarkerEdgeColor','none','MarkerSize',14, ...
                    'DisplayName','Terminal positions');

                hArrowProxy = quiver3(gca, 1e9, 1e9, 1e9, 1, 0, 0, 0, ...
                    'Color',[1 0 0], 'LineWidth',2, 'MaxHeadSize',1.5, ...
                    'DisplayName','Terminal directions');
             end
        end
    end

    xlim([-4, 5]);
    ylim([-3, 5]);
    zlim([-4, 5]);
    
    lgd = legend([hTargets, hArrowProxy], 'Location','northwest', 'FontSize',12);
    set(lgd,'FontName','Helvetica','FontWeight','bold');
    drawnow;
    lgd.Location = 'none';           % 이제부터 수동 위치 고정
    lgd.Units = 'normalized';
    p = lgd.Position;                % [x y w h]
    p(1) = p(1) + 0.02;
    p(2) = p(2) - 0.02;
    lgd.Position = p;

else
    % --- RESULT PLOTTING MODE ---
    stride = max(1, round(opt.Stride));
    
    for i = 1:N
        if numel(results) < i, continue; end
        res = results(i);
        if ~isfield(res,'success') || ~res.success, continue; end
        
        tf = res.trajForward;
        tb = res.trajBackward;
        if isempty(tf) || isempty(tb), continue; end

        if stride > 1
            tf = tf(1:stride:end, :);
            tb = tb(1:stride:end, :);
        end

        tb_fwd = flipud(tb);
        if ~isempty(tb_fwd) && ~isempty(tf)
            if norm(tf(end,1:3) - tb_fwd(1,1:3)) < 1e-9
                tb_fwd = tb_fwd(2:end, :);
            end
        end
        traj = [tf; tb_fwd];

        col = cmap(1 + mod(i-1, size(cmap,1)), :);
        
        % [MODIFIED] Plot Trajectory
        plot3(traj(:,1), traj(:,2), traj(:,3), '-', ...
            'LineWidth', opt.LineWidth, 'Color', col, 'HandleVisibility','off');
        
        % [MODIFIED] Plot Initial Position with matching color
        plot3(starts_pos(i,1), starts_pos(i,2), starts_pos(i,3), 'o', ...
            'MarkerFaceColor', col, 'MarkerEdgeColor', 'none', 'MarkerSize', 5, ...
            'HandleVisibility','off');

        % [MODIFIED] Initial Velocity Arrow
        if opt.ShowVectors && has_vel
             vlen = opt.VectorLen;
             sv = starts_vel(i, :);
             if any(isfinite(sv)) && norm(sv) > 1e-6
                 sv = sv ./ max(norm(sv), 1e-12);
                 drawArrow3D(starts_pos(i,:), sv, vlen, ...
                    'Color', col, ...
                    'HandleVisibility', 'off');
             end
        end

        % Goal Velocity Arrows (Result Mode logic)
        if opt.ShowVectors
            vlen = opt.VectorLen;
            gv = [0 0 0];
            should_plot_goal = false;

            if terminal_dir_free
                if size(traj, 1) >= 2
                    vec = traj(end, 1:3) - traj(end-1, 1:3);
                    gv = vec / max(norm(vec), 1e-12);
                    should_plot_goal = true;
                end
            elseif has_vel
                gv = -goals_vel(i, :);
                should_plot_goal = true;
            end

            if should_plot_goal && any(isfinite(gv))
                gv = gv ./ max(norm(gv), 1e-12);
                drawArrow3D(goals_pos(i,:), gv, vlen, ...
                    'Color', [1 0 0], ...
                    'HandleVisibility', 'off');
            end
        end
    end
    % xlim([-5, 7]);
    % ylim([-3, 5]);
    % zlim([-6, 4]);
    xlim([-4.0, 5.5]);
    ylim([-4.5, 5.5]);
    zlim([-6, 5.2]);
    legend off; 
end

view(3);

% ---- ticks ----
step = opt.TickStep;
xl = xlim; yl = ylim; zl = zlim;
xt = (floor(xl(1)/step)*step) : step : (ceil(xl(2)/step)*step);
yt = (floor(yl(1)/step)*step) : step : (ceil(yl(2)/step)*step);
zt = (floor(zl(1)/step)*step) : step : (ceil(zl(2)/step)*step);
xticks(xt); yticks(yt); zticks(zt);
xtickangle(0);
ytickangle(0);

set(gca, 'LineWidth', 1.2, 'fontsize', 18, 'GridAlpha', 0.15)

% ---- tighten axes to prevent clipping on PDF export ----
ax = gca;
old_units = ax.Units;
ax.Units = 'normalized';
ax.XRuler.TickLabelGapOffset = -2;
ax.YRuler.TickLabelGapOffset = -2;
ax.ZRuler.TickLabelGapOffset = 1;

% Ensure all text/legend/layout extents are finalized before querying TightInset.
drawnow;

outerpos = ax.OuterPosition;   % [left bottom width height]
ti = ax.TightInset;            % [left bottom right top] extra space needed

% Small extra padding (normalized units) so quiver heads/labels don't touch edges
pad = 0.25;

left   = outerpos(1) + ti(1) + pad;
bottom = outerpos(2) + ti(2) + pad;
width  = outerpos(3) - ti(1) - ti(3) - 2*pad;
height = outerpos(4) - ti(2) - ti(4) - 2*pad;

% Clamp to valid normalized geometry (avoid negative/zero sizes)
width  = max(width,  0.10);
height = max(height, 0.10);
left   = min(max(left,   0.00), 1.00 - width);
bottom = min(max(bottom, 0.00), 1.00 - height);

ax.Position = [left bottom width height];
ax.Units = old_units;

% 1. 현재 설정된 축의 범위를 가져옵니다.
xl = xlim; 
yl = ylim; 
zl = zlim;

% 2. 축의 길이를 계산합니다.
x_range = diff(xl);
y_range = diff(yl);
z_range = diff(zl);

% 3. 띄울 간격을 설정합니다 (예: 전체 축 길이의 8~10%)
x_gap = 0.20; 
y_gap = 0.25; 

% 4. X라벨 위치 설정: X축의 중앙, Y축의 최소값보다 약간 아래
xlh.Position = [mean(xl), yl(1) - y_range*x_gap, zl(1)];
xlh.VerticalAlignment = 'top';       % 글자 위쪽이 기준점 (글자가 아래로 내려감)
xlh.HorizontalAlignment = 'center';  % 글자 가운데 정렬

% 5. Y라벨 위치 설정: Y축의 중앙, X축의 최소값보다 약간 왼쪽
ylh.Position = [xl(1) - x_range*y_gap, mean(yl), zl(1)];
ylh.VerticalAlignment = 'middle';
ylh.HorizontalAlignment = 'right';   % 글자 오른쪽이 기준점 (글자가 왼쪽으로 이동)

% 6. Z라벨 (필요시 주석 해제하여 사용)
% zlh.Position = [xl(1), yl(2) + y_range*gap, mean(zl)];

% ---- export ----
if strlength(string(fig_path)) > 0
    exportgraphics(fig, fig_path, 'ContentType','vector');
    if opt.Verbose
        fprintf('Saved figure: %s\n', fig_path);
    end
end

if ~opt.dispFig
    close(fig);
end

end

function hg = drawArrow3D(p0, dir_unit, len, varargin)
% drawArrow3D  Solid 3D arrow using patch (cylinder + cone).
%
%   hg = drawArrow3D(p0, dir_unit, len, 'Name', value, ...)
%     p0        : 1x3 base position
%     dir_unit  : 1x3 direction (need not be perfectly unit; will be normalized)
%     len       : arrow length (data units)
%
% Name-value:
%   'Color'          : 1x3 RGB, default [0 0 0]
%   'BodyRadius'     : shaft radius, default 0.035*len
%   'HeadRadius'     : cone base radius, default 0.085*len
%   'HeadLengthFrac' : fraction of len used for head, default 0.33
%   'Resolution'     : radial resolution, default 20
%   'HandleVisibility': 'on'/'off'
%   'DisplayName'     : legend name
%   'Parent'          : parent axes handle (default gca)

% ---- parse inputs ----
pp = inputParser;
pp.addParameter('Color', [0 0 0], @(c)isnumeric(c)&&numel(c)==3);
pp.addParameter('BodyRadius', [], @(x)isnumeric(x)&&isscalar(x)&&x>0);
pp.addParameter('HeadRadius', [], @(x)isnumeric(x)&&isscalar(x)&&x>0);
pp.addParameter('HeadLengthFrac', 0.33, @(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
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

% radii defaults (relative to len)
if isempty(optA.BodyRadius), optA.BodyRadius = 0.035 * len; end
if isempty(optA.HeadRadius), optA.HeadRadius = 0.09 * len; end

headLen = optA.HeadLengthFrac * len;
headLen = min(headLen, 0.95*len);
bodyLen = len - headLen;

n = round(optA.Resolution);

% ---- build geometry in +Z direction (base at z=0) ----
% shaft cylinder
[Xb, Yb, Zb] = cylinder(optA.BodyRadius, n);
Zb = Zb * bodyLen;
[Fb, Vb] = surf2patch(Xb, Yb, Zb, 'triangles');

% head cone (base at z=bodyLen, tip at z=len)
[Xh, Yh, Zh] = cylinder([optA.HeadRadius 0], n);
Zh = Zh * headLen + bodyLen;
[Fh, Vh] = surf2patch(Xh, Yh, Zh, 'triangles');

% ---- rotation matrix mapping z-axis to direction d ----
z = [0 0 1];
c = dot(z, d);
c = max(min(c, 1), -1);

if abs(1 - c) < 1e-12
    R = eye(3);
elseif abs(1 + c) < 1e-12
    % 180 deg rotation: z -> -z around x-axis
    R = [1 0 0; 0 -1 0; 0 0 -1];
else
    v = cross(z, d);
    s = norm(v);        % = sin(theta)
    u = v / s;          % rotation axis (unit)
    K = [  0   -u(3)  u(2);
          u(3)  0   -u(1);
         -u(2) u(1)   0  ];
    % Rodrigues: R = I + K*sinθ + K^2*(1-cosθ)
    R = eye(3) + K*s + (K*K)*(1 - c);
end

% ---- transform vertices ----
Vb = (R * Vb.').';  Vb = Vb + p0;
Vh = (R * Vh.').';  Vh = Vh + p0;

% ---- group for legend control ----
hg = hggroup('Parent', ax, ...
    'HandleVisibility', char(optA.HandleVisibility), ...
    'DisplayName', char(optA.DisplayName));

% child patches (exclude from legend; legend uses group hg)
patch('Faces', Fb, 'Vertices', Vb, ...
    'Parent', hg, ...
    'FaceColor', optA.Color, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');

patch('Faces', Fh, 'Vertices', Vh, ...
    'Parent', hg, ...
    'FaceColor', optA.Color, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
end
