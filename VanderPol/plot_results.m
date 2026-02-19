% plot_results_final_save.m
% Modified by Gemini for Juho Bae on 2026.02.06.

close all; clear all; clc;

% Plot Parameter
thickness = 3.0; 
marker_size = 10;
font_size_ax = 24; 
font_name = 'Arial';

% Professional Color Palette (RGB)
color_line = [0.15 0.15 0.15]; 
color_init = [0.8500 0.3250 0.0980]; 
color_term = [0.0000 0.4470 0.7410]; 
color_switch = [0.4940 0.1840 0.5560]; 
color_concat = [0.4 0.4 0.4]; 

% Parameter
Instance = 1; % 1: Origin, 2: [0.6, -0.9]
free_x2 = false; % true: free x_2(T), false: fixed x_2(T)
T = 4.0;
rho = 1e-4;
uMax = 1.0;
xi = [2, 2];
if Instance == 1
    xf = [0.0, 0.0];
elseif Instance == 2
    xf = [0.6, -0.9];
end

% Read the CSV file
if Instance == 1 && ~free_x2
    data = readtable('results/data/VDP_origin_fixed_x2_rho=0.01.csv');
elseif Instance == 1 && free_x2
    data = readtable('results/data/VDP_origin_free_x2_rho=0.04.csv');
elseif Instance == 2 && ~free_x2
    data = readtable('results/data/VDP_solution_fixed_x2=-0.9_rho=0.01.csv');
elseif Instance == 2 && free_x2
    data = readtable('results/data/VDP_solution_free_x2_rho=0.03.csv');
end

% Extract time and state variables
t = data.t;
x1_1 = data.u1; x2_1 = data.u2;
p1_1 = data.u3; p2_1 = data.u4;
x1_2 = data.u5; x2_2 = data.u6;
p1_2 = data.u7; p2_2 = data.u8;
alpha = data.u9;

tau = 1/( 1 + exp(-alpha(1)) );

t1 = T * tau * t;
t2 = -T * (1-tau) * flip(t) + T;

% Concatenation Time & State
t_switch = T * tau;
x1_switch = x1_1(end);
x2_switch = x2_1(end);

u1 = zeros(size(p2_1));
u2 = zeros(size(p2_2));
for n = 1:size(u1,1)
   u1(n) = uMax * tanh(p2_1(n) / rho);
end
for n = 1:size(u2,1)
   u2(n) = -uMax * tanh(p2_2(n) / rho);
end

% Combine Data for Single Line Plotting
t_total = [t1; t2];
u_total = [u1; flip(u2)];

fprintf('Concatenation time = %f\n', t_switch);


%% Figure 1: State Trajectory
figure(1); grid on; hold on;
ax = gca;

% 1. Plot Trajectory
h_traj = plot([x1_1; flip(x1_2)], [x2_1; flip(x2_2)], 'Color', 'k', 'LineWidth', thickness);

% 2. Plot Markers
h_init = plot(xi(1), xi(2), 'o', 'Color', color_init, 'MarkerSize', marker_size, 'MarkerFaceColor', color_init, 'LineWidth', 2);
h_term = plot(xf(1), x2_2(1), 'o', 'Color', color_term, 'MarkerSize', marker_size, 'MarkerFaceColor', color_term, 'LineWidth', 2);

% 3. Plot Switch Marker
h_switch = plot(x1_switch, x2_switch, 'd', 'Color', color_switch, 'MarkerSize', marker_size, 'MarkerFaceColor', color_switch, 'LineWidth', 2);

% 4. Concatenation Point Indicators
if Instance == 1
    xlim([-0.5, 2.5]);
elseif Instance == 2
    xlim([0.0, 2.5]);
end
ylim([-1.5, 2.5]);

xl = xlim;
yl = ylim;

plot([x1_switch, x1_switch], [yl(1), x2_switch], '--', 'Color', color_concat, 'LineWidth', 1.5);
plot([xl(1), x1_switch], [x2_switch, x2_switch], '--', 'Color', color_concat, 'LineWidth', 1.5);

% 5. Coordinate Text Label
txt_str = sprintf('(%.2f, %.2f)', x1_switch, x2_switch);
if Instance == 2
    x1_text_pos = x1_switch - 0.4;
else
    x1_text_pos = x1_switch + 0.05;
end
x2_text_pos = x2_switch + 0.04
text(x1_text_pos, x2_text_pos, txt_str, ...
    'FontSize', 24, ...
    'FontName', font_name, ... 
    'VerticalAlignment', 'bottom', ...
    'HorizontalAlignment', 'left', ...
    'Margin', 1);

% 6. Ticks Adjustment (0.5 interval)
xticks(xl(1):0.5:xl(2));
yticks(yl(1):0.5:yl(2));

xlabel('x_1', 'FontSize', 24, 'FontName', font_name);
ylabel('x_2', 'FontSize', 24, 'FontName', font_name);

% 7. Legend
if Instance == 1 && free_x2 == false
    legend([h_init, h_term, h_switch], 'Initial state', 'Terminal state', 'Concatenation point', ...
        'Location', 'northwest', 'FontSize', 22, 'FontName', font_name);
end
% if free_x2
%     legend([h_init, h_term, h_switch], 'Initial State', 'Terminal State (Obtained)', 'Concatenation Point', ...
%         'Location', 'northwest', 'FontSize', 22, 'FontName', font_name);
% else
%     legend([h_init, h_term, h_switch], 'Initial State', 'Terminal State (Prescribed)', 'Concatenation Point', ...
%         'Location', 'northwest', 'FontSize', 22, 'FontName', font_name);
% end

ax.FontSize = font_size_ax;
ax.FontName = font_name;


%% Figure 2: Control Solution
figure(2); grid on; hold on;
ax = gca;

% 1. Plot Single Control Line
plot(t_total, u_total, 'Color', 'k', 'LineWidth', thickness);

% 2. Add Concatenation Point Indicator (Vertical Line)
yl = [-1.0, 1.2];
ylim(yl);
plot([t_switch, t_switch], [-1.0, 1.0], '--', 'Color', color_concat, 'LineWidth', 2.0);

% 3. Add Marker on the Curve at t_switch
[~, idx_sw] = min(abs(t_total - t_switch));
u_sw = u_total(idx_sw);

plot(t_switch, u_sw, 'd', 'Color', color_switch, ...
    'MarkerSize', marker_size, 'MarkerFaceColor', color_switch, 'LineWidth', 2);

% 4. Add Diagonal Arrow pointing to the Marker
% Determine vertical position based on u_sw value
if u_sw >= 0
    y_text_pos = u_sw - 0.7; % Arrow comes from below
    va = 'top'; 
else
    y_text_pos = u_sw + 0.7; % Arrow comes from above
    va = 'bottom';
end

% Clamp text position vertically
y_text_pos = max(min(y_text_pos, yl(2)-0.1), yl(1)+0.1);

% Shift text position horizontally
x_text_offset = 0.65; % 텍스트를 이동시킬 거리
if (Instance == 2)
    x_text_pos = t_switch + x_text_offset;
else
    x_text_pos = t_switch - x_text_offset;
end


% Calculate Vector Components (Text -> Marker)
dx_full = t_switch - x_text_pos;
dy_full = u_sw - y_text_pos;

% Shorten arrow slightly so it doesn't touch text or marker exactly (80% length)
dx_vis = dx_full * 0.8; 
dy_vis = dy_full * 0.8;

% Start point for arrow
x_start_vis = x_text_pos + dx_full * 0.1;
y_start_vis = y_text_pos + dy_full * 0.03;

% Draw Quiver Arrow
quiver(x_start_vis, y_start_vis, dx_vis, dy_vis, 0, ...
    'Color', 'k', 'LineWidth', 2.0, 'MaxHeadSize', 0.5);

% Add Text Label (Shifted Left)
txt_str = sprintf('\\tauT = %.2f', t_switch);
text(x_text_pos, y_text_pos, txt_str, ...
    'FontSize', 24, ...
    'FontName', font_name, ...
    'HorizontalAlignment', 'center', ... 
    'VerticalAlignment', va, ...
    'Margin', 1);

xlabel('t', 'FontSize', 24, 'FontName', font_name);
ylabel('u', 'FontSize', 24, 'FontName', font_name);

ax.FontSize = font_size_ax;
ax.FontName = font_name;
xlim([0, T]); 


%% Save Figures to EPS
% Define save directory
save_dir = fullfile('results', 'figures');
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

% Determine suffix based on free_x2 condition
if free_x2
    cond_str = 'free_x2';
else
    cond_str = 'fixed_x2';
end

% Construct filenames
filename_control = sprintf('VdP_control_inst%d_%s', Instance, cond_str);
filename_traj = sprintf('VdP_traj_inst%d_%s', Instance, cond_str);

% Save Figure 1 (Trajectory)
fprintf('Saving Figure 1 to %s.eps...\n', fullfile(save_dir, filename_traj));
print(figure(1), fullfile(save_dir, filename_traj), '-depsc');

% Save Figure 2 (Control)
fprintf('Saving Figure 2 to %s.eps...\n', fullfile(save_dir, filename_control));
print(figure(2), fullfile(save_dir, filename_control), '-depsc');

fprintf('Done.\n');