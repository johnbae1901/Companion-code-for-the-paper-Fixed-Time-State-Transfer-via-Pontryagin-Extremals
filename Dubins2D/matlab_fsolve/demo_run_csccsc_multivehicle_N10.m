% demo_run_csccsc_multivehicle_N10.m
%
% Purpose:
%   Run the MATLAB CSCCSC multi-vehicle solver and SAVE ONLY the solved
%   (length = t_m) trajectories in a plotter-compatible .mat file.

clear; close all; clc;

% ---------------- user config ----------------
csv_path = '/Users/johnbae/Desktop/3D_curve_paper/chen2023/out_random/log/case_R1/Chen2023/case_R1_initial_states.csv';
meta_path = '/Users/johnbae/Desktop/3D_curve_paper/chen2023/out_random/log/case_R1/Chen2023/case_R1_meta.txt';
case_path = '/Users/johnbae/Desktop/3D_curve_paper/chen2023/out_random/log/case_R1/Chen2023';

r = 1.0;              % turning radius (kappa=1)
res_thresh = 1e-3;     % residual threshold for accept
ds = 0.02;             % sampling step used inside the solver for exporting polylines

% Terminal Direction Free Option
TerminalDirFree = true; 

% Match the Python plot window (edit if you changed python settings)
plot_xlim = [-9, 7.5];
plot_ylim = [-7, 7.5];
plot_ticks = [2, 2];
% -------------------------------------------

assert(exist(csv_path,'file')==2, 'CSV not found: %s', csv_path);
assert(exist(meta_path,'file')==2, 'Meta not found: %s', meta_path);

csv_dir = fileparts(csv_path);
case_dir = fileparts(case_path);
[~, case_name] = fileparts(case_dir);   % e.g., 'case_R1'

% ---- load starts/goals from CSV ----
T = readtable(csv_path);
assert(all(ismember({'x0','y0','theta0','xg','yg','thetag'}, T.Properties.VariableNames)), ...
    'CSV must contain columns: x0,y0,theta0,xg,yg,thetag');

starts = [T.x0, T.y0, T.theta0];
goals  = [T.xg, T.yg, T.thetag];
N = size(starts,1);

% ---- parse tm from meta ----
tm = parse_meta_scalar(meta_path, 'tm');
if isnan(tm)
    error('Failed to parse tm from meta: %s', meta_path);
end

% Provide L as a scalar; the solver will replicate to N internally.
L = tm;

% ---- output .mat path (plotter-compatible) ----
matlab_dir = fullfile(case_dir, 'matlab');
if ~exist(matlab_dir, 'dir'), mkdir(matlab_dir); end
out_mat = fullfile(matlab_dir, sprintf('%s_results_mat.mat', case_name));

% ---- run solver (no plotting; save only the solved length=tm paths) ----
fprintf('Running MATLAB solver for %s (N=%d, tm=%.6f, FreeDir=%d)\n', case_name, N, tm, TerminalDirFree);
results = DubinsFsolveMultiVehicle_new( ...
    starts, goals, L, r, res_thresh, ...
    'do_plot', false, ...
    'save_mat', out_mat, ...
    'case_name', case_name, ...
    'ds', ds, ...
    'plot_xlim', plot_xlim, ...
    'plot_ylim', plot_ylim, ...
    'plot_ticks', plot_ticks, ...
    'TerminalDirFree', TerminalDirFree ... % Pass the option here
);

% disp(results);
fprintf('Saved: %s\n', out_mat);


% ---------------- helper: parse scalar from meta ----------------
function val = parse_meta_scalar(meta_path, key)
    % Parses lines like:  tm: 9.721861 or tm = 9.72
    txt = fileread(meta_path);
    pattern = sprintf('(?m)^%s\\s*[:=]\\s*([-+]?\\d*\\.?\\d+(?:[eE][-+]?\\d+)?)\\s*$', key);
    tok = regexp(txt, pattern, 'tokens', 'once');
    if isempty(tok)
        val = NaN;
    else
        val = str2double(tok{1});
    end
end