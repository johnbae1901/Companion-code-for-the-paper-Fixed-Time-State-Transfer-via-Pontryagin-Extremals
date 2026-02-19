function results = demo_run_unified_3d_multivehicle(out_root, case_name, N, L_total, r, xyz_min, xyz_max, seed, formation_mode, formation_side, terminalDirFree)
% DEMO_RUN_UNIFIED_3D_MULTIVEHICLE
% Solves multi-vehicle trajectory using the Unified Solver (9 combos).
% Matches configuration of demo_run_csccsc_3d_multivehicle_random_tetrahedron.

warning('off', 'MATLAB:ode45:IntegrationTolNotMet');

if nargin < 1 || isempty(out_root), out_root = fullfile(pwd, 'out_unified_random', 'log'); end
if nargin < 2 || isempty(case_name), case_name = 'U1'; end
% Default to 10 vehicles (vertices + edges) to match the user's reference
if nargin < 3 || isempty(N), N = 6; end 
if nargin < 4 || isempty(L_total), L_total = 10.0; end % Sufficient length for maneuvering
if nargin < 5 || isempty(r), r = 1.0; end
if nargin < 6 || isempty(xyz_min), xyz_min = -5.0; end
if nargin < 7 || isempty(xyz_max), xyz_max =  5.0; end
if nargin < 8 || isempty(seed), seed = 1; end
if nargin < 9 || isempty(formation_mode), formation_mode = 'edge_midpoints'; end
if nargin < 10 || isempty(formation_side), formation_side = 4.0; end
if nargin < 11 || isempty(terminalDirFree), terminalDirFree = false; end

rng(seed, 'twister');

% ----------------------
% Formation goals
% ----------------------
[goals_pos, goals_vel] = tetrahedron_formation_points(formation_mode, formation_side, [0 0 0]);
Ng = size(goals_pos,1);
if N ~= Ng
    warning('Formation "%s" implies N=%d goals, but you provided N=%d. Adjusting N to %d.', ...
        formation_mode, Ng, N, Ng);
    % N = Ng;
end

% ----------------------
% Random initial states
% ----------------------
starts_pos = xyz_min + (xyz_max - xyz_min) * rand(N,3);
starts_vel = zeros(N,3);
for i = 1:N
    starts_vel(i,:) = rand_unit_vec();
end

starts6 = [starts_pos, starts_vel];
goals6  = [goals_pos,  goals_vel];

% ----------------------
% Output Setup
% ----------------------
case_dir = fullfile(out_root, ['case_' char(case_name)], ['terminal_dir_free_' char(string(terminalDirFree))]);
if ~exist(case_dir, 'dir'), mkdir(case_dir); end

% Options for solver
opts = struct('Display', 'on', 'Algorithm', 'levenberg-marquardt', 'TerminalDirFree', terminalDirFree);

% Save Meta-data (compatible with plotter)
writematrix(starts6, fullfile(case_dir, ['case_' char(case_name) '_initial_states.csv']));
writematrix(goals6,  fullfile(case_dir, ['case_' char(case_name) '_goals.csv']));

% Save text meta for reference
fid = fopen(fullfile(case_dir, ['case_' char(case_name) '_meta.txt']), 'w');
fprintf(fid, 'case=%s\nN=%d\nL_total=%.4f\nformation_mode=%s\n', case_name, N, L_total, formation_mode);
fclose(fid);

fprintf('[Unified 3D Multi] case=%s, N=%d, L=%.4f, Mode=%s\n', ...
    char(case_name), N, L_total, formation_mode);

% ----------------------
% Run Unified Solver
% ----------------------
results = cell(N,1);

for i = 1:N
    s6 = starts6(i,:);
    g6 = goals6(i,:);
    
    fprintf('  Veh %d: Solving... ', i);
    tic;
    try
        % Call the Unified Solver
        res = Unified3DSolve(s6, g6, L_total, r, ...
            'Display', opts.Display, 'DeltaT', 0.005, 'TerminalDirFree', opts.TerminalDirFree);
    catch ME
        res.success = false;
        res.error = ME.message;
        res.exitflag = -999;
    end
    t_elapsed = toc;
    
    results{i} = res;
    
    if isfield(res, 'success') && res.success
        fprintf('Success! Type: [%s-%s], Res=%.2e, Time=%.2fs\n', ...
            res.type1, res.type2, res.residual, t_elapsed);
    else
        fprintf('FAILED. Time=%.2fs\n', t_elapsed);
    end
end

% Flatten results for cleaner struct array (needed for plotter compatibility)
all_fields = {};
for i = 1:N
    if ~isempty(results{i})
        all_fields = union(all_fields, fieldnames(results{i}));
    end
end
template = cell2struct(repmat({[]}, numel(all_fields), 1), all_fields, 1);
results_norm = repmat(template, N, 1);
for i = 1:N
    if ~isempty(results{i})
        fni = fieldnames(results{i});
        for k = 1:numel(fni)
            results_norm(i).(fni{k}) = results{i}.(fni{k});
        end
    end
end
results = results_norm;

% Save .mat compatible with plotter
case_path = fullfile(case_dir, ['case_' char(case_name) '_results_3d.mat']);
TerminalDirFree = opts.TerminalDirFree;
save(case_path, 'results', 'starts6', 'goals6', 'L_total', 'r', 'seed', 'formation_mode', 'formation_side', 'TerminalDirFree');
fprintf('Saved: %s\n', case_path);

end