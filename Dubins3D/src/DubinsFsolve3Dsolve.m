function res = DubinsFsolve3Dsolve(start6, goal6, l, r, varargin)
% DubinsFsolve3Dsolve  Solve 3D CSCSC via fsolve.
%
% Supports optional "free terminal direction": when TerminalDirFree=true,
% the terminal direction (goal velocity direction) becomes a 3D decision
% variable with the unit-norm constraint ||v_g||=1 added to the residual.
%
% Name-Value options:
%   DeltaT (0.01), Display ('off'), Algorithm ('levenberg-marquardt'),
%   MaxEval (20000), MaxIter (2000)
%   InputInit: 9 vars [a b c d e phi1 phi2 phi3 phi4]
%              if TerminalDirFree=true you may pass 12 vars by appending
%              [vgx vgy vgz]. If you pass 9 vars, goal6(4:6) is appended.
%   TerminalDirFree (false)

% ------------------------
% Parse options
% ------------------------
p = inputParser;
p.addParameter('DeltaT', 0.005, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('Display', 'off', @(x)ischar(x) || isstring(x));
p.addParameter('Algorithm', 'levenberg-marquardt', @(x)ischar(x) || isstring(x));
p.addParameter('MaxEval', 1500, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('MaxIter', 400, @(x)isnumeric(x) && isscalar(x) && x>0);

% p.addParameter('InputInit', [pi/2*r, 0.1, pi/2*r, pi/2*r, 0.1, pi/2*r, 0.05, 0.0, 0.0], ...
%     @(x)isnumeric(x) && (numel(x)==9 || numel(x)==12));
L6 = l/6;
inputInit = [L6, L6, L6, L6, L6,  0, 0, 0, 0];
p.addParameter('InputInit', inputInit, @(x)isnumeric(x) && numel(x)==9);

p.addParameter('TerminalDirFree', false, @(x)(islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x)));

p.parse(varargin{:});
opt = p.Results;
opt.TerminalDirFree = logical(opt.TerminalDirFree);

% ------------------------
% Normalize input directions (defensive)
% ------------------------
start6 = double(start6(:).');
goal6  = double(goal6(:).');
start6(4:6) = start6(4:6) ./ max(1e-12, norm(start6(4:6)));
goal6(4:6)  = goal6(4:6)  ./ max(1e-12, norm(goal6(4:6)));

% ------------------------
% fsolve settings
% ------------------------
options = optimoptions('fsolve', ...
    'Display', char(opt.Display), ...
    'Algorithm', char(opt.Algorithm), ...
    'MaxFunctionEvaluations', opt.MaxEval, ...
    'MaxIterations', opt.MaxIter);

inputInit = double(opt.InputInit(:).');

if opt.TerminalDirFree
    if numel(inputInit) == 9
        inputInit = [inputInit, goal6(4:6)];
        % perturb_dir = rand(1,3); 
        % perturb_dir = perturb_dir / norm(perturb_dir); 
        % inputInit = [inputInit, perturb_dir];
    elseif numel(inputInit) ~= 12
        error('When TerminalDirFree=true, InputInit must have 9 or 12 elements.');
    end
else
    if numel(inputInit) ~= 9
        error('When TerminalDirFree=false, InputInit must have 9 elements.');
    end
end

% ------------------------
% Solve
% ------------------------
F = @(x) Fct_local(x, start6, goal6, l, r, opt.TerminalDirFree);
[solution, fval, exitflag, output] = fsolve(F, inputInit, options);

% ------------------------
% Unpack
% ------------------------
a = solution(1);
b = solution(2);
c = solution(3);
d = solution(4);
e = solution(5);
f = l - a - b - c - d - e;
phi1 = solution(6);
phi2 = solution(7);
phi3 = solution(8);
phi4 = solution(9);

% Decide goal velocity to use for backward construction
goal6_used = goal6;
goal_v_raw = goal6(4:6);
if opt.TerminalDirFree
    goal_v_raw = solution(10:12);
    nv = norm(goal_v_raw);
    if nv < 1e-12
        goal6_used(4:6) = goal6(4:6);
    else
        goal6_used(4:6) = goal_v_raw ./ nv;
    end
end

% [기존 코드 100-109번 줄]
if opt.TerminalDirFree
    goal_v_raw = solution(10:12);
    nv = norm(goal_v_raw);
    if nv < 1e-12
        goal6_used(4:6) = goal6(4:6);
    else
        goal6_used(4:6) = goal_v_raw ./ nv;
    end
    
    % --- [추가할 코드 시작] ---
    % 1. 초기 추정치(Initial Guess) 방향 가져오기
    v_init = inputInit(10:12); 
    v_init = v_init / max(1e-12, norm(v_init)); % 단위 벡터로 정규화
    
    % 2. 수렴된 해(Solution) 방향 가져오기 (이미 위에서 계산됨)
    v_final = goal6_used(4:6);
    
    % 3. 차이(Norm) 계산 및 출력
    diff_val = norm(v_init - v_final);
    fprintf('[TerminalDirFree] Initial vs Final Dir Change (Norm): %.6g\n', diff_val);
    
    % (선택 사항) 결과 구조체에 저장하고 싶다면 나중에 res 구조체 정의할 때 아래 줄 추가
    % res.dir_change = diff_val;
    % --- [추가할 코드 끝] ---
end

trajForward  = getCSCTrajectory3D(r, a, b, c, phi1, phi2, ...
    start6(1), start6(2), start6(3), start6(4), start6(5), start6(6), "forward",  opt.DeltaT);

trajBackward = getCSCTrajectory3D(r, d, e, f, phi3, phi4, ...
    goal6_used(1), goal6_used(2), goal6_used(3), goal6_used(4), goal6_used(5), goal6_used(6), "backward", opt.DeltaT);

% ------------------------
% Pack result struct
% ------------------------
res = struct();
res.success     = exitflag > 0;
res.exitflag    = exitflag;
res.output      = output;
res.fval        = fval;
res.solution    = solution;

res.a = a; res.b = b; res.c = c; res.d = d; res.e = e; res.f = f;
res.phi1 = phi1; res.phi2 = phi2; res.phi3 = phi3; res.phi4 = phi4;

res.trajForward  = trajForward;
res.trajBackward = trajBackward;

res.start6 = start6;
res.goal6_input = goal6;
res.goal6 = goal6_used;
res.goal_v_raw = goal_v_raw;

res.l = l;
res.r = r;
res.DeltaT = opt.DeltaT;
res.TerminalDirFree = opt.TerminalDirFree;

end


% ------------------------
% Local residual function
% ------------------------
function F = Fct_local(x, start6, goal6, l, r, terminalDirFree)

a = x(1);
b = x(2);
c = x(3);
d = x(4);
e = x(5);
f = l - a - b - c - d - e;

phi1 = x(6);
phi2 = x(7);
phi3 = x(8);
phi4 = x(9);

% Terminal direction handling
% - Use normalized direction for getCSCendpoint3D
% - Add unit-norm constraint on the raw parameter when free

goal_v_raw = goal6(4:6);
goal_v_unit = goal6(4:6); % caller already normalized goal6

if terminalDirFree
    goal_v_raw = x(10:12);
    nv = norm(goal_v_raw);
    if nv < 1e-12
        goal_v_unit = goal6(4:6);
    else
        goal_v_unit = goal_v_raw ./ nv;
    end
end

[x1, y1, z1, vx1, vy1, vz1] = getCSCendpoint3D(r, a, b, c, phi1, phi2, ...
    start6(1), start6(2), start6(3), start6(4), start6(5), start6(6), "forward");

[x2, y2, z2, vx2, vy2, vz2] = getCSCendpoint3D(r, d, e, f, phi3, phi4, ...
    goal6(1), goal6(2), goal6(3), goal_v_unit(1), goal_v_unit(2), goal_v_unit(3), "backward");
% [x2, y2, z2, vx2, vy2, vz2] = getCSCendpoint3D(r, d, e, f, phi3, phi4, ...
%     goal6(1), goal6(2), goal6(3), goal6(4), goal6(5), goal6(6), "backward");

pose_err = [
    x1 - x2;
    y1 - y2;
    z1 - z2;
    vx1 + vx2;
    vy1 + vy2;
    vz1 + vz2
];

% Soft inequality constraints (same as original)
neg = @(x) min(0,x);
ineq_a = neg(a); ineq_b = neg(b); ineq_c = neg(c);
ineq_d = neg(d); ineq_e = neg(e);
ineq_sum = max(0, a+b+c+d+e - l);

if terminalDirFree
    unit_err = (goal_v_raw(1)^2 + goal_v_raw(2)^2 + goal_v_raw(3)^2) - 1.0;
    F = [pose_err; 1e1*unit_err; 1e1*ineq_a; 1e1*ineq_b; 1e1*ineq_c; 1e1*ineq_d; 1e1*ineq_e; 1e1*ineq_sum];
else
    F = [pose_err; ...
       1e1*ineq_a; 1e1*ineq_b; 1e1*ineq_c; 1e1*ineq_d; 1e1*ineq_e; ...
       1e1*ineq_sum];
end

end
