#!/usr/bin/env python3
"""
Disk-family (lambda-style) elongation for Chen et al., Automatica 151 (2023), Table 2.

Goal:
- For each remembered Table-2 case (A/B/C, 6 vehicles), compute t_m (already verified)
  and then construct a curvature-bounded path of *exact* length t_m with <=5 segments.
- Construction is "paper-style": a one-parameter moving-disk family (parameter h ~ λ)
  plus 1D bisection. No multi-variate least-squares.

Key logic (matches the paper structure, but uses one standardized disk family):
- Compute Dubins candidates (CSC + CCC) and the Table-2 ell-values (ℓ_m, ℓ_1, ℓ_2).
- If (X,Y) ∈ O: any length >= ℓ_m is feasible by disk deformation -> we deform from shortest.
- If (X,Y) ∈ O^c: feasible set is [ℓ_m,ℓ_1] ∪ [ℓ_2,∞).
  For our formation t_m, we use the ≥ℓ_2 branch:
    pick a base path that attains ℓ_2 per Eq.(1) option list,
    then (if needed) elongate further using disk deformation on that base.

Outputs:
- case_{X}/case_{X}_results_py.mat (plus meta + initial states)


"""

from __future__ import annotations

import math
import csv
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.io import savemat
try:
    import getMinLength_dynamic as r2  # type: ignore
except ImportError:
    import getMinLength as r2

TAU = 2.0 * math.pi
Segment = Tuple[str, float]  # ('L'/'R', angle rad) or ('S', length)

# ---------------------------
# Helpers
# ---------------------------

def wrap_to_pi(a: float) -> float:
    return ((a + math.pi) % (2.0 * math.pi)) - math.pi

def rot90(v: np.ndarray) -> np.ndarray:
    return np.array([-v[1], v[0]], dtype=float)

def unit(v: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < eps:
        return np.zeros_like(v)
    return v / n

def circle_center(p: r2.Pose, R: float, turn: str) -> np.ndarray:
    """Turning circle center for pose p and turn 'L' or 'R'."""
    if turn == "L":
        return np.array([p.x - R*math.sin(p.th), p.y + R*math.cos(p.th)], dtype=float)
    if turn == "R":
        return np.array([p.x + R*math.sin(p.th), p.y - R*math.cos(p.th)], dtype=float)
    raise ValueError("turn must be L or R")

def tangent_dir(center: np.ndarray, point: np.ndarray, turn: str) -> np.ndarray:
    """Unit tangent direction at a point on a circle for a given turning direction."""
    r = unit(point - center)
    # CCW tangent is rot90(r). For 'L' we go CCW, for 'R' we go CW.
    return unit(rot90(r) if turn == "L" else -rot90(r))

def angle_on_circle(center: np.ndarray, point: np.ndarray) -> float:
    v = point - center
    return math.atan2(float(v[1]), float(v[0]))

def arc_delta(theta_from: float, theta_to: float, turn: str) -> float:
    """Positive arc angle to go from theta_from to theta_to with turn direction."""
    if turn == "L":
        return (theta_to - theta_from) % TAU
    else:
        return (theta_from - theta_to) % TAU

def path_length(segments: List[Segment], R: float) -> float:
    L = 0.0
    for typ, v in segments:
        if typ == "S":
            L += v
        else:
            L += abs(v) * R
    return L

def sample_path_world(start: r2.Pose, segments: List[Segment], R: float, ds: float = 0.02) -> Tuple[List[float], List[float]]:
    xs = [start.x]
    ys = [start.y]
    p = start

    def propagate(p: r2.Pose, seg: Segment) -> r2.Pose:
        typ, val = seg
        if typ == "S":
            return r2.Pose(p.x + val * math.cos(p.th), p.y + val * math.sin(p.th), p.th)
        sign = 1.0 if typ == "L" else -1.0
        th0 = p.th
        th1 = th0 + sign * val
        x1 = p.x + sign * R * (math.sin(th1) - math.sin(th0))
        y1 = p.y - sign * R * (math.cos(th1) - math.cos(th0))
        return r2.Pose(x1, y1, th1)

    for typ, val in segments:
        if typ == "S":
            if val <= 0:
                continue
            n = max(1, int(math.ceil(val / ds)))
            step = val / n
            for _ in range(n):
                p = propagate(p, ("S", step))
                xs.append(p.x); ys.append(p.y)
        else:
            if val <= 0:
                continue
            dtheta_step = ds / R
            n = max(1, int(math.ceil(val / dtheta_step)))
            step = val / n
            for _ in range(n):
                p = propagate(p, (typ, step))
                xs.append(p.x); ys.append(p.y)

    return xs, ys

def opposite(turn: str) -> str:
    return "L" if turn == "R" else "R"

# ---------------------------
# Dubins candidates
# ---------------------------

@dataclass(frozen=True)
class PathCandidate:
    name: str
    length: float
    params: r2.DubinsSegmentParams
    segments: List[Segment]

def segments_from_name_and_params(name: str, params: r2.DubinsSegmentParams, R: float) -> List[Segment]:
    base = name[:3]
    t, p, q = params.t, params.p, params.q
    if base in ("RSR", "RSL", "LSR", "LSL"):
        return [(base[0], t), ("S", p * R), (base[2], q)]
    if base == "RLR":
        return [("R", t), ("L", p), ("R", q)]
    if base == "LRL":
        return [("L", t), ("R", p), ("L", q)]
    raise ValueError(f"Unknown Dubins type: {name}")

def compute_dubins_candidates(start: r2.Pose, goal: r2.Pose, kappa: float = 1.0) -> List[PathCandidate]:
    R = 1.0 / kappa
    d, alpha, beta = r2.dubins_parameters(start, goal, R=R)

    cands: List[PathCandidate] = []
    for name, fn in [("RSR", r2._RSR), ("RSL", r2._RSL), ("LSR", r2._LSR), ("LSL", r2._LSL)]:
        params = fn(d, alpha, beta)
        if params is None:
            continue
        L = (params.t + params.p + params.q) * R
        cands.append(PathCandidate(name=name, length=L, params=params, segments=segments_from_name_and_params(name, params, R)))

    for base, sol_fn in [("RLR", r2._RLR_solutions), ("LRL", r2._LRL_solutions)]:
        sols = sol_fn(d, alpha, beta)
        for j, params in enumerate(sols):
            name = f"{base}{j}"
            L = (params.t + params.p + params.q) * R
            cands.append(PathCandidate(name=name, length=L, params=params, segments=segments_from_name_and_params(base, params, R)))
    return cands

# ---------------------------
# Circle-circle tangents (signed-radius trick)
# ---------------------------

def circle_circle_tangents(c1: np.ndarray, r1: float, c2: np.ndarray, r2_signed: float, eps: float = 1e-12) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Return up to two tangent point pairs between circle1(c1,r1) and circle2(c2,|r2|).

    If r2_signed < 0, we effectively compute internal tangents (classic trick).
    """
    d = c2 - c1
    d2 = float(np.dot(d, d))
    if d2 < eps:
        return []
    dr = r1 - r2_signed
    h2 = d2 - dr*dr
    if h2 < -1e-12:
        return []
    h = math.sqrt(max(0.0, h2))
    out: List[Tuple[np.ndarray, np.ndarray]] = []
    perp = rot90(d)
    for sgn in (+1.0, -1.0):
        v = (d * dr + perp * (h * sgn)) / d2
        p1 = c1 + v * r1
        p2 = c2 + v * r2_signed
        out.append((p1, p2))
    return out

# ---------------------------
# Disk-family CSCSC construction
# ---------------------------

@dataclass(frozen=True)
class CSCSCPath:
    segments: List[Segment]
    length: float

@dataclass(frozen=True)
class CSCSCPathBranch:
    branch: Tuple[int, int]   # (i12, i23) tangent-choice indices
    segments: List[Segment]
    length: float


def build_cscsc_via_disk_branch(
    start: r2.Pose,
    goal: r2.Pose,
    turn_seq: Tuple[str, str, str],
    R: float,
    h: float,
    vdir: np.ndarray,
    branch: Tuple[int, int],
    align_thresh: float = 1e-6,
) -> Optional[CSCSCPath]:
    """Build a single CSCSC branch specified by (i12, i23)."""
    t1, t2, t3 = turn_seq
    c1 = circle_center(start, R, t1)
    c3 = circle_center(goal, R, t3)
    mpt = 0.5 * (c1 + c3)

    vdir_u = unit(vdir)
    if float(np.linalg.norm(vdir_u)) < 1e-12:
        return None
    c2 = mpt + h * vdir_u

    r2_12 = R if (t1 == t2) else -R
    r2_23 = R if (t2 == t3) else -R

    tan12 = circle_circle_tangents(c1, R, c2, r2_12)
    tan23 = circle_circle_tangents(c2, R, c3, r2_23)
    if len(tan12) < 2 or len(tan23) < 2:
        return None

    i12, i23 = branch
    if i12 not in (0, 1) or i23 not in (0, 1):
        return None

    x0 = np.array([start.x, start.y], dtype=float)
    xg = np.array([goal.x, goal.y], dtype=float)

    p1, p2 = tan12[i12]
    p3, p4 = tan23[i23]

    d12 = unit(p2 - p1)
    d23 = unit(p4 - p3)
    if float(np.dot(tangent_dir(c1, p1, t1), d12)) < align_thresh:
        return None
    if float(np.dot(tangent_dir(c2, p2, t2), d12)) < align_thresh:
        return None
    if float(np.dot(tangent_dir(c2, p3, t2), d23)) < align_thresh:
        return None
    if float(np.dot(tangent_dir(c3, p4, t3), d23)) < align_thresh:
        return None

    s1 = float(np.linalg.norm(p2 - p1))
    s2 = float(np.linalg.norm(p4 - p3))
    if s1 < 1e-9 or s2 < 1e-9:
        return None

    th1_start = angle_on_circle(c1, x0)
    th3_goal  = angle_on_circle(c3, xg)

    th1_tan = angle_on_circle(c1, p1)
    a1 = arc_delta(th1_start, th1_tan, t1)

    th2_in  = angle_on_circle(c2, p2)
    th2_out = angle_on_circle(c2, p3)
    a2 = arc_delta(th2_in, th2_out, t2)

    th3_tan = angle_on_circle(c3, p4)
    a3 = arc_delta(th3_tan, th3_goal, t3)

    segs: List[Segment] = [(t1, a1), ("S", s1), (t2, a2), ("S", s2), (t3, a3)]

    cleaned: List[Segment] = []
    for typ, val in segs:
        if val < 1e-10:
            continue
        if cleaned and cleaned[-1][0] == typ and typ in ("L", "R"):
            cleaned[-1] = (typ, cleaned[-1][1] + val)
        else:
            cleaned.append((typ, val))
    if len(cleaned) > 5:
        return None

    L = path_length(cleaned, R)
    return CSCSCPath(segments=cleaned, length=L)


def build_cscsc_via_disk_branches(
    start: r2.Pose,
    goal: r2.Pose,
    turn_seq: Tuple[str, str, str],
    R: float,
    h: float,
    vdir: np.ndarray,
) -> List[CSCSCPathBranch]:
    """Build all feasible CSCSC branches (up to 4) for a given (seq, vdir, h)."""
    out: List[CSCSCPathBranch] = []
    for i12 in (0, 1):
        for i23 in (0, 1):
            p = build_cscsc_via_disk_branch(start, goal, turn_seq, R, h, vdir, branch=(i12, i23))
            if p is not None:
                out.append(CSCSCPathBranch(branch=(i12, i23), segments=p.segments, length=p.length))
    return out

def add_middle_loops(segments: List[Segment], R: float, extra_loops: int) -> List[Segment]:
    """Add extra full 2π loops to the middle arc (segment index 2 if it is a turn), keeping segment count."""
    if extra_loops <= 0:
        return segments
    segs = list(segments)
    if len(segs) < 3 or segs[2][0] not in ("L", "R"):
        return segments
    typ, ang = segs[2]
    segs[2] = (typ, ang + extra_loops * TAU)
    return segs

def merge_adjacent_segments(segs: List[Segment], eps: float = 1e-12) -> List[Segment]:
    """Merge consecutive segments of the same type; drop ~0 segments."""
    out: List[Segment] = []
    for typ, val in segs:
        if val <= eps:
            continue
        if out and out[-1][0] == typ:
            out[-1] = (typ, out[-1][1] + val)
        else:
            out.append((typ, val))
    return out

def try_semicircle_push_elongation(
    base_segments: List[Segment],
    R: float,
    L_target: float,
    arc_thresh: float = math.pi - 1e-9,
    max_segments: int = 7,
    eps: float = 1e-12,
) -> Optional[List[Segment]]:
    """
    If base path contains a turn segment with angle >= pi, elongate by pushing a pi-subarc (Fig.4 style).

    Implementation:
      pick an arc (L/R, angle a >= pi),
      split it as a = pre + pi (no post), and replace the final pi-subarc by S(d)+C(pi)+S(d),
      where d = (L_target - L_base)/2.

    This increases length by exactly 2d while preserving endpoints and C^1 continuity.
    """
    L0 = path_length(base_segments, R)
    if L_target <= L0 + 1e-9:
        return base_segments  # nothing to do

    # find a turn segment with angle >= pi; choose the largest one
    candidates = [(i, typ, ang) for i, (typ, ang) in enumerate(base_segments)
                  if typ in ("L", "R") and ang >= arc_thresh]
    if not candidates:
        return None

    i_arc, typ, ang = max(candidates, key=lambda t: t[2])

    delta = L_target - L0
    if delta < -1e-8:
        return None
    d = 0.5 * max(0.0, delta)   # exact length gain is 2d

    # split the arc as pre + pi (to avoid unnecessary segment increase)
    pre = ang - math.pi

    repl: List[Segment] = []
    if pre > eps:
        repl.append((typ, pre))
    if d > eps:
        repl.append(("S", d))
    repl.append((typ, math.pi))
    if d > eps:
        repl.append(("S", d))

    new_segs = base_segments[:i_arc] + repl + base_segments[i_arc+1:]
    new_segs = merge_adjacent_segments(new_segs)

    # sanity: segment-count bound only enforced for this special case
    if len(new_segs) > max_segments:
        # If this ever triggers, you can try a different arc index or split-at-end instead of centered.
        return None

    # exact length check (within numerical tolerance)
    if abs(path_length(new_segs, R) - L_target) > 1e-6:
        # should not happen unless something is inconsistent numerically
        return None

    return new_segs

def find_disk_path_for_length(
    start: r2.Pose,
    goal: r2.Pose,
    L_target: float,
    base: PathCandidate,
    R: float,
    tol: float = 1e-6,
) -> List[Segment]:
    """Find a disk-family CSCSC path (<=5 segments) of length exactly L_target.

    Critical detail:
    - Do NOT pick the shortest tangent branch at each h (can create length gaps).
      Instead, treat each (i12,i23) tangent-choice as a separate branch and solve on it.
    - A single branch may show multiple sign-change intervals over sampled h; try ALL of them.
    """
    # --- Fig.4-style semicircle push: if any arc >= pi exists, use it first ---
    segs_sc = try_semicircle_push_elongation(base.segments, R, L_target, max_segments=7)
    if segs_sc is not None:
        return segs_sc

    base_type = base.name[:3]

    seqs: List[Tuple[str, str, str]] = []
    if base_type in ("RSR", "RSL", "LSR", "LSL"):
        t1, t3 = base_type[0], base_type[2]
        seqs += [(t1, opposite(t1), t3), (t1, t1, t3)]
        seqs += [(t1, opposite(t3), t3), (t1, t3, t3)]
    else:
        if base_type == "RLR":
            seqs.append(("R", "L", "R"))
        elif base_type == "LRL":
            seqs.append(("L", "R", "L"))
        else:
            seqs += [("L", "R", "L"), ("R", "L", "R")]

    if ("L", "R", "L") not in seqs:
        seqs.append(("L", "R", "L"))
    if ("R", "L", "R") not in seqs:
        seqs.append(("R", "L", "R"))

    for extra_loops in range(0, 4):
        target_reduced = L_target - extra_loops * TAU * R
        if target_reduced < 0:
            continue

        for seq in seqs:
            c1_tmp = circle_center(start, R, seq[0])
            c3_tmp = circle_center(goal,  R, seq[2])
            d13 = c3_tmp - c1_tmp
            u13 = unit(d13)
            n13 = unit(rot90(d13))
            t_start = tangent_dir(c1_tmp, np.array([start.x, start.y], float), seq[0])
            t_goal  = tangent_dir(c3_tmp, np.array([goal.x,  goal.y ], float), seq[2])
            vdirs = [n13, u13, t_start, t_goal]

            for vdir in vdirs:
                for side in (+1.0, -1.0):
                    v = side * vdir

                    # For each branch, collect samples
                    branch_samples: Dict[Tuple[int,int], List[Tuple[float, CSCSCPath]]] = {(0,0):[], (0,1):[], (1,0):[], (1,1):[]}

                    def add_sample(hh: float) -> None:
                        if hh == 0.0:
                            # h=0 can be a degenerate limit; skip to avoid artificial discontinuities.
                            return
                        for b in ((0,0),(0,1),(1,0),(1,1)):
                            p = build_cscsc_via_disk_branch(start, goal, seq, R, h=hh, vdir=v, branch=b)
                            if p is not None:
                                branch_samples[b].append((hh, p))

                    # include tiny h to approximate the limit
                    for h0 in [1e-8, 1e-6, 1e-4, 1e-3, 1e-2]:
                        add_sample(h0)

                    h = 0.02
                    for _ in range(170):
                        add_sample(h)
                        h *= 1.25
                        if h > 250.0:
                            break

                    # For each branch: sort and try to bracket crossing(s)
                    for b, samples in branch_samples.items():
                        if not samples:
                            continue
                        samples.sort(key=lambda t: t[0])

                        # exact hits
                        for hh, pp in samples:
                            if abs(pp.length - target_reduced) <= tol:
                                return add_middle_loops(pp.segments, R, extra_loops)

                        # collect ALL sign-change brackets in increasing h
                        brackets: List[Tuple[float,float,float,float]] = []
                        last_h, last_L = samples[0][0], samples[0][1].length
                        for hh, pp in samples[1:]:
                            Lh = pp.length
                            if (last_L - target_reduced) * (Lh - target_reduced) < 0:
                                brackets.append((last_h, last_L, hh, Lh))
                            last_h, last_L = hh, Lh

                        for (h_lo, L_lo, h_hi, L_hi) in brackets:
                            # bisection on this branch
                            for _ in range(120):
                                h_mid = 0.5 * (h_lo + h_hi)
                                p_mid = build_cscsc_via_disk_branch(start, goal, seq, R, h=h_mid, vdir=v, branch=b)
                                if p_mid is None:
                                    h_lo = h_mid
                                    continue
                                L_mid = p_mid.length
                                if abs(L_mid - target_reduced) <= tol:
                                    return add_middle_loops(p_mid.segments, R, extra_loops)
                                if (L_lo - target_reduced) * (L_mid - target_reduced) <= 0:
                                    h_hi = h_mid
                                    L_hi = L_mid
                                else:
                                    h_lo = h_mid
                                    L_lo = L_mid

                            # accept best endpoint if close
                            p_lo = build_cscsc_via_disk_branch(start, goal, seq, R, h=h_lo, vdir=v, branch=b)
                            p_hi = build_cscsc_via_disk_branch(start, goal, seq, R, h=h_hi, vdir=v, branch=b)
                            if p_lo and p_hi:
                                p_best = p_lo if abs(p_lo.length - target_reduced) < abs(p_hi.length - target_reduced) else p_hi
                                segs = add_middle_loops(p_best.segments, R, extra_loops)
                                if abs(path_length(segs, R) - L_target) <= 1e-4:
                                    return segs

    raise RuntimeError("Disk-family construction failed to reach target length (no crossing found).")

# ---------------------------
# O^c base path selection for the >= l2 branch
# ---------------------------

def choose_l2_base_candidate(
    start: r2.Pose,
    goal: r2.Pose,
    ell: r2.EllResult,
    candidates: List[PathCandidate],
    shortest: PathCandidate,
    R: float,
    tol: float = 5e-6,
) -> PathCandidate:
    """Pick a base candidate that realizes ell.l2 per Eq.(1) option list used in reproduce_table2.py."""
    if not (math.isfinite(ell.l2)):
        return shortest

    options: List[PathCandidate] = []

    # option: lm + 2πR (prepend a full loop; merge if same turn)
    base = shortest.name[:3]
    if base in ("RSR","RSL","LSR","LSL","RLR","LRL"):
        first_turn = base[0]  # safe for our candidates
    else:
        first_turn = "L"
    loop_segs = [(first_turn, TAU)] + shortest.segments
    # merge adjacent arcs if needed
    merged: List[Segment] = []
    for typ, val in loop_segs:
        if merged and merged[-1][0] == typ and typ in ("L","R"):
            merged[-1] = (typ, merged[-1][1] + val)
        else:
            merged.append((typ, val))
    loop_len = path_length(merged, R)
    loop_cand = PathCandidate(name=f"loop+{shortest.name}", length=loop_len, params=shortest.params, segments=merged)
    options.append(loop_cand)

    # options: all other Dubins candidates (including CCC long solutions and other CSC)
    for c in candidates:
        if abs(c.length - shortest.length) < 1e-9 and c.name == shortest.name:
            continue
        options.append(c)

    # Choose candidate whose length matches l2 (within tol), else closest above? (safe)
    match = [c for c in options if abs(c.length - ell.l2) <= tol]
    if match:
        return min(match, key=lambda c: c.length)

    # fallback: the option with minimal length >= l2 (as per definition)
    ge = [c for c in options if c.length >= ell.l2 - 1e-9]
    if ge:
        return min(ge, key=lambda c: c.length)

    # ultimate fallback
    return min(options, key=lambda c: c.length)

# ---------------------------
# Main plotting (Table 2 cases)
# ---------------------------
# ---------------------------
# Multi-vehicle / dynamic-N driver
# ---------------------------

from pathlib import Path as _Path

def _select_vehicle_ids(
    case_starts: Dict[int, r2.Pose],
    final_xy: Dict[int, Tuple[float, float]],
    vehicle_ids: Optional[List[int]] = None,
    *,
    strict: bool = True,
) -> List[int]:
    if vehicle_ids is None:
        ids = sorted(set(case_starts.keys()) & set(final_xy.keys()))
    else:
        ids = list(vehicle_ids)

    missing_goals = [i for i in ids if i not in final_xy]
    missing_starts = [i for i in ids if i not in case_starts]
    if strict and (missing_goals or missing_starts):
        raise ValueError(
            f"Vehicle ID mismatch (strict=True). "
            f"missing_goals={missing_goals}, missing_starts={missing_starts}"
        )

    ids = [i for i in ids if (i in final_xy) and (i in case_starts)]
    if not ids:
        raise ValueError("No valid vehicle IDs after matching starts and goals.")
    return ids



def _save_case_log(
    *,
    case_name: str,
    ids: List[int],
    case_starts: Dict[int, r2.Pose],
    final_xy: Dict[int, Tuple[float, float]],
    final_th: float,
    tm: float,
    kappa: float,
    case_log_dir: "_Path",
) -> None:
    """Save per-case artifacts (initial states + small metadata) into case_log_dir."""
    case_log_dir.mkdir(parents=True, exist_ok=True)

    # Initial states (and goals for convenience)
    csv_path = case_log_dir / f"case_{case_name}_initial_states.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["veh_id", "x0", "y0", "theta0", "xg", "yg", "thetag"])
        for i in ids:
            s = case_starts[i]
            gx, gy = final_xy[i]
            w.writerow([i, f"{s.x:.10f}", f"{s.y:.10f}", f"{s.th:.10f}", f"{gx:.10f}", f"{gy:.10f}", f"{final_th:.10f}"])

    meta_path = case_log_dir / f"case_{case_name}_meta.txt"
    with open(meta_path, "w") as f:
        f.write(f"case={case_name}\n")
        f.write(f"N={len(ids)}\n")
        f.write(f"kappa={kappa}\n")
        f.write(f"tm={tm:.10f}\n")



def run_diskfamily_elongation_and_save(
    cases: Dict[str, Dict[int, r2.Pose]],
    final_xy: Dict[int, Tuple[float, float]],
    *,
    final_th: float = 0.0,
    kappa: float = 1.0,
    case_order: Optional[List[str]] = None,
    vehicle_ids: Optional[List[int]] = None,
    strict: bool = True,
    out_dir: str = ".",
    ds: float = 0.02,
) -> None:
    """
    Generalized driver (works for N=6, N=10, ...).

    - cases: {case_name -> {veh_id -> Pose}}
    - final_xy: {veh_id -> (x,y)} goal positions
    - vehicle_ids: optional subset / ordering to use
    - strict: if True, error on any ID mismatch; if False, silently drops missing ones
    - out_dir: output directory (created if missing)
    """
    R = 1.0 / kappa
    out_dir_p = _Path(out_dir)
    out_dir_p.mkdir(parents=True, exist_ok=True)
    log_root = out_dir_p / "log"
    log_root.mkdir(parents=True, exist_ok=True)

    if case_order is None:
        case_order = list(cases.keys())

    for case_name in case_order:
        case_starts = cases[case_name]
        ids = _select_vehicle_ids(case_starts, final_xy, vehicle_ids, strict=strict)

        # Compute ell and t_m for this case
        ell: Dict[int, r2.EllResult] = {}
        for i in ids:
            gx, gy = final_xy[i]
            ell[i] = r2.compute_ell_values(case_starts[i], r2.Pose(gx, gy, final_th), kappa=kappa)
        tm = r2.compute_tm([ell[i] for i in ids])

        case_root = log_root / f"case_{case_name}"
        case_log_dir = case_root / f"Chen2023"
        _save_case_log(
            case_name=case_name,
            ids=ids,
            case_starts=case_starts,
            final_xy=final_xy,
            final_th=final_th,
            tm=tm,
            kappa=kappa,
            case_log_dir=case_log_dir,
        )

        # Compute and save trajectories for plotting (plotting is handled by plotter.py).
        starts_arr = np.zeros((len(ids), 3), dtype=float)
        goals_arr = np.zeros((len(ids), 3), dtype=float)
        veh_ids_arr = np.array(ids, dtype=int).reshape(-1, 1)

        paths_long = np.empty((len(ids), 1), dtype=object)   # each cell: [K x 2] (x,y)
        paths_short = np.empty((len(ids), 1), dtype=object)  # each cell: [K x 2] (x,y)

        shortest_names = np.empty((len(ids), 1), dtype=object)
        base_names = np.empty((len(ids), 1), dtype=object)
        long_seg_counts = np.zeros((len(ids), 1), dtype=int)

        L_short_arr = np.zeros((len(ids), 1), dtype=float)
        L_base_arr = np.zeros((len(ids), 1), dtype=float)
        L_long_arr = np.zeros((len(ids), 1), dtype=float)

        # Store a default plotting window to reproduce the original figure look.
        plot_xlim = np.array([-9, 7.5], dtype=float)
        plot_ylim = np.array([-7, 7.5], dtype=float)
        plot_ticks = np.array([2.0, 2.0], dtype=float)  # (x_step, y_step)

        for idx, i in enumerate(ids):
            start = case_starts[i]
            goal = r2.Pose(final_xy[i][0], final_xy[i][1], final_th)

            starts_arr[idx, :] = [start.x, start.y, start.th]
            goals_arr[idx, :] = [goal.x, goal.y, goal.th]

            cands = compute_dubins_candidates(start, goal, kappa=kappa)
            shortest = min(cands, key=lambda c: c.length)
            short_segs = shortest.segments
            L_short = shortest.length

            # pick base for >=l2 branch if needed
            e = ell[i]
            base = shortest
            if math.isfinite(e.l2) and tm >= e.l2 - 1e-8 and tm > L_short + 1e-8:
                base = choose_l2_base_candidate(start, goal, e, cands, shortest, R)

            # construct long path
            if abs(tm - base.length) <= 5e-6:
                long_segs = base.segments
            else:
                print(
                    f"Attempt: Case {case_name} veh {i} shortest={shortest.name} Ls={L_short:.6f} "
                    f"ell(lm,l1,l2)=({e.lm:.6f},{e.l1 if math.isfinite(e.l1) else float('inf')},"
                    f"{e.l2 if math.isfinite(e.l2) else float('inf')}) "
                    f"base={base.name} Lb={base.length:.6f} tm={tm:.6f}",
                    flush=True,
                )
                long_segs = find_disk_path_for_length(start, goal, tm, base, R)

            # sample to polylines (used by plotter.py)
            xs_l, ys_l = sample_path_world(start, long_segs, R, ds=ds)
            xs_s, ys_s = sample_path_world(start, short_segs, R, ds=ds)

            paths_long[idx, 0] = np.column_stack([np.asarray(xs_l, dtype=float), np.asarray(ys_l, dtype=float)])
            paths_short[idx, 0] = np.column_stack([np.asarray(xs_s, dtype=float), np.asarray(ys_s, dtype=float)])

            shortest_names[idx, 0] = shortest.name
            base_names[idx, 0] = base.name
            long_seg_counts[idx, 0] = int(len(long_segs))

            L_long = path_length(long_segs, R)
            L_short_arr[idx, 0] = float(L_short)
            L_base_arr[idx, 0] = float(base.length)
            L_long_arr[idx, 0] = float(L_long)

            print(
                f"[Case {case_name}] veh {i}: shortest={shortest.name} ({L_short:.6f}), "
                f"base={base.name} ({base.length:.6f}), tm={tm:.6f}, "
                f"long={L_long:.6f}, segs={len(long_segs)}"
            )

        # Save a MATLAB-friendly bundle (easy to load from either Python or MATLAB).
        # Keep Python and MATLAB outputs under separate subfolders for plotting parity.
        # py_out_dir = case_log_dir / "python"
        py_out_dir = case_log_dir
        py_out_dir.mkdir(parents=True, exist_ok=True)
        mat_path = py_out_dir / f"case_{case_name}_results_py.mat"
        savemat(
            str(mat_path),
            {
                "case": case_name,
                "N": float(len(ids)),
                "veh_ids": veh_ids_arr,
                "kappa": float(kappa),
                "R": float(R),
                "tm": float(tm),
                "ds": float(ds),
                "starts": starts_arr,
                "goals": goals_arr,
                "paths_long": paths_long,
                "paths_short": paths_short,
                "shortest_names": shortest_names,
                "base_names": base_names,
                "long_seg_counts": long_seg_counts,
                "L_short": L_short_arr,
                "L_base": L_base_arr,
                "L_long": L_long_arr,
                "plot_xlim": plot_xlim,
                "plot_ylim": plot_ylim,
                "plot_ticks": plot_ticks,
            },
            do_compression=True,
        )
        print(f"Saved: {mat_path}")



# ---------------------------
# Backward-compatible Table-2 wrapper
# ---------------------------

# ---------------------------
# Random-initial wrapper (CLI)
# ---------------------------

import argparse
from pathlib import Path as _UserPath


def _min_triangular_m(N: int) -> int:
    '''Smallest m such that m(m+1)/2 >= N.'''
    if N <= 0:
        raise ValueError("N must be positive")
    m = 1
    while m * (m + 1) // 2 < N:
        m += 1
    return m


def make_final_xy_for_N(
    N: int,
    *,
    side: float = 2.0,
    thetag: float = 0.0,
) -> Dict[int, Tuple[float, float]]:
    '''
    Keep the existing 'final state' style: the triangular formation produced by
    r2.make_triangular_final_xy(...). We just generate enough points and take IDs 1..N.
    '''
    m = _min_triangular_m(N)
    full = r2.make_triangular_final_xy(m=m, side=side, thetag=thetag)
    # Expect contiguous integer IDs starting at 1; enforce it to avoid silent bugs.
    missing = [i for i in range(1, N + 1) if i not in full]
    if missing:
        raise ValueError(f"make_triangular_final_xy did not provide goal IDs {missing}")
    return {i: full[i] for i in range(1, N + 1)}


def make_random_cases(
    N: int,
    x_range: Tuple[float, float],
    y_range: Tuple[float, float],
    *,
    num_cases: int = 1,
    rng: Optional[np.random.Generator] = None,
) -> Dict[str, Dict[int, r2.Pose]]:
    '''
    Generate random initial poses:
      x ~ Uniform[xmin, xmax], y ~ Uniform[ymin, ymax], theta ~ Uniform[0, 2*pi)
    '''
    if rng is None:
        rng = np.random.default_rng()

    xmin, xmax = x_range
    ymin, ymax = y_range
    if not (xmin < xmax):
        raise ValueError("x_range must satisfy xmin < xmax")
    if not (ymin < ymax):
        raise ValueError("y_range must satisfy ymin < ymax")
    if num_cases <= 0:
        raise ValueError("num_cases must be positive")

    cases: Dict[str, Dict[int, r2.Pose]] = {}
    for c in range(num_cases):
        cname = f"R{c + 1}"
        xs = rng.uniform(xmin, xmax, size=N)
        ys = rng.uniform(ymin, ymax, size=N)
        ths = rng.uniform(0.0, TAU, size=N)
        poses: Dict[int, r2.Pose] = {}
        for i in range(1, N + 1):
            poses[i] = r2.Pose(float(xs[i - 1]), float(ys[i - 1]), float(ths[i - 1]))
        cases[cname] = poses
    return cases


def cli_main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(
        description="Disk-family elongation with random initial states (N vehicles)."
    )
    parser.add_argument("--N", type=int, required=True, help="Number of vehicles")
    parser.add_argument(
        "--x_range",
        type=float,
        nargs=2,
        required=True,
        metavar=("XMIN", "XMAX"),
        help="Uniform range for initial x",
    )
    parser.add_argument(
        "--y_range",
        type=float,
        nargs=2,
        required=True,
        metavar=("YMIN", "YMAX"),
        help="Uniform range for initial y",
    )
    parser.add_argument(
        "--kappa", type=float, default=1.0, help="Curvature bound (kappa). R = 1/kappa"
    )
    parser.add_argument("--seed", type=int, default=None, help="RNG seed (optional)")
    parser.add_argument(
        "--num_cases",
        type=int,
        default=1,
        help="How many random instances to generate (default: 1)",
    )
    parser.add_argument(
        "--out_dir",
        type=str,
        default=".",
        help="Output directory for saved result bundles (created if missing)",
    )

    # Keep the 'final state' as currently used in this script: triangular formation parameters.
    parser.add_argument(
        "--side",
        type=float,
        default=2.0,
        help="Triangular formation side length (final state generator)",
    )
    parser.add_argument(
        "--thetag",
        type=float,
        default=0.0,
        help="Global rotation for the triangular formation (final state generator)",
    )
    parser.add_argument(
        "--final_th",
        type=float,
        default=0.0,
        help="Final heading for all vehicles (default: 0)",
    )

    args = parser.parse_args(argv)

    rng = np.random.default_rng(args.seed)

    cases = make_random_cases(
        args.N,
        (args.x_range[0], args.x_range[1]),
        (args.y_range[0], args.y_range[1]),
        num_cases=args.num_cases,
        rng=rng,
    )
    final_xy = make_final_xy_for_N(args.N, side=args.side, thetag=args.thetag)

    run_diskfamily_elongation_and_save(
        cases,
        final_xy,
        final_th=float(args.final_th),
        kappa=float(args.kappa),
        strict=True,
        out_dir=str(_UserPath(args.out_dir)),
    )


if __name__ == "__main__":
    cli_main()
