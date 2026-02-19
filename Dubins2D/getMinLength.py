#!/usr/bin/env python3
"""
Reproduce Table 2 (ℓ_m, ℓ_1, ℓ_2, t_m) from:
Z. Chen, K. Wang, H. Shi, "Elongation of curvature-bounded path", Automatica 151 (2023) 110936.

This script implements:
- Dubins candidate lengths for {RSR, RSL, LSR, LSL, RLR, LRL} with curvature bound κ (default κ=1).
- Set membership (X,Y) ∈ O vs O^c using the paper's definitions (O1..O5).
- ℓ1, ℓ2 in Eq. (1) for (X,Y) ∈ O^c, otherwise ℓ1=ℓ2=+∞.
- Cooperative minimum common time t_m via Eq. (2) as the minimum point in ⋂_i Φ_i.

No external dependencies (only Python stdlib).
"""

from __future__ import annotations
import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

TAU = 2.0 * math.pi

def mod2pi(theta: float) -> float:
    return theta % TAU

@dataclass(frozen=True)
class Pose:
    x: float
    y: float
    th: float  # radians

@dataclass(frozen=True)
class DubinsSegmentParams:
    t: float  # first arc angle (radians)
    p: float  # straight length (CSC) or middle arc angle (CCC), in normalized units (radius=1)
    q: float  # last arc angle (radians)

def dubins_parameters(start: Pose, goal: Pose, R: float) -> Tuple[float, float, float]:
    """
    Normalization used in Shkel & Lumelsky (2001):
    d = distance / R
    alpha = mod2pi(th0 - theta)
    beta  = mod2pi(th1 - theta)
    where theta = atan2(dy, dx).
    """
    dx = (goal.x - start.x) / R
    dy = (goal.y - start.y) / R
    d = math.hypot(dx, dy)
    theta = math.atan2(dy, dx)
    alpha = mod2pi(start.th - theta)
    beta = mod2pi(goal.th - theta)
    return d, alpha, beta

# ---- CSC candidates (each returns (t,p,q) or None if infeasible) ----
def _LSL(d: float, alpha: float, beta: float) -> Optional[DubinsSegmentParams]:
    tmp0 = d + math.sin(alpha) - math.sin(beta)
    p_sq = 2 + d*d - 2*math.cos(alpha-beta) + 2*d*(math.sin(alpha)-math.sin(beta))
    if p_sq < 0:
        return None
    p = math.sqrt(p_sq)
    tmp1 = math.atan2((math.cos(beta)-math.cos(alpha)), tmp0)
    t = mod2pi(-alpha + tmp1)
    q = mod2pi(beta - tmp1)
    return DubinsSegmentParams(t=t, p=p, q=q)

def _RSR(d: float, alpha: float, beta: float) -> Optional[DubinsSegmentParams]:
    tmp0 = d - math.sin(alpha) + math.sin(beta)
    p_sq = 2 + d*d - 2*math.cos(alpha-beta) + 2*d*(-math.sin(alpha)+math.sin(beta))
    if p_sq < 0:
        return None
    p = math.sqrt(p_sq)
    tmp1 = math.atan2((math.cos(alpha)-math.cos(beta)), tmp0)
    t = mod2pi(alpha - tmp1)
    q = mod2pi(-beta + tmp1)
    return DubinsSegmentParams(t=t, p=p, q=q)

def _LSR(d: float, alpha: float, beta: float) -> Optional[DubinsSegmentParams]:
    p_sq = -2 + d*d + 2*math.cos(alpha-beta) + 2*d*(math.sin(alpha)+math.sin(beta))
    if p_sq < 0:
        return None
    p = math.sqrt(p_sq)
    tmp2 = math.atan2((-math.cos(alpha)-math.cos(beta)), (d+math.sin(alpha)+math.sin(beta))) - math.atan2(-2.0, p)
    t = mod2pi(-alpha + tmp2)
    q = mod2pi(-beta + tmp2)
    return DubinsSegmentParams(t=t, p=p, q=q)

def _RSL(d: float, alpha: float, beta: float) -> Optional[DubinsSegmentParams]:
    p_sq = -2 + d*d + 2*math.cos(alpha-beta) - 2*d*(math.sin(alpha)+math.sin(beta))
    if p_sq < 0:
        return None
    p = math.sqrt(p_sq)
    tmp2 = math.atan2((math.cos(alpha)+math.cos(beta)), (d-math.sin(alpha)-math.sin(beta))) - math.atan2(2.0, p)
    t = mod2pi(alpha - tmp2)
    q = mod2pi(beta - tmp2)
    return DubinsSegmentParams(t=t, p=p, q=q)

# ---- CCC candidates: each has up to two solutions due to acos(·) symmetry ----
def _RLR_solutions(d: float, alpha: float, beta: float) -> List[DubinsSegmentParams]:
    tmp0 = (6 - d*d + 2*math.cos(alpha-beta) + 2*d*(math.sin(alpha)-math.sin(beta))) / 8.0
    if abs(tmp0) > 1.0:
        return []
    phi = math.acos(tmp0)
    sols: List[DubinsSegmentParams] = []
    for p in [mod2pi(phi), mod2pi(TAU - phi)]:
        tmp1 = math.atan2((math.cos(alpha)-math.cos(beta)), (d - math.sin(alpha) + math.sin(beta)))
        t = mod2pi(alpha - tmp1 + p/2.0)
        q = mod2pi(alpha - beta - t + p)
        sols.append(DubinsSegmentParams(t=t, p=p, q=q))
    return _unique_params(sols)

def _LRL_solutions(d: float, alpha: float, beta: float) -> List[DubinsSegmentParams]:
    tmp0 = (6 - d*d + 2*math.cos(alpha-beta) + 2*d*(-math.sin(alpha)+math.sin(beta))) / 8.0
    if abs(tmp0) > 1.0:
        return []
    phi = math.acos(tmp0)
    sols: List[DubinsSegmentParams] = []
    for p in [mod2pi(phi), mod2pi(TAU - phi)]:
        tmp1 = math.atan2((math.cos(alpha)-math.cos(beta)), (d + math.sin(alpha) - math.sin(beta)))
        # NOTE: the correct sign here is important; this form reproduces Table 2.
        t = mod2pi(-alpha - tmp1 + p/2.0)
        q = mod2pi(beta - alpha - t + p)
        sols.append(DubinsSegmentParams(t=t, p=p, q=q))
    return _unique_params(sols)

def _unique_params(params: List[DubinsSegmentParams], tol: float = 1e-12) -> List[DubinsSegmentParams]:
    out: List[DubinsSegmentParams] = []
    for p in params:
        if not any(abs(p.t-q.t) < tol and abs(p.p-q.p) < tol and abs(p.q-q.q) < tol for q in out):
            out.append(p)
    return out

def _circle_centers(p: Pose, R: float) -> Tuple[Tuple[float,float], Tuple[float,float]]:
    """Return (c_l, c_r) circle centers for radius R."""
    cl = (p.x - R*math.sin(p.th), p.y + R*math.cos(p.th))
    cr = (p.x + R*math.sin(p.th), p.y - R*math.cos(p.th))
    return cl, cr

def _dist(a: Tuple[float,float], b: Tuple[float,float]) -> float:
    return math.hypot(a[0]-b[0], a[1]-b[1])

def _length_from_params(params: DubinsSegmentParams, R: float) -> float:
    return (params.t + params.p + params.q) * R

@dataclass(frozen=True)
class EllResult:
    lm: float
    l1: float
    l2: float
    shortest_type: str  # e.g. "RSR", "LRL0"
    shortest_params: DubinsSegmentParams

def compute_ell_values(start: Pose, goal: Pose, kappa: float = 1.0) -> EllResult:
    """
    Compute ℓm, ℓ1, ℓ2 according to Eq. (1) and the O / O^c split.
    If (X,Y) ∉ O^c (i.e., either shortest is CCC, or (X,Y) ∈ O), returns ℓ1=ℓ2=+∞.
    """
    R = 1.0 / kappa
    d, alpha, beta = dubins_parameters(start, goal, R=R)

    # compute all candidate lengths
    csc_fns = {"RSR": _RSR, "RSL": _RSL, "LSR": _LSR, "LSL": _LSL}
    csc: Dict[str, Tuple[float, Optional[DubinsSegmentParams]]] = {}
    for name, fn in csc_fns.items():
        p = fn(d, alpha, beta)
        csc[name] = (math.inf, None) if p is None else (_length_from_params(p, R), p)

    rlr = _RLR_solutions(d, alpha, beta)
    lrl = _LRL_solutions(d, alpha, beta)
    ccc: Dict[str, List[Tuple[float, DubinsSegmentParams]]] = {
        "RLR": [(_length_from_params(p, R), p) for p in rlr],
        "LRL": [(_length_from_params(p, R), p) for p in lrl],
    }

    # pick global shortest
    all_cands: List[Tuple[float, str, DubinsSegmentParams]] = []
    for name,(L,p) in csc.items():
        if math.isfinite(L) and p is not None:
            all_cands.append((L, name, p))
    for name, sols in ccc.items():
        for j,(L,p) in enumerate(sols):
            all_cands.append((L, f"{name}{j}", p))
    if not all_cands:
        raise RuntimeError("No Dubins path candidates found (unexpected).")
    lm, shortest_type, shortest_params = min(all_cands, key=lambda t: t[0])

    base = shortest_type[:3]
    if base in ("RLR", "LRL"):
        return EllResult(lm=lm, l1=math.inf, l2=math.inf, shortest_type=shortest_type, shortest_params=shortest_params)

    # shortest is CSC -> decide O vs O^c (paper's O1..O5)
    t, p, q = shortest_params.t, shortest_params.p, shortest_params.q
    O1 = (t * R) >= math.pi * R
    O2 = (q * R) >= math.pi * R
    O3 = (p * R) >= 4.0 / kappa
    clX, crX = _circle_centers(start, R)
    clY, crY = _circle_centers(goal, R)
    O4 = _dist(crX, crY) >= 4.0 / kappa
    O5 = _dist(clX, clY) >= 4.0 / kappa
    in_O = O1 or O2 or O3 or O4 or O5
    if in_O:
        return EllResult(lm=lm, l1=math.inf, l2=math.inf, shortest_type=shortest_type, shortest_params=shortest_params)

    # (X,Y) ∈ O^c -> compute ℓ1, ℓ2 from Eq. (1)
    def _minmax(sols: List[Tuple[float, DubinsSegmentParams]]) -> Tuple[float, float]:
        if not sols:
            return math.inf, math.inf
        lens = sorted(L for L,_ in sols)
        return (lens[0], lens[-1]) if len(lens) >= 2 else (lens[0], math.inf)

    rlr_s, rlr_l = _minmax(ccc["RLR"])
    lrl_s, lrl_l = _minmax(ccc["LRL"])

    l1 = max(rlr_s, lrl_s)

    other_csc = []
    for name,(L,_) in csc.items():
        if not math.isfinite(L):
            continue
        if abs(L - lm) < 1e-8:
            continue
        other_csc.append(L)

    options = [lm + TAU*R, rlr_l, lrl_l] + other_csc
    l2 = min(x for x in options if math.isfinite(x))

    return EllResult(lm=lm, l1=l1, l2=l2, shortest_type=shortest_type, shortest_params=shortest_params)

def compute_tm(ell_list: List[EllResult]) -> float:
    """
    Compute the minimum common feasible length t_m:
      t_m := min ( Φ1 ∩ ... ∩ ΦN ),
    where each Φi = [ℓm,∞) if ℓ1=ℓ2=∞ else [ℓm,ℓ1] ∪ [ℓ2,∞).
    """
    L = max(e.lm for e in ell_list)
    while True:
        updated = False
        for e in ell_list:
            if math.isfinite(e.l1) and math.isfinite(e.l2):
                if (L > e.l1) and (L < e.l2):
                    L = max(L, e.l2)
                    updated = True
        if not updated:
            break
    return L

def _fmt(x: float) -> str:
    return "+inf" if not math.isfinite(x) else f"{x:.4f}"
# ---------------------------
# Multi-vehicle / dynamic-N helpers
# ---------------------------

def triangular_formation_xy(
    num_cols: int,
    spacing: float = 1.0,
    *,
    start_id: int = 1,
    order: str = "front_to_back_top_to_bottom",
) -> Dict[int, Tuple[float, float]]:
    """
    Generate the Chen-style triangular lattice goals.

    For num_cols=3, spacing=1.0, this reproduces the paper's 6-goal set:
      x ∈ {+sqrt3, 0, -sqrt3} with {1,2,3} points per column.

    For num_cols=4 you get 10 goals (add a 4-point column).
    """
    if num_cols < 1:
        raise ValueError("num_cols must be >= 1")

    sqrt3 = math.sqrt(3.0)
    goals: List[Tuple[float, float]] = []

    # Columns: 1,2,...,num_cols points; x decreases by sqrt3*spacing each column.
    for c in range(num_cols):
        n = c + 1
        x = sqrt3 * spacing * (1.0 - c)
        # y: (n-1), (n-3), ..., -(n-1) times spacing
        ys = [(n - 1 - 2 * k) * spacing for k in range(n)]
        if order.endswith("bottom_to_top"):
            ys = list(reversed(ys))
        elif order.endswith("top_to_bottom"):
            pass
        else:
            raise ValueError("order must end with 'top_to_bottom' or 'bottom_to_top'")
        for y in ys:
            goals.append((x, float(y)))

    # Assign IDs
    if order.startswith("front_to_back"):
        ordered = goals
    elif order.startswith("back_to_front"):
        ordered = list(reversed(goals))
    else:
        raise ValueError("order must start with 'front_to_back' or 'back_to_front'")

    return {start_id + i: ordered[i] for i in range(len(ordered))}


def _select_vehicle_ids(
    case_starts: Dict[int, Pose],
    final_xy: Dict[int, Tuple[float, float]],
    vehicle_ids: Optional[List[int]] = None,
    *,
    strict: bool = True,
) -> List[int]:
    """Intersection logic + optional strict checking."""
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

    # If not strict: drop missing ones
    ids = [i for i in ids if (i in final_xy) and (i in case_starts)]
    if not ids:
        raise ValueError("No valid vehicle IDs after matching starts and goals.")
    return ids


def compute_case_ell_tm(
    case_starts: Dict[int, Pose],
    final_xy: Dict[int, Tuple[float, float]],
    *,
    final_th: float = 0.0,
    kappa: float = 1.0,
    vehicle_ids: Optional[List[int]] = None,
    strict: bool = True,
) -> Tuple[Dict[int, EllResult], float, List[int]]:
    """
    Compute {ℓm,ℓ1,ℓ2} for each vehicle and the common minimum t_m for one case.

    Returns:
      ell_dict, t_m, used_vehicle_ids
    """
    ids = _select_vehicle_ids(case_starts, final_xy, vehicle_ids, strict=strict)

    ell: Dict[int, EllResult] = {}
    for i in ids:
        gx, gy = final_xy[i]
        goal = Pose(gx, gy, final_th)
        ell[i] = compute_ell_values(case_starts[i], goal, kappa=kappa)

    tm = compute_tm([ell[i] for i in ids])
    return ell, tm, ids


def reproduce_from_inputs(
    cases: Dict[str, Dict[int, Pose]],
    final_xy: Dict[int, Tuple[float, float]],
    *,
    final_th: float = 0.0,
    kappa: float = 1.0,
    case_order: Optional[List[str]] = None,
    vehicle_ids: Optional[List[int]] = None,
    strict: bool = True,
) -> Dict[str, Tuple[Dict[int, EllResult], float, List[int]]]:
    """
    Generalized Table-2 reproduction driver.

    - cases: mapping case_name -> {veh_id -> Pose}
    - final_xy: mapping veh_id -> (x,y) goal
    - vehicle_ids: optionally force a specific vehicle ordering/subset.

    Returns a dict: case_name -> (ell_dict, tm, used_ids)
    """
    if case_order is None:
        case_order = list(cases.keys())

    out: Dict[str, Tuple[Dict[int, EllResult], float, List[int]]] = {}
    for case_name in case_order:
        ell, tm, ids = compute_case_ell_tm(
            cases[case_name],
            final_xy,
            final_th=final_th,
            kappa=kappa,
            vehicle_ids=vehicle_ids,
            strict=strict,
        )
        out[case_name] = (ell, tm, ids)

        print(f"\n=== Case {case_name} (kappa={kappa}, N={len(ids)}) ===")
        print("i   lm       l1       l2")
        for i in ids:
            e = ell[i]
            print(f"{i}  {_fmt(e.lm):>7}  {_fmt(e.l1):>7}  {_fmt(e.l2):>7}")
        print(f"t_m = {_fmt(tm)}")

    return out


# ---------------------------
# Backward-compatible Table-2 wrapper
# ---------------------------

def reproduce_table2(kappa: float = 1.0) -> None:
    """
    Original hard-coded Table-1 initial conditions + Section-4 goals (6 vehicles).
    Still available for backward compatibility.
    """
    sqrt3 = math.sqrt(3.0)
    final_xy = {
        1: ( sqrt3, 0.0),
        2: ( 0.0, 1.0),
        3: (-sqrt3, 2.0),
        4: (-sqrt3, 0.0),
        5: (-sqrt3,-2.0),
        6: ( 0.0,-1.0),
    }
    final_th = 0.0

    cases: Dict[str, Dict[int, Pose]] = {
        "A": {
            1: Pose( 3.5313, -0.8619, 0.5305),
            2: Pose( 1.2238,  0.9698, 4.8689),
            3: Pose(-3.5775,  1.3472, 1.6328),
            4: Pose( 1.6878,  0.9028, 2.5119),
            5: Pose( 2.9336,  0.0854, 5.4582),
            6: Pose( 1.1577, -0.0281, 5.1353),
        },
        "B": {
            1: Pose( 4.3627, -1.0457, 6.0141),
            2: Pose(-2.3376,  0.2700, 0.2919),
            3: Pose( 2.1806,  3.3248, 5.0283),
            4: Pose(-0.8038,  3.4410, 0.8915),
            5: Pose(-4.5537, -1.3816, 2.6500),
            6: Pose( 1.5350, -0.2869, 5.7537),
        },
        "C": {
            1: Pose( 1.8829,  4.4956, 0.7477),
            2: Pose(-0.9264,  0.0596, 3.1313),
            3: Pose(-3.1202,  1.1104, 6.0302),
            4: Pose(-4.4641,  1.4021, 0.5136),
            5: Pose( 1.6253, -3.9714, 3.9600),
            6: Pose(-0.7889, -2.7028, 1.4063),
        },
    }

    reproduce_from_inputs(
        cases,
        final_xy,
        final_th=final_th,
        kappa=kappa,
        case_order=["A", "B", "C"],
        vehicle_ids=[1, 2, 3, 4, 5, 6],
        strict=True,
    )

def make_triangular_final_xy(m: int, side: float = 2.0, thetag: float = 0.0) -> Dict[int, Tuple[float, float]]:
    """
    m columns with counts 1..m => N=m(m+1)/2 vehicles.
    For side=2: dx=sqrt(3), dy=1, and y levels are {col, col-2, ..., -col}.
    Returns IDs 1..N in a simple left-to-right, top-to-bottom order.
    (원하면 legacy 6대 순서에 맞춰 재정렬도 가능)
    """
    dx = math.sqrt(3.0) / 2.0 * side
    dy = side / 2.0

    pts: List[Tuple[float, float]] = []
    for col in range(m):  # col=0..m-1
        x = (1 - col) * dx
        ys = [(col - 2*k) * dy for k in range(col + 1)]  # top->bottom
        for y in ys:
            pts.append((x, y))

    return {i + 1: pts[i] for i in range(len(pts))}


def main() -> None:
    # reproduce_table2(kappa=1.0)
    final_xy_10 = make_triangular_final_xy(m=4, side=2.0, thetag=0.0)

    cases: Dict[str, Dict[int, Pose]] = {
        "A": {
            1: Pose( 3.5313, -0.8619, 0.5305),
            2: Pose( 1.2238,  0.9698, 4.8689),
            3: Pose(-3.5775,  1.3472, 1.6328),
            4: Pose( 1.6878,  0.9028, 2.5119),
            5: Pose( 2.9336,  0.0854, 5.4582),
            6: Pose( 1.1577, -0.0281, 5.1353),
            7: Pose( 1.8829,  4.4956, 0.7477),
            8: Pose(-0.9264,  0.0596, 3.1313),
            9: Pose(-3.1202,  1.1104, 6.0302),
            10: Pose(-4.4641,  1.4021, 0.5136),
        },
    }

    reproduce_from_inputs(cases=cases, final_xy=final_xy_10, final_th=0.0, kappa=1.0)


if __name__ == "__main__":
    main()
