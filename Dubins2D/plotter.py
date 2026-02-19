#!/usr/bin/env python3
"""
Plotter module for the Chen et al. disk-family benchmark.

Modified to plot terminal velocity directions (red arrows).
- Uses optimized heading (theta_f_opt) if available (TerminalDirFree=True).
- Falls back to goal heading if not.
- Arrow style updated for a sleeker, MATLAB-like appearance.
- Added --empty flag to plot only targets and arrows (setup view).
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat

from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
from matplotlib.legend_handler import HandlerPatch

class ArrowLegendHandler(HandlerPatch):
    def create_artists(self, legend, orig_handle,
                       xdescent, ydescent, width, height, fontsize, trans):
        # 범례 박스 크기(width, height)에 맞춰 화살표 생성
        # (0, height/2) 에서 (width, height/2) 로 뻗는 화살표
        p = mpatches.FancyArrow(0, 0.5 * height, width, 0, 
                                width=height*0.25,       # 화살표 대(Shaft) 두께
                                head_width=height*1.0,   # 화살표 머리(Head) 너비
                                head_length=height*1.0,  # 화살표 머리 길이
                                length_includes_head=True)
        
        self.update_prop(p, orig_handle, legend)
        p.set_transform(trans)
        return [p]

def _as_polyline_xy(item: Any) -> Optional[np.ndarray]:
    """Convert one MATLAB cell item into a [Kx2] float array, or None if empty."""
    if item is None:
        return None
    if isinstance(item, (float, np.floating)) and (not np.isfinite(item)):
        return None

    arr = np.asarray(item)
    if arr.size == 0:
        return None

    arr = np.asarray(arr, dtype=float)
    if arr.ndim != 2 or arr.shape[1] < 2:
        return None
    return arr[:, :2]


def _cell_to_list_optional(cell: Any, N: int | None = None) -> List[Optional[np.ndarray]]:
    if cell is None:
        if N is None:
            raise ValueError("paths cell missing and N not provided")
        return [None] * int(N)

    if isinstance(cell, np.ndarray) and cell.dtype == object:
        flat = cell.reshape(-1)
        out: List[Optional[np.ndarray]] = []
        for item in flat:
            out.append(_as_polyline_xy(item))
        if N is not None and len(out) != int(N):
            raise ValueError(f"Expected {N} paths, got {len(out)}")
        return out

    one = _as_polyline_xy(cell)
    if one is None:
        if N is None:
            return [None]
        return [None] * int(N)
    return [one]


def _scalar(mat: Dict[str, Any], key: str, default: float | None = None) -> float:
    if key not in mat:
        if default is None:
            raise KeyError(key)
        return float(default)
    v = mat[key]
    if isinstance(v, np.ndarray):
        return float(np.asarray(v).reshape(-1)[0])
    return float(v)


def _string(mat: Dict[str, Any], key: str, default: str = "") -> str:
    if key not in mat:
        return default
    v = mat[key]
    if isinstance(v, np.ndarray):
        if v.dtype == object:
            v = v.reshape(-1)[0]
            if isinstance(v, str):
                return v
        try:
            return "".join(chr(int(c)) for c in v.reshape(-1)).strip()
        except Exception:
            pass
        try:
            return str(v.reshape(-1)[0]).strip()
        except Exception:
            return str(v).strip()
    return str(v).strip()


def _get_terminal_heading(mat: Dict[str, Any], idx: int, default_theta: float) -> float:
    """
    Try to fetch 'theta_f_opt' from 'results' struct for vehicle idx.
    If unavailable or NaN, return default_theta (from goals).
    """
    if "results" not in mat:
        return default_theta

    results = mat["results"]
    
    # Handle object array (struct array from MATLAB)
    try:
        # If it's a flat array of objects
        if isinstance(results, np.ndarray) and results.size > idx:
            item = results.reshape(-1)[idx]
            # Check if it has theta_f_opt field
            if hasattr(item, "theta_f_opt"):
                val = item.theta_f_opt
                # Extract scalar if it's an array
                if isinstance(val, np.ndarray):
                    val = val.reshape(-1)[0]
                val = float(val)
                if math.isfinite(val):
                    return val
    except Exception:
        pass
        
    return default_theta


def plot_bundle(mat_path: Path, out_path: Path | None = None, *, dpi: int = 600, empty: bool = False) -> Path:
    mat = loadmat(str(mat_path), squeeze_me=False, struct_as_record=False)

    case = _string(mat, "case", default=mat_path.stem)
    tm = _scalar(mat, "tm", default=float("nan"))

    starts = np.asarray(mat.get("starts"), dtype=float)
    goals = np.asarray(mat.get("goals"), dtype=float)

    if starts.ndim != 2 or starts.shape[1] < 2:
        raise ValueError(f"Invalid starts array shape: {starts.shape}")
    if goals.ndim != 2 or goals.shape[1] < 2:
        raise ValueError(f"Invalid goals array shape: {goals.shape}")

    paths_long_opt = _cell_to_list_optional(mat.get("paths_long"))
    if any(p is None for p in paths_long_opt):
        raise ValueError("paths_long contains empty entries; expected [Kx2] polyline for every vehicle.")
    paths_long: List[np.ndarray] = [p for p in paths_long_opt if p is not None]
    N = len(paths_long)

    paths_short = _cell_to_list_optional(mat.get("paths_short"), N=N)

    # Figure setup
    fig = plt.figure(figsize=(7.5, 7.5))
    ax = fig.add_subplot(1, 1, 1)
    ax.set_aspect("equal", adjustable="box")

    # Bounds
    target_xlim = None
    target_ylim = None

    # Bounds 계산
    if "plot_xlim" in mat and "plot_ylim" in mat:
        target_xlim = np.asarray(mat["plot_xlim"], dtype=float).reshape(-1)
        target_ylim = np.asarray(mat["plot_ylim"], dtype=float).reshape(-1)
    else:
        shorts_xy = [p for p in paths_short if p is not None]
        all_xy = np.vstack([starts[:, :2], goals[:, :2]] + [p for p in paths_long] + shorts_xy)
        xmin, ymin = np.min(all_xy[:, 0]), np.min(all_xy[:, 1])
        xmax, ymax = np.max(all_xy[:, 0]), np.max(all_xy[:, 1])
        pad = 0.08 * max(xmax - xmin, ymax - ymin, 1.0)
        
        target_xlim = [float(xmin - pad), float(xmax + pad)]
        target_ylim = [float(ymin - pad), float(ymax + pad)]

    ax.tick_params(axis="both", labelsize=24, width=1.5, length=6)
    for spine in ax.spines.values():
        spine.set_linewidth(2.0)

    ax.set_xlabel("$x$", fontsize=24, fontweight="bold")
    ax.set_ylabel("$y$", fontsize=24, fontweight="bold")
    ax.grid(True, linewidth=0.5)

    # Plot Goals (Black Stars)
    ax.plot(goals[:, 0], goals[:, 1], "k*", markersize=20, label="Terminal positions", zorder=2)

    # Plot Vehicles
    for i in range(N):
        # 1. Prepare data
        pl = np.asarray(paths_long[i], dtype=float)
        ps = paths_short[i]

        # 2. Decide colors (Use the same color cycle even if skipping paths)
        #    To maintain color consistency, we plot a dummy invisible line if empty
        if not empty:
            # Plot Long Path
            line_long, = ax.plot(pl[:, 0], pl[:, 1], "-", linewidth=3.0, zorder=3)
            color = line_long.get_color()
            
            # Plot Short Path (if exists)
            if ps is not None:
                ps = np.asarray(ps, dtype=float)
                ax.plot(ps[:, 0], ps[:, 1], "--", linewidth=2.0, color=color, zorder=3)
                
            # Plot Start Point
            ax.plot([starts[i, 0]], [starts[i, 1]], "o", markersize=10, color=color, zorder=4)

            # Plot End Point
            if pl.shape[0] > 0:
                ax.plot([pl[-1, 0]], [pl[-1, 1]], "o", markersize=6, color=color, zorder=4)
        else:
            # Advance color cycle without plotting visible path
            # (plotting NaN or empty list might not advance cycle properly in all versions, 
            #  so we plot a point outside view or just use next color prop if needed, 
            #  but plotting empty with label often works. Let's just plot invisible start.)
            # Actually, easiest is to just pick the color from the cycle manually or plot a hidden point.
            # We'll stick to 'plot' but make it invisible if we really care about color matching 
            # future plots. But for 'setup' plot, color doesn't matter much unless we draw starts.
            # Since we don't draw starts/paths, no need for color logic.
            pass


        # 3. Plot Terminal Velocity Direction (Red Arrow)
        if empty:
            # In setup mode, use the target definition directly
            arrow_x, arrow_y = goals[i, 0], goals[i, 1]
            final_theta = goals[i, 2]
        else:
            # In result mode, use optimized result and path endpoint
            goal_theta = goals[i, 2]
            final_theta = _get_terminal_heading(mat, i, goal_theta)
            
            if pl.shape[0] > 0:
                arrow_x, arrow_y = pl[-1, 0], pl[-1, 1]
            else:
                arrow_x, arrow_y = goals[i, 0], goals[i, 1]

        arrow_u = math.cos(final_theta)
        arrow_v = math.sin(final_theta)

        arrow_label = "Terminal direction" if i == 0 else None

        ax.quiver(arrow_x, arrow_y, arrow_u, arrow_v, 
                  angles='xy', scale_units='xy', scale=0.75, 
                  color='r', 
                  edgecolors='white', linewidth=0.8,
                  width=0.006,       
                  headwidth=5,       
                  headlength=6,      
                  headaxislength=6, 
                  pivot='tail', zorder=5,
                  label=arrow_label)

    # Legend
    legend_star = Line2D([0], [0], color='w', marker='*', markerfacecolor='k', 
                         markersize=18, label='Terminal positions')
    
    legend_arrow = mpatches.FancyArrow(0, 0, 1, 0, 
                                       color='r', 
                                       ec='white', lw=0.05,
                                       label='Terminal directions')
    if empty:
        ax.legend(handles=[legend_star, legend_arrow], 
                handler_map={mpatches.FancyArrow: ArrowLegendHandler()},
                loc="upper left", 
                prop={"size": 16, "weight": "bold"})

    # Set Limits & Ticks (Finalizing)
    ax.set_xlim(target_xlim[0], target_xlim[1])
    ax.set_ylim(target_ylim[0], target_ylim[1])

    if "plot_ticks" in mat:
        ticks = np.asarray(mat["plot_ticks"], dtype=float).reshape(-1)
        x_step = float(ticks[0]) if len(ticks) > 0 else 2.0
        y_step = float(ticks[1]) if len(ticks) > 1 else x_step
        
        t_xmin, t_xmax = target_xlim
        t_ymin, t_ymax = target_ylim
        
        raw_xticks = np.arange(math.floor(t_xmin / x_step) * x_step, t_xmax + 1e-9, x_step)
        raw_yticks = np.arange(math.floor(t_ymin / y_step) * y_step, t_ymax + 1e-9, y_step)
        
        valid_xticks = raw_xticks[(raw_xticks >= t_xmin - 1e-9) & (raw_xticks <= t_xmax + 1e-9)]
        valid_yticks = raw_yticks[(raw_yticks >= t_ymin - 1e-9) & (raw_yticks <= t_ymax + 1e-9)]
        
        ax.set_xticks(valid_xticks)
        ax.set_yticks(valid_yticks)

    # Re-apply limits to prevent expansion
    ax.set_xlim(target_xlim[0], target_xlim[1])
    ax.set_ylim(target_ylim[0], target_ylim[1])

    if out_path is None:
        if empty:
            out_path = mat_path.parent / (mat_path.stem + "_setup.pdf")
        else:
            out_path = mat_path.with_suffix(".pdf")
            
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _collect_mat_files(log_root: Path, pattern: str) -> List[Path]:
    return sorted(log_root.glob(pattern))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mat", type=str, default=None, help="Path to a single .mat result bundle")
    ap.add_argument("--out", type=str, default=None, help="Output image path (png/pdf/etc). Default: <mat>.pdf")
    ap.add_argument("--dpi", type=int, default=600, help="DPI for raster outputs (default: 600)")
    ap.add_argument("--log_root", type=str, default=None, help="Plot all bundles under this directory")
    ap.add_argument("--pattern", type=str, default="case_*/case_*_results_*.mat", help="Glob pattern under log_root")
    ap.add_argument("--empty", action="store_true", help="If set, plot only targets and arrows (no paths)")

    args = ap.parse_args()

    if args.mat is None and args.log_root is None:
        raise SystemExit("Provide either --mat or --log_root.")

    if args.mat is not None:
        mat_path = Path(args.mat).expanduser().resolve()
        out_path = Path(args.out).expanduser().resolve() if args.out else None
        saved = plot_bundle(mat_path, out_path, dpi=args.dpi, empty=args.empty)
        print(f"Saved plot: {saved}")
        return

    log_root = Path(args.log_root).expanduser().resolve()
    mats = _collect_mat_files(log_root, args.pattern)
    if not mats:
        raise SystemExit(f"No .mat files found under {log_root} with pattern {args.pattern}")
    for mp in mats:
        saved = plot_bundle(mp, None, dpi=args.dpi, empty=args.empty)
        print(f"Saved plot: {saved}")


if __name__ == "__main__":
    main()