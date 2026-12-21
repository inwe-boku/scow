"""Stage-4 siting: one statewide packing problem with an energy target.

Model (one binary x_i per candidate cell i, at most one turbine per cell):

    minimise   sum_i e_i * c_i * x_i                  (e_i annual energy in GWh, c_i cost in EUR/MWh -> kEUR)
    subject to sum_i e_i * x_i >= E                   (annual energy target E in GWh)
               sum_{i in Q} x_i <= 1  for every Q     (minimum distance, see below)

Minimum distance: two turbines may not stand closer than ``min_distance_m`` (cell centre to cell centre). Instead of
one constraint per conflicting pair, the rule is written with cliques: cell patterns in which every pair is too
close, placed at every grid position. This is exact (every conflicting pair lies in some placed pattern) and gives a
much tighter linear relaxation than pairwise constraints.
"""

from __future__ import annotations

import itertools
import logging

import networkx as nx
import numpy as np
import pandas as pd
import scipy.sparse as sp


def forbidden_offsets(min_distance_m: float, cell_m: float) -> list[tuple[int, int]]:
    """Grid offsets (rows, cols) whose centre distance is below ``min_distance_m``; (0, 0) excluded."""
    r = int(min_distance_m // cell_m) + 1
    return [
        (a, b)
        for a in range(-r, r + 1)
        for b in range(-r, r + 1)
        if (a, b) != (0, 0) and np.hypot(a, b) * cell_m < min_distance_m
    ]


def clique_patterns(offsets: list[tuple[int, int]]) -> list[np.ndarray]:
    """All maximal cell patterns, up to translation, in which every pair of cells is a forbidden offset.

    Returns arrays of shape (k, 2) with offsets relative to the pattern's first cell. Every forbidden offset is the
    difference of two cells of at least one pattern (checked).
    """
    forbidden = set(offsets)
    nodes = [(0, 0), *offsets]
    graph = nx.Graph()
    graph.add_nodes_from(nodes)
    graph.add_edges_from(
        (p, q) for p, q in itertools.combinations(nodes, 2) if (q[0] - p[0], q[1] - p[1]) in forbidden
    )
    patterns = set()
    for clique in nx.find_cliques(graph):
        if (0, 0) not in clique:
            continue
        cells = sorted(clique)
        patterns.add(tuple((a - cells[0][0], b - cells[0][1]) for a, b in cells))
    covered = {(q[0] - p[0], q[1] - p[1]) for pat in patterns for p in pat for q in pat if p != q}
    assert forbidden <= covered, "clique patterns do not cover every forbidden offset"
    return [np.array(pat) for pat in sorted(patterns)]


def packing_matrix(index: np.ndarray, patterns: list[np.ndarray]) -> sp.csr_matrix:
    """Rows of the clique constraints ``A x <= 1`` for the candidates numbered in ``index``.

    ``index`` is a 2-D array on the cost grid holding the candidate number (0..n-1) of each candidate cell and -1
    elsewhere. Every pattern is placed at every position where it covers a candidate; placements with fewer than two
    candidates and duplicate rows are dropped.
    """
    ny, nx_ = index.shape
    n = int(index.max()) + 1
    cand = np.argwhere(index >= 0)
    rows = []
    for pattern in patterns:
        anchors = np.unique(np.concatenate([cand - offset for offset in pattern]), axis=0)
        cell_l = anchors[:, [0]] + pattern[:, 0]
        cell_b = anchors[:, [1]] + pattern[:, 1]
        inside = (cell_l >= 0) & (cell_l < ny) & (cell_b >= 0) & (cell_b < nx_)
        members = np.where(inside, index[cell_l.clip(0, ny - 1), cell_b.clip(0, nx_ - 1)], -1)
        members = members[(members >= 0).sum(axis=1) >= 2]
        rows.append(members)
    width = max(r.shape[1] for r in rows)
    rows = np.vstack([np.pad(r, ((0, 0), (0, width - r.shape[1])), constant_values=-1) for r in rows])
    rows = np.unique(np.sort(rows, axis=1), axis=0)
    r_idx, k_idx = np.nonzero(rows >= 0)
    return sp.csr_matrix((np.ones(len(r_idx)), (r_idx, rows[r_idx, k_idx])), shape=(len(rows), n))


def siting_model(cost: np.ndarray, energy: np.ndarray, *, cell_m: float, min_distance_m: float,
                 blocked: np.ndarray | None = None):
    """Candidates and constraint matrix for the 2-D ``cost`` (EUR/MWh) and ``energy`` (GWh/a) grids.

    Candidates are cells with finite cost and positive finite energy that are not ``blocked`` (e.g. closer than the
    minimum distance to an existing turbine). Returns ``(cells, weights, energy_i, packing)``:
    the (row, col) grid positions, the objective coefficients e_i * c_i in kEUR/a, the energy per candidate in GWh/a
    and the clique matrix.
    """
    ok = np.isfinite(cost) & np.isfinite(energy) & (energy > 0)
    if blocked is not None:
        ok &= ~blocked
    index = np.full(cost.shape, -1, dtype=np.int64)
    index[ok] = np.arange(int(ok.sum()))
    cells = np.argwhere(ok)
    e = energy[ok].astype(float)
    packing = packing_matrix(index, clique_patterns(forbidden_offsets(min_distance_m, cell_m)))
    return cells, e * cost[ok].astype(float), e, packing


def solve_siting(weights, energy_i, packing, *, target_gwh: float, mip_gap: float, time_limit_s: float | None,
                 threads: int = 4):
    """Minimise ``weights @ x`` s.t. ``energy_i @ x >= target_gwh``, ``packing @ x <= 1``, x binary. Uses Gurobi when
    gurobipy is installed (``threads`` applies to Gurobi only), otherwise HiGHS through scipy.

    Returns (x, info). ``x`` is None if no integer solution was found; ``info["infeasible"]`` then tells whether the
    problem is proven infeasible (otherwise the solver stopped, e.g. at the time limit)."""
    n = len(weights)
    try:
        import gurobipy as gp
        from gurobipy import GRB
    except ImportError:
        gp = None
    if gp is not None:
        # Some Compute Server configurations run one thread unless ThreadLimit and Threads are both set to the same
        # number before the environment starts. env.start() still reads gurobi.lic (including compute-server settings).
        with gp.Env(empty=True) as env:
            env.setParam("ThreadLimit", threads)
            env.setParam("Threads", threads)
            env.start()
            with gp.Model("scow_stage4", env=env) as model:
                model.Params.MIPGap = mip_gap
                if time_limit_s is not None:
                    model.Params.TimeLimit = time_limit_s
                x = model.addMVar(n, vtype=GRB.BINARY, obj=weights)
                model.addConstr(energy_i @ x >= target_gwh, name="energy")
                model.addConstr(packing @ x <= 1, name="spacing")
                model.optimize()
                info = dict(solver="gurobi", status=int(model.Status), infeasible=model.Status == GRB.INFEASIBLE)
                return (x.X.copy() if model.SolCount > 0 else None), info
    from scipy.optimize import Bounds, LinearConstraint, milp

    constraints = [LinearConstraint(sp.csr_matrix(energy_i), target_gwh, np.inf), LinearConstraint(packing, -np.inf, 1)]
    options = dict(mip_rel_gap=mip_gap, disp=False)
    if time_limit_s is not None:
        options["time_limit"] = time_limit_s
    res = milp(weights, constraints=constraints, integrality=np.ones(n), bounds=Bounds(0, 1), options=options)
    return res.x, dict(solver="highs", status=int(res.status), infeasible=res.status == 2)


def relative_gap(objective: float, bound: float) -> float | None:
    """(objective - bound) / |bound|; 0 if both are equal, None if undefined (bound 0, objective above it)."""
    if objective <= bound:
        return 0.0
    return None if bound == 0 else (objective - bound) / abs(bound)


def energy_price(weights, energy_i, packing, *, target_gwh: float) -> tuple[float, float]:
    """Solve the linear relaxation with HiGHS; return (objective in kEUR/a, shadow price of the energy target in
    EUR/MWh). The shadow price is the marginal cost of one more MWh."""
    from scipy.optimize import linprog

    a_ub = sp.vstack([-sp.csr_matrix(energy_i), packing]).tocsr()
    b_ub = np.r_[-target_gwh, np.ones(packing.shape[0])]
    res = linprog(weights, A_ub=a_ub, b_ub=b_ub, bounds=(0, 1), method="highs")
    if res.status != 0:
        raise RuntimeError(f"Linear relaxation failed: {res.message}")
    return float(res.fun), float(-res.ineqlin.marginals[0])


def prune(weights, energy_i, packing, keep):
    """Restrict the problem to the candidates in the boolean mask ``keep``; rows with fewer than two kept
    candidates are dropped."""
    sub = packing[:, keep]
    sub = sub[np.asarray(sub.sum(axis=1)).ravel() >= 2]
    return weights[keep], energy_i[keep], sub.tocsr()


def greedy_siting(weights, energy_i, packing, *, target_gwh: float) -> np.ndarray:
    """Feasible fallback: take cells by increasing unit cost, skip cells too close to a taken one, stop at the
    target. Returns a 0/1 vector."""
    by_cell, by_row = packing.tocsc(), packing.tocsr()
    blocked = np.zeros(len(weights), bool)
    x = np.zeros(len(weights))
    total = 0.0
    for i in np.argsort(weights / energy_i, kind="stable"):
        if blocked[i]:
            continue
        x[i], total = 1.0, total + energy_i[i]
        for r in by_cell.indices[by_cell.indptr[i]:by_cell.indptr[i + 1]]:
            blocked[by_row.indices[by_row.indptr[r]:by_row.indptr[r + 1]]] = True
        if total >= target_gwh:
            return x
    raise ValueError("The greedy heuristic did not reach the target")


PRUNE_MARGIN_EUR_PER_MWH = 5.0


def site_turbines(cost: np.ndarray, energy: np.ndarray, *, cell_m: float, min_distance_m: float, target_gwh: float,
                  blocked: np.ndarray | None = None, mip_gap: float = 1e-3, time_limit_s: float | None = 180,
                  threads: int = 4):
    """Turbine cells that produce ``target_gwh`` per year under the minimum distance at the lowest cost found, with
    the distance to the lowest possible cost reported.

    1. The linear relaxation over ALL candidates gives the lower bound L (no integer solution can be cheaper) and the
       energy price p (EUR/MWh).
    2. The integer problem is solved over the cells with unit cost <= p + margin (``time_limit_s`` per pass). The best
       solution U over all passes is kept; U - L bounds its distance to the optimum over all candidates.
    3. If the restricted problem is infeasible, or (U - L) / L exceeds ``mip_gap``, the margin is doubled and step 2
       repeated, until all candidates are in. Dropped cells may be needed, e.g. because whole turbines overshoot the
       target. If a pass ends without a solution at the time limit, widening stops.
    4. If no pass found a solution, the greedy solution (cheapest first, skipping conflicts) is used.
    Even the exact integer optimum may lie more than ``mip_gap`` above L; the gap is reported, not guaranteed.

    Returns (locations, info): ``locations`` holds grid row ``l`` and column ``b`` of each turbine; ``info`` the
    objective U and bound L (kEUR/a), the relative gap (None if undefined), the energy price, the solver and its
    status, the achieved energy and the number of kept candidates.
    """
    cells, weights, energy_i, packing = siting_model(cost, energy, cell_m=cell_m, min_distance_m=min_distance_m,
                                                     blocked=blocked)
    if energy_i.sum() < target_gwh:
        raise ValueError(f"Target {target_gwh} GWh exceeds the energy of all candidates ({energy_i.sum():.0f} GWh)")
    lp_bound, price = energy_price(weights, energy_i, packing, target_gwh=target_gwh)
    margin = PRUNE_MARGIN_EUR_PER_MWH
    best = None  # (objective, chosen candidates, solver info, kept candidates)
    while True:
        keep = weights <= (price + margin) * energy_i
        x, info = solve_siting(*prune(weights, energy_i, packing, keep), target_gwh=target_gwh, mip_gap=mip_gap,
                               time_limit_s=time_limit_s, threads=threads)
        if x is not None:
            chosen = np.flatnonzero(keep)[x > 0.5]
            if best is None or weights[chosen].sum() < best[0]:
                best = (float(weights[chosen].sum()), chosen, info, int(keep.sum()))
        elif not info["infeasible"]:
            logging.warning("Stage 4: the solver stopped without a solution (%s status %s)", info["solver"], info["status"])
            break
        gap = None if best is None else relative_gap(best[0], lp_bound)
        if (gap is not None and gap <= mip_gap) or keep.all():
            break
        margin *= 2
        logging.info("Stage 4: gap to the lower bound %s; widening the margin to %.0f EUR/MWh",
                     "undefined" if gap is None else f"{100 * gap:.3f} %", margin)
    if best is None:
        if keep.all() and info["infeasible"]:
            raise ValueError("The target cannot be reached under the minimum distance")
        logging.warning("Stage 4: using the greedy solution")
        try:
            chosen = np.flatnonzero(greedy_siting(weights, energy_i, packing, target_gwh=target_gwh) > 0.5)
        except ValueError as err:
            raise RuntimeError("No solution: the solver stopped without one and the greedy heuristic did not reach "
                               "the target (which does not prove that the target is unreachable)") from err
        best = (float(weights[chosen].sum()), chosen, dict(solver="greedy", status=-1), len(keep))
    objective, chosen, info, kept = best
    gap = relative_gap(objective, lp_bound)
    locations = pd.DataFrame({"l": cells[chosen, 0], "b": cells[chosen, 1]}).sort_values(["l", "b"], ignore_index=True)
    logging.info(
        "Stage 4: %s turbines, %.1f GWh/a, objective %.0f kEUR/a, lower bound %.0f (gap %s), "
        "energy price %.2f EUR/MWh, %s of %s candidates kept, %s status %s",
        len(chosen), energy_i[chosen].sum(), objective, lp_bound, "undefined" if gap is None else f"{100 * gap:.3f} %",
        price, kept, len(keep), info["solver"], info["status"],
    )
    return locations, dict(solver=info["solver"], status=info["status"], objective=objective, lp_bound=lp_bound,
                           gap=gap, energy_price=price, energy_gwh=float(energy_i[chosen].sum()), kept=kept,
                           candidates=len(keep))
