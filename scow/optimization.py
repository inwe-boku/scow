"""Stage-4 siting: one statewide packing problem with an energy target.

Model (one binary x_i per candidate cell i, at most one turbine per cell):

    minimise   sum_i e_i * c_i * x_i                  (e_i annual energy in GWh, c_i cost in EUR/MWh -> kEUR)
    subject to sum_i e_i * x_i >= E                   (annual energy target E in GWh)
               sum_{i in Q} x_i <= 1  for every Q     (minimum distance, see below)

Minimum distance: two turbines may not stand closer than ``min_distance_m`` (cell centre to cell centre). Instead of
one constraint per conflicting pair, the rule is written with cliques: cell patterns in which every pair is too
close, placed at every grid position. This is exact (every conflicting pair lies in some placed pattern) and gives a
much tighter linear relaxation than pairwise constraints.

Solution: a quick start solution, then one integer problem over all candidates that could still beat it (see
``site_turbines``); the reported gap is proven for the full problem.
"""

from __future__ import annotations

import itertools
import logging
import time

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
                 threads: int = 4, start: np.ndarray | None = None):
    """Minimise ``weights @ x`` s.t. ``energy_i @ x >= target_gwh``, ``packing @ x <= 1``, x binary. Uses Gurobi when
    gurobipy is installed (``threads`` and the 0/1 MIP ``start`` apply to Gurobi only), otherwise HiGHS through scipy.

    Returns (x, info). ``x`` is None if no integer solution was found; ``info["infeasible"]`` then tells whether the
    problem is proven infeasible (otherwise the solver stopped, e.g. at the time limit). ``info["bound"]`` is the
    solver's lower bound on the optimum of this problem (None if unavailable), ``info["runtime_s"]`` its run time.
    ``time_limit_s`` counts from the call, model construction included."""
    n = len(weights)
    started = time.monotonic()

    def left() -> float | None:
        return None if time_limit_s is None else max(0.0, time_limit_s - (time.monotonic() - started))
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
                x = model.addMVar(n, vtype=GRB.BINARY, obj=weights)
                model.addConstr(energy_i @ x >= target_gwh, name="energy")
                model.addConstr(packing @ x <= 1, name="spacing")
                if start is not None:
                    x.Start = start
                if time_limit_s is not None:
                    model.Params.TimeLimit = left()
                model.optimize()
                try:
                    bound = float(model.ObjBound)
                except (gp.GurobiError, AttributeError):
                    bound = None
                info = dict(solver="gurobi", status=int(model.Status), infeasible=model.Status == GRB.INFEASIBLE,
                            bound=_finite(bound), runtime_s=time.monotonic() - started)
                return (x.X.copy() if model.SolCount > 0 else None), info
    from scipy.optimize import Bounds, LinearConstraint, milp

    constraints = [LinearConstraint(sp.csr_matrix(energy_i), target_gwh, np.inf), LinearConstraint(packing, -np.inf, 1)]
    options = dict(mip_rel_gap=mip_gap, disp=False)
    if time_limit_s is not None:
        options["time_limit"] = left()
    res = milp(weights, constraints=constraints, integrality=np.ones(n), bounds=Bounds(0, 1), options=options)
    return res.x, dict(solver="highs", status=int(res.status), infeasible=res.status == 2,
                       bound=_finite(getattr(res, "mip_dual_bound", None)), runtime_s=time.monotonic() - started)


def _finite(value) -> float | None:
    """``value`` as float, or None if missing or not finite (solvers report +-1e100 or inf for "no bound")."""
    if value is None:
        return None
    value = float(value)
    return value if np.isfinite(value) and abs(value) < 1e90 else None


def relative_gap(objective: float, bound: float) -> float | None:
    """(objective - bound) / |objective| (Gurobi's definition); 0 if the objective is at or below the bound, None if
    undefined (objective 0, bound below it)."""
    if objective <= bound:
        return 0.0
    return None if objective == 0 else (objective - bound) / abs(objective)


def lp_relaxation(weights, energy_i, packing, *, target_gwh: float,
                  time_limit_s: float | None = None) -> tuple[float, float, np.ndarray]:
    """Solve the linear relaxation with HiGHS. Returns its objective L (kEUR/a, a lower bound on every integer
    solution), the shadow price of the energy target (EUR/MWh, the marginal cost of one more MWh) and the reduced
    cost d_i >= 0 of every candidate (kEUR/a): by LP duality every solution with x_i = 1 costs at least L + d_i.
    ``time_limit_s`` counts from the call, building the matrices included."""
    from scipy.optimize import linprog

    started = time.monotonic()
    a_ub = sp.vstack([-sp.csr_matrix(energy_i), packing]).tocsr()
    b_ub = np.r_[-target_gwh, np.ones(packing.shape[0])]
    options = {} if time_limit_s is None else dict(time_limit=max(0.0, time_limit_s - (time.monotonic() - started)))
    res = linprog(weights, A_ub=a_ub, b_ub=b_ub, bounds=(0, 1), method="highs", options=options)
    if res.status != 0:
        raise RuntimeError(f"Linear relaxation failed: {res.message}")
    return float(res.fun), float(-res.ineqlin.marginals[0]), np.maximum(np.asarray(res.lower.marginals, float), 0.0)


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
RESTRICTED_TIME_S = 60.0
# The problem is defined with the exact target; bounds and gap refer to it. A solver solution is accepted if it falls
# short by at most this much (1 kWh/a), which only absorbs the solvers' round-off (feasibility tolerance about 1e-6);
# it does not relax the problem. The stage-4 metadata validator uses the same tolerance. The certificate (bound and
# gap) therefore holds up to this numerical tolerance: a solution short of the target by less than 1 kWh/a may cost
# slightly less than the exact optimum.
TARGET_TOLERANCE_GWH = 1e-6


def site_turbines(cost: np.ndarray, energy: np.ndarray, *, cell_m: float, min_distance_m: float, target_gwh: float,
                  blocked: np.ndarray | None = None, mip_gap: float = 1e-3, time_limit_s: float | None = 6 * 3600,
                  threads: int = 4):
    """Turbine cells that produce ``target_gwh`` per year under the minimum distance at the lowest cost found, with
    a proven bound on the distance to the lowest possible cost.

    1. The linear relaxation over ALL candidates gives the lower bound L, the energy price p and reduced costs d_i.
    2. Start solution U: the integer problem over the cells with unit cost <= p + 5 EUR/MWh (at most
       ``RESTRICTED_TIME_S``); if it has none, the greedy solution. If (U - L) / U <= ``mip_gap``, done.
    3. Otherwise ONE integer problem over all candidates except those that provably cannot be in a solution cheaper
       than U (L + d_i > U), started from U. Its bound is valid for the full problem, because every solution at most
       as expensive as U uses only kept cells.
    ``time_limit_s`` covers all steps together. The reported gap is (U - B) / U with B = max(L, solver bound of
    step 3).

    Returns (locations, info): ``locations`` holds grid row ``l`` and column ``b`` of each turbine; ``info`` the
    objective U, the bounds L (``lp_bound``), of step 3 (``mip_bound``, None if not run or unavailable) and B
    (``bound``), the gap (None if undefined), the energy price, the solver and status of the last integer solve (or
    "greedy"), the achieved energy, the candidates kept in step 3 and the run time. Every solver solution is checked
    against target and minimum distance before it is used.
    """
    started = time.monotonic()

    def remaining() -> float | None:
        return None if time_limit_s is None else max(0.0, time_limit_s - (time.monotonic() - started))

    cells, weights, energy_i, packing = siting_model(cost, energy, cell_m=cell_m, min_distance_m=min_distance_m,
                                                     blocked=blocked)
    if energy_i.sum() < target_gwh:
        raise ValueError(f"Target {target_gwh} GWh exceeds the energy of all candidates ({energy_i.sum():.0f} GWh)")
    n = len(weights)

    def feasible(chosen: np.ndarray) -> bool:
        x = np.zeros(n)
        x[chosen] = 1.0
        ok = energy_i[chosen].sum() >= target_gwh - TARGET_TOLERANCE_GWH and (packing @ x).max(initial=0) <= 1
        if not ok:
            logging.warning("Stage 4: the solver's solution misses the target or the minimum distance; not used")
        return ok

    lp_bound, price, reduced = lp_relaxation(weights, energy_i, packing, target_gwh=target_gwh,
                                             time_limit_s=remaining())
    logging.info("Stage 4: %s candidates, %s spacing rows; LP bound %.0f kEUR/a, energy price %.2f EUR/MWh (%.0f s)",
                 n, packing.shape[0], lp_bound, price, time.monotonic() - started)

    chosen, info = None, None
    keep = weights <= (price + PRUNE_MARGIN_EUR_PER_MWH) * energy_i
    restricted = prune(weights, energy_i, packing, keep)
    budget = RESTRICTED_TIME_S if remaining() is None else min(RESTRICTED_TIME_S, remaining())
    if keep.any() and budget > 0:
        x, info = solve_siting(*restricted, target_gwh=target_gwh, mip_gap=mip_gap,
                               time_limit_s=budget, threads=threads)
        if x is not None and feasible(np.flatnonzero(keep)[x > 0.5]):
            chosen = np.flatnonzero(keep)[x > 0.5]
        logging.info("Stage 4: start problem with %s cells: %s status %s, %s", int(keep.sum()), info["solver"],
                     info["status"], "no solution" if chosen is None else f"{weights[chosen].sum():.0f} kEUR/a")
    if chosen is None:
        try:
            chosen = np.flatnonzero(greedy_siting(weights, energy_i, packing, target_gwh=target_gwh) > 0.5)
            info = dict(solver="greedy", status=-1)
            logging.info("Stage 4: greedy start solution %.0f kEUR/a", weights[chosen].sum())
        except ValueError:
            logging.warning("Stage 4: no start solution")

    mip_bound, kept = None, n
    upper = np.inf if chosen is None else float(weights[chosen].sum())
    gap = None if chosen is None else relative_gap(upper, lp_bound)
    if gap is not None and gap <= mip_gap:
        logging.info("Stage 4: the start solution is within %.3f %% of the LP bound; no further solve", 100 * gap)
    elif remaining() == 0:
        if chosen is None:
            raise RuntimeError("No solution: the time limit was reached before the full problem")
        logging.warning("Stage 4: time limit reached before the full problem")
    else:
        keep = np.ones(n, bool)
        start = None
        if chosen is not None:
            keep = lp_bound + reduced <= upper + 1e-6 * max(1.0, abs(upper))
            keep[chosen] = True
            start = np.isin(np.flatnonzero(keep), chosen).astype(float)
        kept = int(keep.sum())
        logging.info("Stage 4: full problem over %s of %s candidates (the others cannot beat the start solution), "
                     "time limit %s", kept, n, "none" if remaining() is None else f"{remaining():.0f} s")
        x, full = solve_siting(*prune(weights, energy_i, packing, keep), target_gwh=target_gwh, mip_gap=mip_gap,
                               time_limit_s=remaining(), threads=threads, start=start)
        mip_bound = full["bound"]
        logging.info("Stage 4: full problem: %s status %s, bound %s, %.0f s", full["solver"], full["status"],
                     "none" if mip_bound is None else f"{mip_bound:.0f} kEUR/a", full["runtime_s"])
        if x is not None:
            found = np.flatnonzero(keep)[x > 0.5]
            if feasible(found) and weights[found].sum() < upper:
                chosen, upper = found, float(weights[found].sum())
        if full["infeasible"] and chosen is not None:
            logging.warning("Stage 4: the solver reports the full problem infeasible although the start solution is "
                            "feasible (numerical trouble); keeping the start solution")
        if chosen is None:
            if full["infeasible"]:
                raise ValueError("The target cannot be reached under the minimum distance")
            raise RuntimeError("No solution: the solver stopped without one and the greedy heuristic did not reach "
                               "the target (which does not prove that the target is unreachable)")
        info = full

    bound = lp_bound if mip_bound is None else max(lp_bound, mip_bound)
    gap = relative_gap(upper, bound)
    runtime = time.monotonic() - started
    locations = pd.DataFrame({"l": cells[chosen, 0], "b": cells[chosen, 1]}).sort_values(["l", "b"], ignore_index=True)
    logging.info(
        "Stage 4: %s turbines, %.1f GWh/a, objective %.0f kEUR/a, bound %.0f (LP %.0f), gap %s, energy price %.2f "
        "EUR/MWh, %s status %s, %.0f s",
        len(chosen), energy_i[chosen].sum(), upper, bound, lp_bound, "undefined" if gap is None else f"{100 * gap:.3f} %",
        price, info["solver"], info["status"], runtime,
    )
    return locations, dict(solver=info["solver"], status=info["status"], objective=upper, lp_bound=lp_bound,
                           mip_bound=mip_bound, bound=bound, gap=gap, energy_price=price,
                           energy_gwh=float(energy_i[chosen].sum()), kept=kept, candidates=n, runtime_s=runtime)
