import itertools

import numpy as np

from scow.optimization import clique_patterns, forbidden_offsets, packing_matrix, siting_model, solve_siting

CELL_M = 199.3402076010825  # grid of the 2024 study


def test_450_m_equals_the_former_three_pixel_stencil():
    former = {
        (sl * a, sb * b)
        for a in range(3)
        for b in range(3)
        if (a, b) not in ((0, 0), (2, 2))
        for sl in (1, -1)
        for sb in (1, -1)
    }
    assert set(forbidden_offsets(450, CELL_M)) == former


def test_clique_rows_forbid_exactly_the_conflicting_pairs():
    rng = np.random.default_rng(0)
    mask = rng.random((20, 24)) < 0.6
    index = np.full(mask.shape, -1)
    index[mask] = np.arange(mask.sum())
    cells = np.argwhere(mask)
    for distance in (450, 600):
        forbidden = set(forbidden_offsets(distance, CELL_M))
        a = packing_matrix(index, clique_patterns(list(forbidden))).tocsc()
        together = (a.T @ a).tocoo()
        shared = {(i, j) for i, j in zip(together.row, together.col) if i < j}
        conflicts = {
            (i, j)
            for i, j in itertools.combinations(range(len(cells)), 2)
            if tuple(cells[j] - cells[i]) in forbidden
        }
        assert shared == conflicts


def test_solver_matches_brute_force_on_a_small_grid():
    rng = np.random.default_rng(1)
    cost = rng.uniform(30, 60, (4, 5))
    energy = rng.uniform(5, 20, (4, 5))
    cost[1, 2] = np.nan
    cells, weights, energy_i, packing = siting_model(cost, energy, cell_m=CELL_M, min_distance_m=450)
    target = 30.0
    x, info = solve_siting(weights, energy_i, packing, target_gwh=target, mip_gap=0, time_limit_s=None)
    forbidden = set(forbidden_offsets(450, CELL_M))
    best = np.inf
    for k in range(1, len(cells) + 1):
        for subset in itertools.combinations(range(len(cells)), k):
            if any(tuple(cells[j] - cells[i]) in forbidden for i, j in itertools.combinations(subset, 2)):
                continue
            if energy_i[list(subset)].sum() >= target:
                best = min(best, weights[list(subset)].sum())
    assert np.isclose(weights @ x, best)
    assert energy_i[x > 0.5].sum() >= target


def test_full_problem_finds_a_cell_dropped_from_the_start_problem():
    # Two conflicting cells, target 10 GWh: LP price 30 EUR/MWh drops B (36 EUR/MWh) from the start problem, but B
    # alone (360 kEUR) is cheaper than A (390 kEUR). The gap to the LP bound (390 vs 300) must trigger the full problem.
    from scow import optimization

    cost = np.array([[30.0, 36.0]])
    energy = np.array([[13.0, 10.0]])
    locations, info = optimization.site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=10,
                                                 mip_gap=1e-3, time_limit_s=None)
    assert locations[["l", "b"]].values.tolist() == [[0, 1]]
    assert np.isclose(info["objective"], 360.0)


def test_greedy_solution_respects_distance_and_target():
    from scow.optimization import greedy_siting

    rng = np.random.default_rng(2)
    cost = rng.uniform(30, 60, (15, 15))
    energy = rng.uniform(5, 20, (15, 15))
    cells, weights, energy_i, packing = siting_model(cost, energy, cell_m=CELL_M, min_distance_m=600)
    x = greedy_siting(weights, energy_i, packing, target_gwh=100)
    assert energy_i @ x >= 100
    assert (packing @ x).max() <= 1


def test_blocked_cells_are_never_chosen():
    from scow.optimization import site_turbines

    cost = np.array([[30.0, 50.0, 50.0, 50.0, 31.0]])
    energy = np.full((1, 5), 10.0)
    blocked = np.array([[True, False, False, False, False]])
    locations, _ = site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=20, blocked=blocked,
                                 time_limit_s=None)
    assert [0, 0] not in locations[["l", "b"]].values.tolist()


def _grid(cells, shape):
    cost, energy = np.full(shape, np.nan), np.full(shape, np.nan)
    for (r, c), (e, k) in cells.items():
        energy[r, c], cost[r, c] = e, k
    return cost, energy


def test_infeasible_start_problem_falls_back_to_the_full_problem():
    # The cheap cells (30 EUR/MWh) cannot reach 24 GWh without conflicts and block the centre; only the centre cell
    # (36 EUR/MWh, outside the first margin) reaches the target.
    from scow.optimization import site_turbines

    cheap = {rc: (10.0, 30.0) for rc in [(0, 1), (0, 2), (2, 0), (2, 3), (3, 1)]}
    cost, energy = _grid(cheap | {(2, 2): (24.0, 36.0)}, (4, 4))
    locations, info = site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=24, time_limit_s=None)
    assert np.isclose(info["objective"], 864.0)
    assert locations[["l", "b"]].values.tolist() == [[2, 2]]


def _full_problem_stops(monkeypatch, bound):
    """Let the start problem solve normally and the full problem stop without a solution, reporting ``bound``.
    Returns the list of keyword arguments of all solver calls."""
    from scow import optimization

    real, calls = optimization.solve_siting, []

    def fake(*args, **kwargs):
        calls.append(kwargs)
        if len(calls) == 1:
            return real(*args, **kwargs)
        return None, dict(solver="test", status=9, infeasible=False, bound=bound, runtime_s=0.0)

    monkeypatch.setattr(optimization, "solve_siting", fake)
    return calls


def test_full_problem_without_solution_keeps_the_start_solution(monkeypatch):
    # Start problem (A only) finds A, 23 % above the LP bound; the full problem stops without a solution.
    from scow import optimization

    calls = _full_problem_stops(monkeypatch, bound=None)
    locations, info = optimization.site_turbines(np.array([[30.0, 36.0]]), np.array([[13.0, 10.0]]), cell_m=CELL_M,
                                                 min_distance_m=450, target_gwh=10, time_limit_s=None)
    assert len(calls) == 2
    assert calls[1]["start"].tolist() == [1.0, 0.0]  # the start solution, in the order of the kept candidates
    assert locations[["l", "b"]].values.tolist() == [[0, 0]]
    assert np.isclose(info["objective"], 390.0)
    assert info["mip_bound"] is None and info["bound"] == info["lp_bound"]


def test_the_full_problem_bound_is_used_only_when_stronger_than_the_lp_bound(monkeypatch):
    from scow import optimization

    for mip_bound, expected in ((350.0, 350.0), (100.0, None)):
        _full_problem_stops(monkeypatch, bound=mip_bound)
        _, info = optimization.site_turbines(np.array([[30.0, 36.0]]), np.array([[13.0, 10.0]]), cell_m=CELL_M,
                                             min_distance_m=450, target_gwh=10, time_limit_s=None)
        expected = info["lp_bound"] if expected is None else expected
        assert info["mip_bound"] == mip_bound
        assert np.isclose(info["bound"], expected)
        assert np.isclose(info["gap"], (390.0 - expected) / 390.0)


def test_a_start_solution_within_the_gap_of_the_lp_bound_ends_the_solve(monkeypatch):
    from scow import optimization

    real, calls = optimization.solve_siting, []
    monkeypatch.setattr(optimization, "solve_siting", lambda *a, **k: calls.append(k) or real(*a, **k))
    _, info = optimization.site_turbines(np.array([[30.0, 50.0]]), np.array([[10.0, 10.0]]), cell_m=CELL_M,
                                         min_distance_m=450, target_gwh=10, time_limit_s=None)
    assert len(calls) == 1
    assert info["gap"] == 0.0 and info["mip_bound"] is None


def test_dropping_cells_by_reduced_cost_keeps_the_optimum():
    # Random grids with mip_gap 0: the full problem over the cells that could beat the start solution must reach the
    # brute-force optimum over all cells.
    from scow.optimization import site_turbines

    forbidden = set(forbidden_offsets(450, CELL_M))
    for seed in range(6):
        rng = np.random.default_rng(10 + seed)
        cost = rng.uniform(30, 60, (3, 5))
        energy = rng.uniform(5, 20, (3, 5))
        target = 25.0
        cells, weights, energy_i, _ = siting_model(cost, energy, cell_m=CELL_M, min_distance_m=450)
        best = np.inf
        for k in range(1, len(cells) + 1):
            for subset in itertools.combinations(range(len(cells)), k):
                if energy_i[list(subset)].sum() < target or any(
                        tuple(cells[j] - cells[i]) in forbidden for i, j in itertools.combinations(subset, 2)):
                    continue
                best = min(best, weights[list(subset)].sum())
        assert np.isfinite(best)
        _, info = site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=target, mip_gap=0,
                                time_limit_s=None)
        assert np.isclose(info["objective"], best)


def test_gap_is_relative_to_the_objective():
    from scow.optimization import relative_gap, site_turbines

    _, info = site_turbines(np.array([[0.0, 40.0]]), np.array([[12.0, 12.0]]), cell_m=CELL_M, min_distance_m=450,
                            target_gwh=10, time_limit_s=None)
    assert info["gap"] == 0.0
    assert relative_gap(5.0, 4.0) == 0.2
    assert relative_gap(0.0, -1.0) is None


def test_a_solver_solution_that_breaks_a_rule_is_not_used(monkeypatch):
    # The start problem is made to return a solution with both conflicting cells; it must be rejected, and the
    # greedy start (A, 390 kEUR) and the full problem (B, 360 kEUR) take over.
    from scow import optimization

    real, calls, calls_start = optimization.solve_siting, [], []

    def broken_start(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            calls_start.append(kwargs["start"])
        if len(calls) == 1:
            return np.ones(len(args[0])), dict(solver="test", status=2, infeasible=False, bound=None, runtime_s=0.0)
        return real(*args, **kwargs)

    monkeypatch.setattr(optimization, "solve_siting", broken_start)
    cost, energy = np.array([[30.0, 36.0]]), np.array([[13.0, 10.0]])
    monkeypatch.setattr(optimization, "PRUNE_MARGIN_EUR_PER_MWH", 100.0)  # both cells in the start problem
    locations, info = optimization.site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=10,
                                                 time_limit_s=None)
    assert len(calls) == 2
    assert calls_start[0].tolist() == [1.0, 0.0]  # the greedy start, not the broken one
    assert locations[["l", "b"]].values.tolist() == [[0, 1]]
    assert np.isclose(info["objective"], 360.0)


def test_a_broken_full_solution_does_not_replace_a_valid_start(monkeypatch):
    from scow import optimization

    real, calls = optimization.solve_siting, []

    def broken_full(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            return real(*args, **kwargs)
        # No turbine at all: cheaper than the start solution, but misses the target.
        return np.zeros(len(args[0])), dict(solver="test", status=2, infeasible=False, bound=None, runtime_s=0.0)

    monkeypatch.setattr(optimization, "solve_siting", broken_full)
    locations, info = optimization.site_turbines(np.array([[30.0, 36.0]]), np.array([[13.0, 10.0]]), cell_m=CELL_M,
                                                 min_distance_m=450, target_gwh=10, time_limit_s=None)
    assert len(calls) == 2
    assert locations[["l", "b"]].values.tolist() == [[0, 0]]
    assert np.isclose(info["objective"], 390.0)


def test_metadata_with_contradictory_bounds_are_rejected():
    import pytest

    from scow.artifact_validators import _validate_stage4_certificate

    good = dict(objective_keur=300.0, lp_bound_keur=290.0, mip_bound_keur=297.0, bound_keur=297.0,
                gap_relative=0.01, solver_runtime_s=5.0)
    _validate_stage4_certificate(good)
    for change in (dict(lp_bound_keur=350.0, bound_keur=350.0, gap_relative=0.0),  # bound above the objective
                   dict(bound_keur=290.0, gap_relative=10 / 300),  # bound is not max(LP, MIP)
                   dict(gap_relative=0.0),  # gap does not match
                   dict(mip_bound_keur=float("nan")),
                   dict(solver_runtime_s=-1.0)):
        with pytest.raises(ValueError):
            _validate_stage4_certificate(good | change)
