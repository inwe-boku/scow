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


def test_pruning_keeps_a_dropped_cell_that_beats_the_incumbent():
    # Two conflicting cells, target 10 GWh: LP price 30 EUR/MWh drops B (36 EUR/MWh) at margin 5, but B alone
    # (360 kEUR) is cheaper than A (390 kEUR). The gap to the lower bound (390 vs 300) must widen the margin.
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


def test_infeasible_restricted_problem_widens_instead_of_failing():
    # The cheap cells (30 EUR/MWh) cannot reach 24 GWh without conflicts and block the centre; only the centre cell
    # (36 EUR/MWh, outside the first margin) reaches the target.
    from scow.optimization import site_turbines

    cheap = {rc: (10.0, 30.0) for rc in [(0, 1), (0, 2), (2, 0), (2, 3), (3, 1)]}
    cost, energy = _grid(cheap | {(2, 2): (24.0, 36.0)}, (4, 4))
    locations, info = site_turbines(cost, energy, cell_m=CELL_M, min_distance_m=450, target_gwh=24, time_limit_s=None)
    assert np.isclose(info["objective"], 864.0)
    assert locations[["l", "b"]].values.tolist() == [[2, 2]]


def test_a_later_pass_without_solution_keeps_the_earlier_one(monkeypatch):
    # First pass (A only) finds A, 30 % above the bound; the wider second pass is made to stop without a solution.
    from scow import optimization

    real, calls = optimization.solve_siting, []

    def first_pass_only(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            return real(*args, **kwargs)
        return None, dict(solver="test", status=1, infeasible=False)

    monkeypatch.setattr(optimization, "solve_siting", first_pass_only)
    locations, info = optimization.site_turbines(np.array([[30.0, 36.0]]), np.array([[13.0, 10.0]]), cell_m=CELL_M,
                                                 min_distance_m=450, target_gwh=10, time_limit_s=None)
    assert len(calls) == 2
    assert locations[["l", "b"]].values.tolist() == [[0, 0]]
    assert np.isclose(info["objective"], 390.0)


def test_zero_cost_gives_zero_gap():
    from scow.optimization import relative_gap, site_turbines

    _, info = site_turbines(np.array([[0.0, 40.0]]), np.array([[12.0, 12.0]]), cell_m=CELL_M, min_distance_m=450,
                            target_gwh=10, time_limit_s=None)
    assert info["gap"] == 0.0
    assert relative_gap(5.0, 0.0) is None
