import hashlib
import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

import scow.allocation as allocation
from social_cost_inference.optimization import OptimizationRequest


def _inputs(tmp_path, monkeypatch):
    monkeypatch.setattr("scow.paths.results_dir", lambda: tmp_path)
    coords = {"y": np.arange(6) * -200.0, "x": np.arange(6) * 200.0}
    grid = lambda v: xr.DataArray(np.full((6, 6), v, float), dims=("y", "x"), coords=coords)
    energy, power, existing = grid(10.0), grid(4.0), grid(5.0)
    lcoe = grid(60.0)
    lcoe[0, 0] = 10.0  # by far the cheapest cell
    social_cost = xr.Dataset({"min_lcoe": lcoe, "Local Social Cost": grid(0.0)})
    request = OptimizationRequest(scenario="t", artifact_key="t_key", objective="soco", min_distance_m=450.0,
                                  generation_target_twh=0.01)
    return dict(request=request, power=power, energy=energy, existing_km=existing, social_cost=social_cost)


def test_excluded_cells_are_never_chosen_and_are_recorded(tmp_path, monkeypatch):
    kwargs = _inputs(tmp_path, monkeypatch)
    free = allocation.optimize_allocation(**kwargs)
    assert (0, 0) in {tuple(r) for r in pd.read_csv(free.locations_path)[["l", "b"]].to_numpy()}
    assert json.loads(free.metadata_path.read_text())["exclusion"] is None
    excluded = np.zeros((6, 6), bool)
    excluded[0, 0] = True
    art = allocation.optimize_allocation(**kwargs, excluded=excluded, exclusion="test mask")
    chosen = pd.read_csv(art.locations_path)
    assert not excluded[chosen["l"], chosen["b"]].any()
    meta = json.loads(art.metadata_path.read_text())
    assert meta["exclusion"] == "test mask" and meta["cells_excluded"] == 1 and len(meta["excluded_sha256"]) == 64
    assert meta["cells_blocked_by_existing_turbines"] == 0


def test_exclusion_needs_mask_and_name(tmp_path, monkeypatch):
    kwargs = _inputs(tmp_path, monkeypatch)
    with pytest.raises(ValueError, match="both"):
        allocation.optimize_allocation(**kwargs, excluded=np.zeros((6, 6), bool))
    with pytest.raises(ValueError, match="boolean"):
        allocation.optimize_allocation(**kwargs, excluded=np.zeros((6, 6)), exclusion="x")


def test_excluded_cells_next_to_existing_turbines_are_counted_once_each(tmp_path, monkeypatch):
    kwargs = _inputs(tmp_path, monkeypatch)
    existing = kwargs["existing_km"].copy()
    existing[0, :] = 0.1  # first row blocked by existing turbines
    excluded = np.zeros((6, 6), bool)
    excluded[:2, 0] = True  # overlaps the blocked row in one cell
    art = allocation.optimize_allocation(**(kwargs | {"existing_km": existing}), excluded=excluded, exclusion="m")
    meta = json.loads(art.metadata_path.read_text())
    assert meta["cells_blocked_by_existing_turbines"] == 6 and meta["cells_excluded"] == 2
    assert meta["excluded_sha256"] == hashlib.sha256(np.packbits(excluded).tobytes()).hexdigest()
    chosen = pd.read_csv(art.locations_path)
    assert (chosen["l"] > 0).all() and not excluded[chosen["l"], chosen["b"]].any()


def test_exclusion_metadata_must_be_complete():
    from scow.artifact_validators import _validate_stage4_exclusion

    _validate_stage4_exclusion({"exclusion": None, "cells_excluded": None, "excluded_sha256": None})
    _validate_stage4_exclusion({})  # artifacts written before exclusions existed
    with pytest.raises(ValueError, match="together"):
        _validate_stage4_exclusion({"exclusion": "m", "cells_excluded": None, "excluded_sha256": None})
    with pytest.raises(ValueError, match="SHA-256"):
        _validate_stage4_exclusion({"exclusion": "m", "cells_excluded": 1, "excluded_sha256": "x"})
