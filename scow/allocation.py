from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
import logging
from pathlib import Path

import numpy as np
import xarray as xr

from scow.analysis_atlas import load_analysis_atlas
from scow.logging_utils import configure_script_logging
from scow.artifact_validators import validate_stage4_metadata
from scow.optimization import site_turbines
from scow.paths import opt_cost_path, opt_locations_path, opt_metadata_path
from scow.social_cost import get_social_cost_atlas
from scow.study import ScowStudy
from scow.utils import locations_to_gdf
from social_cost_inference.atlas import SocialCostAtlas
from social_cost_inference.optimization import OptimizationArtifacts, OptimizationRequest


def load_energy_for_stage4(atlas, power):
    """Return annual energy in GWh, deriving it when CLEO `optimal_energy` is unusable."""

    energy = atlas.wind.data.optimal_energy.compute()
    if not energy.isnull().all():
        return energy

    lcoe = atlas.wind.data.lcoe.compute()
    capacity_factors = atlas.wind.data.capacity_factors.compute()
    valid = np.isfinite(lcoe).any(dim="turbine")
    argmin = lcoe.fillna(np.inf).argmin(dim="turbine")

    selected_cf = xr.apply_ufunc(
        lambda cf_vals, idx_vals: np.take_along_axis(
            cf_vals,
            idx_vals[None, ...].astype(np.int64),
            axis=0,
        )[0],
        capacity_factors,
        argmin,
        input_core_dims=[["turbine", "y", "x"], ["y", "x"]],
        output_core_dims=[["y", "x"]],
        vectorize=False,
        dask="allowed",
        output_dtypes=[capacity_factors.dtype],
    )
    return (power * selected_cf * 8760 / 1_000_000).where(valid).rename("optimal_energy")


def objective_cost_array(social_cost, objective: str):
    """Return the current stage-4 cost surface for one named objective."""

    if objective == "lcoe":
        return social_cost["min_lcoe"].compute()
    if objective == "loco":
        return social_cost["Local Social Cost"].compute()
    if objective == "soco":
        return (social_cost["Local Social Cost"] + social_cost["min_lcoe"]).compute()
    raise ValueError(f"Unknown stage-4 objective: {objective}")


def load_allocation_inputs(*, atlas_file: Path, study: ScowStudy):
    """Load the atlas-derived inputs consumed by stage 4."""

    atlas = load_analysis_atlas(
        study,
        atlas_file,
        require_optimal_power=True,
        require_optimal_energy=True,
    )
    power = atlas.wind.data.optimal_power.compute()
    energy = load_energy_for_stage4(atlas, power)
    # Distance from each cell centre to the nearest cell with an existing turbine (km), built in stage 1 from the
    # turbines known at the decision date. New turbines keep the minimum distance to these as well.
    existing_km = atlas.landscape.data["distance_existing_turbines"].compute()
    social_cost_atlas = get_social_cost_atlas(study)
    return power, energy, existing_km, social_cost_atlas


def stage4_cell_size(reference: xr.DataArray, *others: xr.DataArray) -> float:
    """Cell size in metres of the common stage-4 grid; raise unless all arrays share one (y, x) grid of square cells
    with uniform spacing."""
    x, y = reference["x"].to_numpy(), reference["y"].to_numpy()
    for da in (reference, *others):
        if da.dims != ("y", "x"):
            raise ValueError(f"stage 4 needs (y, x) arrays, got {da.name}: {da.dims}")
        if not (np.allclose(da["x"], x, rtol=0, atol=1e-3) and np.allclose(da["y"], y, rtol=0, atol=1e-3)):
            raise ValueError(f"{da.name} is not on the grid of {reference.name}")
    dx, dy = np.diff(x), np.diff(y)
    cell_m = float(abs(dx[0]))
    monotonic = (np.all(dx > 0) or np.all(dx < 0)) and (np.all(dy > 0) or np.all(dy < 0))
    if not (monotonic and np.allclose(np.abs(dx), cell_m, rtol=0, atol=1e-6)
            and np.allclose(np.abs(dy), cell_m, rtol=0, atol=1e-6)):
        raise ValueError("stage 4 needs square cells with uniform, monotonic spacing (coordinates in metres)")
    return cell_m


def optimize_allocation(
    *,
    request: OptimizationRequest,
    power,
    energy,
    existing_km: xr.DataArray,
    social_cost: xr.Dataset,
    logger: logging.Logger | logging.LoggerAdapter | None = None,
    excluded: np.ndarray | None = None,
    exclusion: str | None = None,
) -> OptimizationArtifacts:
    """Solve one stage-4 siting objective and write the canonical artifacts.

    ``excluded`` (boolean, on the grid of ``energy``) marks further cells where no turbine may stand, e.g. cells
    outside a common cell set or protected areas; ``exclusion`` names it in the metadata."""

    if logger is None:
        logger = configure_script_logging("stage4")

    logger.info("Solving objective %s for %s TWh/a", request.objective, request.generation_target_twh)
    cost_array = objective_cost_array(social_cost, request.objective)
    locations_path = opt_locations_path(request.artifact_key, request.objective)
    cost_path = opt_cost_path(request.artifact_key, request.objective)
    metadata_path = opt_metadata_path(request.artifact_key, request.objective)

    energy = energy.compute() if energy.chunks is not None else energy
    cell_m = stage4_cell_size(energy, cost_array, power, existing_km)
    # Same rule as between new turbines: centre distance below the minimum distance is not allowed.
    # The grids are checked above; work on plain arrays so that xarray does not realign coordinates.
    cost_np, energy_np, existing_np = cost_array.to_numpy(), energy.to_numpy(), existing_km.to_numpy()
    eligible = np.isfinite(cost_np) & np.isfinite(energy_np) & (energy_np > 0)
    if np.isnan(existing_np[eligible]).any():
        raise ValueError("distance_existing_turbines is missing at cells that are candidates for stage 4")
    blocked = existing_np * 1000 < request.min_distance_m
    by_existing = int(blocked.sum())
    if (excluded is None) != (exclusion is None):
        raise ValueError("give both excluded and exclusion, or neither")
    if excluded is not None:
        excluded = np.asarray(excluded)
        if excluded.dtype != bool or excluded.shape != blocked.shape:
            raise ValueError(f"excluded must be a boolean array of shape {blocked.shape}")
        blocked = blocked | excluded
    locations, solve_info = site_turbines(
        cost_np,
        energy_np,
        cell_m=cell_m,
        min_distance_m=request.min_distance_m,
        target_gwh=request.generation_target_twh * 1000,
        blocked=blocked,
    )

    cost_at_best_locations = locations_to_gdf(
        cost_array,
        locations,
        cost_name=request.objective,
        energy_array=energy,
        power_array=power,
    )
    if cost_at_best_locations.isna().any().any():
        raise ValueError(f"Selected turbines for {request.objective} have missing cost, energy or power values")
    cost_at_best_locations = cost_at_best_locations.sort_values(by=request.objective)
    cost_at_best_locations["CumSumEnergy"] = cost_at_best_locations["Energy"].cumsum() / 1000
    metadata = {
        "artifact_key": request.artifact_key,
        "objective": request.objective,
        "min_distance_m": float(request.min_distance_m),
        "generation_target_twh": float(request.generation_target_twh),
        "energy_price_eur_per_mwh": solve_info["energy_price"],
        "lp_bound_keur": solve_info["lp_bound"],
        "mip_bound_keur": solve_info["mip_bound"],
        "bound_keur": solve_info["bound"],
        "objective_keur": solve_info["objective"],
        "gap_relative": solve_info["gap"],
        "solver_runtime_s": solve_info["runtime_s"],
        "solver": solve_info["solver"],
        "cells_blocked_by_existing_turbines": by_existing,
        "exclusion": exclusion,
        "cells_excluded": None if excluded is None else int(excluded.sum()),
        "excluded_sha256": None if excluded is None else hashlib.sha256(np.packbits(excluded).tobytes()).hexdigest(),
        "solver_status": solve_info["status"],
        "energy_gwh": solve_info["energy_gwh"],
    }
    metadata["generated_at_utc"] = datetime.now(timezone.utc).isoformat()
    metadata["locations_file"] = locations_path.name
    metadata["cost_file"] = cost_path.name
    # Check the metadata (target, bounds, gap) before anything is written.
    validate_stage4_metadata(metadata, artifact_key=request.artifact_key, objective=request.objective)
    metadata_text = json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + "\n"
    locations.to_csv(locations_path)
    cost_at_best_locations.to_csv(cost_path)
    metadata_path.write_text(metadata_text)
    logger.info("Wrote stage-4 costs for %s to %s", request.objective, cost_path)
    return OptimizationArtifacts(
        scenario=request.scenario,
        artifact_key=request.artifact_key,
        objective=request.objective,
        locations_path=locations_path,
        cost_path=cost_path,
        metadata_path=metadata_path,
    )
