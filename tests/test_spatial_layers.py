from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import xarray as xr
import yaml
from shapely.geometry import Point, box

from scow.spatial import centre_inside, distance_km
from scow.studies import STUDIES

REPO = Path(__file__).resolve().parents[1]


def test_distance_counts_targets_outside_the_grid():
    grid = xr.DataArray(np.zeros((3, 4)), coords={"y": [500.0, 300.0, 100.0], "x": [100.0, 300.0, 500.0, 700.0]}, dims=("y", "x"))
    # The centre of a cell two columns west of the grid, in the middle row.
    targets = gpd.GeoDataFrame(geometry=[Point(-300, 300)], crs="EPSG:31287")
    distance = distance_km(targets, grid, margin_m=1000)
    assert distance.values[1] == pytest.approx([0.4, 0.6, 0.8, 1.0])
    assert distance.values[0, 0] == pytest.approx(np.hypot(0.4, 0.2))


def test_centre_inside_ignores_cells_that_are_only_touched():
    grid = xr.DataArray(np.zeros((2, 3)), coords={"y": [300.0, 100.0], "x": [100.0, 300.0, 500.0]}, dims=("y", "x"))
    # Covers the middle cell of the upper row and touches its neighbours.
    frame = gpd.GeoDataFrame(geometry=[box(150, 180, 450, 400)], crs="EPSG:31287")
    assert centre_inside(frame, grid).values.tolist() == [[False, True, False], [False, False, False]]


def test_v150_curve_is_the_4200_kw_mode():
    turbine = yaml.safe_load((REPO / "resources" / "Vestas.V150.4200.yml").read_text())
    kw = dict(zip(turbine["V"], np.array(turbine["cf"]) * turbine["capacity"]))
    assert [round(kw[v]) for v in (3, 7, 10, 13, 24.5, 25)] == [81, 1711, 4047, 4200, 1570, 0]


def test_v162_curve_is_the_6200_kw_mode():
    turbine = yaml.safe_load((REPO / "resources" / "Vestas.V162.6200.yml").read_text())
    kw = dict(zip(turbine["V"], np.array(turbine["cf"]) * turbine["capacity"]))
    assert [round(kw[v]) for v in (3, 7, 10, 13, 24, 24.5)] == [34, 2000, 5483, 6200, 2451, 0]


def test_2024_turbines_have_a_cost():
    study = STUDIES["lower_austria_wind_2024"]
    assert set(study["turbines"]) == set(study["turbine_cost_eur_per_kw"])


def test_yield_sensitivities_change_only_the_yield():
    base = STUDIES["lower_austria_wind_2024"]
    for label in ("yield_288", "yield_360"):
        study = STUDIES[f"lower_austria_wind_2024_{label}"]
        assert {key for key in study if study[key] != base[key]} == {"loss_factor", "output_key"}
