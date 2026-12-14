from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import xarray as xr
import yaml
from shapely.geometry import Point, box

from scow.spatial import GWA_FILES, NUTS_FILES, centre_inside, distance_km, national_border, prepare_atlas_inputs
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


def test_national_border_is_the_edge_of_the_country_without_gaps_inside():
    grid = xr.DataArray(np.zeros((2, 5)), coords={"y": [300.0, 100.0], "x": [100.0, 300.0, 500.0, 700.0, 900.0]}, dims=("y", "x"))
    # Two municipalities with a gap of one metre between them. The country ends at x = 790.
    austria = gpd.GeoDataFrame(geometry=[box(-9000, -9000, 399, 9000), box(400, -9000, 790, 9000)], crs="EPSG:31287")
    distance = distance_km(national_border(austria, grid), grid, margin_m=1000)
    assert distance.values[0] == pytest.approx([0.6, 0.4, 0.2, 0.0, 0.0])


def test_both_decisions_offer_the_same_variables():
    old, new = STUDIES["lower_austria_wind_2014"], STUDIES["lower_austria_wind_2024"]
    only_2024 = {
        "birdlife_keep_free",
        "military_low_flight_routes",
        "connectivity_red_deer",
        "distance_sensitive_building_land",
        "habitat_forest",
    }
    assert set(new["binary"] + new["continuous"]) - set(old["binary"] + old["continuous"]) == only_2024
    assert set(old["binary"] + old["continuous"]) < set(new["binary"] + new["continuous"])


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
    for label in ("yield_260", "yield_313"):
        study = STUDIES[f"lower_austria_wind_2024_{label}"]
        assert {key for key in study if study[key] != base[key]} == {"loss_factor", "output_key"}


def test_an_atlas_built_from_other_wind_data_is_rejected(tmp_path):
    for folder, names in (("gwa", GWA_FILES), ("nuts", NUTS_FILES)):
        (tmp_path / folder).mkdir()
        for name in names:
            (tmp_path / folder / name).touch()
    study = {"gwa_raw": "gwa", "nuts": "nuts", "turbines": ()}
    prepare_atlas_inputs(tmp_path / "atlas", study, tmp_path)
    prepare_atlas_inputs(tmp_path / "atlas", study, tmp_path)  # the same inputs are accepted again

    raw = tmp_path / "other" / "data" / "raw" / "AUT"
    raw.mkdir(parents=True)
    last = raw / GWA_FILES[-1]
    for wrong in ("copy", "dangling link"):
        last.touch() if wrong == "copy" else last.symlink_to(tmp_path / "missing.tif")
        with pytest.raises(RuntimeError, match="move it aside"):
            prepare_atlas_inputs(tmp_path / "other", study, tmp_path)
        assert not (raw / GWA_FILES[0]).exists()  # nothing is linked before the check
        last.unlink()


def test_paper_variant_changes_only_the_zoning_rule_and_the_protected_terms():
    base, paper = STUDIES["lower_austria_wind_2024"], STUDIES["lower_austria_wind_2024_paper"]
    assert {key for key in paper if paper[key] != base.get(key)} == {"output_key", "zoning_touch", "protected"}
