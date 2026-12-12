import json

import zarr

from scow.spatial import set_turbine_costs
from scow.studies import STUDIES, WIND


def test_only_the_2024_study_has_its_own_costs():
    assert STUDIES["lower_austria_wind_2014"]["economics"] == WIND["economics"]
    assert STUDIES["lower_austria_wind_2014_modern"]["economics"] == WIND["economics"]
    study = STUDIES["lower_austria_wind_2024"]
    assert study["economics"].keys() == WIND["economics"].keys()
    assert set(study["turbine_cost_eur_per_kw"]) == set(study["turbines"])


def test_set_turbine_costs_changes_only_the_named_turbines(tmp_path):
    meta = [{"id": "a", "overnight_cost_eur_per_kw": 1.0}, {"id": "b"}]
    zarr.open_group(tmp_path / "wind.zarr", mode="w").attrs["cleo_turbines_json"] = json.dumps(meta)
    set_turbine_costs(tmp_path / "wind.zarr", {"b": 2.0})
    stored = json.loads(zarr.open_group(tmp_path / "wind.zarr", mode="r").attrs["cleo_turbines_json"])
    assert stored == [{"id": "a", "overnight_cost_eur_per_kw": 1.0}, {"id": "b", "overnight_cost_eur_per_kw": 2.0}]
