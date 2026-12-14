"""Stage 1: build one study's atlas and export its design matrix.

Every model term is built from the sources in ``scow/studies.py``, with one
explicit function per term family. Each study has its own atlas under
``data/atlas/<output_key>``. A missing source stops the run.
"""

from __future__ import annotations

import json
import shutil
import time
import warnings
from contextlib import contextmanager
from pathlib import Path

import cleo
import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
import rasterio.features
import rioxarray as rxr
import xarray as xr
import zarr
from cleo.unification import Unifier
from rasterio.enums import Resampling
from scipy.ndimage import distance_transform_edt
from shapely.geometry import box

from scow.studies import STUDIES

# Rasterisation counts every cell a feature touches, as in the 2014 study. Exceptions, which count cell centres only:
# the Alpine Convention, pastures and, since 2026-12-13, the zoning.
TOUCH = True
# Distances count targets up to this far outside the study grid.
DISTANCE_MARGIN_M = 50_000
DEM_STRIP_ROWS = 50

# Filters carried over unchanged from the 2014 recipe.
MAIN_RUNNING_WATERS = (
    "100 km² Gewässer",
    "1000 km² Gewässer",
    "10000 km² Gewässer",
    "500 km² Gewässer",
    "4000 km² Gewässer",
)
MIN_STANDING_WATER_KM2 = 0.03125
MAJOR_ROADS = ("A", "S", "B", "L")
RESIDENTIAL = ("Bauland Wohn- oder Mischnutzung", "Bauland Wohn- oder Mischnutzung nachhaltig")
OTHER_BUILDING = ("Bauland Betriebsnutzung", "Bauland-Sondergebiet", "Bauland-Kerngebiet Handelseinrichtungen")
GREENLAND = ("Grünland-Campingplatz", "Grünland-Kleingarten", "Grünland-land- und forstwirtschaftliche Hofstelle")
RESIDENTIAL_BUILDINGS = ("01", "02", "03")  # types in the address register: one home, several homes, residential communities
# Buffer distances by ICAO code: Vöslau, Wr. Neustadt/West MIL, Wr. Neustadt/Ost, Wien-Schwechat, Tulln MIL.
AIRPORT_BUFFERS_M = {"LOAV": 2500, "LOXN": 5000, "LOAN": 5000, "LOWW": 6250, "LOXT": 5000}
LEAF_TYPE_CODES = {"broadleaved": (1,), "coniferous": (2,)}  # HRL forest; a study can name its own
LEAF_TYPE_NO_DATA = 254  # and above: unclassified or outside, in HRL forest and CLCplus
# Weinviertel and Industrieviertel by district, the first three digits of the municipality code (GKZ).
WEIN_INDUSTRIEVIERTEL = (308, 310, 312, 316) + (304, 306, 307, 317, 318, 323)
LOW_FLIGHT_BUFFER_M = 90  # rotor radius, the buffer of the planners (methods report 2024, p. 8)
BIRDLIFE_TYPES = {"birdlife_exclusion": "AZ", "birdlife_precaution": "VZ", "birdlife_keep_free": "FZ"}
BIRDLIFE_NOT_ASSESSED = "SekROP2014"  # the wind power zones of 2014


@contextmanager
def timed_step(name: str):
    """Print a coarse timing line for one build step."""
    start = time.perf_counter()
    print(f"[start] {name}", flush=True)
    try:
        yield
    finally:
        print(f"[done] {name} ({time.perf_counter() - start:.1f}s)", flush=True)


def atlas_root(repo_root: Path, study: dict) -> Path:
    return repo_root / "data" / "atlas" / study["output_key"]


def term_columns(study: dict) -> list[str]:
    """Design-matrix columns the model needs: every part of every term, in order."""
    columns = []
    for term in study["binary"] + study["continuous"]:
        for part in term.split(":"):
            if part not in columns:
                columns.append(part)
    return columns


def base_layers(study: dict) -> list[str]:
    """The term columns except min_lcoe and the distances, in the order to build them."""
    return [column for column in term_columns(study) if column != "min_lcoe" and not column.startswith("distance_")]


class Sources:
    """Resolve and read the sources of one study. A missing source raises an error."""

    def __init__(self, study: dict, repo_root: Path, crs: str):
        self.study = study
        self.root = repo_root
        self.crs = crs

    def path(self, key: str) -> str:
        try:
            relative = self.study["sources"][key]
        except KeyError as exc:
            raise KeyError(f"Study {self.study['output_key']!r} names no source {key!r}") from exc
        return self._resolve(relative)

    def _resolve(self, relative: str) -> str:
        relative, _, layer = relative.partition("#")
        if ".zip" in relative:
            archive, _, member = relative.partition(".zip")
            archive_path = self.root / f"{archive}.zip"
            if not archive_path.is_file():
                raise FileNotFoundError(f"Missing source archive: {archive_path}")
            resolved = f"/vsizip/{archive_path}{member}"
        else:
            resolved = str(self.root / relative)
            if not Path(resolved).exists():
                raise FileNotFoundError(f"Missing source: {resolved}")
        return f"{resolved}#{layer}" if layer else resolved

    def vector(self, key: str, *, where: str | None = None, columns=None, encoding: str | None = None) -> gpd.GeoDataFrame:
        entries = self.study["sources"][key]
        entries = entries if isinstance(entries, tuple) else (entries,)
        frames = []
        for entry in entries:
            path, _, layer = self._resolve(entry).partition("#")
            frame = pyogrio.read_dataframe(path, layer=layer or None, where=where, columns=columns, encoding=encoding)
            if frame.crs is None:
                raise ValueError(f"Vector source has no CRS: {entry}")
            frames.append(frame.to_crs(self.crs))
        return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]

    def raster(self, key: str, like: xr.DataArray) -> xr.DataArray:
        """Open a raster, limited to the part around ``like`` if it has the CRS of the study."""
        raster = rxr.open_rasterio(self.path(key), masked=True).squeeze()
        return _window(raster, like) if raster.rio.crs == self.crs else raster


def _window(raster: xr.DataArray, like: xr.DataArray, margin_m: float = 1000) -> xr.DataArray:
    """The part of ``raster`` around ``like``. The margin leaves interpolation at the edge unchanged."""
    x, y = like["x"], like["y"]
    return raster.sel(
        x=slice(float(x.min()) - margin_m, float(x.max()) + margin_m),
        y=slice(float(y.max()) + margin_m, float(y.min()) - margin_m),
    )


def _stage(atlas: cleo.Atlas, da: xr.DataArray, name: str) -> None:
    raster = da.rename(name)
    if raster.rio.crs is None:
        raster = raster.rio.write_crs(atlas.crs)
    atlas.landscape.add_dataarray(name, raster, if_exists="replace").materialize()


def _burn(atlas: cleo.Atlas, frame: gpd.GeoDataFrame, name: str, column: str | None = None, touch: bool = TOUCH) -> None:
    if frame.empty:
        raise ValueError(f"No features selected for layer {name!r}")
    atlas.landscape.rasterize(frame, name=name, column=column, all_touched=touch, if_exists="replace").materialize()


def centre_inside(frame: gpd.GeoDataFrame, grid: xr.DataArray) -> xr.DataArray:
    """True for cells whose centre lies in a feature of ``frame``."""
    mask = rasterio.features.geometry_mask(frame.geometry, grid.shape, grid.rio.transform(), invert=True)
    return xr.DataArray(mask, coords={"y": grid["y"], "x": grid["x"]}, dims=("y", "x"))


def _clip(atlas: cleo.Atlas, frame: gpd.GeoDataFrame, study: dict) -> gpd.GeoDataFrame:
    return frame.clip(atlas.get_nuts_area(study["region"]).geometry)


def _slope_degrees(dem: xr.DataArray) -> xr.DataArray:
    """Slope after Horn (1981), as in the 2014 study. The outermost pixels have no slope."""
    z = dem.values.astype("float64")
    dx, dy = abs(dem.rio.resolution()[0]), abs(dem.rio.resolution()[1])
    west, east = (z[:-2, i] + 2 * z[1:-1, i] + z[2:, i] for i in (slice(None, -2), slice(2, None)))
    north, south = (z[i, :-2] + 2 * z[i, 1:-1] + z[i, 2:] for i in (slice(None, -2), slice(2, None)))
    slope = np.full(z.shape, np.nan)
    slope[1:-1, 1:-1] = np.degrees(np.arctan(np.hypot((east - west) / (8 * dx), (south - north) / (8 * dy))))
    return dem.copy(data=slope)


def _dem_to_grid(source: str, grid: xr.DataArray, transform=None) -> xr.DataArray:
    """Interpolate the DEM, or ``transform`` of it, linearly to the cell centres of ``grid``.

    The DEM is read in strips because the whole 10 m DEM does not fit into memory on smaller machines.
    """
    strips = []
    with rxr.open_rasterio(source, masked=True) as dem:
        for start in range(0, grid.sizes["y"], DEM_STRIP_ROWS):
            strip = grid.isel(y=slice(start, start + DEM_STRIP_ROWS))
            window = _window(dem.squeeze(drop=True), strip)
            window = transform(window) if transform else window
            strips.append(window.interp(x=strip["x"], y=strip["y"]).astype("float32"))
    return xr.concat(strips, dim="y")


def _cell_average(raster: xr.DataArray, grid: xr.DataArray, crs: str) -> xr.DataArray:
    """Reproject ``raster`` to ``grid`` and average the values within each cell."""
    average = raster.rio.reproject_match(grid.rio.write_crs(crs), resampling=Resampling.average)
    average = average.assign_coords(x=grid["x"], y=grid["y"])
    average.attrs["units"] = "1"
    return average


def _airports(atlas: cleo.Atlas, src: Sources, study: dict) -> gpd.GeoDataFrame:
    clc = src.vector("clc")
    clc = clc.loc[clc["CODE_18"].astype(int) == 124]
    clc = _clip(atlas, clc, study)
    airspace_path = src.path("airspace")
    named = gpd.read_file(airspace_path, driver="LIBKML", layer="Airports").to_crs(atlas.crs)
    airports = clc.sjoin(named, predicate="contains", how="left")
    # Every CLC airport polygon needs an airport point (Name = ICAO code) with a buffer distance.
    unknown = set(airports["Name"].fillna("<no airport point>")) - set(AIRPORT_BUFFERS_M)
    if unknown:
        raise ValueError(f"CLC airports without a buffer distance: {sorted(unknown)}")
    airports["geometry"] = airports.apply(lambda row: row.geometry.buffer(AIRPORT_BUFFERS_M[row["Name"]]), axis=1)
    return airports


def _existing_turbines(atlas: cleo.Atlas, src: Sources, study: dict) -> gpd.GeoDataFrame:
    """Turbines in Lower Austria with a permit before the cutoff year, and others in Austria commissioned before it."""
    cutoff = study["existing_turbines_before"]
    register = src.vector("existing_turbines_register")
    register = register.loc[register["DAT_BESCH"].dt.year < cutoff]
    complete = "existing_turbines_igw" in study["sources"]
    path = src.path("existing_turbines_igw" if complete else "existing_turbines_elsewhere")
    igw = pd.read_csv(path, sep=";", decimal="," if complete else ".").dropna(subset=["lon", "lat"])
    igw = igw.loc[igw["Jahr"] < cutoff]
    igw = gpd.GeoDataFrame(igw, geometry=gpd.points_from_xy(igw["lon"], igw["lat"]), crs="EPSG:4326").to_crs(atlas.crs)
    if not complete:
        # The municipal boundaries are exact; the NUTS boundary is generalised and misplaces turbines near the border.
        igw = igw.loc[~igw.within(src.vector("overnight_stays").union_all())]
    return pd.concat([register[["geometry"]], igw[["geometry"]]], ignore_index=True)


def _homes_outside_building_land(src: Sources) -> gpd.GeoDataFrame:
    """Residential buildings in Lower Austria that stand outside building land, for example farmhouses."""
    register = pd.read_csv(src.path("address_register"), sep=";", dtype=str, encoding="utf-8-sig")
    register = register.loc[register["EIGENSCHAFT"].isin(RESIDENTIAL_BUILDINGS)]
    homes = [
        gpd.GeoDataFrame(geometry=gpd.points_from_xy(g["RW"].astype(float), g["HW"].astype(float)), crs=int(epsg)).to_crs(src.crs)
        for epsg, g in register.groupby("EPSG")
    ]
    homes = pd.concat(homes, ignore_index=True)
    # Building land is known only for Lower Austria.
    homes = homes.loc[homes.index.isin(homes.sjoin(src.vector("overnight_stays")[["geometry"]], predicate="within").index)]
    zoning = src.vector("municipal_zoning", encoding="utf-8")
    building_land = zoning.loc[zoning["WIDMUNG"].str.startswith("Bauland"), ["geometry"]]
    return homes.loc[~homes.index.isin(homes.sjoin(building_land, predicate="within").index)]


def _municipal_zoning(src: Sources, categories: tuple[str, ...]) -> gpd.GeoDataFrame:
    zoning = src.vector("municipal_zoning", encoding="utf-8")
    return zoning.loc[zoning["WIDMUNG"].str.contains("|".join(categories), na=False)]


GWA_FILES = tuple(
    f"AUT_{layer}_{height}.tif"
    for layer in ("air-density", "combined-Weibull-A", "combined-Weibull-k")
    for height in (10, 50, 100, 150, 200)
)
NUTS_FILES = tuple(f"NUTS_RG_03M_2021_4326.{ext}" for ext in ("shp", "shx", "dbf", "prj", "cpg"))


def prepare_atlas_inputs(atlas_dir: Path, study: dict, repo_root: Path) -> None:
    """Link the shared cleo inputs into the study's atlas and copy the study's turbines.

    Only the expected input files are linked, one by one, into real directories. cleo then writes its
    caches into the atlas and never into the shared folders. The turbine files of this repository take
    precedence over the ones packaged with cleo.
    """
    raw = atlas_dir / "data" / "raw" / "AUT"
    gwa = [repo_root / study["gwa_raw"] / name for name in GWA_FILES]
    nuts = [repo_root / study["nuts"] / name for name in NUTS_FILES]
    missing = [str(p) for p in gwa + nuts if not p.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing shared cleo inputs: {missing}")

    for target in (raw, atlas_dir / "data" / "nuts"):
        for directory in (target, *target.parents):
            if directory.is_symlink():
                raise RuntimeError(f"Atlas directory must not be a symlink: {directory}")
            if directory == atlas_dir:
                break
    links = {target / file.name: file for target, files in ((raw, gwa), (atlas_dir / "data" / "nuts", nuts)) for file in files}
    for link, file in links.items():
        if link.is_symlink() or link.exists():
            if not (link.exists() and link.samefile(file)):
                raise RuntimeError(f"The atlas was built from another input; move it aside first: {link}")
    for link, file in links.items():
        link.parent.mkdir(parents=True, exist_ok=True)
        if not link.exists():
            link.symlink_to(file)
    (atlas_dir / "resources").mkdir(exist_ok=True)
    for turbine in study["turbines"]:
        shutil.copyfile(repo_root / "resources" / f"{turbine}.yml", atlas_dir / "resources" / f"{turbine}.yml")


def interpolate_dem_to_wind_grid(atlas: cleo.Atlas, source: str) -> None:
    """Interpolate the study DEM to the wind grid, as in the 2014 study, and place it where cleo reads elevation."""
    Unifier(chunk_policy=atlas.chunk_policy, fingerprint_method=atlas.fingerprint_method).materialize_wind(atlas)
    with xr.open_zarr(Path(atlas.path) / "wind.zarr", consolidated=False) as wind:
        grid = wind["template"].rio.write_crs(atlas.crs)
    elevation = _dem_to_grid(source, grid).rio.write_crs(atlas.crs).rio.write_nodata(np.nan)
    target = Path(atlas.path) / "data" / "raw" / "AUT" / "AUT_elevation_w_bathymetry.tif"
    part = target.with_suffix(".part")
    elevation.rio.to_raster(part, driver="GTiff")
    part.replace(target)


def build_layer(atlas: cleo.Atlas, layer: str, src: Sources, study: dict) -> None:
    """Build one base layer. There is one explicit branch per term family."""
    data = atlas.landscape.data
    if layer == "zoning":
        zones = src.vector("zoning")
        if gap := study.get("zoning_gap_m"):
            zones = gpd.GeoDataFrame(geometry=[zones.union_all().buffer(gap).buffer(-gap)], crs=zones.crs)
        _burn(atlas, zones, layer, touch=study.get("zoning_touch", False))
    elif layer == "elevation":
        pass  # Canonical cleo layer, built from the study DEM by interpolate_dem_to_wind_grid.
    elif layer == "slope":
        slope = _dem_to_grid(src.path("elevation"), data["elevation"], transform=_slope_degrees)
        slope.attrs = {"units": "degree"}
        _stage(atlas, slope.where(data["elevation"].notnull()), layer)
    elif layer == "tree_cover_density":
        tcd = src.raster("tree_cover_density", like=data["elevation"])
        tcd = xr.where(tcd > 200, np.nan, tcd / 100).rio.write_crs(atlas.crs).interp_like(data["elevation"])
        tcd.attrs["units"] = "%"
        _stage(atlas, tcd, layer)
    elif layer in ("broadleaved", "coniferous"):
        # Share of the cell covered by this type of tree.
        dlt = src.raster("leaf_type", like=data["elevation"])
        codes = study.get("leaf_type_codes", LEAF_TYPE_CODES)[layer]
        leaf = dlt.isin(codes).astype("float32").where(dlt < LEAF_TYPE_NO_DATA)
        # With NaN declared as no data, cells at the edge of the source use the pixels that exist.
        leaf = leaf.rio.write_crs(dlt.rio.crs).rio.write_nodata(np.nan)
        _stage(atlas, _cell_average(leaf, data["elevation"], atlas.crs), layer)
    elif layer == "forest_wein_industrieviertel":
        municipalities = src.vector("overnight_stays")
        region = centre_inside(municipalities.loc[(municipalities["GKZ"] // 100).isin(WEIN_INDUSTRIEVIERTEL)], data["elevation"])
        forest = (data["broadleaved"] + data["coniferous"]).load()
        forest.attrs["units"] = "1"
        _stage(atlas, forest.where(region | forest.isnull(), 0), layer)
    elif layer == "pastures":
        clc = src.vector("clc")
        _burn(atlas, clc.loc[clc["CODE_18"].astype(int) == 231], layer, touch=False)  # as in the 2014 study
    elif layer == "water_bodies":
        running = src.vector("running_waters")
        standing = src.vector("standing_waters")
        running = running.loc[running["GEW_KAT"].isin(MAIN_RUNNING_WATERS)].dissolve()
        standing = standing.loc[standing["FLAECHEKM2"] >= MIN_STANDING_WATER_KM2].dissolve()
        _burn(atlas, pd.concat([standing, running]), layer)
    elif layer == "alps_convention":
        _burn(atlas, src.vector(layer), layer, touch=False)  # cell centres only, as in the 2014 study
    elif layer in (
        "preservation",
        "protected_areas",
        "vineyards",
    ):
        _burn(atlas, src.vector(layer), layer)
    elif layer == "military_low_flight_routes":
        routes = src.vector(layer)
        routes["geometry"] = routes.buffer(LOW_FLIGHT_BUFFER_M)
        _burn(atlas, routes, layer)
    elif layer == "overnight_stays":
        # In thousands. Not clipped: clipping reorders the municipalities and changes shared border cells.
        # The first column of a year is the total. Municipalities without a figure ("-") count as zero.
        stays = src.vector(layer)
        table = pd.read_excel(src.path("overnight_stays_table"), header=2).dropna(subset="GKZ").set_index("GKZ")
        nights = pd.to_numeric(table[study["overnight_stays_year"]], errors="coerce")
        stays["overnight_stays"] = stays["GKZ"].map(nights).fillna(0) / 1000
        _burn(atlas, stays, layer, column="overnight_stays")
    elif layer.startswith(("habitat_", "connectivity_")):
        with rxr.open_rasterio(src.path(layer), masked=True) as raster:
            _stage(atlas, _cell_average(raster.squeeze(drop=True), data["elevation"], atlas.crs), layer)
    elif layer in BIRDLIFE_TYPES:
        birdlife = src.vector("birdlife")
        _burn(atlas, birdlife.loc[birdlife["Typ"] == BIRDLIFE_TYPES[layer]], layer)
        # BirdLife exempted the wind power zones of 2014 from its assessment and from the restrictions of the zones
        # around them (report, p. 19). Cells there are 0, also where they touch a BirdLife zone (owner decision 2026-12-13).
        settled = birdlife.loc[birdlife["Typ"] == BIRDLIFE_NOT_ASSESSED]
        if len(settled):  # only in the zoning of 2024
            _stage(atlas, atlas.landscape.data[layer].where(~centre_inside(settled, data["elevation"]), 0), layer)
    elif layer == "airports_buff":
        _burn(atlas, _airports(atlas, src, study), layer)
    elif layer == "restricted_military_areas":
        areas = gpd.read_file(src.path("airspace"), driver="LIBKML", layer="Restricted areas military (R)")
        _burn(atlas, areas.to_crs(atlas.crs), layer)
    else:
        raise KeyError(f"No build rule for layer {layer!r}")


def distance_targets(atlas: cleo.Atlas, target: str, src: Sources, study: dict) -> gpd.GeoDataFrame:
    """Features to measure the distance to. Features outside the study region count where the source has them."""
    if target in ("power_lines", "buildings_in_greenland", "sensitive_building_land"):
        return src.vector(target)
    if target == "roads":
        where = "EDGECAT IN ({})".format(", ".join(f"'{c}'" for c in MAJOR_ROADS))
        return src.vector("roads", where=where, columns=["EDGECAT"])
    if target == "existing_turbines":
        return _existing_turbines(atlas, src, study)
    if target == "residential_buildings":
        return _municipal_zoning(src, RESIDENTIAL)
    if target == "other_building_land":
        return _municipal_zoning(src, OTHER_BUILDING)
    if target == "greenland_zonings":
        return _municipal_zoning(src, GREENLAND)
    if target == "homes_outside_building_land":
        return _homes_outside_building_land(src)
    if target == "national_border":
        return national_border(src.vector("austria"), atlas.landscape.data["elevation"])
    raise KeyError(f"No targets for distance {target!r}")


def national_border(austria: gpd.GeoDataFrame, grid: xr.DataArray) -> gpd.GeoDataFrame:
    """The area outside Austria, around the grid. The buffer closes hairline gaps between the municipalities."""
    x, y = grid["x"], grid["y"]
    around = box(float(x.min()), float(y.min()), float(x.max()), float(y.max())).buffer(2 * DISTANCE_MARGIN_M)
    return gpd.GeoDataFrame(geometry=[around.difference(austria.buffer(1).union_all())], crs=austria.crs)


def distance_km(targets: gpd.GeoDataFrame, grid: xr.DataArray, margin_m: float = DISTANCE_MARGIN_M) -> xr.DataArray:
    """Distance from each cell centre to the nearest cell with a target, in km.

    Targets are burned on the study grid extended by ``margin_m`` on all sides. Within the region this is the
    distance cleo computes; cleo itself ignores targets outside the region.
    """
    x, y = grid["x"].values, grid["y"].values
    dx, dy = float(x[1] - x[0]), float(y[1] - y[0])
    pad_x, pad_y = int(np.ceil(margin_m / abs(dx))), int(np.ceil(margin_m / abs(dy)))
    transform = rasterio.Affine(dx, 0, x[0] - (pad_x + 0.5) * dx, 0, dy, y[0] - (pad_y + 0.5) * dy)
    shape = (y.size + 2 * pad_y, x.size + 2 * pad_x)
    burned = rasterio.features.rasterize(targets.geometry, out_shape=shape, transform=transform, all_touched=TOUCH)
    if not burned.any():
        raise ValueError("No distance targets on the extended grid")
    distance = distance_transform_edt(burned == 0, sampling=(abs(dy), abs(dx)))[pad_y:-pad_y, pad_x:-pad_x]
    return xr.DataArray(distance / 1000, coords={"y": grid["y"], "x": grid["x"]}, dims=("y", "x"), attrs={"units": "km"})


def set_turbine_costs(store: Path, costs: dict[str, float]) -> None:
    """Write investment costs into the store's turbine metadata, where cleo prefers them to its own cost model."""
    attrs = zarr.open_group(store, mode="r+").attrs
    turbines = json.loads(attrs["cleo_turbines_json"])
    if missing := set(costs) - {turbine["id"] for turbine in turbines}:
        raise KeyError(f"Turbines with a cost but not in the atlas: {sorted(missing)}")
    for turbine in turbines:
        if turbine["id"] in costs:
            turbine["overnight_cost_eur_per_kw"] = costs[turbine["id"]]
    attrs["cleo_turbines_json"] = json.dumps(turbines, separators=(",", ":"), ensure_ascii=False)


def compute_min_lcoe(atlas: cleo.Atlas, study: dict) -> xr.DataArray:
    """Quasi-LCOE per cell: the cheapest of the study's turbines."""
    cf = {"loss_factor": study["loss_factor"], "air_density": study["air_density"]}
    atlas.wind.select(turbines=list(study["turbines"]))
    try:
        atlas.wind.compute("capacity_factors", **cf).materialize(overwrite=True, allow_method_change=True)
        for metric in ("lcoe", "min_lcoe_turbine", "optimal_power", "optimal_energy"):
            with timed_step(f"materialize {metric}"):
                atlas.wind.compute(metric, cf=cf, economics=study["economics"]).materialize(overwrite=True)
        return atlas.wind.data["lcoe"].min(dim="turbine").rename("min_lcoe")
    finally:
        atlas.wind.clear_selection()


def design_matrix(atlas: cleo.Atlas, study: dict) -> pd.DataFrame:
    """Flatten zoning and the term columns. Cells with missing values are dropped in those columns only."""
    columns = ["zoning"] + term_columns(study)
    frame = atlas.flatten(domain="landscape")
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise KeyError(f"Design-matrix columns missing from the atlas: {missing}")
    matrix = frame[columns].dropna(how="any", axis=0)
    if matrix.empty or matrix["zoning"].sum() == 0:
        raise ValueError("Design matrix has no rows or no zoned cells after dropping missing values")
    return matrix


def prepare_spatial_data(study_id: str, repo_root: Path) -> Path:
    """Build the study's atlas and write ``data/processed/dc_data_<output_key>.csv``."""
    study = STUDIES[study_id]
    with timed_step("initialize atlas"):
        prepare_atlas_inputs(atlas_root(repo_root, study), study, repo_root)
        atlas = cleo.Atlas(atlas_root(repo_root, study), "AUT", study["crs"], area=study["region"])
        src = Sources(study, repo_root, atlas.crs)
        interpolate_dem_to_wind_grid(atlas, src.path("elevation"))
        atlas.build()
        if "turbine_cost_eur_per_kw" in study:
            set_turbine_costs(atlas._active_wind_store_path(), study["turbine_cost_eur_per_kw"])

    layers = ["zoning"] + base_layers(study)
    for layer in layers:
        with timed_step(f"build {layer}"):
            build_layer(atlas, layer, src, study)

    distances = [column.removeprefix("distance_") for column in term_columns(study) if column.startswith("distance_")]
    with timed_step("compute distances"):
        for target in distances:
            distance = distance_km(distance_targets(atlas, target, src, study), atlas.landscape.data["elevation"])
            _stage(atlas, distance.where(atlas.landscape.data["valid_mask"]), f"distance_{target}")

    with timed_step("compute min_lcoe"):
        # GWA boundary cells have no wind data and give NaN; they are dropped with the design matrix.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="All-NaN slice encountered", category=RuntimeWarning)
            _stage(atlas, compute_min_lcoe(atlas, study), "min_lcoe")

    with timed_step("export design matrix"):
        out = repo_root / "data" / "processed" / f"dc_data_{study['output_key']}.csv"
        out.parent.mkdir(parents=True, exist_ok=True)
        design_matrix(atlas, study).to_csv(out)
    return out
