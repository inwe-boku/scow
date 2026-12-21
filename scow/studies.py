"""Study definitions as plain data.

A study names:
- its observed decision (``sources["zoning"]``);
- the turbine set and the cutoff year for existing turbines;
- the source of every input layer;
- the model terms.

Stage 1 (``scow/spatial.py``) builds each model term from these sources
with one explicit function per term family.

Source paths are relative to the repository. A path through an
archive is written as ``archive.zip/member``. A layer inside a multi-layer
file is written as ``file#layer``.
"""

from __future__ import annotations

TURBINES_2014 = (
    "Enercon.E40.500",
    "Enercon.E82.3000",
    "Enercon.E101.3050",
    "Enercon.E115.3000",
    "Vestas.V100.1800",
    "Vestas.V100.2000",
    "Vestas.V112.3075",
)
TURBINES_MODERN = ("Enercon.E138.3500", "Enercon.E160.5560", "Vestas.V150.4200")
TURBINES_2024 = TURBINES_MODERN + ("Vestas.V162.6200",)

WIND = dict(
    region="Niederösterreich",
    crs="EPSG:31287",
    # The yield is 28 % below the modelled gross yield of GWA 4, in all studies. Derivation: STUDIES.md, section 8.
    loss_factor=0.72,
    # Owner decision 2026-12-12: correct the yield for air density, which falls with elevation.
    air_density=True,
    economics=dict(
        discount_rate=0.05,
        lifetime_a=25,
        om_fixed_eur_per_kw_a=20.0,
        om_variable_eur_per_kwh=0.008,
        bos_cost_share=0.3,
        grid_connect_cost_eur_per_kw=0.0,
    ),
    num_runs=2500,
    seed=42,
    selection_criterion="BIC",
    protected=("min_lcoe",),
    # Shared cleo inputs, relative to the repository: Global Wind Atlas 4 rasters (owner decision 2026-12-13: for all
    # studies; the paper used GWA 3) and NUTS boundaries.
    # Stage 1 links them into each study's atlas.
    gwa_raw=".local/gwa4/AUT",
    nuts="data/site/nuts",
)

# Offered in both studies (owner decision 2026-12-13: same methods, each with the data known at the time of its decision).
BINARY = (
    "airports_buff",
    "alps_convention",
    "birdlife_exclusion",
    "birdlife_precaution",
    "pastures",
    "preservation",
    "protected_areas",
    "restricted_military_areas",
    "vineyards",
    "water_bodies",
)
CONTINUOUS = (
    # Shares of the cell, not yes/no. They replace tree cover density and its interactions (owner decisions 2026-12-13).
    "broadleaved",
    "coniferous",
    "distance_buildings_in_greenland",
    "distance_existing_turbines",
    "distance_greenland_zonings",
    "distance_homes_outside_building_land",
    "distance_national_border",
    "distance_other_building_land",
    "distance_power_lines",
    "distance_residential_buildings",
    "distance_roads",
    "elevation",
    # Share of forest in the Weinviertel and the Industrieviertel, 0 elsewhere. The 2014 zoning left out all forest there.
    "forest_wein_industrieviertel",
    "min_lcoe",
    "overnight_stays",
    "slope",
)

SITE = "data/site/"
NOE_2014 = ".local/noe_wind_2014/"
_BUNDLE_2024 = ".local/zoning_data/noe_wind_2024/"
B24 = dict(
    obs=_BUNDLE_2024 + "01_observed_decision/",
    res=_BUNDLE_2024 + "02_resource_cost_inputs/",
    set=_BUNDLE_2024 + "03_distance_settlement_inputs/",
    env=_BUNDLE_2024 + "04_environmental_legal_context/",
    orn=_BUNDLE_2024 + "05_ornithology/",
    leg=_BUNDLE_2024 + "06_legacy_review/",
)
MOORS = B24["env"] + "moorinventar_at_v1-1_2025.zip/MoorinventarAT.gpkg#MoorinventarAT_v1"
VINEYARDS = B24["env"] + "noe_weinbau_fluren_epsg31259.zip"  # state 2026-03, no earlier one is available
ADDRESS_REGISTER = SITE + "gwr/GEBAEUDE.csv"  # BEV, buildings of Austria with their type, state 2022-04-03
AUSTRIA = SITE + "vgd/VGD_0.shp"  # BEV, cadastral municipalities of Austria

SOURCES_2014 = dict(
    zoning=SITE + "zones/Zonierung_noe.shp",
    elevation=SITE + "elevation/dhm_at_lamb_10m_2018.tif",
    leaf_type=SITE + "forest/2012/DLT_2012_020m_at_31287_d02/DLT_2012_020m_at_31287_d02.tif",
    running_waters=SITE + "water_bodies/Fliessgewaesser.shp",
    standing_waters=SITE + "water_bodies/StehendeGewaesser.shp",
    preservation=SITE + "preservation/RRU_REGROP_ELTPolygon_0.shp",  # state 2015-07-13
    # Areas protected later lie within older ones, so the state of 2023 equals that of 2013 (difference below 0.001 km²).
    protected_areas=tuple(
        SITE + f"schutzgebiete/WDPA_WDOECM_Dec2023_Public_AUT_shp-polygons_{i}.shp" for i in (1, 2, 3)
    )
    + (NOE_2014 + "natural_monuments_2014.gpkg", MOORS),
    alps_convention=SITE + "alps/alpsconvention.shp",
    clc=SITE + "clc/CLC_2018_AT.shp",  # GAP: 2018, not 2012
    airspace=SITE + "airspace/20231228LuftraumAT.kml",
    power_lines=SITE + "buildings/BAU_2700_STROMLEITUNG_L_0.shp",  # GAP: state 2023
    roads=SITE + "gip/gip_network_ogd.gpkg#EDGE_OGD",
    buildings_in_greenland=SITE + "landuse/Erhaltenswerte_gebaeude.shp",  # GAP: state 2023-11
    municipal_zoning=SITE + "landuse/Widmungen_noe.shp",  # GAP: state 2023-12
    address_register=ADDRESS_REGISTER,  # GAP: state 2022
    vineyards=VINEYARDS,  # GAP: state 2026
    # The register lacks turbines dismantled since; the table of IG Windkraft retrieved in 2023-12 has many of them.
    existing_turbines_register=B24["set"] + "noe_windkraftanlagen_verfahrensdaten_2026-10.zip",
    existing_turbines_igw=SITE + "AT_turbines/igwturbines.csv",
    # Zones of the BirdLife study of 2013-11-11, read from its maps, without the bird reserves. Derivation: make_layers.py in the same folder.
    birdlife=NOE_2014 + "birdlife_zoning_2013.gpkg",
    overnight_stays=B24["env"] + "noe_gemeinden_gkz.gpkg",
    overnight_stays_table=B24["env"] + "noe_uebernachtungen_gemeinden_2012-2025.xlsx",
    austria=AUSTRIA,
)

UBA_2024 = B24["env"] + "naturschutzgebiete_2024.zip/SG_AT_2024_v_April.gpkg"

# The file of the 2014 zones consists of about 23,000 separate dots. They are joined by widening them by this distance
# and narrowing the result again; the zones then cover 278 km². 60 to 100 m gives 273 to 281 km².
ZONING_GAP_2014_M = 80

STUDIES = {
    "lower_austria_wind_2014": dict(
        **WIND,
        legal_reference="LGBl. 8001/1-0",
        zoning_gap_m=ZONING_GAP_2014_M,
        output_key="2014",
        turbines=TURBINES_2014,
        existing_turbines_before=2014,
        overnight_stays_year=2013,
        sources=SOURCES_2014,
        binary=BINARY,
        continuous=CONTINUOUS,
    ),
    # The 2014 decision valued with modern turbines (former runtime label "modern").
    "lower_austria_wind_2014_modern": dict(
        **WIND,
        legal_reference="LGBl. 8001/1-0",
        zoning_gap_m=ZONING_GAP_2014_M,
        output_key="modern",
        turbines=TURBINES_MODERN,
        existing_turbines_before=2014,
        overnight_stays_year=2013,
        sources=SOURCES_2014,
        binary=BINARY,
        continuous=CONTINUOUS,
    ),
    "lower_austria_wind_2024": WIND
    | dict(
        legal_reference="LGBl. 47/2024",
        output_key="lower_austria_wind_2024",
        # Confirmed by the owner (2026-12-12); V162 added by owner decision 2026-12-13.
        turbines=TURBINES_2024,
        # Owner decision 2026-12-12: register sites with a permit before 2024 count as stock,
        # because the permit was known at planning time.
        existing_turbines_before=2024,
        # Owner decision 2026-12-12: real costs in 2023 prices. Sources and derivation: STUDIES.md, section 7.
        economics=dict(
            discount_rate=0.044,
            lifetime_a=25,
            om_fixed_eur_per_kw_a=30.0,
            om_variable_eur_per_kwh=0.0064,
            bos_cost_share=0.3,
            grid_connect_cost_eur_per_kw=0.0,
        ),
        # Replaces cleo's cost model, which ends in 2016.
        turbine_cost_eur_per_kw={
            "Enercon.E138.3500": 1710.0,
            "Enercon.E160.5560": 1580.0,
            "Vestas.V150.4200": 1720.0,
            "Vestas.V162.6200": 1500.0,
        },
        overnight_stays_year=2023,
        leaf_type_codes=dict(broadleaved=(3, 4), coniferous=(2,)),
        sources=dict(
            # Owner decision 2026-12-12: the full 2024 zoning (P20) counts as chosen.
            zoning=B24["obs"] + "wind_zones_2024_epsg31259.zip",
            elevation=B24["res"] + "ogd-10m-at.zip/dhm_at_lamb_10m_2018.tif",
            # CLCplus Backbone 2023 (10 m, images of 2022-10 to 2024-03). Owner decision 2026-12-13.
            leaf_type=B24["env"] + "clcplus_backbone_2023_10m_noe.tif",
            running_waters=B24["env"] + "Routen_v16.zip",
            standing_waters=B24["env"] + "stehendeGewaesser_v16.zip",
            # GAP: programmes in force in 2026-10 (thirteen of twenty regions), not the draft of 2023 the planners used.
            # Owner decision 2026-12-13.
            preservation=B24["env"] + "noe_regrop_elt_2026-10.zip",
            # Owner decision 2026-12-12: Umweltbundesamt 2024 (matches WDPA at Jaccard 0.995 in NÖ).
            protected_areas=tuple(
                f"{UBA_2024}#{layer}_AT_2024"
                for layer in ("NP", "BP", "ESG_FFH", "ESG_VSR", "NSG", "LSG", "GLT", "NAP", "S", "RAMSAR", "NDKM")
            )
            + (MOORS,),
            vineyards=VINEYARDS,
            address_register=ADDRESS_REGISTER,
            alps_convention=B24["leg"] + "alpine_convention_perimeter.zip",
            clc=B24["env"] + "CLC_2018_AT_clip.zip",
            airspace=SITE + "airspace/20231228LuftraumAT.kml",
            power_lines=B24["set"] + "DLM_2000_BAUTEN_20240507.zip/BAU_2700_STROMLEITUNG_L.shp",
            roads=B24["set"] + "B_gip_network_ogd.zip/gip_network_ogd.gpkg#EDGE_OGD",
            buildings_in_greenland=SITE + "landuse/Erhaltenswerte_gebaeude.shp",
            # State 2023-12, before the decision. The planners used the state of 2021-12-31.
            municipal_zoning=SITE + "landuse/Widmungen_noe.shp",
            # Special building land with higher protection (schools, hospitals, care homes), state 2020-12-31.
            # The planning department (RU7) used this selection for the 2024 amendment. Not published.
            sensitive_building_land=B24["set"] + "BS_20201231_Selektion.shp.zip",
            # Owner decision 2026-12-12: NÖ procedure register, DAT_BESCH < 2024 (866 sites).
            existing_turbines_register=B24["set"] + "noe_windkraftanlagen_verfahrensdaten_2026-10.zip",
            existing_turbines_elsewhere=B24["set"] + "igwindkraft_turbines_2026-12-12.csv",
            birdlife=B24["orn"] + "Birdlife_Zonierung_Wind_NOE_2024.zip",
            # Municipal boundaries from the 2014 study (all 573 codes match) with the figures of the state.
            overnight_stays=B24["env"] + "noe_gemeinden_gkz.gpkg",
            overnight_stays_table=B24["env"] + "noe_uebernachtungen_gemeinden_2012-2025.xlsx",
            austria=AUSTRIA,
            # Austro Control, 24 areas, in force in this form since 2022. Offered since 2026-12-13 (owner decision).
            military_low_flight_routes=".local/austro_control/military_low_flight_routes_2026-12-13.geojson",
            # Connectivity of red deer habitat (ConEn), cell average. Offered since 2026-12-13 (owner decision).
            connectivity_red_deer=B24["env"] + "conen_connectivity_red_deer_100m.tif",
            # Structural connectivity of forest habitats (ConEn, ILEN), weighted by Red List threat status. The name
            # habitat_forest is kept for comparability with earlier runs. Offered since 2026-12-13 (owner decision).
            habitat_forest=B24["env"] + "conen_habitat_forest_100m.tif",
            # Further ConEn maps: structural connectivity of alpine and open-land habitats, and functional connectivity
            # (cumulative current) of the rock ptarmigan. Names kept as above.
            # Prepared but not offered: add a name to `continuous` to offer it.
            habitat_alpine=B24["env"] + "conen_habitat_alpine_100m.tif",
            habitat_open_land=B24["env"] + "conen_habitat_open_land_100m.tif",
            habitat_rock_ptarmigan=B24["env"] + "conen_habitat_rock_ptarmigan_100m.tif",
        ),
        # Owner decisions 2026-12-12:
        # - overnight_stays uses 2023, the last full year before the decision;
        # - the distance to special building land with higher protection is added.
        # Owner decisions 2026-12-13: the average connectivity of red deer habitat and the forest habitats are added.
        binary=BINARY + ("birdlife_keep_free", "military_low_flight_routes"),
        continuous=CONTINUOUS + ("connectivity_red_deer", "distance_sensitive_building_land", "habitat_forest"),
        # Further candidates from VARIABLE_INVENTORY.md, not in the first model. The data is in the bundle.
        candidates=dict(
            flood_discharge_areas_hq100=B24["env"] + "noe_hyd_hw100_epsg31259.zip",
            groundwater_and_water_protection=B24["env"] + "noe_schutz_schongebiete_epsg31259.zip",
            nature_monuments=B24["env"] + "noe_nature_monuments_rna_naturdenkmal_epsg31259.zip",
            unesco_world_heritage=B24["env"] + "noe_unesco_world_heritage_epsg31259.zip",
            wildlife_corridors=B24["env"] + "austria_wildlife_corridors_lrva_2022.zip",
            material_extraction_min212=B24["env"] + "noe_regrop_min212_epsg31259.zip",
            regional_green_zone_wien_umland=B24["env"] + "REGGZ_WUNO_epsg31259.zip",
        ),
    ),
}

# Sensitivity of the 2024 study to the yield: 26 % and 31.3 % below the gross yield. Basis: STUDIES.md, section 8.
# Run them only on request of the owner (decision 2026-12-13).
for _label, _loss_factor in (("yield_260", 0.74), ("yield_313", 0.687)):
    _study = STUDIES["lower_austria_wind_2024"]
    STUDIES[f"lower_austria_wind_2024_{_label}"] = _study | dict(
        output_key=f"{_study['output_key']}_{_label}", loss_factor=_loss_factor
    )

# 2024 with the zoning rule of the paper: a cell counts as zoned if a zone touches it. Red deer connectivity stays in
# the final model. Owner decision 2026-12-13.
STUDIES["lower_austria_wind_2024_paper"] = STUDIES["lower_austria_wind_2024"] | dict(
    output_key="lower_austria_wind_2024_paper",
    zoning_touch=True,
    protected=("min_lcoe", "connectivity_red_deer"),
)

# Test 2026-12-21 (owner request, small run): five further ConEn connectivity maps prepared, four of them offered to
# the model and not protected (red deer stays protected as in the paper study). No stage 1 for this key: the design
# matrix is the one of lower_austria_wind_2024_paper plus the five columns, averaged to the cells with the stage-1
# cell average (`scow.spatial._cell_average`), restricted to the 482,015 cells with values in all five maps (the
# paper study has 482,529; the maps end at the Lower Austrian border). Stage 1 for this key would not reproduce it.
_SPECIES = ("wolf", "brown_hare", "grey_partridge", "ground_squirrel", "capercaillie")
_paper = STUDIES["lower_austria_wind_2024_paper"]
STUDIES["lower_austria_wind_2024_species_test"] = _paper | dict(
    output_key="lower_austria_wind_2024_species_test",
    sources=_paper["sources"] | {f"connectivity_{s}": B24["env"] + f"conen_connectivity_{s}_100m.tif" for s in _SPECIES},
    # Capercaillie is not offered: almost no zoned cell has a value above 0, so its coefficient cannot be estimated
    # (first test run stopped, 2026-12-21).
    continuous=_paper["continuous"] + tuple(f"connectivity_{s}" for s in _SPECIES if s != "capercaillie"),
)

# Full run 2026-12-21 (owner decision): red deer, wolf, brown hare, grey partridge and ground squirrel are all offered,
# none is protected; only min_lcoe stays protected. Capercaillie is left out (cannot be estimated, see above).
STUDIES["lower_austria_wind_2024_species"] = STUDIES["lower_austria_wind_2024_species_test"] | dict(
    output_key="lower_austria_wind_2024_species",
    protected=("min_lcoe",),
)

# Base specification of 2024: the zoning rule of the paper, without any ConEn habitat or connectivity map (owner
# decision 2026-12-21). Base for social costs and avoidance costs, since the planners did not use these maps; the
# species study extends it. No stage 1 for this key: the design matrix is the one of lower_austria_wind_2024_species
# without the ConEn columns, so the cells are the same (482,015). Stage 1 for this key would keep more cells.
STUDIES["lower_austria_wind_2024_base"] = _paper | dict(
    output_key="lower_austria_wind_2024_base",
    continuous=tuple(v for v in _paper["continuous"] if v not in ("connectivity_red_deer", "habitat_forest")),
    protected=("min_lcoe",),
)
