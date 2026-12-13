"""Study definitions as plain data.

A study names:
- its observed decision (``sources["zoning"]``);
- the turbine set and the cutoff year for existing turbines;
- the source of every input layer;
- the model terms.

Stage 1 (``scow/spatial.py``) builds each model term from these sources
with one explicit function per term family.

Source paths are relative to the study's ``data_root``. A path through an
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

BINARY_2014 = (
    "airports_buff",
    "alps_convention",
    "important_bird_areas",
    "protected_areas:important_bird_areas",
    "pastures",
    "preservation",
    "protected_areas",
    "restricted_military_areas",
    "water_bodies",
)
CONTINUOUS_2014 = (
    # Shares of the cell, not yes/no. They replace tree cover density and its interactions (owner decisions 2026-12-13).
    "broadleaved",
    "coniferous",
    "distance_buildings_in_greenland",
    "distance_existing_turbines",
    "distance_greenland_zonings",
    "distance_other_building_land",
    "distance_power_lines",
    "distance_residential_buildings",
    "distance_roads",
    "elevation",
    "min_lcoe",
    "overnight_stays",
    "slope",
)

SOURCES_2014 = dict(
    zoning="zones/Zonierung_noe.shp",
    elevation="elevation/dhm_at_lamb_10m_2018.tif",
    leaf_type="forest/2015/DLT_2015_020m_at_31287_d02/DLT_2015_020m_at_31287_d02.tif",
    running_waters="water_bodies/Fliessgewaesser.shp",
    standing_waters="water_bodies/StehendeGewaesser.shp",
    preservation="preservation/RRU_REGROP_ELTPolygon_0.shp",
    protected_areas=tuple(
        f"schutzgebiete/WDPA_WDOECM_Dec2023_Public_AUT_shp-polygons_{i}.shp" for i in (1, 2, 3)
    ),
    alps_convention="alps/alpsconvention.shp",
    clc="clc/CLC_2018_AT.shp",
    airspace="airspace/20231228LuftraumAT.kml",
    power_lines="buildings/BAU_2700_STROMLEITUNG_L_0.shp",
    roads="gip/gip_network_ogd.gpkg#EDGE_OGD",
    buildings_in_greenland="landuse/Erhaltenswerte_gebaeude.shp",
    municipal_zoning="landuse/Widmungen_noe.shp",
    # IG Windkraft table (retrieved 2023-12) joined to BEV turbine points.
    existing_turbines_igw="AT_turbines/igwturbines.csv",
    existing_turbines_bev="buildings/BAU_2200_BETRIEB_P_0.shp",
    important_bird_areas="iba/Europe_KBA.shp",  # restricted: BirdLife International
    overnight_stays="tourism/Naechtigungen.shp",  # restricted: Statistik Austria
)

B24 = dict(
    obs="01_observed_decision/",
    res="02_resource_cost_inputs/",
    set="03_distance_settlement_inputs/",
    env="04_environmental_legal_context/",
    orn="05_ornithology/",
    leg="06_legacy_review/",
)
UBA_2024 = B24["env"] + "naturschutzgebiete_2024.zip/SG_AT_2024_v_April.gpkg"

# The file of the 2014 zones consists of about 23,000 separate dots. They are joined by widening them by this distance
# and narrowing the result again; the zones then cover 278 km². 60 to 100 m gives 273 to 281 km².
ZONING_GAP_2014_M = 80

STUDIES = {
    "lower_austria_wind_2014": dict(
        **WIND,
        legal_reference="LGBl. 8001/1-0",
        data_root="data/site",
        zoning_gap_m=ZONING_GAP_2014_M,
        output_key="2014",
        turbines=TURBINES_2014,
        existing_turbines_before=2015,
        sources=SOURCES_2014,
        binary=BINARY_2014,
        continuous=CONTINUOUS_2014,
    ),
    # The 2014 decision valued with modern turbines (former runtime label "modern").
    "lower_austria_wind_2014_modern": dict(
        **WIND,
        legal_reference="LGBl. 8001/1-0",
        data_root="data/site",
        zoning_gap_m=ZONING_GAP_2014_M,
        output_key="modern",
        turbines=TURBINES_MODERN,
        existing_turbines_before=2015,
        sources=SOURCES_2014,
        binary=BINARY_2014,
        continuous=CONTINUOUS_2014,
    ),
    "lower_austria_wind_2024": WIND
    | dict(
        legal_reference="LGBl. 47/2024",
        data_root=".local/zoning_data/noe_wind_2024",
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
                for layer in ("NP", "BP", "ESG_FFH", "ESG_VSR", "NSG", "LSG", "GLT", "NAP", "S", "RAMSAR")
            ),
            # State 2026-03. A 2024 state is not available.
            vineyards=B24["env"] + "noe_weinbau_fluren_epsg31259.zip",
            alps_convention=B24["leg"] + "alpine_convention_perimeter.zip",
            clc=B24["env"] + "CLC_2018_AT_clip.zip",
            airspace=B24["env"] + "LuftraumAT_2026-01-23_080116.kmz",
            power_lines=B24["set"] + "DLM_2000_BAUTEN_20240507.zip/BAU_2700_STROMLEITUNG_L.shp",
            roads=B24["set"] + "B_gip_network_ogd.zip/gip_network_ogd.gpkg#EDGE_OGD",
            buildings_in_greenland=B24["set"] + "noe_erhaltenswerte_gebaeude_rru_wi_geb_epsg31259.zip",
            # GAP: state 2025-08, not 2024.
            municipal_zoning=B24["set"] + "noe_widmungshuellen_rru_wi_huelle_epsg31259.zip",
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
            # Connectivity of red deer habitat (ConEn), cell average. Offered since 2026-12-13 (owner decision).
            connectivity_red_deer=B24["env"] + "conen_connectivity_red_deer_100m.tif",
            # Location of forest habitats, over several species (ConEn). Offered since 2026-12-13 (owner decision).
            habitat_forest=B24["env"] + "conen_habitat_forest_100m.tif",
            # Further ConEn maps: habitat locations, and connectivity for the rock ptarmigan.
            # Prepared but not offered: add a name to `continuous` to offer it.
            habitat_alpine=B24["env"] + "conen_habitat_alpine_100m.tif",
            habitat_open_land=B24["env"] + "conen_habitat_open_land_100m.tif",
            habitat_rock_ptarmigan=B24["env"] + "conen_habitat_rock_ptarmigan_100m.tif",
        ),
        # Owner decisions 2026-12-12:
        # - the BirdLife zones AZ and VZ replace important_bird_areas;
        # - overnight_stays uses 2023, the last full year before the decision;
        # - the distance to special building land with higher protection is added;
        # - vineyards are added: the methods report names them as a new conflict criterion.
        # Owner decisions 2026-12-13: the average connectivity of red deer habitat and the forest habitats are added.
        binary=(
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
        ),
        continuous=CONTINUOUS_2014 + ("connectivity_red_deer", "distance_sensitive_building_land", "habitat_forest"),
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
