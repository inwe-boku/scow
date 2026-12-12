"""Study definitions as plain data.

Every study names its observed decision, turbine set, cutoff year for
existing turbines and model variables. For each variable it gives the
operation, the source and, where needed, a column or filter. Source paths
are relative to the study's ``data_root``.

Operations:
    raster    read a raster onto the atlas grid
    burn      rasterise vector features as 0/1
    value     rasterise a numeric column of vector features
    distance  burn the features, then compute the distance to them in km
    derived   computed from other layers or by cleo (see ``note``)

``None`` as a source means that no usable data exists yet.

This module only describes the studies. Stage 1 does not read it yet.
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

WIND = dict(
    region="Niederösterreich",
    crs="EPSG:31287",
    loss_factor=0.71197,
    economics=dict(
        discount_rate=0.05,
        lifetime_a=25,
        om_fixed_eur_per_kw_a=20.0,
        om_variable_eur_per_kwh=0.008,
        bos_cost_share=0.3,
        grid_connect_cost_eur_per_kw=0.0,
    ),
)

# Category filters on the municipal zoning layer (field WIDMUNG), as used in 2014.
RESIDENTIAL = ("Bauland Wohn- oder Mischnutzung", "Bauland Wohn- oder Mischnutzung nachhaltig")
OTHER_BUILDING = ("Bauland Betriebsnutzung", "Bauland-Sondergebiet", "Bauland-Kerngebiet Handelseinrichtungen")
GREENLAND = ("Grünland-Campingplatz", "Grünland-Kleingarten", "Grünland-land- und forstwirtschaftliche Hofstelle")

STUDIES = {
    "lower_austria_wind_2014": dict(
        **WIND,
        legal_reference="LGBl. 8001/1-0",
        data_root="data/site",
        output_key="2014",
        zoning="zones/Zonierung_noe.shp",
        turbines=TURBINES_2014,
        existing_turbines_before=2015,
        binary={
            "airports_buff": ("derived", "clc/CLC_2018_AT.shp", "CLC 124 joined with Austro Control airports, fixed buffers per airport"),
            "alps_convention": ("burn", "alps/alpsconvention.shp"),
            "broadleaved": ("derived", "forest/2015/DLT_2015_020m_at_31287_d02/DLT_2015_020m_at_31287_d02.tif", "DLT == 1"),
            "coniferous": ("derived", "forest/2015/DLT_2015_020m_at_31287_d02/DLT_2015_020m_at_31287_d02.tif", "DLT == 2"),
            "important_bird_areas": ("burn", "iba/Europe_KBA.shp", "restricted: BirdLife International"),
            "pastures": ("derived", None, "cleo CLC category 231"),
            "preservation": ("burn", "preservation/RRU_REGROP_ELTPolygon_0.shp"),
            "protected_areas": ("burn", "schutzgebiete/*.shp", "WDPA Dec2023"),
            "restricted_military_areas": ("burn", "airspace/*.kml", "layer 'Restricted areas military (R)', newest file"),
            "water_bodies": ("burn", "water_bodies/{Fliessgewaesser,StehendeGewaesser}.shp"),
        },
        continuous={
            "distance_buildings_in_greenland": ("distance", "landuse/Erhaltenswerte_gebaeude.shp"),
            "distance_existing_turbines": ("distance", "AT_turbines/igwturbines.csv", "IG Windkraft, Jahr < existing_turbines_before"),
            "distance_greenland_zonings": ("distance", "landuse/Widmungen_noe.shp", GREENLAND),
            "distance_other_building_land": ("distance", "landuse/Widmungen_noe.shp", OTHER_BUILDING),
            "distance_power_lines": ("distance", "buildings/BAU_2700_STROMLEITUNG_L_0.shp"),
            "distance_residential_buildings": ("distance", "landuse/Widmungen_noe.shp", RESIDENTIAL),
            "distance_roads": ("distance", "gip/", "GIP network"),
            "elevation": ("raster", "elevation/dhm_at_lamb_10m_2018.tif"),
            "min_lcoe": ("derived", None, "cleo: GWA wind resource, turbines, economics"),
            "overnight_stays": ("value", "tourism/Naechtigungen.shp", "column Naechtigun; restricted: Statistik Austria"),
            "slope": ("derived", "elevation/dhm_at_lamb_10m_2018.tif", "degrees from elevation"),
            "tree_cover_density": ("raster", "forest/2015/TCD_2015_020m_at_31287_d02/TCD_2015_020m_at_31287_d02.tif"),
        },
        interactions=(
            "protected_areas:important_bird_areas",
            "tree_cover_density:broadleaved",
            "tree_cover_density:coniferous",
        ),
        protected=("min_lcoe",),
    ),
    "lower_austria_wind_2024": dict(
        **WIND,
        legal_reference="LGBl. 47/2024",
        data_root=".local/zoning_data/noe_wind_2024",
        output_key="lower_austria_wind_2024",
        # TEST ONLY: economics as in 2014. Not acceptable for the real study; needs 2024 cost parameters.
        # Owner decision 2026-12-12: the full 2024 zoning (P20) counts as chosen, including retained 2014 zones.
        # Prior zoning (P19) is a sensitivity check only, not part of the social-cost sum.
        zoning="01_observed_decision/wind_zones_2024_epsg31259.zip",
        # Confirmed by the owner (2026-12-12).
        turbines=TURBINES_MODERN,
        # Owner decision 2026-12-12: turbines with a permit before the decision year count as stock,
        # because the permit was known at planning time.
        existing_turbines_before=2024,
        binary={
            "airports_buff": ("derived", "04_environmental_legal_context/CLC_2018_AT_clip.zip", "as 2014; airports from LuftraumAT_2026-01-23 kmz"),
            "alps_convention": ("burn", "06_legacy_review/alpine_convention_perimeter.zip"),
            # GAP: forest leaf type exists only for 2015 (HRL 2018 not downloaded).
            "broadleaved": ("derived", "06_legacy_review/2_FOR_HRL_forest_2015.zip", "DLT 2015 == 1"),
            "coniferous": ("derived", "06_legacy_review/2_FOR_HRL_forest_2015.zip", "DLT 2015 == 2"),
            # NEW 2024: BirdLife zones that the amendment used as a criterion (field Typ).
            "birdlife_exclusion": ("burn", "05_ornithology/Birdlife_Zonierung_Wind_NOE_2024.zip", "Typ == 'AZ'"),
            "birdlife_precaution": ("burn", "05_ornithology/Birdlife_Zonierung_Wind_NOE_2024.zip", "Typ == 'VZ'"),
            "pastures": ("derived", None, "cleo CLC category 231"),
            "preservation": ("burn", "06_legacy_review/noe_regrop_elt_preservation_epsg31259.zip"),
            # Owner decision 2026-12-12: Umweltbundesamt 2024. In NÖ it matches WDPA at Jaccard 0.995.
            "protected_areas": ("burn", "04_environmental_legal_context/naturschutzgebiete_2024.zip", "areal layers NP, BP, ESG_FFH, ESG_VSR, NSG, LSG, GLT, NAP, S, RAMSAR"),
            "restricted_military_areas": ("burn", "04_environmental_legal_context/LuftraumAT_2026-01-23_080116.kmz", "layer 'Restricted areas military (R)'"),
            "water_bodies": ("burn", "04_environmental_legal_context/{Routen_v16,stehendeGewaesser_v16}.zip"),
        },
        continuous={
            "distance_buildings_in_greenland": ("distance", "03_distance_settlement_inputs/noe_erhaltenswerte_gebaeude_rru_wi_geb_epsg31259.zip"),
            # Owner decision 2026-12-12: NÖ procedure register, which reflects the authority's knowledge.
            # DAT_BESCH < 2024 selects 866 sites: 813 'Errichtet', 51 'Genehmigt', 2 'Abgebaut' (status as of 2026-10).
            "distance_existing_turbines": ("distance", "03_distance_settlement_inputs/noe_windkraftanlagen_verfahrensdaten_2026-10.zip", "DAT_BESCH < existing_turbines_before"),
            # GAP: the zoning-hull file is the 2025-08 state, not 2024.
            "distance_greenland_zonings": ("distance", "03_distance_settlement_inputs/noe_widmungshuellen_rru_wi_huelle_epsg31259.zip", GREENLAND),
            "distance_other_building_land": ("distance", "03_distance_settlement_inputs/noe_widmungshuellen_rru_wi_huelle_epsg31259.zip", OTHER_BUILDING),
            "distance_power_lines": ("distance", "03_distance_settlement_inputs/DLM_2000_BAUTEN_20240507.zip", "layer BAU_2700_STROMLEITUNG_L"),
            "distance_residential_buildings": ("distance", "03_distance_settlement_inputs/noe_widmungshuellen_rru_wi_huelle_epsg31259.zip", RESIDENTIAL),
            "distance_roads": ("distance", "03_distance_settlement_inputs/B_gip_network_ogd.zip", "GIP network"),
            "elevation": ("raster", "02_resource_cost_inputs/ogd-10m-at.zip", "same DEM as 2014"),
            "min_lcoe": ("derived", None, "cleo: GWA wind resource, turbines, economics"),
            "slope": ("derived", "02_resource_cost_inputs/ogd-10m-at.zip", "degrees from elevation"),
            "tree_cover_density": ("raster", "06_legacy_review/2_FOR_HRL_forest_2015.zip", "TCD 2015"),
        },
        interactions=(
            "tree_cover_density:broadleaved",
            "tree_cover_density:coniferous",
        ),
        protected=("min_lcoe",),
        # Owner decision 2026-12-12: overnight_stays is left out of the first 2024 model (no 2024 data).
        # Further candidates from VARIABLE_INVENTORY.md. They are not in the first model;
        # add them selectively. The data is in the bundle.
        candidates={
            "flood_discharge_areas_hq100": "04_environmental_legal_context/noe_hyd_hw100_epsg31259.zip",
            "groundwater_and_water_protection": "04_environmental_legal_context/noe_schutz_schongebiete_epsg31259.zip",
            "nature_monuments": "04_environmental_legal_context/noe_nature_monuments_rna_naturdenkmal_epsg31259.zip",
            "unesco_world_heritage": "04_environmental_legal_context/noe_unesco_world_heritage_epsg31259.zip",
            "wildlife_corridors": "04_environmental_legal_context/austria_wildlife_corridors_lrva_2022.zip",
            "wine_growing_areas": "04_environmental_legal_context/noe_weinbau_fluren_epsg31259.zip",
            "material_extraction_min212": "04_environmental_legal_context/noe_regrop_min212_epsg31259.zip",
            "regional_green_zone_wien_umland": "04_environmental_legal_context/REGGZ_WUNO_epsg31259.zip",
        },
    ),
}
