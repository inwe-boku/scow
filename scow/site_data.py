# %% imports
import logging

import geopandas as gpd
import pandas as pd


def process_tourism(data_path):

    # read geodata on austrian municipalities
    austria = gpd.read_file(data_path / 'vgd' / 'vgd_oesterreich.shp')
    austria = austria[['GKZ', 'PG', 'BL', 'geometry']].dissolve(by='GKZ')
    austria.reset_index(inplace=True)
    austria['GKZ'] = austria['GKZ'].astype('int')

    # process tourism data
    stays = pd.read_excel(data_path / 'tourism' / 'Tabelle 30 GEH 2018.xlsx',
                          header=[0, 1, 2, 3], skiprows=[0, 5, 6], na_values=['GEH'])
    stays = stays.loc[~stays.iloc[:, 0].isna(), :]
    stays = stays.loc[[not isinstance(e, str) for e in stays.iloc[:, 0]], :]

    col = pd.DataFrame.from_records(data=stays.columns.to_flat_index())
    col = col.replace({"-\n": "", "\n": " ", " ": ""}, regex=True)
    for i in range(0, 4):
        col.loc[col[i].str.contains('Unnamed'), i] = ''

    col = [col.loc[row, :].str.cat(sep=' ').strip() for row in col.index]

    winter = 'WINTERSAISON2017/2018 ÜBERNACHTUNGEN INSGESAMT'
    summer = 'SOMMERSAISON2018 ÜBERNACHTUNGEN INSGESAMT'

    stays.columns = col
    stays['GEM.KENNZIFFER'] = stays['GEM.KENNZIFFER'].astype('int')
    stays[winter] = stays[[winter]].replace('-', 0).astype('float')
    stays[summer] = stays[[summer]].astype('float').fillna(0)
    stays['overnight_stays'] = stays[[winter, summer]].sum(axis=1)

    # merge overnight stays into municipality-geodata
    geostays = austria.merge(stays[['GEM.KENNZIFFER', 'overnight_stays']], left_on='GKZ', right_on='GEM.KENNZIFFER',
                             how='left')
    geostays['overnight_stays'] = geostays['overnight_stays'].fillna(0)
    # geostays.to_file(ROOTDIR / 'data/tourism/overnight_stays.shp')

    logging.info('Touristic overnight stays preprocessed')
    return geostays

# %% data dict for Austrian data
def generate_data_dict(data_path, wdpa_date="Mar2024", country="AUT"):
    data_dict = {
        'bev_bauten.zip':
            [data_path / 'buildings',
             'https://data.bev.gv.at/download/DLM/DLM_20230125/DLM_2000_BAUTEN_20230125.zip'],
        'rnj_power_curve_000-smooth.csv':
            [data_path / 'power_curves',
             'https://raw.githubusercontent.com/renewables-ninja/vwf/master/power_curves/Wind%20Turbine%20Power%20Curves%20%7E%205%20(0.01ms%20with%200.00%20w%20smoother).csv'],
        'oep_wind_turbine_library.zip':
            [data_path / 'power_curves',
             "https://openenergy-platform.org/api/v0/schema/supply/tables/wind_turbine_library/rows/?form=datapackage"],
        'vgd_oesterreich.zip':
            [data_path / 'vgd',
             "https://data.bev.gv.at/download/Verwaltungsgrenzen/shp/20211001/VGD_Oesterreich_gst_20211001.zip"],
        'CLC_2018_AT.zip':
            [data_path / 'clc',
             'https://docs.umweltbundesamt.at/s/beBw8fmwyCMA2ga/download/CLC_2018_AT_clip.zip'],
        'gridkit_europe.zip':
            [data_path / 'grid',
             'https://zenodo.org/record/47317/files/gridkit_euorpe.zip?download=1'],
        # WARNING: Zonierung_noe.shp must be the 2014 P19 zoning layer (RRU_WIND_ZONEN_P19),
        # which is byte-for-byte identical to the locally staged RRU_WIND_ZONEN_P19Polygon_0.*
        # files. The P19 WFS endpoint is no longer online. The active URL below serves the
        # current P20 layer (RRU_WIND_ZONEN_P20_ROG14), which is a different geometry and must
        # NOT be used as a substitute for the 2014 baseline. Do not re-download this entry
        # from the active URL; obtain Zonierung_noe.shp from the locally staged P19 source.
        'Zonierung_noe.zip':
            [data_path / 'zones',
             # "https://sdi.noe.gv.at/at.gv.noe.geoserver/OGD/wfs?request=GetFeature&version=1.1.0&typeName=OGD:RRU_WIND_ZONEN_P19&srsName=EPSG:31259&outputFormat=shape-zip&format_options=CHARSET:UTF-8"],  # 2014 P19 baseline — no longer online
             "https://sdi.noe.gv.at/at.gv.noe.geoserver/OGD/wfs?request=GetFeature&version=1.1.0&typeName=OGD:RRU_WIND_ZONEN_P20_ROG14&srsName=EPSG:31259&outputFormat=shape-zip&format_options=CHARSET:UTF-8"],  # current P20 layer — WRONG for 2014 baseline
        'B_gip_network_ogd.zip':
            [data_path / 'gip',
             'https://open.gip.gv.at/ogd/B_gip_network_ogd.zip'],
        'Fliessgewaesser.zip':
            [data_path / 'water_bodies',
             'https://docs.umweltbundesamt.at/s/YkgTDiDs9DPstCJ/download/Routen_v16.zip'],
        'StehendeGewaesser.zip':
            [data_path / 'water_bodies',
             'https://docs.umweltbundesamt.at/s/t4jHoXmrwrsjnea/download/stehendeGewaesser_v16.zip', ],
        'Adressregister.zip':
            [data_path / 'gwr',
             'https://data.bev.gv.at/download/Adressregister/Archiv_Adressregister/Adresse_Relationale_Tabellen_Stichtagsdaten_20220403.zip'],
        'elevation.zip':
            [data_path / 'elevation',
             'https://gis.ktn.gv.at/OGD/Geographie_Planung/ogd-10m-at.zip'],
        'Widmungen_noe.zip':
            [data_path / 'landuse',
             'https://sdi.noe.gv.at/at.gv.noe.geoserver/OGD/wfs?request=GetFeature&version=1.1.0&typeName=OGD:RRU_WI_HUELLE&srsName=EPSG:31259&outputFormat=shape-zip&format_options=CHARSET:UTF-8'],
        'wald_aut.zip':
            [data_path / 'forest',
             'https://docs.umweltbundesamt.at/s/m46gNNrsMBTgCt9/download/2_FOR_HRL_forest_2015.zip'],
        'Erhaltenswerte_gebaeude.zip':
            [data_path / 'landuse',
             'https://sdi.noe.gv.at/at.gv.noe.geoserver/OGD/wfs?request=GetFeature&version=1.1.0&typeName=OGD:RRU_WI_GEB&srsName=EPSG:31259&outputFormat=shape-zip&format_options=CHARSET:UTF-8'],
        # find latest download-link at: https://www.austrocontrol.at/piloten/vor_dem_flug/aim_produkte/luftraumstruktur
        'LuftraumAT.kmz':
            [data_path / 'airspace',
             'https://www.austrocontrol.at/jart/prj3/ac/data/dokumente/20260319LuftraumAT_2026-01-23_080116.kmz'],
        'alpsconvention.zip':
            [data_path / 'alps',
             'https://maps.eurac.edu/geoserver/ows?format_options=charset%3AUTF-8&outputFormat=SHAPE-ZIP&request=GetFeature&service=WFS&srs=EPSG%3A32632&typename=geonode%3Aalpineconvention_2f19551311fb14f3075b85124055c19d&version=1.0.0'],
             # 'https://www.atlas.alpconv.org/geoserver/ows?service=WFS&version=1.0.0&request=GetFeature&typename=geonode%3AAlpine_Convention_Perimeter_2018_v2&outputFormat=SHAPE-ZIP&srs=EPSG%3A3034&format_options=charset%3AUTF-8'],
        # find latest download link at: https://www.protectedplanet.net/country/AUT
        f'wdpa_{country}.zip':
            [data_path / 'schutzgebiete',
             f'https://d1gam3xoknrgr2.cloudfront.net/current/WDPA_WDOECM_{wdpa_date}_Public_{country}_shp.zip'],
        'Regionale_Raumordnung.zip':
            [data_path / 'preservation',
             'https://sdi.noe.gv.at/at.gv.noe.geoserver/OGD/wfs?request=GetFeature&version=1.1.0&typeName=OGD:RRU_REGROP_ELT&srsName=EPSG:31259&outputFormat=shape-zip&format_options=CHARSET:UTF-8']
    }

    return data_dict
