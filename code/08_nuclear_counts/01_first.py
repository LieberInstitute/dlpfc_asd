from pyhere import here
import pandas as pd
import geopandas as gpd

sample_path = here(
    'code', '01b_spaceranger_clean_probset', 'sample-list-21-03.txt'
)
tissue_positions_path = here(
    'processed-data', '01b_spaceranger_clean_probeset', '{}', 'outs',
    'spatial', 'tissue_positions.csv'
)
scale_factors_path = here(
    'processed-data', '01b_spaceranger_clean_probeset', '{}', 'outs',
    'spatial', 'scalefactors_json.json'
)
nuclear_path = here(
    'processed-data', '01b_spaceranger_clean_probeset', 'segmentation', '{}',
    'outs', 'nucleus_segmentations.geojson'
)

sample_id = list(pd.read_csv(sample_path, header = None, sep = '\t').iloc[:,0])[0]

#   Read in Visium spots as a GeoDataFrame consisting of Points
spot_df = pd.read_csv(str(tissue_positions_path).format(sample_id))
spot_gdf = gpd.GeoDataFrame(
    spot_df,
    #   Careful here-- need to verify this is the correct orientation!
    geometry = gpd.points_from_xy(
        spot_df['pxl_row_in_fullres'], spot_df['pxl_col_in_fullres']
    )
)

nuc_gdf = gpd.read_file(str(nuclear_path).format(sample_id))