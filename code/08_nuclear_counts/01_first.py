from pyhere import here
import pandas as pd
import geopandas as gpd
import json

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

sample_ids = list(pd.read_csv(sample_path, header = None, sep = '\t').iloc[:,0])

#   Fill in paths for this particular sample
sample_id = sample_ids[0]
tissue_positions_path = str(tissue_positions_path).format(sample_id)
nuclear_path = str(nuclear_path).format(sample_id)
scale_factors_path = str(scale_factors_path).format(sample_id)

#   Read in Visium spots as a GeoDataFrame consisting of Points
spot_df = pd.read_csv(tissue_positions_path)
spot_gdf = gpd.GeoDataFrame(
    spot_df,
    #   Careful here-- need to verify this is the correct orientation!
    geometry = gpd.points_from_xy(
        spot_df['pxl_row_in_fullres'], spot_df['pxl_col_in_fullres']
    )
)

#   Make the Visium spots have the correct radius (give them nonzero area)
with open(scale_factors_path, 'r') as f:
    scale_factors = json.load(f)

spot_gdf['geometry'] = spot_gdf.buffer(
    scale_factors['spot_diameter_fullres'] / 2
)

nuc_gdf = gpd.read_file(nuclear_path)