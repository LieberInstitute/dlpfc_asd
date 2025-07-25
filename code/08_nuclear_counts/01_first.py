from pyhere import here
import pandas as pd
import geopandas as gpd
import json
import os
import matplotlib.pyplot as plt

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
plot_dir = here('plots', '08_nuclear_counts')

os.makedirs(plot_dir, exist_ok = True)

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
        spot_df['pxl_col_in_fullres'], spot_df['pxl_row_in_fullres']
    )
)

#   Make the Visium spots have the correct radius (give them nonzero area)
with open(scale_factors_path, 'r') as f:
    scale_factors = json.load(f)

spot_gdf['geometry'] = spot_gdf.buffer(
    scale_factors['spot_diameter_fullres'] / 2
)

#   For some reason, the default CRS is 'EPSG:4326', which seems inappropriate
#   for flat 2D data like a Visium capture area / image. Force the CRS to be 
#   None and read in the nuclear segmentations
nuc_gdf = gpd.read_file(nuclear_path).set_crs(None, allow_override = True)

#   Plot spots and nuclear segmentations spatially (full capture area) to
#   ensure coordinate systems are properly aligned
fig, ax = plt.subplots()
spot_gdf['geometry'].plot(ax = ax, facecolor = 'none')
nuc_gdf['geometry'].plot(ax = ax, facecolor = 'blue', edgecolor = 'blue')
plt.gca().invert_yaxis()
plt.savefig(os.path.join(plot_dir, f'alignment_check_{sample_id}.png'))
plt.close('all')

a = gpd.sjoin(spot_gdf, nuc_gdf, how = 'inner', predicate = 'intersects')