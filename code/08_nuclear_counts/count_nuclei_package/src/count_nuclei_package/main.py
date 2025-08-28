
import argparse
from pyhere import here
import pandas as pd
import numpy as np
import geopandas as gpd
import json
import os
import matplotlib.pyplot as plt
import tifffile
import session_info

from .utils import overlay_plot, join_and_count

################################################################################
#   Parse arguments
################################################################################


parser = argparse.ArgumentParser(
    description="Count nuclei and related metrics within Visium spots."
)
parser.add_argument(
    '-s', '--spatial_dir', type=str, required=True,
    help='Path to the spatial output directory, created by spaceranger count, containing tissue_positions.csv and scalefactors_json.json'
)
parser.add_argument(
    '-n', '--nuclear_path', type=str, required=True,
    help='Path to the nuclear segmentations .geojson file created by spaceranger segment'
)
parser.add_argument(
    '-i', '--image_path', type=str, required=True,
    help='Path to the raw image .tif file used both for spaceranger segment and spaceranger count'
)
parser.add_argument(
    '-o', '--output_dir', type=str, required=True,
    help='Output directory for spot-level results'
)
parser.add_argument(
    '-p', '--plot_dir', type=str, required=False,
    help='Directory to save plots (defaults to output_dir if not specified)'
)
parser.add_argument(
    '-S', '--sample_id', type=str, required=True,
    help='Sample ID associated with the Visium data'
)

args = parser.parse_args()

# Set plot_dir to output_dir if not specified
if args.plot_dir is None:
    args.plot_dir = args.output_dir

# Set up file paths
tissue_positions_path = os.path.join(args.spatial_dir, 'tissue_positions.csv')
scale_factors_path = os.path.join(args.spatial_dir, 'scalefactors_json.json')
nuclear_path = args.nuclear_path
image_path = args.image_path
out_path = os.path.join(args.output_dir, f'{args.sample_id}.csv.gz')
plot_dir = args.plot_dir
sample_id = args.sample_id

os.makedirs(os.path.join(plot_dir, 'segmentation_check'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, 'alignment_check'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, '5_nucleus_spot'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, 'many_nuclei_spot'), exist_ok = True)
os.makedirs(args.output_dir, exist_ok = True)

################################################################################
#   Main
################################################################################

#   Read in Visium spots as a GeoDataFrame consisting of Points
spot_df = pd.read_csv(tissue_positions_path)
spot_gdf = gpd.GeoDataFrame(
    spot_df,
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
plt.savefig(os.path.join(plot_dir, 'alignment_check', f'{sample_id}.png'))
plt.close('all')

#   Define a subregion for plotting, centered at the center of all Visium spots
spot_bounds = spot_gdf.total_bounds
start = (
    int((spot_bounds[2] + spot_bounds[0] + 1000) / 2),
    int((spot_bounds[3] + spot_bounds[1] + 1000) / 2)
)

img = tifffile.imread(image_path)

overlay_plot(
    img = img,
    spot_gdf = spot_gdf,
    nuc_gdf = nuc_gdf,
    start = start,
    box_len = 1000,
    plot_path = os.path.join(plot_dir, 'segmentation_check', f'{sample_id}.png')
)

#   Spatial join, counting number of nuclei fully within each spot, touching
#   each spot, and having centroids within each spot, repectively
join_and_count(
    nuc_gdf, spot_gdf, predicate='within', col_name='num_nuclei_within'
)
join_and_count(
    nuc_gdf, spot_gdf, predicate='intersects', col_name='num_nuclei_intersect'
)

nuc_gdf['centroid'] = nuc_gdf['geometry'].centroid
join_and_count(
    nuc_gdf.set_geometry('centroid'), spot_gdf, predicate='within',
    col_name='num_nuclei_centroid_within'
)

#   Calculate the proportion of spot area covered by nuclei
over_gdf = gpd.overlay(nuc_gdf, spot_gdf, how = 'intersection')
over_gdf["intersection_area"] = over_gdf.geometry.area
over_area_gdf = (
    over_gdf
        .groupby("barcode")
        ["intersection_area"]
        .sum()
        .reset_index()
)
spot_gdf = spot_gdf.merge(over_area_gdf, on="barcode", how="left")
spot_gdf["nuclear_coverage"] = (spot_gdf["intersection_area"] / spot_gdf.geometry.area).fillna(0)
assert all(spot_gdf.loc[spot_gdf['num_nuclei_intersect'] == 0, 'nuclear_coverage'] == 0)

#   To verify counting of nuclei per spot worked, examine the first spot with
#   5 reported nuclei
overlay_plot(
    img = img,
    spot_gdf = spot_gdf,
    nuc_gdf = nuc_gdf,
    start = (
        spot_gdf
            .loc[spot_gdf['num_nuclei_within'] == 5, :]
            .iloc[[0], :]
            .total_bounds[:2]
            .astype(int)
    ),
    box_len = int(np.ceil(scale_factors['spot_diameter_fullres'])),
    plot_path = os.path.join(plot_dir, '5_nucleus_spot', f'{sample_id}.png')
)

#   Check spots with very many nuclei. What do they look like?
large_num_nuclei = int(spot_gdf['num_nuclei_within'].quantile(0.995))
overlay_plot(
    img = img,
    spot_gdf = spot_gdf,
    nuc_gdf = nuc_gdf,
    start = (
        spot_gdf
            .loc[spot_gdf['num_nuclei_within'] == large_num_nuclei, :]
            .iloc[[0], :]
            .total_bounds[:2]
            .astype(int)
    ),
    box_len = int(np.ceil(scale_factors['spot_diameter_fullres'])),
    plot_path = os.path.join(plot_dir, 'many_nuclei_spot', f'{sample_id}.png')
)

#   Clean up and export nuclei counts
spot_gdf['key'] = spot_gdf['barcode'] + '_' + sample_id
spot_gdf = spot_gdf.loc[
    : ,
    [
        'key', 'num_nuclei_within', 'num_nuclei_intersect',
        'num_nuclei_centroid_within', 'nuclear_coverage'
    ]
]
spot_gdf.to_csv(out_path, index = False)

session_info.show()
