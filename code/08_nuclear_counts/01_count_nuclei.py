from pyhere import here
import pandas as pd
import numpy as np
import geopandas as gpd
import json
import os
import matplotlib.pyplot as plt
import tifffile
import session_info

# sample_path = here(
#     'code', '01c_spaceranger_final_dataset', 'sample-list-21-03.txt'
# )
##read the final_dataset files
sample_files = [
    here('code', '01c_spaceranger_final_dataset', 'sample-list-25-09-08.txt'),
    here('code', '01c_spaceranger_final_dataset', 'sample-list-25-09-15.txt'),
    here('code', '01c_spaceranger_final_dataset', 'sample-list-25-09-19.txt')
]

sample_df = pd.concat(
    [pd.read_csv(f, header=None, sep='\t') for f in sample_files],
    ignore_index=True
) 
tissue_positions_path = here(
    'processed-data', '01c_spaceranger_final_dataset', '{}', 'outs',
    'spatial', 'tissue_positions.csv'
)
scale_factors_path = here(
    'processed-data', '01c_spaceranger_final_dataset', '{}', 'outs',
    'spatial', 'scalefactors_json.json'
)
nuclear_path = here(
    'processed-data', '01c_spaceranger_final_dataset', 'segmentation', '{}',
    'outs', 'nucleus_segmentations.geojson'
)
out_path = here('processed-data', '08_nuclear_counts', '{}.csv.gz')
image_path = here('raw-data', 'images', '{}.tif')
plot_dir = here('plots', '08_nuclear_counts', 'final_dataset')

os.makedirs(os.path.join(plot_dir, 'segmentation_check'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, 'alignment_check'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, '5_nucleus_spot'), exist_ok = True)
os.makedirs(os.path.join(plot_dir, 'many_nuclei_spot'), exist_ok = True)
os.makedirs(out_path.parent, exist_ok = True)

################################################################################
#   Functions
################################################################################

def overlay_plot(img, spot_gdf, nuc_gdf, start, box_len, plot_path):
    #   Subset image, spots, and nuclei to a small region
    img_small = np.flipud(
        img[start[1]:(start[1] + box_len), start[0]:(start[0] + box_len), :]
    )
    spot_gdf_small = spot_gdf.cx[
        start[0]:(start[0] + box_len), start[1]:(start[1] + box_len)
    ]
    nuc_gdf_small = nuc_gdf.cx[
        start[0]:(start[0] + box_len), start[1]:(start[1] + box_len)
    ]
    
    #   Overlay H&E, spots, and segmentations for a small region
    fig, ax = plt.subplots()
    spot_gdf_small['geometry'].plot(ax = ax, facecolor = 'none')
    nuc_gdf_small['geometry'].plot(
        ax = ax, facecolor = 'none', edgecolor = 'blue'
    )
    plt.imshow(
        img_small,
        extent = (start[0], start[0] + box_len, start[1], start[1] + box_len)
    )
    plt.gca().invert_yaxis()
    plt.savefig(plot_path)
    plt.close('all')

def join_and_count(nuc_gdf, spot_gdf, predicate, col_name):
    join_gdf = gpd.sjoin(
        nuc_gdf, spot_gdf, how = 'right', predicate = predicate
    )
    spot_gdf[col_name] = (
        join_gdf
            .dropna()
            .groupby(join_gdf.dropna().index)
            .size()
    )
    spot_gdf[col_name] = (
        spot_gdf[col_name]
            .fillna(0)
            .astype(int)
    )

################################################################################
#   Main
################################################################################
sample_ids = sample_df.iloc[:, 0].tolist()
image_ids  = sample_df.iloc[:, 0].tolist() #for high res images
#sample_ids = list(pd.read_csv(sample_path, header = None, sep = '\t').iloc[:,0])

#   Fill in paths for this particular sample
#sample_id = sample_ids[int(os.getenv('SLURM_ARRAY_TASK_ID')) - 1]
#task_id = 10
task_id = int(os.getenv('SLURM_ARRAY_TASK_ID')) - 1
sample_id = sample_ids[task_id]
image_id  = image_ids[task_id]
tissue_positions_path = str(tissue_positions_path).format(sample_id)
nuclear_path = str(nuclear_path).format(sample_id)
scale_factors_path = str(scale_factors_path).format(sample_id)
#image_path = str(image_path).format(sample_id)
image_path = here('raw-data', 'images', f'{image_id}.tif')
out_path = str(out_path).format(sample_id)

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

###### many spots with less number of nuclei ######
num_nuclei = int(spot_gdf['num_nuclei_within'].quantile(0))
# Pick one spot with many nuclei

center_spot = (
    spot_gdf
    .loc[spot_gdf['num_nuclei_within'] == num_nuclei]
    .iloc[[0]]
)

xmin, ymin, xmax, ymax = center_spot.total_bounds
center_x = (xmin + xmax) / 2
center_y = (ymin + ymax) / 2

# Make a larger crop (about 5 spot diameters)
box_len = int(5 * scale_factors['spot_diameter_fullres'])

start = (
    int(center_x - box_len / 2),
    int(center_y - box_len / 2)
)

overlay_plot(
    img=img,
    spot_gdf=spot_gdf,
    nuc_gdf=nuc_gdf,
    start=(start[0] - 1000, start[1] + 1000),   # right and up,
    box_len=box_len,
    plot_path=os.path.join(
        plot_dir,
        "many_nuclei_region",
        f"{sample_id}.png"
    )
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
