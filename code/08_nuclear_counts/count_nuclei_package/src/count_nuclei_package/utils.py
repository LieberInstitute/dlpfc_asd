import numpy as np
import matplotlib.pyplot as plt
import geopandas as gpd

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
