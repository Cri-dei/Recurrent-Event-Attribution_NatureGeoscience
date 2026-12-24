# -*- coding: utf-8 -*-
"""
Created on Tue Oct 13 2026

@author: Cristina Deidda (VUB)

Pre-processing and observational figures for the paper:
"New framework to attribute multivariate- and temporal-compounding extremes to anthropogenic climate change"

Clean version of '1_Final_Pipeline_seasonal.py' and '4. Cumulat_function_plot_forpaper.py'
(same data, same definitions), keeping only what is used in the paper, plus new maps of Belgium.

  1. Indices over Belgium, growing season Mi-Me (paper: April-October, Mi=4, Me=10), 1954-2022
       P-E   : RMI precipitation - ERA5-Land evaporation, summed over the season          [mm]
       TX90p : days with RMI Tmax above the 90th percentile of 1954-1984 (5-day window)    [d]
     -> csv files, input of the temporal attribution in R (rwwaTemporal)

  2. Paper figures
       Scatter TX90p vs P-E, coloured by year (2018-2022 highlighted)
       Cumulative P-E from the 1st of Mi for selected years, with return-period curves (season shading up to Me)

  3. NEW - maps of Belgium (same indices computed in every grid cell)
       Figure maps   a) P-E anomaly 2018-2022   b) TX90p anomaly 2018-2022   c) Spearman correlation TX90p vs P-E
                     d-f) number of years in 2018-2022 above the 5-year return level: P-E, TX90p, BIV (both)
       Figure trends Sen's slope 1954-2022 of P-E and TX90p (dots: Mann-Kendall p < 0.05)

Run cell by cell (#%%) or as a whole script.
"""

import os
import json
import urllib.request
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.path import Path as MplPath
from scipy import stats
from xclim.core.calendar import percentile_doy
from xclim.indices import tx90p

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    import cartopy.io.shapereader as shpreader
    from shapely.geometry import Point
    from shapely.prepared import prep
    HAS_CARTOPY = True
except ImportError:
    HAS_CARTOPY = False
    print("cartopy not found: maps are drawn without borders and without the Belgium mask")


###########################################################################################################################################################
############################################      Settings        ############################################

# Directories
base_dir = "C:\\Users\\Cristina\\OneDrive - Vrije Universiteit Brussel\\Documents\\GitHub_Projects\\CompoundAttribution\\PreProcessing\\"

dir_Rmi      = os.path.join(base_dir, "Data", "RMI")
dir_ERA5Land = os.path.join(base_dir, "Data", "Era5Land")
dir_Gmst     = os.path.join(base_dir, "Data", "GMST")
gmst_file    = os.path.join(os.path.dirname(os.path.normpath(base_dir)), "Final variables", "GMST_annual_smoothed_computed.csv")   # GMST of the paper
plot_dir     = os.path.join(base_dir, "Output", "Plots")
var_dir      = os.path.join(base_dir, "Output", "Final variables")

os.makedirs(plot_dir, exist_ok=True)
os.makedirs(var_dir, exist_ok=True)

# Boundaries for the paper maps (Eurostat GISCO, NUTS 2021, 1:1 million, WGS84): downloaded once into Data/Shapefiles
shp_dir = os.path.join(base_dir, "Data", "Shapefiles")
gisco = "https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/"
url_countries = gisco + "NUTS_RG_01M_2021_4326_LEVL_0.geojson"   # countries
url_provinces = gisco + "NUTS_RG_01M_2021_4326_LEVL_2.geojson"   # Belgian provinces (NUTS 2)

save_plot = "Yes"
save_csv  = "Yes"
save_nc   = "Yes"     # gridded indices and map fields

# Growing season and period
Mi, Me = 4, 10                                  # growing season: first and last month (both included), e.g. 4, 8 = April - August
# tag added to ALL output files, also for April-October ("_Mi4Me10"), so that runs with different seasons
# never overwrite each other (read by script 2 V8 and by rwwa-Temporal_V2 with the same Mi, Me)
season_tag = f"_Mi{Mi}Me{Me}"
first_year, last_year = 1954, 2022
ref_tx  = slice("1954-01-01", "1984-01-01")      # reference for the TX90p percentiles (as in the paper)
ref_years = (1954, 1983)                         # reference years for the map anomalies (= TX90p reference)

# Paper figures
list_y = [2018, 2019, 2020, 2021, 2022]          # highlighted years in the scatter plot
th_lines = {"tx90p": 55, "pe": -90}              # fixed lines of the old scatter plot (Plot_correlation_grad_y)
year_list = [1976, 2018, 2019, 2020, 2021, 2022]   # growing seasons in the cumulative plot (1976: historical reference drought)
rp_cum = [2, 5, 10, 20, 50]                      # return periods of the cumulative curves
rp_first_year = 1954                             # first year for the cumulative return-period curves (paper version: 1961)
return_period_colors = {2: "red", 10: "green", 20: "blue", 50: "cyan"}

# Maps
window_years = (2018, 2022)                      # recurrent event window (n = 5)
rp_map = 5                                        # return period of the thresholds in the maps
# Event selection (as in the R package rwwa-Temporal_V2): a year is an event when its return period is >= the chosen
# return period, i.e. the index exceeds the rp-year return level of a stationary fit.
sel_tag = ""                                      # kept for the output file names
ev_cols = {"P-E": "#E69F00", "TX90p": "#009E73", "BIV": "#0072B2"}   # same colours as the R figures
year_cols_paper = {2018: "#D95F02", 2019: "#1B9E77", 2020: "#CC79A7", 2021: "#3B6FB6", 2022: "#8B0000"}   # same year colours in all figures


###########################################################################################################################################################
############################################      Functions        ############################################

def Weight_mean(var):
    """Area-weighted (cos latitude) mean over Belgium, as in Functions_opt.py."""
    weights = np.cos(np.deg2rad(var.latitude))
    weights.name = "weights"
    return var.weighted(weights).mean(dim=("longitude", "latitude"))


def Growing_season(ds, start_m, end_m):
    """Select the months start_m to end_m (both included), as in Functions_opt.py."""
    list_month = np.arange(start_m, end_m + 1)
    return ds.isel(time=ds.time.dt.month.isin(list_month))


def daily(da):
    """Daily time stamps (00:00), so that RMI and ERA5-Land are aligned by date and not by position."""
    return da.assign_coords(time=da.time.dt.floor("D"))


def sel_years(da, y0, y1):
    return da.sel(time=(da.time.dt.year >= y0) & (da.time.dt.year <= y1))


def compute_tx90p(T, ref):
    """TX90p: days above the calendar-day 90th percentile (5-day window) of the reference period. T in K."""
    T.attrs["units"] = "K"
    tas_per = percentile_doy(T.sel(time=ref), window=5, per=90).sel(percentiles=90)
    tx = tx90p(T, tas_per)
    return tx.assign_coords(year=tx.time.dt.year).swap_dims({"time": "year"}).drop_vars("time")


def Plot_correlation_grad_y(temp_amax, prec_amax, time_amax, list_y, var1name, var2name, save, units1, units2, plot_dir, lines=None):
    """Scatter of the two indices coloured by year, with selected years highlighted (paper figure)."""
    plt.figure(figsize=(12, 8))
    sc = plt.scatter(temp_amax, prec_amax, c=time_amax, cmap="YlOrBr", s=30)
    cbar = plt.colorbar(sc)
    cbar.set_label("Year", fontsize=13)

    colors = ["cyan", "blue", "green", "yellowgreen", "red", "purple"]
    for i, year in enumerate(list_y):
        year_mask = (time_amax == year)
        plt.scatter(temp_amax[year_mask], prec_amax[year_mask], color=colors[i % len(colors)], label=f"Year {year}", s=70)

    ftitl = f"Correlation {var1name} - {var2name}"
    if lines is not None:
        plt.axvline(lines[0], color="gray", linestyle="--")
        plt.axhline(lines[1], color="gray", linestyle="--")
        ftitl = ftitl + "_line"

    plt.xlabel(f"{var1name} [{units1}]", fontsize=13)
    plt.ylabel(f"{var2name} [{units2}]", fontsize=13)
    plt.legend(loc="upper right", fontsize=13)
    if save == "Yes":
        plt.savefig(os.path.join(plot_dir, f"{ftitl}_grad_Y{season_tag}.png"), dpi=900, bbox_inches="tight")
    plt.show()


def belgium_mask(lat, lon):
    """Boolean (lat, lon) mask of the grid cells inside Belgium (Natural Earth borders, needs cartopy)."""
    if not HAS_CARTOPY:
        return xr.DataArray(np.ones((lat.size, lon.size), bool), coords={"latitude": lat, "longitude": lon}, dims=("latitude", "longitude"))
    shp = shpreader.natural_earth(resolution="10m", category="cultural", name="admin_0_countries")
    geom = [r.geometry for r in shpreader.Reader(shp).records() if r.attributes["ADMIN"] == "Belgium"][0]
    pg = prep(geom)
    LON, LAT = np.meshgrid(lon.values, lat.values)
    inside = np.array([pg.contains(Point(x, y)) for x, y in zip(LON.ravel(), LAT.ravel())]).reshape(LON.shape)
    return xr.DataArray(inside, coords={"latitude": lat, "longitude": lon}, dims=("latitude", "longitude"))


def cell_apply(func, *arrays, mask, nout=1):
    """Apply func(series1, series2, ...) -> tuple of nout scalars to every grid cell inside 'mask' (arrays: year x lat x lon)."""
    out = [np.full(mask.shape, np.nan) for _ in range(nout)]
    for i, j in zip(*np.where(mask)):
        res = func(*[a[:, i, j] for a in arrays])
        res = res if isinstance(res, tuple) else (res,)
        for o, r in zip(out, res):
            o[i, j] = r
    return out


def rl_norm_lower(x, rp):
    """Stationary Normal (MLE): return level in the lower tail (dry P-E) for the selection of rp-year events."""
    x = x[np.isfinite(x)]
    return stats.norm.ppf(1 / rp, np.mean(x), np.std(x))


def rl_gev_upper(x, rp):
    """Stationary GEV (MLE): return level in the upper tail (TX90p) for the selection of rp-year events."""
    x = x[np.isfinite(x)]
    try:
        c, loc, scale = stats.genextreme.fit(x)
        return stats.genextreme.ppf(1 - 1 / rp, c, loc=loc, scale=scale)
    except Exception:
        return np.nan


def rp_of_value(x, value, dist, lower=False):
    """Return period (years) of a value under the stationary fit: 'gev' (upper tail) or 'norm' (lower tail if lower=True)."""
    x = x[np.isfinite(x)]
    if dist == "gev":
        c, loc, scale = stats.genextreme.fit(x)
        p = stats.genextreme.cdf(value, c, loc=loc, scale=scale) if lower else stats.genextreme.sf(value, c, loc=loc, scale=scale)
    else:
        mu, sd = np.mean(x), np.std(x)
        p = stats.norm.cdf(value, mu, sd) if lower else stats.norm.sf(value, mu, sd)
    return 1 / p


def sen_mk(x, years):
    """Sen's slope (per decade) and Mann-Kendall p-value."""
    ok = np.isfinite(x)
    x, t = x[ok], years[ok]
    i, j = np.triu_indices(len(x), k=1)
    slope = np.median((x[j] - x[i]) / (t[j] - t[i])) * 10
    p = stats.kendalltau(t, x).pvalue
    return slope, p


def plot_map(ax, field, title, cmap, vmin=None, vmax=None, norm=None, mask=None, label=None, cbar=True, ticks=None, title_color="black"):
    """One map panel of Belgium."""
    f = field.where(mask) if mask is not None else field
    kw = dict(cmap=cmap, shading="auto")
    kw.update(dict(norm=norm) if norm is not None else dict(vmin=vmin, vmax=vmax))
    if HAS_CARTOPY:
        kw["transform"] = ccrs.PlateCarree()
    pm = ax.pcolormesh(f.longitude, f.latitude, f.values, **kw)
    if HAS_CARTOPY:
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), linewidth=0.6)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=0.6)
        ax.set_extent([2.5, 6.45, 49.45, 51.55], crs=ccrs.PlateCarree())
    else:
        ax.set_aspect(1 / np.cos(np.deg2rad(50.5)))
    ax.set_title(title, fontsize=11, fontweight="bold", loc="left", color=title_color)
    if cbar:
        cb = plt.colorbar(pm, ax=ax, orientation="horizontal", pad=0.04, shrink=0.85, ticks=ticks)
        if label:
            cb.set_label(label, fontsize=10)
    return pm


def _scatter_panel(fig, ax, df_ind, rp, th_tx, th_pe, highlight_years=(2018, 2020, 2022), colour_years=None,
                   year_cols=None, label_offsets=None, label_other_compound=False, region_label=None, title=None, letter="a)",
                   rp_lines=None, same_colours=False, highlight_colour=None, tx_on_x=True):
    """Panel: growing-season TX90p vs P-E coloured by year, compound region and highlighted years (used by the paper figures).
    rp_lines: (rp TX90p, rp P-E) of the dashed lines; if given, the legend shows each line with its return period and value.
    same_colours: True keeps the year colour scale (colour bar) also for the highlighted years, which are only drawn larger
    and labelled with the year, without a legend entry per year.
    tx_on_x: True = TX90p on the x-axis and P-E on the y-axis (as in the R figure of the observations; compound hot-dry
    years in the lower-right corner); False = P-E on x and TX90p on y (previous version)."""
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    tx, pe, yr = df_ind.tx90p.values, df_ind.pe.values, df_ind.year.values
    x, y = (tx, pe) if tx_on_x else (pe, tx)

    dx, dy = np.ptp(x) * 0.06, np.ptp(y) * 0.06
    xlim = (x.min() - dx, x.max() + (2.5 * dx if tx_on_x else dx))   # room for the label of the hottest year (2018)
    ylim = (y.min() - dy, y.max() + 2 * dy)
    ax.set_xlim(xlim); ax.set_ylim(ylim)

    # compound hot-dry region (TX90p above and P-E below the thresholds)
    if tx_on_x:
        ax.fill_between([th_tx, xlim[1]], ylim[0], th_pe, color="#E7C8CF", alpha=0.45, lw=0, zorder=0)
        ax.axvline(th_tx, color="0.25", linestyle="--", lw=1.2, zorder=1)
        ax.axhline(th_pe, color="0.25", linestyle="--", lw=1.2, zorder=1)
    else:
        ax.fill_between([xlim[0], th_pe], th_tx, ylim[1], color="#E7C8CF", alpha=0.45, lw=0, zorder=0)
        ax.axhline(th_tx, color="0.25", linestyle="--", lw=1.2, zorder=1)
        ax.axvline(th_pe, color="0.25", linestyle="--", lw=1.2, zorder=1)

    sc = ax.scatter(x, y, c=yr, cmap="YlOrBr", s=70, edgecolor="0.3", linewidth=0.5, zorder=2)
    cbar = fig.colorbar(sc, ax=ax, pad=0.015, fraction=0.045)
    cbar.set_label("Year", fontsize=13)
    cbar.ax.tick_params(labelsize=12)

    # colour_years: coloured markers with a legend entry; highlight_years: larger markers with the year written next to them
    if colour_years is None:
        colour_years = highlight_years
    if year_cols is None:
        year_cols = {2018: "#D95F02", 2019: "#1B9E77", 2020: "#CC79A7", 2021: "#3B6FB6", 2022: "#8B0000"}
    other_cols = ["#7570B3", "#E7298A", "#66A61E", "#E6AB02"]
    label_offsets = {} if label_offsets is None else label_offsets
    comp = (tx > th_tx) & (pe < th_pe)
    handles, j = [], 0
    for cy in colour_years:
        if cy not in yr:
            continue
        k = np.where(yr == cy)[0][0]
        big = cy in highlight_years
        if same_colours and big and highlight_colour is not None:
            col = highlight_colour                # one colour for all highlighted years
            txt_col = "black"
        elif same_colours:
            col = sc.cmap(sc.norm(cy))            # same colour as on the year colour bar
            txt_col = "black"
        else:
            col = year_cols.get(cy)
            if col is None:
                col = other_cols[j % len(other_cols)]; j += 1
            txt_col = col
        ax.scatter(x[k], y[k], s=300 if big else 140, color=col, edgecolor="black", linewidth=1.6 if big else 0.9, zorder=4)
        if big:
            ax.annotate(str(cy), (x[k], y[k]), xytext=label_offsets.get(cy, (10, 8)), textcoords="offset points",
                        fontsize=14, fontweight="bold", color=txt_col, zorder=5)
        if not same_colours:
            handles.append(Line2D([], [], marker="o", ls="", markersize=12 if big else 9, markerfacecolor=col,
                                  markeredgecolor="black", label=str(cy)))

    # other compound years inside the region (e.g. 1959): plotted as normal points, labelled only if requested
    for k in (np.where(comp & ~np.isin(yr, list(highlight_years)))[0] if label_other_compound else []):
        ax.annotate(str(yr[k]), (x[k], y[k]), xytext=label_offsets.get(yr[k], (-8, -16)), textcoords="offset points",
                    fontsize=11, color="0.35", ha="right", zorder=5)

    if region_label is None:
        region_label = f"compound hot-dry region\n({rp}-yr levels: TX90p > {th_tx:.1f} d,\n P-E < {th_pe:.1f} mm)"
    if rp_lines is not None:
        handles.append(Line2D([], [], color="0.25", ls="--", lw=1.2, label=f"TX90p > {rp_lines[0]}-yr level"))
        handles.append(Line2D([], [], color="0.25", ls="--", lw=1.2, label=f"P-E < {rp_lines[1]}-yr level"))
    handles.append(Patch(facecolor="#E7C8CF", alpha=0.6, label=region_label))
    ax.legend(handles=handles, loc="upper right", fontsize=12, framealpha=0.9)

    lab_tx, lab_pe = "Growing-season TX90p (days)", "Growing-season P-E (mm)"
    ax.set_xlabel(lab_tx if tx_on_x else lab_pe, fontsize=14)
    ax.set_ylabel(lab_pe if tx_on_x else lab_tx, fontsize=14)
    ax.tick_params(labelsize=12)
    if title:
        ax.set_title(title, fontsize=14)
    if letter:
        ax.text(-0.08, 1.03, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")
    return ax


def _maps_panels(fig, gs_r, lon, lat, n_maps, rp, window, ev_cols, letters=("b", "c", "d")):
    """Panels: BIV (large), P-E and TX90p maps of the number of years in the window above the rp-year level, with a
    shared colourbar. gs_r: a 3 x 2 sub-gridspec (row 0: BIV, row 1: P-E and TX90p, row 2: colourbar)."""
    w0, w1 = window
    n_win = w1 - w0 + 1
    proj = dict(projection=ccrs.PlateCarree()) if HAS_CARTOPY else {}
    extent = [2.5, 6.45, 49.45, 51.55]
    cmap_k = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.05, 0.95, n_win + 1)))
    norm_k = BoundaryNorm(np.arange(-0.5, n_win + 1), cmap_k.N)

    def map_panel(spec, field, label, big=False, ylabels=True):
        axm = fig.add_subplot(spec, **proj)
        kw = dict(cmap=cmap_k, norm=norm_k, shading="auto")
        if HAS_CARTOPY:
            kw["transform"] = ccrs.PlateCarree()
        pm = axm.pcolormesh(lon, lat, field, **kw)
        if HAS_CARTOPY:
            axm.add_feature(cfeature.BORDERS.with_scale("10m"), linewidth=0.7)
            axm.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=0.7)
            axm.set_extent(extent, crs=ccrs.PlateCarree())
            gl = axm.gridlines(draw_labels=True, linewidth=0.3, color="0.6", alpha=0.6,
                               xlocs=[3, 4, 5, 6], ylocs=[49.5, 50, 50.5, 51, 51.5])
            gl.top_labels = gl.right_labels = False
            gl.xlabel_style = gl.ylabel_style = {"size": 12 if big else 9}
        else:
            axm.set_xlim(extent[:2]); axm.set_ylim(extent[2:])
            axm.set_aspect(1 / np.cos(np.deg2rad(50.5)), adjustable="box")
            axm.set_xticks([3, 4, 5, 6]); axm.set_yticks([49.5, 50, 50.5, 51, 51.5])
            axm.set_xticklabels([f"{v}°E" for v in [3, 4, 5, 6]])
            axm.set_yticklabels([f"{v}°N" for v in [49.5, 50, 50.5, 51, 51.5]])
            axm.tick_params(labelsize=12 if big else 9)
        if not ylabels:
            if HAS_CARTOPY:
                gl.left_labels = False
            else:
                axm.set_yticklabels([])
        axm.set_title(label, loc="left", fontsize=16 if big else 13, fontweight="bold",
                      color=ev_cols[label.split(") ")[1].split(" ")[0]])
        return pm

    pm = map_panel(gs_r[0, :], n_maps["BIV"], f"{letters[0]}) BIV", big=True)
    map_panel(gs_r[1, 0], n_maps["P-E"], f"{letters[1]}) P-E")
    map_panel(gs_r[1, 1], n_maps["TX90p"], f"{letters[2]}) TX90p", ylabels=False)

    cax = fig.add_subplot(gs_r[2, :])
    cb = fig.colorbar(pm, cax=cax, orientation="horizontal", ticks=np.arange(0, n_win + 1))
    cb.set_label(f"Years in {w0}–{w1} above the {rp}-year return level\n(k out of n = {n_win})", fontsize=12)
    cb.ax.tick_params(labelsize=12)

    return cb


def Figure_scatter_maps(df_ind, lon, lat, n_maps, rp, window, th_tx, th_pe, ev_cols, plot_dir, save_plot,
                        first_year=1954, last_year=2022, title=None, fname="Figure_scatter_maps",
                        highlight_years=(2018, 2020, 2022), year_cols=None, label_offsets=None, label_other_compound=False,
                        region_label=None, colour_years=None):
    """
    Paper figure: a) growing-season TX90p vs P-E over Belgium, coloured by year, with the compound hot-dry
    region (both indices beyond their thresholds) and selected years highlighted; b) BIV, c) P-E, d) TX90p maps:
    number of years in the window above the rp-year return level in each grid cell (k out of n).
    n_maps: dict {"BIV": 2D array, "P-E": 2D array, "TX90p": 2D array} (lat x lon, NaN outside Belgium).
    colour_years: coloured markers with a legend entry; highlight_years: larger markers with the year written next to them.
    """
    from matplotlib.gridspec import GridSpec
    fig = plt.figure(figsize=(17, 8.5))
    gs = GridSpec(1, 2, width_ratios=[1.3, 1], wspace=0.22, figure=fig)
    gs_r = gs[1].subgridspec(3, 2, height_ratios=[1.45, 1, 0.06], hspace=0.32, wspace=0.08)

    ax = fig.add_subplot(gs[0])
    _scatter_panel(fig, ax, df_ind, rp, th_tx, th_pe, highlight_years, colour_years, year_cols, label_offsets,
                   label_other_compound, region_label, title, letter="a)")
    _maps_panels(fig, gs_r, lon, lat, n_maps, rp, window, ev_cols, letters=("b", "c", "d"))

    if save_plot == "Yes":
        plt.savefig(os.path.join(plot_dir, f"{fname}_RP{rp}.png"), dpi=600, bbox_inches="tight")
        plt.savefig(os.path.join(plot_dir, f"{fname}_RP{rp}.pdf"), bbox_inches="tight")
    plt.show()
    return fig


def load_geojson(url, path):
    """Read a GeoJSON file, downloading it the first time."""
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        print("Downloading", url)
        urllib.request.urlretrieve(url, path)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def geometry_rings(geom):
    """List of (N, 2) arrays (lon, lat) with all rings of a Polygon / MultiPolygon."""
    polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
    return [np.asarray(ring) for poly in polys for ring in poly]


def rings_path(rings):
    """Matplotlib Path of a set of rings (exterior and holes), used to test which grid cells are inside."""
    verts, codes = [], []
    for r in rings:
        verts.extend(r.tolist()); codes.extend([MplPath.MOVETO] + [MplPath.LINETO] * (len(r) - 2) + [MplPath.CLOSEPOLY])
    return MplPath(np.asarray(verts), codes)


def belgium_boundaries(shp_dir, url_countries, url_provinces):
    """Belgian border, Belgian provinces and neighbouring countries (rings in lon/lat)."""
    countries = load_geojson(url_countries, os.path.join(shp_dir, os.path.basename(url_countries)))
    provinces = load_geojson(url_provinces, os.path.join(shp_dir, os.path.basename(url_provinces)))
    be = [r for f in countries["features"] if f["properties"]["CNTR_CODE"] == "BE" for r in geometry_rings(f["geometry"])]
    neigh = {f["properties"]["CNTR_CODE"]: geometry_rings(f["geometry"]) for f in countries["features"]
             if f["properties"]["CNTR_CODE"] in ("NL", "FR", "DE", "LU")}
    prov = [r for f in provinces["features"] if f["properties"]["CNTR_CODE"] == "BE" for r in geometry_rings(f["geometry"])]
    return dict(belgium=be, neighbours=neigh, provinces=prov)


def mask_inside(lon, lat, rings):
    """Boolean (lat, lon) array: grid-cell centres inside the polygon."""
    LON, LAT = np.meshgrid(lon, lat)
    return rings_path(rings).contains_points(np.c_[LON.ravel(), LAT.ravel()]).reshape(LON.shape)


def _be_map(ax, lon, lat, field, bnd, inside, cmap, norm, title, title_col, ylabels=True, title_fs=14, tick_fs=10,
            extent=(2.45, 6.5, 49.45, 51.56), show_brussels=True):
    """One map of Belgium: sea, neighbouring countries, field clipped to the border, provinces, border, Brussels."""
    from matplotlib.patches import Polygon as MplPolygon
    import matplotlib.patheffects as pe
    ax.set_facecolor("#DDE9F3")                                       # sea
    for rings in bnd["neighbours"].values():                          # neighbouring countries
        for r in rings:
            ax.add_patch(MplPolygon(r, closed=True, fc="#EEEEEE", ec="white", lw=0.6, zorder=1))
    for r in bnd["belgium"]:                                          # Belgium background (cells without data)
        ax.add_patch(MplPolygon(r, closed=True, fc="#F7F7F7", ec="none", zorder=1))
    f = np.where(inside & np.isfinite(field), field, np.nan)
    pm = ax.pcolormesh(lon, lat, np.ma.masked_invalid(f), cmap=cmap, norm=norm, shading="auto", zorder=2)
    for r in bnd["provinces"]:
        ax.plot(r[:, 0], r[:, 1], color="0.35", lw=0.45, zorder=3)
    for r in bnd["belgium"]:
        ax.plot(r[:, 0], r[:, 1], color="black", lw=1.1, zorder=4)
    if show_brussels:
        ax.plot(4.352, 50.847, marker="*", ms=9, mfc="white", mec="black", mew=0.8, zorder=5)
        ax.text(4.40, 50.88, "Brussels", fontsize=tick_fs - 1, zorder=5,
                path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    ax.set_xlim(extent[:2]); ax.set_ylim(extent[2:])
    ax.set_aspect(1 / np.cos(np.deg2rad(50.5)))
    ax.set_xticks([3, 4, 5, 6]); ax.set_xticklabels([f"{v}°E" for v in [3, 4, 5, 6]])
    ax.set_yticks([49.5, 50, 50.5, 51, 51.5])
    ax.set_yticklabels([f"{v}°N" for v in [49.5, 50, 50.5, 51, 51.5]] if ylabels else [])
    ax.tick_params(labelsize=tick_fs, length=3)
    ax.set_title(title, loc="left", fontsize=title_fs, fontweight="bold", color=title_col)
    return pm


def _k_colours(n_win):
    cmap_k = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.05, 0.95, n_win + 1)))
    return cmap_k, BoundaryNorm(np.arange(-0.5, n_win + 1), cmap_k.N)


def Figure4_scatter_maps(df_ind, lon, lat, n_maps, bnd, rp, window, th_tx, th_pe, year_cols, ev_cols, plot_dir, save_plot,
                         colour_years=None, highlight_years=None, label_offsets=None, rp_lines=None,
                         region_label="compound hot-dry region", fname="Figure4_scatter_maps", same_colours=True,
                         highlight_colour="#E8645A"):
    """Figure 4: a) growing-season TX90p vs P-E with the compound region; b) BIV (large), c) P-E, d) TX90p maps of
    the years in the window above the rp-year return level, clipped to the Belgian border (GISCO).
    rp_lines: (rp TX90p, rp P-E) of the dashed lines in panel a, written in the legend with their values."""
    w0, w1 = window
    n_win = w1 - w0 + 1
    cmap_k, norm_k = _k_colours(n_win)
    inside = mask_inside(lon, lat, bnd["belgium"])

    fig = plt.figure(figsize=(17, 8.5))
    gs = GridSpec(1, 2, width_ratios=[1.3, 1], wspace=0.22, figure=fig)
    gs_r = gs[1].subgridspec(3, 2, height_ratios=[1.45, 1, 0.06], hspace=0.30, wspace=0.08)

    ax = fig.add_subplot(gs[0])
    _scatter_panel(fig, ax, df_ind, rp, th_tx, th_pe, highlight_years, colour_years, year_cols, label_offsets,
                   False, region_label, None, letter="a)", rp_lines=rp_lines, same_colours=same_colours,
                   highlight_colour=highlight_colour)

    pm = _be_map(fig.add_subplot(gs_r[0, :]), lon, lat, n_maps["BIV"], bnd, inside, cmap_k, norm_k,
                 "b) BIV", ev_cols["BIV"], title_fs=16, tick_fs=11)
    _be_map(fig.add_subplot(gs_r[1, 0]), lon, lat, n_maps["P-E"], bnd, inside, cmap_k, norm_k,
            "c) P-E", ev_cols["P-E"], title_fs=13, tick_fs=8, show_brussels=False)
    _be_map(fig.add_subplot(gs_r[1, 1]), lon, lat, n_maps["TX90p"], bnd, inside, cmap_k, norm_k,
            "d) TX90p", ev_cols["TX90p"], ylabels=False, title_fs=13, tick_fs=8, show_brussels=False)
    cb = fig.colorbar(pm, cax=fig.add_subplot(gs_r[2, :]), orientation="horizontal", ticks=np.arange(0, n_win + 1))
    cb.set_label(f"Years in {w0}\u2013{w1} above the {rp}-year return level\n(k out of n = {n_win})", fontsize=12)
    cb.ax.tick_params(labelsize=12)

    if save_plot == "Yes":
        plt.savefig(os.path.join(plot_dir, f"{fname}_RP{rp}.png"), dpi=600, bbox_inches="tight")
        plt.savefig(os.path.join(plot_dir, f"{fname}_RP{rp}.pdf"), bbox_inches="tight")
    plt.show()
    return fig


month_abbr = {1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May", 6: "Jun", 7: "Jul", 8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec"}
month_name = {1: "January", 2: "February", 3: "March", 4: "April", 5: "May", 6: "June", 7: "July", 8: "August",
              9: "September", 10: "October", 11: "November", 12: "December"}

def season_axis(Mi, Me):
    """Day index (0 = 1st of month Mi) of the last day of month Me, and month ticks/labels of the year from 1st of Mi."""
    start = pd.Timestamp(2001, Mi, 1)                                  # non-leap reference year
    months = pd.date_range(start, periods=13, freq="MS")
    ticks = [(m - start).days for m in months]
    labels = [month_abbr[m.month] for m in months]
    end = pd.Timestamp(2001 + (Me < Mi), Me, 1) + pd.offsets.MonthEnd(0)
    season_end = (end - start).days
    end_label = f"{end.day} {month_name[Me]}"
    return season_end, ticks, labels, end_label


def Figure_cumulative_PE(curves, rp_curves, year_cols, plot_dir, save_plot, Mi=4, Me=10,
                         season_level=None, season_rp=5, rp_period="", ref_col="0.55", fname="Figure_cumulative_PE",
                         invert_y=False, ax=None, legend_ax=None, letter=None, season_label=None):
    """
    Paper figure: cumulative P-E from the 1st of month Mi for selected growing seasons, against empirical return-period curves.
    curves: dict {year: cumulative series starting on the 1st of Mi}; rp_curves: DataFrame (day x return period).
    Mi, Me: first and last month of the growing season (both included), as in Growing_season.
    year_cols: colours of the years (same as the scatter/maps figure); years without a colour (e.g. 1976) are grey.
    The dot on the last day of Me is the growing-season P-E of each year, i.e. its x value in the scatter plot;
    season_level marks the season_rp-year level of the growing-season P-E (the threshold used in the scatter and maps).
    invert_y: True = negative P-E (drier) upwards, as in the original figure. Default False (conventional axis, drier downwards).
    ax, legend_ax: draw into existing axes (panel of a larger figure); the legend goes into legend_ax if given.
    """
    from matplotlib.lines import Line2D

    season_end, month_start, month_lab, end_label = season_axis(Mi, Me)
    if season_label is None:
        season_label = f"Growing season ({month_name[Mi]}–{month_name[Me]})"

    standalone = ax is None
    if standalone:
        fig, ax = plt.subplots(figsize=(12, 6.2))
    else:
        fig = ax.figure
    ax.axvspan(0, season_end + 1, color="#F1ECE4", lw=0, zorder=0)
    ax.text((season_end + 1) / 2, 1.01, season_label, transform=ax.get_xaxis_transform(),
            ha="center", va="bottom", fontsize=14, color="0.3")
    ax.axhline(0, color="0.3", lw=0.8, zorder=1)
    ax.axvline(season_end, color="0.45", lw=0.8, ls=":", zorder=1)

    # empirical return-period curves (grey, darker = rarer), labelled at their right end
    greys = plt.get_cmap("Greys")(np.linspace(0.35, 0.9, rp_curves.shape[1]))
    for col, rp in zip(greys, rp_curves.columns):
        yv = rp_curves[rp].values
        ax.plot(np.arange(len(yv)), yv, ls=(0, (4, 2)), lw=1.4, color=col, zorder=2)
        ax.text(len(yv) + 3, yv[-1], f"{rp}-yr", va="center", fontsize=10, color=col)

    # growing seasons
    handles = []
    for yr, cum in curves.items():
        cum = np.asarray(cum)
        col = year_cols.get(yr, ref_col)
        ref = yr not in year_cols
        ax.plot(np.arange(len(cum)), cum, color=col, lw=1.6 if ref else 2.2, ls="-", zorder=3)
        if len(cum) > season_end:
            ax.scatter(season_end, cum[season_end], s=50, color=col, edgecolor="black", linewidth=0.6, zorder=5)
        handles.append(Line2D([], [], color=col, lw=1.6 if ref else 2.2, label=f"{yr}"))

    if season_level is not None:
        ax.plot([season_end - 7, season_end + 7], [season_level] * 2, color="black", lw=2.5, zorder=6)

    handles.append(Line2D([], [], color="0.5", ls=(0, (4, 2)), lw=1.4, label=f"Return period\n(empirical{', ' + rp_period if rp_period else ''})"))
    handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="black",
                          label=f"Growing-season P-E\n({end_label})"))
    if season_level is not None:
        handles.append(Line2D([], [], color="black", lw=2.5, label=f"{season_rp}-yr level of\ngrowing-season P-E ({season_level:.0f} mm)"))
    if legend_ax is not None:
        legend_ax.axis("off")
        legend_ax.legend(handles=handles, loc="center left", frameon=False, fontsize=11)
    else:
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.07, 0.5), frameon=False, fontsize=11)
    if letter:
        ax.text(-0.08, 1.03, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")

    ax.set_xticks(month_start)
    ax.set_xticklabels(month_lab)
    ax.set_xlim(0, 365)
    ax.set_ylabel(f"Cumulative P-E since 1 {month_name[Mi]} (mm)", fontsize=13)
    if invert_y:
        ax.invert_yaxis()
        # arrow in the top-left corner: drier upwards
        ax.annotate("", xy=(0.025, 0.97), xytext=(0.025, 0.80), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-|>", color="0.25", lw=1.6))
        ax.text(0.04, 0.885, "drier", transform=ax.transAxes, va="center", fontsize=14, color="0.25")
    else:
        # arrow in the bottom-left corner: lower values = drier conditions
        ax.annotate("", xy=(0.025, 0.03), xytext=(0.025, 0.20), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-|>", color="0.25", lw=1.6))
        ax.text(0.04, 0.115, "drier", transform=ax.transAxes, va="center", fontsize=14, color="0.25")
    ax.tick_params(labelsize=12)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)

    if not standalone:
        return ax
    if save_plot == "Yes":
        plt.savefig(os.path.join(plot_dir, f"{fname}.png"), dpi=600, bbox_inches="tight")
        plt.savefig(os.path.join(plot_dir, f"{fname}.pdf"), bbox_inches="tight")
    plt.show()
    return fig


###########################################################################################################################################################
############################################      Import data        ############################################
#%% RMI (P, Tmax) and ERA5-Land (E) data

Rmi_data = xr.open_dataset(os.path.join(dir_Rmi, "RMI_processed_data1.nc"))
P_rmi = daily(Rmi_data.Precipitation)
T_rmi = daily(Rmi_data.MaxTemperature + 273.15)

E_Era50_0 = xr.open_dataset(os.path.join(dir_ERA5Land, "E_Era5_daily.nc"))
E_Era50 = daily(-E_Era50_0.e * 1000).squeeze(drop=True)      # m (negative = evaporation) -> mm (positive)

# GMST: the same smoothed series as the paper (GISS, 4-year smoothing as in R smooth_series: mean of years t-2..t+1)
# (V12 and earlier read Data/GMST/EA-drought_gmst-smoothed.dat, a different series: before ~1980 it differs from the paper one)
gmst = pd.read_csv(gmst_file)[["year", "gmst_smooth"]].rename(columns={"gmst_smooth": "gmst"})
gmst = gmst[(gmst["year"] >= first_year) & (gmst["year"] <= last_year)]
if gmst["gmst"].isna().any():
    raise ValueError(f"Missing smoothed GMST in {gmst_file} for years {gmst.loc[gmst['gmst'].isna(), 'year'].tolist()}")


###########################################################################################################################################################
####################################%%%%%    Indices: mean over Belgium     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%###################################
#%%

P_rmi_weight  = Weight_mean(P_rmi)
T_rmi_weight  = Weight_mean(T_rmi)
E_Era5_weight = Weight_mean(E_Era50)

# Daily P-E, aligned by date (the original code subtracted the two arrays by position)
P_rmi_weight, E_Era5_weight = xr.align(P_rmi_weight.sel(time=P_rmi_weight.time.dt.year >= first_year),
                                       E_Era5_weight.sel(time=E_Era5_weight.time.dt.year >= first_year), join="inner")
PE_daily = P_rmi_weight - E_Era5_weight
print(f"Daily P-E: {PE_daily.time.values[0]} to {PE_daily.time.values[-1]} ({PE_daily.time.size} days)")

# P-E: sum over the growing season
PE_y = Growing_season(PE_daily, Mi, Me).groupby("time.year").sum("time")
PE_y = PE_y.sel(year=slice(first_year, last_year))

# TX90p over the growing season
T_gp_rmi = Growing_season(T_rmi_weight.sel(time=T_rmi_weight.time.dt.year >= first_year), Mi, Me)
TX90_rmi = compute_tx90p(T_gp_rmi, ref_tx).sel(year=slice(first_year, last_year))

# Seasonal P, E and T (for the csv files, as before)
P_gp_rmi_y  = sel_years(Growing_season(P_rmi_weight, Mi, Me), first_year, last_year).groupby("time.year").sum("time")
E_gp_Era5_y = sel_years(Growing_season(E_Era5_weight, Mi, Me), first_year, last_year).groupby("time.year").sum("time")
T_gp_rmi_y  = sel_years(T_gp_rmi, first_year, last_year).groupby("time.year").mean("time")

# One table with the indices and GMST
df_ind = pd.DataFrame({"year": PE_y.year.values, "pe": PE_y.values}).merge(
         pd.DataFrame({"year": TX90_rmi.year.values, "tx90p": TX90_rmi.values}), on="year").merge(gmst, on="year", how="left")
df_ind = df_ind[["year", "gmst", "tx90p", "pe"]]
print(df_ind.tail(6))


#%%###########  Save final data ########################

if save_csv == "Yes":
    df_ind.to_csv(os.path.join(var_dir, f"tx90p_pe_gmst{season_tag}.csv"), index=False)        # input of the R temporal attribution
    pd.DataFrame({"year": PE_y.year.values, "PE": PE_y.values}).to_csv(os.path.join(var_dir, f"PE_year_Mi{Mi}Me{Me}.csv"), index=False)
    pd.DataFrame({"year": TX90_rmi.year.values, "variable": TX90_rmi.values}).to_csv(os.path.join(var_dir, f"TX90_rmi_Mi{Mi}Me{Me}.csv"), index=False)
    P_gp_rmi_y.to_dataframe(name="P").to_csv(os.path.join(var_dir, f"P_year_Mi{Mi}Me{Me}.csv"))
    E_gp_Era5_y.to_dataframe(name="E").to_csv(os.path.join(var_dir, f"E_year_Mi{Mi}Me{Me}.csv"))
    T_gp_rmi_y.to_dataframe(name="T").to_csv(os.path.join(var_dir, f"T_gs_Mi{Mi}Me{Me}.csv"))


###########################################################################################################################################################
####################################%%%%%    PAPER FIGURE: scatter TX90p vs P-E     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%###################################
#%%

Plot_correlation_grad_y(df_ind.tx90p.values, df_ind.pe.values, df_ind.year.values, list_y, "TX90p", "P-E",
                        save_plot, "d", "mm", plot_dir, lines=(th_lines["tx90p"], th_lines["pe"]))


###########################################################################################################################################################
####################################%%%%%    PAPER FIGURE: cumulative P-E from the start of the growing season (Mi)     %%%%%%%%%%%%%%%%%%%%###################################
#%%

GG = pd.DataFrame({"Date": pd.to_datetime(PE_daily.time.values), "PE_Era": PE_daily.values})

# Check for missing days (NaN values, or dates missing in RMI or ERA5-Land) and put the series on a full daily calendar
full_days = pd.date_range(GG.Date.min(), GG.Date.max(), freq="D")
n_nan, n_gap = int(GG.PE_Era.isna().sum()), len(full_days) - len(GG)
print(f"Daily P-E: {len(GG)} days, {n_nan} NaN values, {n_gap} missing dates")
GG = GG.set_index("Date").reindex(full_days).rename_axis("Date").reset_index()
missing = GG[GG.PE_Era.isna()]
if len(missing) > 0:
    print("Missing days per year:", missing.Date.dt.year.value_counts().sort_index().to_dict())

def cumulative_PE(GG, year):
    """Cumulative P-E from the 1st of month Mi of 'year' to the 1st of Mi of the next year (missing days add nothing to the sum)."""
    x1 = GG[(GG.Date >= f"{year}-{Mi:02d}-01") & (GG.Date <= f"{year+1}-{Mi:02d}-01")]
    return x1.PE_Era.fillna(0).cumsum().reset_index(drop=True)

# Years whose one-year window (from the 1st of Mi) is covered by the data, with at most 5% missing days
n_days = 365
def window_ok(year):
    x1 = GG[(GG.Date >= f"{year}-{Mi:02d}-01") & (GG.Date <= f"{year+1}-{Mi:02d}-01")]
    return len(x1) >= n_days and x1.PE_Era.isna().mean() <= 0.05

rp_years = [year for year in range(rp_first_year, last_year + 1) if window_ok(year)]
if len(rp_years) == 0:
    raise ValueError("No complete one-year window: check the printout above (P-E dates and missing days)")
cumulative_table = pd.DataFrame({year: cumulative_PE(GG, year) for year in rp_years}).iloc[:n_days]
print(f"Return-period curves from {min(rp_years)}-{max(rp_years)} ({len(rp_years)} years)")

# Empirical return periods for each day (lower tail: the driest values), as in the original code
sorted_PE = np.sort(cumulative_table.values, axis=1)
N = sorted_PE.shape[1]
empirical_probs = np.arange(1, N + 1) / (N + 1)
PE_retperiod = pd.DataFrame({rp: [np.interp(1 / rp, empirical_probs, row) for row in sorted_PE] for rp in rp_cum})


# Paper figure: same year colours as the scatter/maps figure; dots on the last day of Me = growing-season P-E (x axis of the scatter)
curves = {year: cumulative_PE(GG, year) for year in year_list}
season_level_5yr = rl_norm_lower(df_ind.pe.values, 5)          # 5-year level of the growing-season P-E (scatter and maps threshold)

Figure_cumulative_PE(curves, PE_retperiod, year_cols_paper, plot_dir, save_plot, Mi=Mi, Me=Me,
                     season_level=season_level_5yr, season_rp=5, rp_period=f"{min(rp_years)}\u2013{max(rp_years)}",
                     invert_y=True,   # as in the submitted figure: drier (more negative P-E) upwards
                     fname=f"Figure_cumulative_PE{season_tag}")


###########################################################################################################################################################
####################################%%%%%    NEW: indices in every grid cell     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%###################################
#%%

# ERA5-Land evaporation interpolated to the RMI grid (linear); cells at the border, outside the ERA5-Land grid
# centres, take the nearest ERA5-Land value, so that no RMI cell along the border or the coast is lost
E_lin  = E_Era50.interp(latitude=P_rmi.latitude, longitude=P_rmi.longitude)
E_near = E_Era50.interp(latitude=P_rmi.latitude, longitude=P_rmi.longitude, method="nearest", kwargs={"fill_value": None})
E_on_rmi = E_lin.fillna(E_near)

P_cell, E_cell = xr.align(Growing_season(sel_years(P_rmi, first_year, last_year), Mi, Me),
                          Growing_season(sel_years(E_on_rmi, first_year, last_year), Mi, Me), join="inner")

# P-E per cell
PE_cell = (P_cell - E_cell).groupby("time.year").sum("time", min_count=1)

# TX90p per cell
T_cell = Growing_season(sel_years(T_rmi, first_year, last_year), Mi, Me)
TX90_cell = compute_tx90p(T_cell, ref_tx)

# Cells with data: separate masks for P-E and TX90p (TX90p does not depend on ERA5-Land), and their intersection
# for the compound index. The figures clip the cells to the Belgian border (here: Natural Earth; script 2: GISCO).
mask_pe = PE_cell.notnull().all("year")
mask_tx = T_cell.notnull().any("time")
inside_be = belgium_mask(PE_cell.latitude, PE_cell.longitude)
mask = mask_pe & mask_tx & inside_be                    # cells used by the 6-panel figure and the trends
print(f"{int(mask_pe.sum())} cells with P-E, {int(mask_tx.sum())} with TX90p, {int(mask.sum())} with both inside Belgium")

PE_cell = PE_cell.where(mask_pe)
TX90_cell = TX90_cell.where(mask_tx)

# Check: the mean of the cells is close to the national index (TX90p of the mean temperature is not the mean of TX90p)
print("P-E   national vs mean of cells (first years):", np.round(PE_y.values[:3], 1), np.round(Weight_mean(PE_cell).values[:3], 1))


#%% Map fields

years = PE_cell.year.values
w0, w1 = window_years
in_ref = (years >= ref_years[0]) & (years <= ref_years[1])
in_win = (years >= w0) & (years <= w1)

pe_arr = PE_cell.transpose("year", "latitude", "longitude").values
tx_arr = TX90_cell.transpose("year", "latitude", "longitude").values
m2d = mask.values
m_pe, m_tx = mask_pe.values, mask_tx.values

# a-b) anomaly of the 2018-2022 mean with respect to the reference period
PE_anom = PE_cell.sel(year=slice(w0, w1)).mean("year") - PE_cell.sel(year=slice(*ref_years)).mean("year")
TX_anom = TX90_cell.sel(year=slice(w0, w1)).mean("year") - TX90_cell.sel(year=slice(*ref_years)).mean("year")

# c) Spearman correlation between TX90p and P-E (negative: hot seasons are dry)
rho, = cell_apply(lambda tx, pe: stats.spearmanr(tx, pe, nan_policy="omit")[0], tx_arr, pe_arr, mask=m2d)

# d-f) stationary rp-year return levels per cell and number of years above them in 2018-2022
thr_pe, = cell_apply(lambda pe: rl_norm_lower(pe, rp_map), pe_arr, mask=m_pe)
thr_tx, = cell_apply(lambda tx: rl_gev_upper(tx, rp_map), tx_arr, mask=m_tx)
exc_pe = pe_arr < thr_pe
exc_tx = tx_arr > thr_tx
n_pe  = np.where(m_pe, exc_pe[in_win].sum(0), np.nan)
n_tx  = np.where(m_tx, exc_tx[in_win].sum(0), np.nan)
n_biv = np.where(m_pe & m_tx, (exc_pe & exc_tx)[in_win].sum(0), np.nan)

# Trends 1954-2022: Sen's slope per decade and Mann-Kendall p-value
sl_pe, p_pe = cell_apply(lambda pe: sen_mk(pe, years), pe_arr, mask=m2d, nout=2)
sl_tx, p_tx = cell_apply(lambda tx: sen_mk(tx, years), tx_arr, mask=m2d, nout=2)

# Same return levels for the national indices (compare with the thresholds of the R analysis)
print(f"National {rp_map}-yr levels: P-E {rl_norm_lower(df_ind.pe.values, rp_map):.1f} mm, TX90p {rl_gev_upper(df_ind.tx90p.values, rp_map):.1f} d")

grid = lambda a, name: xr.DataArray(a, coords=mask.coords, dims=mask.dims, name=name)
maps = xr.Dataset({"PE_anom": PE_anom, "TX90p_anom": TX_anom, "rho_spearman": grid(rho, "rho"),
                   "thr_PE": grid(thr_pe, "thr_PE"), "thr_TX90p": grid(thr_tx, "thr_TX90p"),
                   "n_PE": grid(n_pe, "n_PE"), "n_TX90p": grid(n_tx, "n_TX90p"), "n_BIV": grid(n_biv, "n_BIV"),
                   "sen_PE": grid(sl_pe, "sen_PE"), "p_PE": grid(p_pe, "p_PE"),
                   "sen_TX90p": grid(sl_tx, "sen_TX90p"), "p_TX90p": grid(p_tx, "p_TX90p"),
                   "mask": mask, "mask_pe": mask_pe, "mask_tx": mask_tx})
maps.attrs = {"window": f"{w0}-{w1}", "reference": f"{ref_years[0]}-{ref_years[1]}", "rp": rp_map,
              "season": f"months {Mi}-{Me}", "PE": "RMI P - ERA5-Land E (interpolated to the RMI grid)", "TX90p": "RMI Tmax"}

if save_nc == "Yes":
    xr.Dataset({"PE": PE_cell, "TX90p": TX90_cell}).to_netcdf(os.path.join(var_dir, f"PE_TX90p_grid_Mi{Mi}Me{Me}.nc"))
    maps.to_netcdf(os.path.join(var_dir, f"Maps_{w0}_{w1}_RP{rp_map}{sel_tag}{season_tag}.nc"))


###########################################################################################################################################################
####################################%%%%%    NEW FIGURE: maps of Belgium     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%###################################
#%%

subplot_kw = dict(projection=ccrs.PlateCarree()) if HAS_CARTOPY else {}
fig, axes = plt.subplots(2, 3, figsize=(14, 8.5), subplot_kw=subplot_kw)

# Row 1: what happened in 2018-2022, and how strongly the two indices are coupled
vpe = np.nanmax(np.abs(PE_anom.values))
vtx = np.nanmax(np.abs(TX_anom.values))
plot_map(axes[0, 0], PE_anom, f"a) P-E: anomaly {w0}-{w1}", "BrBG", -vpe, vpe, mask=mask,
         label=f"mm (vs {ref_years[0]}-{ref_years[1]})")
plot_map(axes[0, 1], TX_anom, f"b) TX90p: anomaly {w0}-{w1}", "RdBu_r", -vtx, vtx, mask=mask,
         label=f"days (vs {ref_years[0]}-{ref_years[1]})")
plot_map(axes[0, 2], maps.rho_spearman, f"c) Correlation TX90p, P-E", "RdBu", -1, 1, mask=mask,
         label=f"Spearman \u03c1 ({first_year}-{last_year}); < 0: hot and dry together")

# Row 2: recurrence - number of years above the rp-year level in the 5-year window (k out of n = 5)
cmap_k = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.05, 0.95, w1 - w0 + 2)))
norm_k = BoundaryNorm(np.arange(-0.5, w1 - w0 + 2), cmap_k.N)
for ax, (lab, n_k, let) in zip(axes[1], [("P-E", n_pe, "d"), ("TX90p", n_tx, "e"), ("BIV", n_biv, "f")]):
    pm = plot_map(ax, grid(n_k, lab), f"{let}) {lab}", cmap_k, norm=norm_k, mask=mask, cbar=False, title_color=ev_cols[lab])
cb = fig.colorbar(pm, ax=axes[1, :].tolist(), orientation="horizontal", fraction=0.05, pad=0.06, shrink=0.6,
                  ticks=np.arange(0, w1 - w0 + 2))
cb.set_label(f"Years in {w0}-{w1} above the {rp_map}-year return level (k out of n = {w1 - w0 + 1})", fontsize=10)

if save_plot == "Yes":
    plt.savefig(os.path.join(plot_dir, f"Figure_maps_Belgium_{w0}_{w1}_RP{rp_map}{sel_tag}{season_tag}.png"), dpi=600, bbox_inches="tight")
    plt.savefig(os.path.join(plot_dir, f"Figure_maps_Belgium_{w0}_{w1}_RP{rp_map}{sel_tag}{season_tag}.pdf"), bbox_inches="tight")
plt.show()


###########################################################################################################################################################
####################################%%%%%    PAPER FIGURE 4: scatter TX90p vs P-E + maps (k out of n), GISCO boundaries     %%%%%%%%%%%%%%%%###################################
#%%
# Runs after the cells above, or on its own from the saved files (set rp_fig to the return period of a saved map file)

rp_fig = 5                                        # return period of the maps b-d (k out of n); the file Maps_..._RP<rp_fig>.nc must exist (run the maps cells with rp_map = rp_fig)
rp_compound = {"tx90p": 5, "pe": 5}              # dashed lines and compound region in panel a: both indices beyond their 5-year levels
colour_years = (2018, 2019, 2020, 2021, 2022)    # years drawn on top in panel a
highlight_years = (2018, 2019, 2020, 2021, 2022) # large marker + year label (same colour scale as all years, no year legend)

# always read the files of the current season (Mi, Me), so that maps of another season left in memory are not used
maps = xr.open_dataset(os.path.join(var_dir, f"Maps_{window_years[0]}_{window_years[1]}_RP{rp_fig}{sel_tag}{season_tag}.nc"))
if "df_ind" not in globals():
    df_ind = pd.read_csv(os.path.join(var_dir, f"tx90p_pe_gmst{season_tag}.csv"))
n_maps = {"BIV": maps.n_BIV.values, "P-E": maps.n_PE.values, "TX90p": maps.n_TX90p.values}   # NaN where no data; clipped to the GISCO border

# thresholds of panel a: stationary return levels of the national indices (same fits as the attribution)
th_tx_fig = rl_gev_upper(df_ind.tx90p.values, rp_compound["tx90p"])
th_pe_fig = rl_norm_lower(df_ind.pe.values, rp_compound["pe"])
comp_years = df_ind.year[(df_ind.pe < th_pe_fig) & (df_ind.tx90p > th_tx_fig)].tolist()
print(f"Season {Mi}-{Me}: TX90p > {th_tx_fig:.1f} d ({rp_compound['tx90p']}-yr), P-E < {th_pe_fig:.1f} mm ({rp_compound['pe']}-yr); compound years:", comp_years)

bnd = belgium_boundaries(shp_dir, url_countries, url_provinces)

Figure4_scatter_maps(df_ind, maps.longitude.values, maps.latitude.values, n_maps, bnd, rp_fig, window_years,
                     th_tx_fig, th_pe_fig, year_cols_paper, ev_cols, plot_dir, save_plot,
                     colour_years=colour_years, highlight_years=highlight_years,
                     label_offsets={2019: (12, -20)},                   # move a year label (points); default is above right
                     rp_lines=(rp_compound["tx90p"], rp_compound["pe"]),
                     fname=f"Figure4_scatter_maps{sel_tag}{season_tag}",
                     highlight_colour="#E8645A")     # colour of the highlighted years (None = colour of the colour bar)


#%% Supplementary: trends 1954-2022

fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), subplot_kw=subplot_kw)
for ax, (lab, sl, p, unit, cmap, let) in zip(axes, [("P-E", sl_pe, p_pe, "mm", "BrBG", "a"), ("TX90p", sl_tx, p_tx, "days", "RdBu_r", "b")]):
    v = np.nanmax(np.abs(sl))
    plot_map(ax, grid(sl, lab), f"{let}) {lab}: trend {first_year}-{last_year}", cmap, -v, v, mask=mask, label=f"{unit} per decade")
    LON, LAT = np.meshgrid(mask.longitude, mask.latitude)
    sig = (p < 0.05) & m2d
    kw = dict(transform=ccrs.PlateCarree()) if HAS_CARTOPY else {}
    ax.scatter(LON[sig], LAT[sig], s=1.5, c="k", marker=".", lw=0, **kw)

if save_plot == "Yes":
    plt.savefig(os.path.join(plot_dir, f"FigureS_trend_maps_Belgium{season_tag}.png"), dpi=600, bbox_inches="tight")
plt.show()
