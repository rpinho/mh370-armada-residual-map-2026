"""Raw data loaders: AusSeabed 150m bathymetry, ATSB Phase 2 sonar, OI 2018 & 2025-26 Armada tracks, DSTG prior, CSIRO Pleiades drift."""
from __future__ import annotations

from dataclasses import dataclass
import glob
import json
import os
import re
import xml.etree.ElementTree as ET
import numpy as np
import rasterio
from rasterio.features import rasterize
import shapely
from shapely.geometry import LineString, MultiPolygon, Polygon, shape
from shapely.ops import unary_union
from shapely.validation import make_valid

from .grid import AnalysisGrid, NM_TO_KM, get_transformers


@dataclass(frozen=True)
class TerrainLayers:
    depth_mean: np.ndarray     # meters (negative = below sea level)
    slope_mean: np.ndarray     # degrees (computed on native 150m grid before aggregation)
    slope_p90: np.ndarray      # degrees (90th percentile of native 150m slopes in each 0.01 deg cell)
    slope_max: np.ndarray      # degrees
    tri_mean: np.ndarray       # Terrain Ruggedness Index (m), computed on native 150m grid
    valid_mask: np.ndarray     # bool, True where AusSeabed 150m bathy exists


@dataclass(frozen=True)
class TrackFix:
    phase: str
    vessel: str
    timestamp: str
    lon: float
    lat: float
    speed_kts: float | None
    on_station: bool


def compute_native_slope_and_tri(
    elev: np.ndarray,
    res_lon_deg: float,
    res_lat_deg: float,
    row_lats: np.ndarray,
    work_bufs: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Horn's 3x3 slope (degrees) and Terrain Ruggedness Index (m) on native bathymetry pixels.

    Uses exact per-row metric pixel spacing dx(lat), dy to avoid lat/lon distortion.
    Optionally reuses preallocated float64 workspace buffers to keep peak RSS < 0.4 GB.
    """
    z = elev.astype(np.float64, copy=False)
    ny, nx = z.shape
    if work_bufs is not None and work_bufs[0].shape[0] >= ny and work_bufs[0].shape[1] >= nx:
        slope_deg = work_bufs[0][:ny, :nx]
        tri = work_bufs[1][:ny, :nx]
        dz_dx = work_bufs[2][:ny - 2, :nx - 2]
        tmp = work_bufs[3][:ny - 2, :nx - 2]
        slope_deg.fill(np.nan)
        tri.fill(np.nan)
    else:
        slope_deg = np.full((ny, nx), np.nan, dtype=np.float64)
        tri = np.full((ny, nx), np.nan, dtype=np.float64)
        if ny < 3 or nx < 3:
            return slope_deg, tri
        dz_dx = np.empty((ny - 2, nx - 2), dtype=np.float64)
        tmp = np.empty((ny - 2, nx - 2), dtype=np.float64)

    if ny < 3 or nx < 3:
        return slope_deg, tri

    # 3x3 neighborhood slices (zero-copy views)
    z1 = z[0:-2, 0:-2]; z2 = z[0:-2, 1:-1]; z3 = z[0:-2, 2:]
    z4 = z[1:-1, 0:-2]; z5 = z[1:-1, 1:-1]; z6 = z[1:-1, 2:]
    z7 = z[2:,   0:-2]; z8 = z[2:,   1:-1]; z9 = z[2:,   2:]

    # Local metric spacing (WGS84 meters per degree)
    lat_rad = np.deg2rad(row_lats[1:-1])[:, None]
    dx = res_lon_deg * 111319.49 * np.cos(lat_rad)
    dy = res_lat_deg * 110946.26

    # In-place Horn's dz/dx: ((z3 + 2*z6 + z9) - (z1 + 2*z4 + z7)) / (8*dx)
    np.copyto(dz_dx, z6)
    dz_dx *= 2.0
    dz_dx += z3
    dz_dx += z9
    np.copyto(tmp, z4)
    tmp *= 2.0
    tmp += z1
    tmp += z7
    dz_dx -= tmp
    dz_dx /= (8.0 * dx)

    # In-place Horn's dz/dy into slope_deg[1:-1, 1:-1]
    dz_dy = slope_deg[1:-1, 1:-1]
    np.copyto(dz_dy, z8)
    dz_dy *= 2.0
    dz_dy += z7
    dz_dy += z9
    np.copyto(tmp, z2)
    tmp *= 2.0
    tmp += z1
    tmp += z3
    dz_dy -= tmp
    dz_dy /= (8.0 * dy)

    np.hypot(dz_dx, dz_dy, out=dz_dy)
    np.arctan(dz_dy, out=dz_dy)
    np.rad2deg(dz_dy, out=dz_dy)

    # Riley et al. (1999) Terrain Ruggedness Index: RMS elevation difference to 8 neighbors (in-place)
    sq_sum = tri[1:-1, 1:-1]
    sq_sum.fill(0.0)
    for zn in (z1, z2, z3, z4, z6, z7, z8, z9):
        np.subtract(zn, z5, out=tmp)
        np.square(tmp, out=tmp)
        sq_sum += tmp
    sq_sum /= 8.0
    np.sqrt(sq_sum, out=sq_sum)
    return slope_deg, tri


def load_ausseabed_terrain(data_dir: str, grid: AnalysisGrid) -> TerrainLayers:
    """Load all AusSeabed 150m GeoTIFFs, compute native slopes/TRI, and aggregate onto the 0.01 deg grid.

    Streams slope_p90 histogram computation in 70-row chunks (<= 60 MB peak transient RAM)
    to keep total process RSS strictly < 0.4 GB while preserving bit-for-bit identical p90 values.
    """
    tifs = sorted(glob.glob(os.path.join(data_dir, "raw/ausseabed/bathy_*.tif")))
    if not tifs:
        raise FileNotFoundError(f"No AusSeabed bathy GeoTIFFs found under {data_dir}/raw/ausseabed")

    ny, nx = grid.shape
    depth_sum = np.zeros((ny, nx), dtype=np.float64)
    depth_cnt = np.zeros((ny, nx), dtype=np.int32)
    slope_sum = np.zeros((ny, nx), dtype=np.float64)
    slope_cnt = np.zeros((ny, nx), dtype=np.int32)
    slope_max = np.full((ny, nx), -np.inf, dtype=np.float64)
    tri_sum = np.zeros((ny, nx), dtype=np.float64)
    slope_p90 = np.full((ny, nx), np.nan, dtype=np.float64)

    import gc

    n_bins = 240
    bin_width = 0.25
    band_rows = 50  # Half-degree bands (14.4 MB uint8 histogram) keeps peak RSS strictly < 0.4 GB

    from .grid import LAT_MAX, LON_MIN, RES_DEG

    # Pre-read only metadata bounds per GeoTIFF
    tif_row_ranges: list[tuple[str, int, int]] = []
    with rasterio.Env(GDAL_CACHEMAX=16):
        for tif in tifs:
            with rasterio.open(tif) as src:
                r_top = int(np.floor((LAT_MAX - src.bounds.top) / RES_DEG)) - 1
                r_bot = int(np.ceil((LAT_MAX - src.bounds.bottom) / RES_DEG)) + 1
                tif_row_ranges.append((tif, r_top, r_bot))

        # Reusable 100-row uint8 histogram (28.8 MB) + fixed-size tile workspace (20 MB) to prevent malloc fragmentation
        hist_buf = np.zeros((band_rows * nx, n_bins), dtype=np.uint8)
        sub_rows = 10
        cdf_sub = np.empty((sub_rows * nx, n_bins), dtype=np.uint16)
        work_bufs = tuple(np.empty((600, 1024), dtype=np.float64) for _ in range(4))
        arr_buf = np.empty((600, 1024), dtype=np.float64)

        for r0 in range(0, ny, band_rows):
            r1 = min(r0 + band_rows, ny)
            ch_h = r1 - r0
            n_cells = ch_h * nx
            chunk_hist = hist_buf[:n_cells]
            chunk_hist.fill(0)

            for tif, tr0, tr1 in tif_row_ranges:
                if tr1 < r0 or tr0 >= r1:
                    continue
                with rasterio.open(tif) as src:
                    # Read only the row window overlapping [r0, r1) plus a 1-pixel halo for Horn's 3x3
                    res_lon, res_lat = src.res
                    lat_hi = LAT_MAX - r0 * RES_DEG
                    lat_lo = LAT_MAX - r1 * RES_DEG
                    row_start = max(0, int(np.floor((src.bounds.top - lat_hi) / res_lat)) - 2)
                    row_stop = min(src.height, int(np.ceil((src.bounds.top - lat_lo) / res_lat)) + 2)
                    if row_stop - row_start < 3:
                        continue
                    win = rasterio.windows.Window(0, row_start, src.width, row_stop - row_start)
                    h, w = row_stop - row_start, src.width
                    raw_tile = src.read(1, window=win)
                    if h <= arr_buf.shape[0] and w <= arr_buf.shape[1]:
                        arr = arr_buf[:h, :w]
                        np.copyto(arr, raw_tile)
                    else:
                        arr = raw_tile.astype(np.float64)
                    del raw_tile
                    if src.nodata is not None:
                        arr[arr == src.nodata] = np.nan
                    arr[(arr >= 0.0) | (arr < -11000.0)] = np.nan

                    win_top = src.bounds.top - row_start * res_lat
                    row_lats = win_top - (np.arange(h) + 0.5) * res_lat
                    col_lons = src.bounds.left + (np.arange(w) + 0.5) * res_lon

                    slope_deg, tri = compute_native_slope_and_tri(arr, res_lon, res_lat, row_lats, work_bufs=work_bufs)

                    gi = np.floor((LAT_MAX - row_lats) / RES_DEG).astype(np.int32)
                    gj = np.floor((col_lons - LON_MIN) / RES_DEG).astype(np.int32)
                    gi2d, gj2d = np.meshgrid(gi, gj, indexing="ij")

                    in_chunk = (gi2d >= r0) & (gi2d < r1) & (gj2d >= 0) & (gj2d < nx)
                    valid_d = in_chunk & np.isfinite(arr)
                    if np.any(valid_d):
                        r_idx = gi2d[valid_d]
                        c_idx = gj2d[valid_d]
                        np.add.at(depth_sum, (r_idx, c_idx), arr[valid_d])
                        np.add.at(depth_cnt, (r_idx, c_idx), 1)

                    valid_s = in_chunk & np.isfinite(slope_deg) & np.isfinite(tri)
                    if np.any(valid_s):
                        r_idx = gi2d[valid_s]
                        c_idx = gj2d[valid_s]
                        s_vals = slope_deg[valid_s]
                        t_vals = tri[valid_s]
                        np.add.at(slope_sum, (r_idx, c_idx), s_vals)
                        np.add.at(slope_cnt, (r_idx, c_idx), 1)
                        np.add.at(tri_sum, (r_idx, c_idx), t_vals)
                        np.maximum.at(slope_max, (r_idx, c_idx), s_vals)

                        flat_local = (r_idx - r0) * nx + c_idx
                        b_idx = np.clip((s_vals / bin_width).astype(np.int32), 0, n_bins - 1)
                        np.add.at(chunk_hist, (flat_local, b_idx), 1)

                    del arr, slope_deg, tri, gi2d, gj2d, in_chunk, valid_d, valid_s

            # Compute p90 in tiny 10-row sub-slices (5.7 MB transient RAM)
            for s0 in range(0, ch_h, sub_rows):
                s1 = min(s0 + sub_rows, ch_h)
                m = (s1 - s0) * nx
                sub_h = chunk_hist[s0 * nx : s1 * nx]
                cdf = cdf_sub[:m]
                np.cumsum(sub_h, axis=1, dtype=np.uint16, out=cdf)
                totals = cdf[:, -1]
                thresh = np.ceil(0.90 * totals).astype(np.uint16)
                p90_bin = np.argmax(cdf >= thresh[:, None], axis=1)
                slope_p90[r0 + s0 : r0 + s1, :] = np.where(totals > 0, (p90_bin + 0.5) * bin_width, np.nan).reshape(s1 - s0, nx)

        del hist_buf, cdf_sub, work_bufs, arr_buf
    gc.collect()

    valid_mask = slope_cnt > 0
    depth_mean = np.where(depth_cnt > 0, depth_sum / np.maximum(depth_cnt, 1), np.nan)
    slope_mean = np.where(valid_mask, slope_sum / np.maximum(slope_cnt, 1), np.nan)
    tri_mean = np.where(valid_mask, tri_sum / np.maximum(slope_cnt, 1), np.nan)
    slope_max = np.where(valid_mask, slope_max, np.nan)

    return TerrainLayers(
        depth_mean=depth_mean,
        slope_mean=slope_mean,
        slope_p90=slope_p90,
        slope_max=slope_max,
        tri_mean=tri_mean,
        valid_mask=valid_mask,
    )


def _parse_kml_coords(coord_text: str) -> list[tuple[float, float]]:
    pts = []
    for tok in coord_text.strip().split():
        parts = tok.split(",")
        if len(parts) >= 2:
            pts.append((float(parts[0]), float(parts[1])))
    return pts


def _ring_to_valid_polygon(coords: list[tuple[float, float]]) -> Polygon | MultiPolygon:
    if coords[0] != coords[-1]:
        coords = coords + [coords[0]]
    poly = Polygon(coords)
    if not poly.is_valid:
        poly = make_valid(poly)
    return poly


def load_search_areas_kml(data_dir: str) -> dict[str, object]:
    """Load Search areas/doc.kml: 7th arc polyline, OI 2018 polygon, OI 2024 proposed, ATSB outer boundary."""
    kml_path = os.path.join(data_dir, "raw/caption/unpacked/Search areas/doc.kml")
    tree = ET.parse(kml_path)
    root = tree.getroot()
    ns = "{http://www.opengis.net/kml/2.2}"

    arc7_pts: list[tuple[float, float]] = []
    oi2018_polys = []
    oi2024_polys = []
    atsb_outer_polys = []

    for pm in root.findall(f".//{ns}Placemark"):
        name_el = pm.find(f"{ns}name")
        name = name_el.text.strip() if (name_el is not None and name_el.text) else ""
        coord_els = pm.findall(f".//{ns}coordinates")
        if name == "Arc 7 at 20000ft":
            for c in coord_els:
                if c.text:
                    arc7_pts.extend(_parse_kml_coords(c.text))
        elif name == "Ocean Infinity 2018 search":
            for c in coord_els:
                if c.text:
                    pts = _parse_kml_coords(c.text)
                    if len(pts) >= 4:
                        oi2018_polys.append(_ring_to_valid_polygon(pts))
        elif name == "Ocean Infinity proposed 2024 area":
            for c in coord_els:
                if c.text:
                    pts = _parse_kml_coords(c.text)
                    if len(pts) >= 4:
                        oi2024_polys.append(_ring_to_valid_polygon(pts))
        elif name == "Australia/China/Malaysia 2014-2017 search":
            for c in coord_els:
                if c.text:
                    pts = _parse_kml_coords(c.text)
                    if len(pts) >= 4:
                        atsb_outer_polys.append(_ring_to_valid_polygon(pts))

    return {
        "arc7_coords": arc7_pts,
        "oi2018_geom": unary_union(oi2018_polys) if oi2018_polys else None,
        "oi2024_geom": unary_union(oi2024_polys) if oi2024_polys else None,
        "atsb_outer_geom": unary_union(atsb_outer_polys) if atsb_outer_polys else None,
    }


def _rasterize_geoms(geoms: list, grid: AnalysisGrid) -> np.ndarray:
    shapes = [(g, 1) for g in geoms if g is not None and not getattr(g, "is_empty", False)]
    if not shapes:
        return np.zeros(grid.shape, dtype=bool)
    mask = rasterize(
        shapes,
        out_shape=grid.shape,
        transform=grid.transform,
        fill=0,
        dtype=np.uint8,
        all_touched=False,
    )
    return mask.astype(bool)


def _rasterize_geom(geom, grid: AnalysisGrid) -> np.ndarray:
    return _rasterize_geoms([geom], grid)


def load_atsb_phase2_4layer_tiles(data_dir: str, grid: AnalysisGrid, z: int = 9) -> tuple[np.ndarray, np.ndarray]:
    """Load the official 4-layer Geoscience Australia Phase 2 5m sonar mosaic tiles (L{z}R{r}C{c}.png).

    Includes ALL 4 Phase-2 layers: Deep-Tow SSS, AUV SSS 2015-17 infill, DHJ SAS, and Go Phoenix SAS.
    Returns (mask_bool, cov_frac_float) on the 0.01-deg AnalysisGrid.
    """
    import math
    from PIL import Image

    tile_dir = os.path.join(data_dir, f"raw/ausseabed_tiles_z{z}")
    if not os.path.isdir(tile_dir):
        raise FileNotFoundError(f"Missing 4-layer Phase-2 tile cache: {tile_dir}")

    n = 2 ** z
    # Map every grid cell center (lon, lat) -> exact fractional tile & pixel coordinate in Web Mercator XYZ
    lat_rad = np.deg2rad(grid.lats)
    y_tile_f = (1.0 - np.log(np.tan(lat_rad) + 1.0 / np.cos(lat_rad)) / math.pi) / 2.0 * n
    x_tile_f = (grid.lons + 180.0) / 360.0 * n

    # Also sample 3x3 subpixel offsets inside each 0.01 deg cell to compute exact sub-cell coverage fraction
    offsets = [-0.0033, 0.0, 0.0033]
    ny, nx = grid.shape
    hit_count = np.zeros((ny, nx), dtype=np.uint8)

    # Preload all existing tiles into memory (only ~40-60 non-empty 256x256 PNGs -> < 4 MB)
    tile_alpha: dict[tuple[int, int], np.ndarray] = {}
    for fname in os.listdir(tile_dir):
        if not fname.endswith(".png"):
            continue
        m = re.match(rf"L{z}R(\d+)C(\d+)\.png$", fname)
        if not m:
            continue
        r_idx, c_idx = int(m.group(1)), int(m.group(2))
        fpath = os.path.join(tile_dir, fname)
        if os.path.getsize(fpath) < 250:
            continue  # empty transparent tile
        im = Image.open(fpath).convert("RGBA")
        alpha = np.asarray(im)[:, :, 3] > 0
        if np.any(alpha):
            tile_alpha[(r_idx, c_idx)] = alpha

    for dlat in offsets:
        l_rad = np.deg2rad(grid.lats + dlat)
        yf = (1.0 - np.log(np.tan(l_rad) + 1.0 / np.cos(l_rad)) / math.pi) / 2.0 * n
        r_arr = np.floor(yf).astype(np.int32)
        py_arr = np.clip(np.floor((yf - r_arr) * 256.0).astype(np.int32), 0, 255)
        for dlon in offsets:
            xf = (grid.lons + dlon + 180.0) / 360.0 * n
            c_arr = np.floor(xf).astype(np.int32)
            px_arr = np.clip(np.floor((xf - c_arr) * 256.0).astype(np.int32), 0, 255)
            # Vectorized lookup per unique tile
            for (tr, tc), alpha in tile_alpha.items():
                ri = np.flatnonzero(r_arr == tr)
                ci = np.flatnonzero(c_arr == tc)
                if ri.size == 0 or ci.size == 0:
                    continue
                vals = alpha[np.ix_(py_arr[ri], px_arr[ci])]
                hit_count[np.ix_(ri, ci)] += vals.astype(np.uint8)

    cov_frac = hit_count.astype(np.float64) / 9.0
    return cov_frac >= 0.33, cov_frac


def load_atsb_phase2_masks(data_dir: str, grid: AnalysisGrid) -> dict[str, np.ndarray]:
    """Load exact 4-layer ATSB Phase 2 sonar coverage from AusSeabed 5m tiles + WFS Deep-Tow split.

    NOTE: AusSeabed WFS omits the 4th AUV SSS 2015-17 infill layer and serves coarse bounding polygons
    for DHJ/GoPhoenix SAS. Using the official 4-layer tile mosaic (MH370_Phase2_5m_WGS84) prevents
    both (a) convex-hull over-coverage and (b) false 'holiday' classification of AUV-infilled seabed.
    """
    atsb_4layer, cov_frac = load_atsb_phase2_4layer_tiles(data_dir, grid, z=9)

    # Also rasterize WFS Deep-Tow SSS exact swath polygon to separate Deep-Tow SSS vs AUV/SAS infill
    import gc
    dt_path = os.path.join(data_dir, "raw/ausseabed/phase2_sss_deeptow.geojson")
    with open(dt_path) as f:
        gj = json.load(f)
    raw_geoms = [feat["geometry"] for feat in gj.get("features", []) if feat.get("geometry")]
    del gj
    wfs_deeptow = _rasterize_geoms(raw_geoms, grid)
    del raw_geoms
    gc.collect()

    sss_deeptow = atsb_4layer & wfs_deeptow
    auv_or_sas = atsb_4layer & (~wfs_deeptow)
    return {
        "atsb_phase2_any": atsb_4layer,
        "atsb_tile_cov_frac": cov_frac,
        "sss_deeptow": sss_deeptow,
        "atsb_sas_any": auv_or_sas,
        "wfs_deeptow_only": wfs_deeptow,
    }


def _parse_speed_from_label(label: str) -> tuple[str, float | None]:
    """Parse timestamp and speed in knots from MH370-CAPTION placemark labels like '2025-03-06 11:00Z 10.2kts, 278.0°'."""
    ts_m = re.match(r"(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}Z?)", label)
    ts = ts_m.group(1) if ts_m else ""
    sp_m = re.search(r"([0-9]+(?:\.[0-9]+)?)\s*kts", label, re.I)
    sp = float(sp_m.group(1)) if sp_m else None
    return ts, sp


def load_armada_tracks(data_dir: str, grid: AnalysisGrid, max_speed_kts: float = 6.5) -> list[TrackFix]:
    """Load Armada 78-06 (Phases 1-2) and Armada 86-05 (Phases 3-4/live) AIS point fixes with transit filtering."""
    sources = [
        ("Phase 1", "Armada 78-06", "raw/caption/unpacked/Armada-78-06-2025-02-08-to-2025-03-06-Phase1/doc.kml"),
        ("Phase 2", "Armada 78-06", "raw/caption/unpacked/ARMADA 78 06 - Phase 2 -2025-03-06-to-2025-04-08-MH370-CAPTION.net.kml"),
        ("Phase 3", "Armada 86-05", "raw/caption/unpacked/ARMADA 86 05 - Phase 3 - 2025-12-30-to-2026-01-23-MH370-CAPTION.net.kml"),
        ("Phase 4", "Armada 86-05", "raw/trise5631/tracking_MH370-CAPTION.net.kml"),
    ]
    from .grid import LAT_MAX, LAT_MIN, LON_MAX, LON_MIN, RES_DEG
    ny, nx = grid.shape

    fixes: list[TrackFix] = []
    for phase, vessel, rel in sources:
        path = os.path.join(data_dir, rel)
        tree = ET.parse(path)
        root = tree.getroot()
        for pm in root.iter():
            if not pm.tag.endswith("Placemark"):
                continue
            name = ""
            pt_el = None
            for ch in pm:
                if ch.tag.endswith("name") and ch.text:
                    name = ch.text.strip()
                elif ch.tag.endswith("Point"):
                    pt_el = ch
            if pt_el is None:
                continue
            coord_el = None
            for ch in pt_el.iter():
                if ch.tag.endswith("coordinates") and ch.text:
                    coord_el = ch
                    break
            if coord_el is None:
                continue
            pts = _parse_kml_coords(coord_el.text)
            if not pts:
                continue
            lon, lat = pts[0]
            ts, sp = _parse_speed_from_label(name)

            # Frozen on-station filter (FREEZE.md Section 3.4)
            in_domain = (LAT_MIN <= lat <= LAT_MAX) and (LON_MIN <= lon <= LON_MAX)
            near_arc = False
            if in_domain:
                ri = int(np.clip(np.floor((LAT_MAX - lat) / RES_DEG), 0, ny - 1))
                ci = int(np.clip(np.floor((lon - LON_MIN) / RES_DEG), 0, nx - 1))
                near_arc = abs(float(grid.arc_dist_km[ri, ci])) <= 120.0
            speed_ok = (sp is None) or (sp <= max_speed_kts)
            on_station = in_domain and near_arc and speed_ok

            fixes.append(TrackFix(
                phase=phase,
                vessel=vessel,
                timestamp=ts,
                lon=lon,
                lat=lat,
                speed_kts=sp,
                on_station=on_station,
            ))
    return fixes


def rasterize_armada_footprint(
    fixes: list[TrackFix],
    grid: AnalysisGrid,
    auv_radius_km: float = 5.5,
    max_seg_km: float = 40.0,
) -> dict[str, np.ndarray]:
    """Convert on-station Armada AIS fixes into buffered AUV operational coverage masks (per-phase & union)."""
    to_m, to_deg = get_transformers()
    radius_m = auv_radius_km * 1000.0
    max_seg_m = max_seg_km * 1000.0

    by_phase: dict[str, list[TrackFix]] = {}
    for fx in fixes:
        if fx.on_station:
            by_phase.setdefault(fx.phase, []).append(fx)

    masks: dict[str, np.ndarray] = {}
    all_geoms = []
    for phase, p_fixes in sorted(by_phase.items()):
        pts_m = [to_m.transform(f.lon, f.lat) for f in p_fixes]
        geoms_m = []
        # Connect consecutive on-station fixes if within max_seg_m; otherwise buffer single point
        from shapely.geometry import Point
        for i, pt in enumerate(pts_m):
            if i > 0:
                prev = pts_m[i - 1]
                d = np.hypot(pt[0] - prev[0], pt[1] - prev[1])
                if 1.0 <= d <= max_seg_m:
                    geoms_m.append(LineString([prev, pt]).buffer(radius_m, quad_segs=8))
                else:
                    geoms_m.append(Point(pt).buffer(radius_m, quad_segs=8))
            else:
                geoms_m.append(Point(pt).buffer(radius_m, quad_segs=8))
        if geoms_m:
            geoms_deg = [
                shapely.transform(g, lambda coords: np.column_stack(to_deg.transform(coords[:, 0], coords[:, 1])))
                for g in geoms_m
            ]
            masks[phase] = _rasterize_geoms(geoms_deg, grid)
            all_geoms.append(masks[phase])
        else:
            masks[phase] = np.zeros(grid.shape, dtype=bool)

    if all_geoms:
        union_mask = np.zeros(grid.shape, dtype=bool)
        for m in all_geoms:
            union_mask |= m
        masks["oi2526_any"] = union_mask
    else:
        masks["oi2526_any"] = np.zeros(grid.shape, dtype=bool)
    return masks


def build_dstg_7th_arc_prior(data_dir: str, grid: AnalysisGrid, sigma_perp_nm: float = 20.0) -> np.ndarray:
    """Build the 2D 7th-arc prior: DSTG Fig 10.3 along-arc PDF x Gaussian cross-track PDF, normalized on corridor_60nm."""
    path = os.path.join(data_dir, "raw/ga_csiro/dstg_fig10_3_digitized.json")
    with open(path) as f:
        d = json.load(f)
    lat_tab = np.asarray(d["lat"], dtype=np.float64)
    p_tab = np.asarray(d["p"], dtype=np.float64)
    order = np.argsort(lat_tab)
    lat_tab = lat_tab[order]
    p_tab = p_tab[order]

    along_density = np.interp(grid.arc_lat, lat_tab, p_tab, left=0.0, right=0.0)
    sigma_km = sigma_perp_nm * NM_TO_KM
    cross_density = np.exp(-0.5 * (grid.arc_dist_km / sigma_km) ** 2)

    raw = along_density * cross_density * grid.cell_area_km2
    raw = np.where(grid.corridor_60nm, raw, 0.0)
    total = float(raw.sum())
    if total <= 0.0:
        raise ValueError("DSTG 7th-arc prior integrated to zero")
    return raw / total


def build_pleiades_drift_likelihood(
    grid: AnalysisGrid,
    flotsam_floor: float = 0.05,
) -> np.ndarray:
    """CSIRO Part III (Griffin & Oke 2017, EP174155) Pleiades-1A backward-drift likelihood surface.

    Frozen nodes (FREEZE.md Section 3.6):
      - Primary:    35.6S, 92.8E (w=0.65, sigma=28 km)
      - Secondary1: 34.7S, 92.6E (w=0.20, sigma=30 km)
      - Secondary2: 35.3S, 91.8E (w=0.15, sigma=30 km)
      - Flotsam null floor: epsilon_drift (default 0.05)
    """
    to_m, _ = get_transformers()
    gx, gy = to_m.transform(grid.lon2d, grid.lat2d)

    nodes = [
        (92.8, -35.6, 0.65, 28.0),
        (92.6, -34.7, 0.20, 30.0),
        (91.8, -35.3, 0.15, 30.0),
    ]
    mix = np.zeros(grid.shape, dtype=np.float64)
    for lon0, lat0, w, sigma_km in nodes:
        x0, y0 = to_m.transform(lon0, lat0)
        d_km = np.hypot(gx - x0, gy - y0) / 1000.0
        mix += w * np.exp(-0.5 * (d_km / sigma_km) ** 2)

    # Normalize peak of mixture to 1.0 before adding flotsam-null floor
    mix = mix / max(float(mix.max()), 1e-12)
    return (1.0 - flotsam_floor) * mix + flotsam_floor
