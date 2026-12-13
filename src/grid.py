"""Equal-area / metric spatial grid anchored to the 7th arc (32S - 39S)."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from pyproj import CRS, Geod, Transformer
from rasterio.transform import from_origin
import shapely
from shapely.geometry import LineString

# Frozen domain (FREEZE.md Section 2)
LAT_MIN = -39.0
LAT_MAX = -32.0
LON_MIN = 85.5
LON_MAX = 97.5
RES_DEG = 0.01  # 700 rows x 1200 cols

AEQD_PROJ = "+proj=aeqd +lat_0=-35.5 +lon_0=92.5 +datum=WGS84 +units=m +no_defs"
NM_TO_KM = 1.852


@dataclass(frozen=True)
class AnalysisGrid:
    lats: np.ndarray          # (ny,) cell centers, descending (north -> south)
    lons: np.ndarray          # (nx,) cell centers, ascending (west -> east)
    lat2d: np.ndarray         # (ny, nx)
    lon2d: np.ndarray         # (ny, nx)
    cell_area_km2: np.ndarray # (ny, nx) exact WGS84 ellipsoidal cell area in km^2
    transform: object         # rasterio Affine transform
    arc_dist_km: np.ndarray   # (ny, nx) signed distance to 7th arc (km; +east, -west)
    arc_lat: np.ndarray       # (ny, nx) latitude of nearest point on 7th arc
    corridor_25nm: np.ndarray # (ny, nx) bool, |dist| <= 25 NM (46.30 km)
    corridor_40nm: np.ndarray # (ny, nx) bool, |dist| <= 40 NM (74.08 km)
    corridor_60nm: np.ndarray # (ny, nx) bool, |dist| <= 60 NM (111.12 km)

    @property
    def shape(self) -> tuple[int, int]:
        return (len(self.lats), len(self.lons))


def get_transformers() -> tuple[Transformer, Transformer]:
    crs_wgs84 = CRS.from_epsg(4326)
    crs_aeqd = CRS.from_proj4(AEQD_PROJ)
    to_m = Transformer.from_crs(crs_wgs84, crs_aeqd, always_xy=True)
    to_deg = Transformer.from_crs(crs_aeqd, crs_wgs84, always_xy=True)
    return to_m, to_deg


def compute_ellipsoidal_row_areas_km2(lats: np.ndarray, res_deg: float) -> np.ndarray:
    """Exact WGS84 ellipsoidal area (km^2) for a single cell of width/height res_deg at each lat."""
    geod = Geod(ellps="WGS84")
    areas = np.empty(len(lats), dtype=np.float64)
    half = res_deg / 2.0
    for i, lat in enumerate(lats):
        lon_ring = [0.0, res_deg, res_deg, 0.0]
        lat_ring = [lat - half, lat - half, lat + half, lat + half]
        area_m2, _ = geod.polygon_area_perimeter(lon_ring, lat_ring)
        areas[i] = abs(area_m2) / 1e6
    return areas


def build_grid(arc_coords_lonlat: list[tuple[float, float]]) -> AnalysisGrid:
    """Build the frozen 0.01-degree analysis grid and compute signed distance to the 7th arc."""
    ny = int(round((LAT_MAX - LAT_MIN) / RES_DEG))
    nx = int(round((LON_MAX - LON_MIN) / RES_DEG))

    # Descending latitudes (row 0 = northernmost cell center) to match rasterio north-up convention
    lats = LAT_MAX - (np.arange(ny, dtype=np.float64) + 0.5) * RES_DEG
    lons = LON_MIN + (np.arange(nx, dtype=np.float64) + 0.5) * RES_DEG
    lon2d, lat2d = np.meshgrid(lons, lats)

    row_areas = compute_ellipsoidal_row_areas_km2(lats, RES_DEG)
    cell_area_km2 = np.broadcast_to(row_areas[:, None], (ny, nx)).copy()
    transform = from_origin(LON_MIN, LAT_MAX, RES_DEG, RES_DEG)

    # Filter arc points to local span [-42, -28] and densify in AEQD meters
    to_m, _ = get_transformers()
    local_arc = [(lon, lat) for lon, lat in arc_coords_lonlat if -43.0 <= lat <= -27.0]
    if len(local_arc) < 5:
        raise ValueError(f"Insufficient 7th arc points in local span: {len(local_arc)}")
    # Sort arc south-to-north by latitude for consistent sign convention
    local_arc.sort(key=lambda p: p[1])
    arc_line_deg = LineString(local_arc)
    arc_line_m = shapely.transform(arc_line_deg, lambda coords: np.column_stack(to_m.transform(coords[:, 0], coords[:, 1])))

    # Sample arc densely every 500 m for fast vectorized KDTree distance + sign
    total_len = arc_line_m.length
    n_samples = max(int(total_len / 500.0), 500)
    dists_along = np.linspace(0.0, total_len, n_samples)
    arc_pts_m = np.array([arc_line_m.interpolate(d).coords[0] for d in dists_along], dtype=np.float64)

    # Corresponding latitudes of dense arc samples
    _, to_deg = get_transformers()
    arc_sample_lon, arc_sample_lat = to_deg.transform(arc_pts_m[:, 0], arc_pts_m[:, 1])

    # Tangent vectors (pointing north-east along arc) to define +east / -west sign
    tangents = np.gradient(arc_pts_m, axis=0)
    tnorm = np.linalg.norm(tangents, axis=1, keepdims=True)
    tangents = tangents / np.maximum(tnorm, 1e-9)
    # Right-hand normal (eastward of north-east tangent): (ty, -tx)
    east_normal = np.column_stack([tangents[:, 1], -tangents[:, 0]])

    from scipy.spatial import cKDTree
    tree = cKDTree(arc_pts_m)

    # Chunked AEQD projection + KDTree query (100 rows at a time) keeps peak RSS < 0.4 GB
    arc_dist_km = np.empty((ny, nx), dtype=np.float64)
    arc_lat = np.empty((ny, nx), dtype=np.float64)
    for r0 in range(0, ny, 100):
        r1 = min(r0 + 100, ny)
        gx, gy = to_m.transform(lon2d[r0:r1].ravel(), lat2d[r0:r1].ravel())
        pts = np.column_stack([gx, gy])
        dist_m, idx = tree.query(pts, workers=1)
        vec = pts - arc_pts_m[idx]
        sign = np.where(np.sum(vec * east_normal[idx], axis=1) >= 0.0, 1.0, -1.0)
        arc_dist_km[r0:r1] = (sign * dist_m / 1000.0).reshape(r1 - r0, nx)
        arc_lat[r0:r1] = arc_sample_lat[idx].reshape(r1 - r0, nx)
        del gx, gy, pts, dist_m, idx, vec, sign

    abs_d = np.abs(arc_dist_km)
    return AnalysisGrid(
        lats=lats,
        lons=lons,
        lat2d=lat2d,
        lon2d=lon2d,
        cell_area_km2=cell_area_km2,
        transform=transform,
        arc_dist_km=arc_dist_km,
        arc_lat=arc_lat,
        corridor_25nm=abs_d <= 25.0 * NM_TO_KM,
        corridor_40nm=abs_d <= 40.0 * NM_TO_KM,
        corridor_60nm=abs_d <= 60.0 * NM_TO_KM,
    )
