"""Permanent pytest regression suite for mh370_armada_residual_map (SWARM_IT_RULES.md Rule 4)."""
from __future__ import annotations

import os
import numpy as np
import pytest
from shapely.geometry import Polygon

from src.grid import AnalysisGrid, build_grid, compute_ellipsoidal_row_areas_km2
from src.loaders import (
    _parse_speed_from_label,
    _rasterize_geom,
    build_dstg_7th_arc_prior,
    build_pleiades_drift_likelihood,
    compute_native_slope_and_tri,
    load_armada_tracks,
    load_atsb_phase2_masks,
    load_ausseabed_terrain,
    load_search_areas_kml,
    rasterize_armada_footprint,
)
from src.models import compute_campaign_pod, run_model_a, run_model_b, run_model_c

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "data")


def test_ellipsoidal_area_matches_analytical_zone():
    """Verify Assumption A8: WGS84 cell areas at 35S are ~18% smaller than at equator (cos(-35 deg) = 0.819)."""
    lats = np.array([0.0, -35.0, -39.0])
    areas = compute_ellipsoidal_row_areas_km2(lats, 0.01)
    # Equator 0.01 x 0.01 deg is ~1.2309 km^2
    assert 1.22 < areas[0] < 1.24
    # Ratio at 35S should be close to cos(35 deg) ~ 0.819
    ratio = areas[1] / areas[0]
    assert 0.815 < ratio < 0.825
    assert areas[2] < areas[1] < areas[0]


def test_native_slope_anti_smoothing_proof():
    """Verify Assumption A2: computing slope on native 150m grid before aggregating preserves steep scarps."""
    # Construct a synthetic 150m bathymetry grid with a 30-degree Broken Ridge escarpment step
    ny, nx = 30, 30
    res_lat = 0.0018  # ~200m
    res_lon = 0.0022  # ~200m at 35S
    row_lats = -35.0 - np.arange(ny) * res_lat
    dx_m = res_lon * 111319.49 * np.cos(np.deg2rad(-35.0))
    # Steep ridge of width 4 pixels (~800m): rises 400m over 2 pixels (~400m) -> ~45 deg slope!
    z = np.full((ny, nx), -4000.0, dtype=np.float64)
    z[:, 14:16] = -3600.0
    z[:, 16:18] = -3200.0
    z[:, 18:20] = -3600.0

    slope_native, tri_native = compute_native_slope_and_tri(z, res_lon, res_lat, row_lats)
    p90_native = np.nanpercentile(slope_native, 90)
    max_native = np.nanmax(slope_native)

    # Downsample elevation 6x6 first (simulating naive 0.01 deg aggregation before slope)
    z_coarse = z.reshape(5, 6, 5, 6).mean(axis=(1, 3))
    slope_coarse, _ = compute_native_slope_and_tri(
        z_coarse, res_lon * 6, res_lat * 6, row_lats[::6]
    )
    max_coarse = np.nanmax(slope_coarse)

    assert max_native > 35.0, f"Expected steep native scarp > 35 deg, got {max_native}"
    assert max_coarse < 15.0, f"Expected coarse-first smoothing to attenuate scarp < 15 deg, got {max_coarse}"
    assert p90_native > max_coarse * 0.8


def test_speed_label_parser():
    ts, sp = _parse_speed_from_label("2025-03-06 11:00Z 10.2kts, 278.0°")
    assert ts == "2025-03-06 11:00Z"
    assert sp == pytest.approx(10.2)

    ts2, sp2 = _parse_speed_from_label("2025-02-08 09:00Z -kts, -°")
    assert ts2 == "2025-02-08 09:00Z"
    assert sp2 is None


def test_pod_monotonicity_and_bounds():
    """Verify POD strictly decreases with steeper slope and higher TRI, and remains in [0, pod0]."""
    slopes = np.array([0.0, 5.0, 10.0, 20.0, 35.0])
    tris = np.array([0.0, 10.0, 40.0, 100.0, 200.0])
    pod = compute_campaign_pod(slopes, tris, pod0=0.95, alpha=0.40)
    assert np.all(pod >= 0.95 * 0.40 - 1e-9)
    assert np.all(pod <= 0.95 + 1e-9)
    assert np.all(np.diff(pod) < 0.0)


@pytest.mark.skipif(
    not os.path.isdir(os.path.join(DATA_DIR, "raw", "ausseabed")),
    reason="Raw AusSeabed GeoTIFF/tile data excluded from lightweight archive; download per data/manifest.json",
)
def test_real_data_atsb_4layer_and_models_determinism():
    """Verify Assumption A4 (4-layer Phase-2 tile mosaic includes AUV infill, rejects WFS convex-hull bloat) and determinism."""
    sa = load_search_areas_kml(DATA_DIR)
    grid = build_grid(sa["arc7_coords"])
    atsb_p2 = load_atsb_phase2_masks(DATA_DIR, grid)
    atsb_outer = _rasterize_geom(sa["atsb_outer_geom"], grid)
    oi2024 = _rasterize_geom(sa["oi2024_geom"], grid)

    # Regression test 1: 4-layer tile mosaic must cover strictly more of ATSB outer than WFS Deep-Tow alone
    # (proving the 4th AUV SSS 2015-17 infill + SAS layers are captured)
    outer_area = float(grid.cell_area_km2[atsb_outer].sum())
    p2_4layer_in_outer = float(grid.cell_area_km2[atsb_outer & atsb_p2["atsb_phase2_any"]].sum())
    wfs_dt_in_outer = float(grid.cell_area_km2[atsb_outer & atsb_p2["wfs_deeptow_only"]].sum())
    assert outer_area > 50000.0
    assert p2_4layer_in_outer > wfs_dt_in_outer + 5000.0, (
        f"Expected 4-layer mosaic ({p2_4layer_in_outer:.1f}) to exceed WFS Deep-Tow ({wfs_dt_in_outer:.1f}) by >5000 km^2"
    )
    # Regression test 2: No WFS GoPhoenix convex-hull bloat inside the 2024 proposed area!
    p2_in_2024 = float(grid.cell_area_km2[oi2024 & atsb_p2["atsb_phase2_any"]].sum())
    assert p2_in_2024 < 1000.0, f"Convex-hull bloat regression: ATSB Phase-2 inside OI 2024 proposed = {p2_in_2024:.1f} km^2"

    # Verify AIS tracks parse and separate transit vs on-station
    fixes = load_armada_tracks(DATA_DIR, grid)
    assert len(fixes) > 3000
    on_station = [f for f in fixes if f.on_station]
    transit = [f for f in fixes if not f.on_station]
    assert len(on_station) > 500
    assert len(transit) > 500

    # Verify Models A, B, C produce valid probability distributions summing to 1.0
    terrain = load_ausseabed_terrain(DATA_DIR, grid)
    oi2018 = _rasterize_geom(sa["oi2018_geom"], grid)
    oi2526 = rasterize_armada_footprint(fixes, grid, auv_radius_km=5.5)["oi2526_any"]
    prior = build_dstg_7th_arc_prior(DATA_DIR, grid)
    pleiades = build_pleiades_drift_likelihood(grid, flotsam_floor=0.05)

    assert prior.sum() == pytest.approx(1.0, abs=1e-9)

    ra1 = run_model_a(prior, grid, terrain, atsb_p2["atsb_phase2_any"], atsb_outer, oi2018, oi2526)
    ra2 = run_model_a(prior, grid, terrain, atsb_p2["atsb_phase2_any"], atsb_outer, oi2018, oi2526)
    rb = run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, oi2526)
    rc = run_model_c(prior, pleiades, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, oi2526)

    assert np.array_equal(ra1.posterior, ra2.posterior)
    assert ra1.posterior.sum() == pytest.approx(1.0, abs=1e-9)
    assert rb.posterior.sum() == pytest.approx(1.0, abs=1e-9)
    assert rc.posterior.sum() == pytest.approx(1.0, abs=1e-9)
    # Correlated terrain shadowing in Model C must yield strictly >= survival than independent Model B on steep covered cells
    steep_cov = terrain.valid_mask & (terrain.slope_p90 > 20.0) & (atsb_p2["atsb_phase2_any"] | oi2018)
    assert np.any(steep_cov)
    assert float(rc.survival[steep_cov].mean()) > float(rb.survival[steep_cov].mean())


def test_peak_rss_under_400mb():
    """R2 regression test: chunked slope_p90 loader must keep peak RSS strictly < 0.4 GB (400 MB)."""
    import resource, sys
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # On macOS ru_maxrss is in bytes; on Linux it is in kilobytes
    rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0
    assert rss_mb < 400.0, f"Peak RSS regression: {rss_mb:.1f} MB >= 400.0 MB"
