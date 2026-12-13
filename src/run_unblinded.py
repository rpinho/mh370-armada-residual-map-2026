"""Frozen unblinded analysis script for Lead #60 (mh370_armada_residual_map).

Run ONLY after pre-unblinding 6,000-trial calibration (src/null_calibration.py) passes all gates.
"""
from __future__ import annotations

import csv
import json
import os
import time
import numpy as np

from .grid import build_grid
from .loaders import (
    _rasterize_geom,
    build_dstg_7th_arc_prior,
    build_pleiades_drift_likelihood,
    load_armada_tracks,
    load_atsb_phase2_masks,
    load_ausseabed_terrain,
    load_search_areas_kml,
    rasterize_armada_footprint,
)
from .models import run_model_a, run_model_b, run_model_c


def _area_km2(grid, mask: np.ndarray) -> float:
    return round(float(grid.cell_area_km2[mask].sum()), 1)


def run_unblinded(data_dir: str, results_dir: str) -> dict:
    t0 = time.time()
    os.makedirs(results_dir, exist_ok=True)

    # Verify pre-unblinding gate file exists and passed
    cal_path = os.path.join(results_dir, "null_calibration.json")
    if not os.path.exists(cal_path):
        raise RuntimeError("Pre-unblinding gate missing: run src/null_calibration.py first.")
    with open(cal_path) as f:
        cal = json.load(f)
    if not cal.get("all_gates_passed"):
        raise RuntimeError("Pre-unblinding gates did NOT pass; aborting unblinding.")

    # Load frozen datasets
    sa = load_search_areas_kml(data_dir)
    grid = build_grid(sa["arc7_coords"])
    terrain = load_ausseabed_terrain(data_dir, grid)
    atsb_p2 = load_atsb_phase2_masks(data_dir, grid)
    atsb_outer = _rasterize_geom(sa["atsb_outer_geom"], grid)
    oi2018 = _rasterize_geom(sa["oi2018_geom"], grid)
    oi2024_prop = _rasterize_geom(sa["oi2024_geom"], grid)

    fixes = load_armada_tracks(data_dir, grid)
    armada_30 = rasterize_armada_footprint(fixes, grid, auv_radius_km=3.0)
    armada_55 = rasterize_armada_footprint(fixes, grid, auv_radius_km=5.5)
    armada_80 = rasterize_armada_footprint(fixes, grid, auv_radius_km=8.0)

    prior = build_dstg_7th_arc_prior(data_dir, grid)
    pleiades_05 = build_pleiades_drift_likelihood(grid, flotsam_floor=0.05)

    # Per-phase Armada AIS summary
    phase_summary = {}
    for ph in ["Phase 1", "Phase 2", "Phase 3", "Phase 4"]:
        p_all = [f for f in fixes if f.phase == ph]
        p_on = [f for f in p_all if f.on_station]
        ts_all = [f.timestamp for f in p_all if f.timestamp]
        ts_on = [f.timestamp for f in p_on if f.timestamp]
        m55 = armada_55.get(ph, np.zeros(grid.shape, dtype=bool))
        phase_summary[ph] = {
            "vessel": p_all[0].vessel if p_all else "",
            "total_fixes": len(p_all),
            "on_station_fixes": len(p_on),
            "date_range_all": [min(ts_all), max(ts_all)] if ts_all else [],
            "date_range_on_station": [min(ts_on), max(ts_on)] if ts_on else [],
            "footprint_km2_r5p5": _area_km2(grid, m55),
            "footprint_in_40nm_km2_r5p5": _area_km2(grid, m55 & grid.corridor_40nm),
        }

    # Exact coverage accounting in ±25 NM and ±40 NM (and inside 2024 proposed area)
    prev_cov = atsb_p2["atsb_phase2_any"] | oi2018
    coverage_accounting = {}
    for band_name, band_mask in [
        ("corridor_25nm_32S_39S", grid.corridor_25nm),
        ("corridor_40nm_32S_39S", grid.corridor_40nm),
        ("oi_proposed_2024_area", oi2024_prop),
    ]:
        atsb_out_b = band_mask & atsb_outer
        atsb_p2_b = band_mask & atsb_p2["atsb_phase2_any"]
        atsb_holidays_b = atsb_out_b & (~atsb_p2["atsb_phase2_any"])
        oi18_b = band_mask & oi2018
        oi18_new_b = oi18_b & (~atsb_p2["atsb_phase2_any"])

        armada_bracket = {}
        for r_label, amask in [("r3p0_conservative", armada_30["oi2526_any"]), ("r5p5_baseline", armada_55["oi2526_any"]), ("r8p0_optimistic", armada_80["oi2526_any"])]:
            a_b = band_mask & amask
            newly = a_b & (~prev_cov)
            re_searched = a_b & prev_cov
            still_unsearched = band_mask & (~(prev_cov | amask))
            armada_bracket[r_label] = {
                "oi2526_total_km2": _area_km2(grid, a_b),
                "oi2526_newly_cleared_km2": _area_km2(grid, newly),
                "oi2526_researched_overlap_km2": _area_km2(grid, re_searched),
                "still_unsearched_km2": _area_km2(grid, still_unsearched),
                "pct_band_covered_cumulative": round(100.0 * (1.0 - _area_km2(grid, still_unsearched) / max(_area_km2(grid, band_mask), 1e-6)), 2),
            }

        coverage_accounting[band_name] = {
            "total_area_km2": _area_km2(grid, band_mask),
            "atsb_outer_km2": _area_km2(grid, atsb_out_b),
            "atsb_phase2_exact_km2": _area_km2(grid, atsb_p2_b),
            "atsb_internal_holidays_km2": _area_km2(grid, atsb_holidays_b),
            "oi2018_total_km2": _area_km2(grid, oi18_b),
            "oi2018_newly_cleared_km2": _area_km2(grid, oi18_new_b),
            "pre_2025_cumulative_km2": _area_km2(grid, band_mask & prev_cov),
            "oi2025_2026_by_radius": armada_bracket,
        }

    # Already-searched 4-way slope/NaN decomposition masks (R1)
    cov_any_55 = prev_cov | armada_55["oi2526_any"]
    flat_mask = terrain.valid_mask & (terrain.slope_p90 < 5.0)
    mod_mask = terrain.valid_mask & (terrain.slope_p90 >= 5.0) & (terrain.slope_p90 < 15.0)
    steep_mask = terrain.valid_mask & (terrain.slope_p90 >= 15.0)
    nan_bathy_mask = ~terrain.valid_mask

    def _model_summary(pre, post):
        already_searched_pct = round(100.0 * float(post.posterior[cov_any_55].sum()), 2)
        return {
            "remaining_prior_mass_pre_2025": round(pre.remaining_prior_mass, 5),
            "remaining_prior_mass_post_2026": round(post.remaining_prior_mass, 5),
            "prior_mass_newly_cleared_by_oi2526": round(pre.remaining_prior_mass - post.remaining_prior_mass, 5),
            "relative_residual_reduction_pct": round(100.0 * (pre.remaining_prior_mass - post.remaining_prior_mass) / max(pre.remaining_prior_mass, 1e-12), 2),
            "posterior_share_in_unsearched_pct": round(100.0 * float(post.posterior[~cov_any_55].sum()), 2),
            "posterior_share_in_already_searched_pct": already_searched_pct,
            "already_searched_decomposition_pct": {
                "flat_lt5deg": round(100.0 * float(post.posterior[cov_any_55 & flat_mask].sum()), 2),
                "moderate_5_to_15deg": round(100.0 * float(post.posterior[cov_any_55 & mod_mask].sum()), 2),
                "steep_ge15deg": round(100.0 * float(post.posterior[cov_any_55 & steep_mask].sum()), 2),
                "missing_bathy_nan_imputed": round(100.0 * float(post.posterior[cov_any_55 & nan_bathy_mask].sum()), 2),
            },
            "posterior_share_in_steep_ge15deg_pct": round(100.0 * float(post.posterior[steep_mask].sum()), 2),
            "posterior_share_in_corridor_25nm_pct": round(100.0 * float(post.posterior[grid.corridor_25nm].sum()), 2),
            "posterior_share_in_corridor_40nm_pct": round(100.0 * float(post.posterior[grid.corridor_40nm].sum()), 2),
            "top_pockets": post.pockets,
        }

    # Run Models A, B, C sequentially (freeing large arrays immediately to keep peak RSS < 0.4 GB)
    import gc
    zero_mask = np.zeros(grid.shape, dtype=bool)
    a_pre = run_model_a(prior, grid, terrain, atsb_p2["atsb_phase2_any"], atsb_outer, oi2018, zero_mask)
    a_post = run_model_a(prior, grid, terrain, atsb_p2["atsb_phase2_any"], atsb_outer, oi2018, armada_55["oi2526_any"])
    model_a_sum = _model_summary(a_pre, a_post)
    pockets_rows = [("Model_A_Deterministic_Gap", a_post.pockets)]
    del a_pre, a_post

    b_pre = run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, zero_mask)
    b_post = run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"])
    model_b_sum = _model_summary(b_pre, b_post)
    b_post_rem = round(b_post.remaining_prior_mass, 5)
    b_post_searched_pct = round(100.0 * float(b_post.posterior[cov_any_55].sum()), 2)
    pockets_rows.append(("Model_B_Terrain_POD_Bayes", b_post.pockets))
    del b_pre, b_post

    c_pre = run_model_c(prior, pleiades_05, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, zero_mask)
    c_post = run_model_c(prior, pleiades_05, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"])
    model_c_sum = _model_summary(c_pre, c_post)
    c_post_rem = round(c_post.remaining_prior_mass, 5)
    c_post_searched_pct = round(100.0 * float(c_post.posterior[cov_any_55].sum()), 2)
    pockets_rows.append(("Model_C_Joint_Correlated_Pleiades", c_post.pockets))
    del c_pre, c_post
    gc.collect()

    # Sensitivity sweeps (extracted & freed one-by-one to keep peak RSS < 0.4 GB)
    b_r30_rem = round(run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_30["oi2526_any"]).remaining_prior_mass, 5)
    b_r80_rem = round(run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_80["oi2526_any"]).remaining_prior_mass, 5)

    b_flat = run_model_b(prior, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"], alpha_override=1.0)
    b_flat_rem = round(b_flat.remaining_prior_mass, 5)
    b_flat_searched_pct = round(100.0 * float(b_flat.posterior[cov_any_55].sum()), 2)
    del b_flat

    c_eps25_rem = round(run_model_c(prior, build_pleiades_drift_likelihood(grid, flotsam_floor=0.25), grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"]).remaining_prior_mass, 5)

    c_rho00 = run_model_c(prior, pleiades_05, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"], rho_terrain=0.0)
    c_rho00_rem = round(c_rho00.remaining_prior_mass, 5)
    c_rho00_searched_pct = round(100.0 * float(c_rho00.posterior[cov_any_55].sum()), 2)
    del c_rho00

    c_rho80 = run_model_c(prior, pleiades_05, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"], rho_terrain=0.80)
    c_rho80_rem = round(c_rho80.remaining_prior_mass, 5)
    c_rho80_searched_pct = round(100.0 * float(c_rho80.posterior[cov_any_55].sum()), 2)
    del c_rho80

    c_fs65 = run_model_c(prior, pleiades_05, grid, terrain, atsb_p2["sss_deeptow"], atsb_p2["atsb_sas_any"], atsb_outer, oi2018, armada_55["oi2526_any"], f_shadow_max=0.65)
    c_fs65_rem = round(c_fs65.remaining_prior_mass, 5)
    c_fs65_searched_pct = round(100.0 * float(c_fs65.posterior[cov_any_55].sum()), 2)
    del c_fs65
    gc.collect()

    # R4 Drift 2 sensitivity: speed <= 7.5 kts inside domain vs <= 6.5 kts implemented
    fixes_75 = load_armada_tracks(data_dir, grid, max_speed_kts=7.5)
    n_extra_75 = sum(1 for f in fixes_75 if f.on_station) - sum(1 for f in fixes if f.on_station)
    armada_55_75kts = rasterize_armada_footprint(fixes_75, grid, auv_radius_km=5.5)["oi2526_any"]

    # Write CSV of all top pockets across Models A, B, C
    csv_path = os.path.join(results_dir, "residual_pockets.csv")
    fieldnames = [
        "model", "rank", "pocket_type", "centroid_lat", "centroid_lon",
        "lat_min", "lat_max", "lon_min", "lon_max", "arc_dist_km",
        "area_km2", "posterior_mass", "mean_survival",
        "median_slope_p90_deg", "max_slope_p90_deg", "median_depth_m", "frac_covered_any",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for mname, plist in pockets_rows:
            for p in plist:
                row = {"model": mname, **p}
                w.writerow(row)

    summary = {
        "run_utc": "2026-12-13",
        "elapsed_sec": round(time.time() - t0, 2),
        "terrain_bathy_coverage_25nm_pct": round(100.0 * float(grid.cell_area_km2[grid.corridor_25nm & terrain.valid_mask].sum() / grid.cell_area_km2[grid.corridor_25nm].sum()), 2),
        "terrain_bathy_coverage_40nm_pct": round(100.0 * float(grid.cell_area_km2[grid.corridor_40nm & terrain.valid_mask].sum() / grid.cell_area_km2[grid.corridor_40nm].sum()), 2),
        "armada_phases": phase_summary,
        "coverage_accounting": coverage_accounting,
        "models": {
            "Model_A": model_a_sum,
            "Model_B": model_b_sum,
            "Model_C": model_c_sum,
        },
        "sensitivity": {
            "Model_B_flat_POD_alpha1_counterfactual": {
                "remaining_prior_mass": b_flat_rem,
                "already_searched_share_pct": b_flat_searched_pct,
                "terrain_degradation_excess_pp": round(b_post_searched_pct - b_flat_searched_pct, 2),
            },
            "Model_B_rem_mass_r3p0_r5p5_r8p0": [b_r30_rem, b_post_rem, b_r80_rem],
            "Model_C_rem_mass_eps05_eps25": [c_post_rem, c_eps25_rem],
            "Model_C_rem_mass_rho00_rho50_rho80": [c_rho00_rem, c_post_rem, c_rho80_rem],
            "Model_C_already_searched_share_pct_rho00_rho50_rho80": [
                c_rho00_searched_pct,
                c_post_searched_pct,
                c_rho80_searched_pct,
            ],
            "freeze_drift_1_fshadow_0p50_vs_0p65": {
                "Model_C_rem_mass_0p50_vs_0p65": [c_post_rem, c_fs65_rem],
                "Model_C_already_searched_pct_0p50_vs_0p65": [c_post_searched_pct, c_fs65_searched_pct],
            },
            "freeze_drift_2_speed_6p5_vs_7p5kts": {
                "extra_on_station_fixes_at_7p5kts": n_extra_75,
                "newly_cleared_25nm_km2_6p5_vs_7p5": [
                    _area_km2(grid, grid.corridor_25nm & armada_55["oi2526_any"] & (~prev_cov)),
                    _area_km2(grid, grid.corridor_25nm & armada_55_75kts & (~prev_cov)),
                ],
                "newly_cleared_40nm_km2_6p5_vs_7p5": [
                    _area_km2(grid, grid.corridor_40nm & armada_55["oi2526_any"] & (~prev_cov)),
                    _area_km2(grid, grid.corridor_40nm & armada_55_75kts & (~prev_cov)),
                ],
                "newly_cleared_2024prop_km2_6p5_vs_7p5": [
                    _area_km2(grid, oi2024_prop & armada_55["oi2526_any"] & (~prev_cov)),
                    _area_km2(grid, oi2024_prop & armada_55_75kts & (~prev_cov)),
                ],
            },
        },
    }

    out_json = os.path.join(results_dir, "unblinded_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    return summary


if __name__ == "__main__":
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    s = run_unblinded(os.path.join(base, "data"), os.path.join(base, "results"))
    print("UNBLINDED COMPLETE in", s["elapsed_sec"], "sec")
    print(json.dumps({
        "armada_phases": s["armada_phases"],
        "coverage_25nm": s["coverage_accounting"]["corridor_25nm_32S_39S"],
        "coverage_40nm": s["coverage_accounting"]["corridor_40nm_32S_39S"],
        "coverage_2024prop": s["coverage_accounting"]["oi_proposed_2024_area"],
        "sensitivity": s["sensitivity"],
    }, indent=2))
