"""Three genuinely independent spatial-residual & search-effectiveness models (Models A, B, C)."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.ndimage import label

from .grid import AnalysisGrid
from .loaders import TerrainLayers


@dataclass(frozen=True)
class ModelResult:
    name: str
    posterior: np.ndarray        # (ny, nx) normalized residual probability on corridor_60nm
    survival: np.ndarray         # (ny, nx) cumulative non-detection probability S(x) in [0, 1]
    remaining_prior_mass: float  # sum(prior * survival) before renormalization (fraction of prior surviving)
    pockets: list[dict]          # top ranked residual pockets


def compute_campaign_pod(
    slope_p90: np.ndarray,
    tri_mean: np.ndarray,
    pod0: float,
    alpha: float,
    theta0: float = 5.0,
    theta_s: float = 12.0,
    tri_s: float = 120.0,
) -> np.ndarray:
    """Physics-motivated terrain-degraded Probability of Detection POD(x) in [0, pod0].

    Where bathymetry is missing (NaN), falls back conservatively to moderate slope (8 deg, TRI=40 m).
    """
    s = np.where(np.isfinite(slope_p90), slope_p90, 8.0)
    t = np.where(np.isfinite(tri_mean), tri_mean, 40.0)
    excess = np.maximum(0.0, s - theta0)
    decay = np.exp(-((excess / theta_s) ** 2) - (t / tri_s))
    return pod0 * (alpha + (1.0 - alpha) * decay)


def extract_residual_pockets(
    posterior: np.ndarray,
    survival: np.ndarray,
    grid: AnalysisGrid,
    terrain: TerrainLayers,
    covered_any: np.ndarray,
    covered_atsb_outer: np.ndarray,
    corridor_mask: np.ndarray,
    top_k: int = 10,
    density_quantile: float = 0.96,
    min_area_km2: float = 15.0,
) -> list[dict]:
    """Identify and rank spatially contiguous high-residual pockets by integrated posterior probability mass."""
    # Use probability density per km^2 so thresholding is area-invariant
    density = np.where(corridor_mask, posterior / np.maximum(grid.cell_area_km2, 1e-9), 0.0)
    pos_vals = density[density > 0.0]
    if pos_vals.size == 0:
        return []
    thresh = float(np.quantile(pos_vals, density_quantile))
    hot = (density >= thresh) & corridor_mask

    labeled, n_comp = label(hot, structure=np.ones((3, 3), dtype=int))
    pockets = []
    for cid in range(1, n_comp + 1):
        m = labeled == cid
        area = float(grid.cell_area_km2[m].sum())
        if area < min_area_km2:
            continue
        mass = float(posterior[m].sum())
        lat_vals = grid.lat2d[m]
        lon_vals = grid.lon2d[m]
        w = posterior[m]
        w_sum = max(float(w.sum()), 1e-15)
        lat_c = float(np.sum(lat_vals * w) / w_sum)
        lon_c = float(np.sum(lon_vals * w) / w_sum)
        arc_d_mean = float(np.sum(grid.arc_dist_km[m] * w) / w_sum)

        s_vals = terrain.slope_p90[m]
        valid_s = s_vals[np.isfinite(s_vals)]
        slope_p90_med = float(np.median(valid_s)) if valid_s.size > 0 else float("nan")
        slope_p90_max = float(np.max(valid_s)) if valid_s.size > 0 else float("nan")
        d_vals = terrain.depth_mean[m]
        valid_d = d_vals[np.isfinite(d_vals)]
        depth_med = float(np.median(valid_d)) if valid_d.size > 0 else float("nan")

        frac_covered = float(covered_any[m].mean())
        frac_atsb_outer = float(covered_atsb_outer[m].mean())
        if frac_covered < 0.15:
            if frac_atsb_outer > 0.50:
                p_type = "atsb_internal_holiday"
            else:
                p_type = "unsearched_corridor"
        elif frac_covered > 0.85:
            p_type = "terrain_shadowed_searched"
        else:
            p_type = "mixed_edge_or_shadow"

        pockets.append({
            "lat_min": round(float(lat_vals.min()), 3),
            "lat_max": round(float(lat_vals.max()), 3),
            "lon_min": round(float(lon_vals.min()), 3),
            "lon_max": round(float(lon_vals.max()), 3),
            "centroid_lat": round(lat_c, 3),
            "centroid_lon": round(lon_c, 3),
            "arc_dist_km": round(arc_d_mean, 1),
            "area_km2": round(area, 1),
            "posterior_mass": round(mass, 5),
            "mean_survival": round(float(survival[m].mean()), 3),
            "median_slope_p90_deg": round(slope_p90_med, 2) if np.isfinite(slope_p90_med) else None,
            "max_slope_p90_deg": round(slope_p90_max, 2) if np.isfinite(slope_p90_max) else None,
            "median_depth_m": round(depth_med, 0) if np.isfinite(depth_med) else None,
            "frac_covered_any": round(frac_covered, 3),
            "pocket_type": p_type,
        })

    pockets.sort(key=lambda x: x["posterior_mass"], reverse=True)
    for rank, p in enumerate(pockets[:top_k], start=1):
        p["rank"] = rank
    return pockets[:top_k]


def run_model_a(
    prior: np.ndarray,
    grid: AnalysisGrid,
    terrain: TerrainLayers,
    atsb_p2_any: np.ndarray,
    atsb_outer: np.ndarray,
    oi2018: np.ndarray,
    oi2526: np.ndarray,
) -> ModelResult:
    """Model A: Deterministic coverage-gap & swath-holiday subtraction."""
    covered_any = atsb_p2_any | oi2018 | oi2526
    survival = np.where(covered_any, 0.0, 1.0)
    unnorm = prior * survival
    rem = float(unnorm.sum())
    posterior = unnorm / rem if rem > 0.0 else np.zeros_like(prior)
    pockets = extract_residual_pockets(
        posterior, survival, grid, terrain, covered_any, atsb_outer, grid.corridor_40nm
    )
    return ModelResult(
        name="Model_A_Deterministic_Gap",
        posterior=posterior,
        survival=survival,
        remaining_prior_mass=rem,
        pockets=pockets,
    )


def run_model_b(
    prior: np.ndarray,
    grid: AnalysisGrid,
    terrain: TerrainLayers,
    atsb_sss: np.ndarray,
    atsb_sas: np.ndarray,
    atsb_outer: np.ndarray,
    oi2018: np.ndarray,
    oi2526: np.ndarray,
    c_ais: float = 0.85,
    alpha_override: float | None = None,
) -> ModelResult:
    """Model B: Terrain-slope / bathymetric-roughness POD Bayesian update (independent multi-pass survival)."""
    a_sss = 0.35 if alpha_override is None else alpha_override
    a_sas = 0.55 if alpha_override is None else alpha_override
    a_oi18 = 0.60 if alpha_override is None else alpha_override
    a_oi25 = 0.65 if alpha_override is None else alpha_override
    survival = np.ones(grid.shape, dtype=np.float64)
    for mask, pod0, alpha in [
        (atsb_sss, 0.92, a_sss),
        (atsb_sas, 0.95, a_sas),
        (oi2018,   0.95, a_oi18),
        (oi2526,   0.96 * c_ais, a_oi25),
    ]:
        if np.any(mask):
            pod = compute_campaign_pod(terrain.slope_p90, terrain.tri_mean, pod0=pod0, alpha=alpha)
            survival[mask] *= (1.0 - pod[mask])
            del pod

    unnorm = prior * survival
    rem = float(unnorm.sum())
    posterior = unnorm / rem if rem > 0.0 else np.zeros_like(prior)
    covered_any = atsb_sss | atsb_sas | oi2018 | oi2526
    pockets = extract_residual_pockets(
        posterior, survival, grid, terrain, covered_any, atsb_outer, grid.corridor_40nm
    )
    return ModelResult(
        name="Model_B_Terrain_POD_Bayes",
        posterior=posterior,
        survival=survival,
        remaining_prior_mass=rem,
        pockets=pockets,
    )


def run_model_c(
    prior: np.ndarray,
    pleiades_lik: np.ndarray,
    grid: AnalysisGrid,
    terrain: TerrainLayers,
    atsb_sss: np.ndarray,
    atsb_sas: np.ndarray,
    atsb_outer: np.ndarray,
    oi2018: np.ndarray,
    oi2526: np.ndarray,
    rho_terrain: float = 0.50,
    c_ais: float = 0.85,
    f_shadow_max: float = 0.50,
) -> ModelResult:
    """Model C: Joint 7th-arc prior x Correlated-Terrain POD x CSIRO Pleiades-1A backward-drift posterior.

    Correlated terrain obscuration model:
      A fraction f_pers(x) = rho_terrain * f_shadow(x) of a steep cell is persistently shadowed
      across repeat sonar passes, while (1 - f_pers(x)) is subject to independent multi-pass POD.
      Thus S_C(x) = f_pers(x) + (1 - f_pers(x)) * S_indep(x) when covered by >= 1 campaign, else 1.0.
    """
    s_indep = np.ones(grid.shape, dtype=np.float64)
    for mask, pod0, alpha in [
        (atsb_sss, 0.92, 0.35),
        (atsb_sas, 0.95, 0.55),
        (oi2018,   0.95, 0.60),
        (oi2526,   0.96 * c_ais, 0.65),
    ]:
        if np.any(mask):
            pod = compute_campaign_pod(terrain.slope_p90, terrain.tri_mean, pod0=pod0, alpha=alpha)
            s_indep[mask] *= (1.0 - pod[mask])
            del pod

    # Persistent terrain shadow fraction derived from native 150m slope & TRI
    s = np.where(np.isfinite(terrain.slope_p90), terrain.slope_p90, 8.0)
    t = np.where(np.isfinite(terrain.tri_mean), terrain.tri_mean, 40.0)
    decay = np.exp(-((np.maximum(0.0, s - 5.0) / 12.0) ** 2) - (t / 120.0))
    f_pers = (rho_terrain * f_shadow_max) * (1.0 - decay)
    del s, t, decay

    covered_any = atsb_sss | atsb_sas | oi2018 | oi2526
    survival = np.where(covered_any, f_pers + (1.0 - f_pers) * s_indep, 1.0)
    del f_pers, s_indep

    # Joint prior combining 7th-arc prior and Pleiades-1A backward-drift likelihood
    joint_prior = prior * pleiades_lik
    jp_sum = float(joint_prior.sum())
    if jp_sum > 0.0:
        joint_prior = joint_prior / jp_sum

    unnorm = joint_prior * survival
    rem = float(unnorm.sum())
    posterior = unnorm / rem if rem > 0.0 else np.zeros_like(prior)
    pockets = extract_residual_pockets(
        posterior, survival, grid, terrain, covered_any, atsb_outer, grid.corridor_40nm
    )
    return ModelResult(
        name="Model_C_Joint_Correlated_Pleiades",
        posterior=posterior,
        survival=survival,
        remaining_prior_mass=rem,
        pockets=pockets,
    )
