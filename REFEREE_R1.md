# REFEREE_R1.md — Blind CLEAN_ROOM Adversarial Audit (Lead #60: `mh370_armada_residual_map`)

**Audited Commit:** `193221ed0300c41cc5011cf1e2160237c1f121ac` (`HEAD -> main`, 2026-12-13)  
**Audit Standard:** `SWARM_IT_RULES.md` + Blind CLEAN_ROOM Checklist  
**Social Embargo:** Observed (strictly private; no GitHub/Zenodo/social release until `VERDICT: ACCEPT`).  

## VERDICT: MINOR REVISION

The repository demonstrates strong scientific engineering in its core spatial data pipeline—most notably catching and replacing the bloated AusSeabed WFS convex-hull polygon (`phase2_sas_gophoenix.geojson`) with the official 4-layer 5 m AusSeabed mosaic tile pyramid, enforcing native 150 m Horn's slope/TRI computation before `0.01°` aggregation, achieving bit-for-bit fresh-clone reproducibility, and writing an unusually candid `GRIEF.md`. However, four concrete defects prevent an immediate `ACCEPT`: (1) **misattribution of the headline `65.3%–67.9%` "terrain-shadowed" share**, which actually sums *all* already-searched cells (including flat `<5°` seabed and missing-bathymetry cells); (2) **peak RSS of `4.46–4.54 GB`** (>11× the `< 0.4 GB` M5 budget) due to `int64` promotion in `np.cumsum(slope_hist, axis=1)`; (3) a **factual contradiction** between `STATUS.md:10` (`95.3%` bathymetry coverage in ±40 NM) and `results/unblinded_summary.json:4` (`78.03%`); and (4) **two undisclosed parameter drifts** from `FREEZE.md`. All four are cleanly fixable in a single revision pass.

---

## 1. Checklist Verification Summary

| # | Audit Item | Status | Exact Evidence |
|---|---|---|---|
| 1 | Git pre-registration ordering (`b81e8ee` before `3422d24`/`193221e`) | **PASS (with 2 silent drifts)** | `b81e8ee` (`12:57:24 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, and initial `data/manifest.json` 55 min before `3422d24` (`13:52:31 -0500`). `FREEZE.md` was never edited post-freeze. However, two implementation parameters silently drifted from `FREEZE.md` (see §3.2 & §3.3). |
| 2 | `pytest` + fresh-clone bit-for-bit reproducibility (`< 0.4 GB` RAM) | **PARTIAL FAIL (RAM)** | `pytest -v`: **5/5 PASSED** (`8.16 s`, 1,330 Shapely deprecation warnings). Fresh clone (isolated clean-room checkout with symlinked `data/raw`): `results/residual_pockets.csv` is **bit-for-bit identical** (`sha256=fbfc81376f4111ed4bb0a2ae750db6a580b119bd5f241ddad3ddaac07caf7412`); `results/null_calibration.json` and `results/unblinded_summary.json` are **100% identical** except `elapsed_sec` (`8.36` vs `8.67 s`; `9.33` vs `9.19 s`). **FAILS `< 0.4 GB` RAM target:** `/usr/bin/time -l` measured peak RSS = **`4.48 GB`** (`pytest`), **`4.46 GB`** (`src.null_calibration`), and **`4.54 GB`** (`src.run_unblinded`). |
| 3a | 4-layer 5 m AusSeabed mosaic tile integration (`53` `z=9` tiles) | **PASS** | Verified `192` tiles cached (`53` non-empty `>= 250 B`) covering `r ∈ [305, 316], c ∈ [377, 392]`. Checked boundary rows/cols (`r=304` north of `-32.547°`, `c>=393` east of `96.328°`): **`0.0 km²`** of `atsb_outer` or `wfs_deeptow` falls outside the tile cache. `p2_4layer` (`104,935.5 km²`) recovers `17,311.3 km²` of SAS + 4th AUV SSS infill missing from `wfs_deeptow` (`87,652.0 km²`), with only `27.8 km²` (`0.03%`) edge quantization mismatch, and eliminates the `9,783.3 km²` WFS convex-hull bloat inside the OI 2024 proposed area (now `88.4 km²`). |
| 3b | OI 2025–26 Phases 1–4 track provenance & `R_AUV = 5.5 [3.0–8.0] km` | **MINOR ISSUE** | `3,313` fixes across Phases 1–4 verified; `0` spurious `>24 h` time-gap bridges found in `rasterize_armada_footprint`. `R_AUV ∈ [3.0, 8.0] km` bracketing is cleanly implemented. However, `src/loaders.py:402` omits the `FREEZE.md:43` `<= 7.5 kts` operational-box clause, dropping `40` in-domain fixes (`Phase 1: 5, Phase 2: 11, Phase 3: 13, Phase 4: 11`, including the live `7.1 kts` fix noted in `GRIEF.md:30`). |
| 3c | Model B/C Bayesian POD-vs-slope math & `65–68%` terrain-shadowed share | **FAIL (Misattribution)** | The `67.91%` (Model B) / `65.28%` (Model C) figure is computed over **all already-searched cells** (`src/run_unblinded.py:147`), NOT terrain-shadowed cells. Only **`14.02%` (Model B) / `15.87%` (Model C)** lies in steep (`≥15°`) searched terrain; a zero-terrain-degradation counterfactual (`α = 1.0`) already yields **`44.79%`** searched share purely from `1 - POD_0`. Additionally, `src/models.py:223` uses `0.50` instead of frozen `1 - α_min = 0.65` (`FREEZE.md:64`). |
| 3d | Honest caveats in `GRIEF.md` | **PASS** | `GRIEF.md` transparently discloses proprietary OI AUV swath/altitude/shadow gaps (`GRIEF.md:13-21`), uncalibrated POD-vs-slope & `ρ_terrain` sensitivity (`GRIEF.md:23-25`), GA Record 2017/13 Pleiades-1A flotsam null (`GRIEF.md:28`), 32°S–39°S / ±60 NM domain truncation (`GRIEF.md:29`), and ongoing Phase 4 live status (`GRIEF.md:30`). |

---

## 2. Required Revisions (Must Fix Before `ACCEPT`)

### R1 (Critical — Scientific Attribution): Decompose and Relabel the `65.3%–67.9%` "Terrain-Shadowed" Share
- **Location:** `src/run_unblinded.py:147`, `results/unblinded_summary.json:257,450`, `STATUS.md:45-46`, `GRIEF.md:24-25`.
- **Defect:** `src/run_unblinded.py:147` defines:
  ```python
  "posterior_share_in_searched_terrain_shadow_pct": round(100.0 * float(post.posterior[cov_any_55].sum()), 2)
  ```
  This sums posterior mass over **every already-searched cell** (`cov_any_55`), regardless of slope. Independent decomposition of `post.posterior[cov_any_55]` by native 150 m `slope_p90` shows:

  | Searched Subset | Model B Share (%) | Model C Share (%) |
  |---|---:|---:|
  | **Total already-searched (`cov_any_55`)** | **67.91%** | **65.28%** |
  | Flat seabed (`slope_p90 < 5°`) | 14.55% | 11.84% |
  | Moderate terrain (`5° ≤ slope_p90 < 15°`) | 27.20% | 27.79% |
  | **Steep terrain (`slope_p90 ≥ 15°`)** | **14.02%** | **15.87%** |
  | Missing bathymetry (`NaN`, imputed as `8°, TRI=40 m`) | 12.14% | 9.79% |

  Furthermore, a zero-terrain-degradation counterfactual (`α = 1.0`, constant flat `POD_0 = 0.92–0.95` everywhere) yields **`44.79%`** searched-area posterior share in Model B (`remaining_prior_mass = 0.14826`) solely because `1 - POD_0 = 0.05–0.08` integrated over `99.2%` of the high-prior ±25 NM corridor is comparable to the `8.2%` unsearched prior mass.
- **Required fix:** Rename the metric in `src/run_unblinded.py:147` to `posterior_share_in_already_searched_pct`, add the explicit 4-way slope/NaN breakdown (and the `α = 1.0` flat-POD baseline) to `results/unblinded_summary.json`, and update `STATUS.md` and `GRIEF.md` so the headline accurately distinguishes **already-searched residual mass (`65.3%–67.9%`)** from **steep-terrain (`≥15°`) searched mass (`14.0%–15.9%`)** and **terrain-degradation excess over flat `POD_0` (`+23.1 pp` in Model B)**.

### R2 (Major — Compute Budget): Reduce Peak RAM from `4.54 GB` to `< 0.4 GB`
- **Location:** `src/loaders.py:98-100, 153-159`.
- **Defect:** `slope_hist = np.zeros((ny * nx, 240), dtype=np.uint16)` occupies `403 MB`, and `cdf = np.cumsum(slope_hist, axis=1)` (`src/loaders.py:155`) promotes to `int64` (`700 × 1200 × 240 × 8 = 1.61 GB`), followed by `cdf >= thresh[:, None]` broadcast temporaries, driving peak RSS to **`4.46 GB`** (`null_calibration.py`) and **`4.54 GB`** (`run_unblinded.py`).
- **Required fix:** Compute `slope_p90` in-place or in row chunks (e.g., 50-row blocks using `dtype=np.uint32`, or streaming per-tile row chunks) so peak RSS stays strictly `< 0.4 GB` while preserving bit-for-bit identical numerical outputs. Verify with `/usr/bin/time -l`.

### R3 (Moderate — Factual Contradiction): Fix Bathymetry Coverage Number in `STATUS.md:10`
- **Location:** `STATUS.md:10` vs `results/unblinded_summary.json:4`.
- **Defect:** `STATUS.md:10` claims `"95.3% valid bathymetry inside ±40 NM"`, whereas `results/unblinded_summary.json:4` reports `"terrain_bathy_coverage_40nm_pct": 78.03` (and independent verification confirms ±25 NM is `90.24%` and ±40 NM is `78.03%`).
- **Required fix:** Correct `STATUS.md:10` to `78.03%` inside ±40 NM (`90.24%` inside ±25 NM) and note in `GRIEF.md` that the `21.97%` missing-bathymetry cells inside ±40 NM use the conservative `8° / TRI = 40 m` fallback (`src/models.py:34-35`), contributing `9.79%–12.14%` of posterior mass.

### R4 (Moderate — Pre-Registration Fidelity): Reconcile or Explicitly Disclose Two `FREEZE.md` Drifts
- **Drift 1 (`FREEZE.md:64` vs `src/models.py:223`):** `FREEZE.md:64` froze `f_shadow(x) = (1 - α_min) * (1 - decay)` (`0.65` for `α_min = 0.35`), whereas `src/models.py:223` hardcodes `0.50 * (1.0 - decay)`. Either restore `0.65` (with a regression test) or explicitly log the `0.50` deviation and its numerical sensitivity in `GRIEF.md`.
- **Drift 2 (`FREEZE.md:43` vs `src/loaders.py:402`):** `FREEZE.md:43` froze `speed <= 6.5 knots (or inside the 2024 proposed / 32°S–39°S operational box with speed <= 7.5 knots)`, whereas `src/loaders.py:402` omits the `<= 7.5 kts` clause, dropping `40` in-domain fixes (including *Armada 86-05*'s live `7.1 kts` fix cited in `GRIEF.md:30`). Either implement the frozen `<= 7.5 kts` clause inside `oi2024_geom` or disclose the exact km² impact of the stricter `<= 6.5 kts` filter in `GRIEF.md`.

---

## 3. Minor Observations (Recommended Cleanup)
1. **Suite 1 Generative Circularity (`src/null_calibration.py:92`):** Suite 1 sets `s_true = res_c.survival.ravel()` and then compares Models A, B, and C against that same generative truth. While this validly demonstrates Model A's catastrophic `96.9%` steep-terrain false exclusion vs continuous POD models, Model C's `92.7%` vs Model B's `85.7%` top-20% recovery edge is partly circular because `s_true` is Model C's own survival field. Disclose this in `GRIEF.md` (and delete unused `u = rng.random(n_trials)` at `src/null_calibration.py:105`).
2. **Tile sub-pixel threshold sensitivity (`src/loaders.py:315`):** `cov_frac >= 0.33` (≥3 of 9 subpixels) is reasonable, but note that ATSB ±25 NM internal holidays vary smoothly with threshold: `802.7 km²` (`>=0.11`), `900.0 km²` (`>=0.33`), `1,010.1 km²` (`>=0.50`), `1,094.6 km²` (`>=0.66`).
3. **Stale test filenames in `ASSUMPTIONS.md:8,10,14`:** References `tests/test_terrain_slope.py`, `tests/test_coverage_geometry.py`, and `tests/test_geodesy.py`, which were consolidated into `tests/test_pipeline.py`. Update or footnote.
4. **Shapely DeprecationWarnings (`src/grid.py:84`, `src/loaders.py:451`):** `1,330` warnings per pytest run; easy to silence cleanly by migrating from `shapely.ops.transform` if desired.
