# GRIEF.md — Adversarial Referee Audit (Lead #60: `mh370_armada_residual_map`)

Per `SWARM_IT_RULES.md` Rule 6 ("Before the referee sees it, attack it as the harshest referee would and fix or disclose what breaks"), updated following the blind R1 CLEAN_ROOM referee audit (`REFEREE_R1.md`):

---

## 1. Fatal / Major Referee Attacks & How We Addressed (or Disclosed) Them

### Attack 1 (FIXED DURING AUDIT): AusSeabed WFS Convex-Hull Bloat & Missing 4th AUV SSS Infill Layer
- **What broke initially:** Our initial loader used `phase2_sas_dhj.geojson` and `phase2_sas_gophoenix.geojson` from AusSeabed WFS. Inspection revealed `phase2_sas_gophoenix.geojson` is a single `8.061 deg²` (~80,000 km²) convex hull that falsely painted `9,783.3 km²` of the 2024 Ocean Infinity proposed area as "already searched by ATSB", while simultaneously **omitting** the 4th ATSB Phase-2 AUV SSS 2015–2017 infill layer.
- **Fix applied:** Replaced WFS SAS polygons with the official 4-layer Geoscience Australia 5 m sonar mosaic tile pyramid (`https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/L9R{r}C{c}.png`, 53 non-empty `z=9` tiles covering 32°S–39°S at ~250 m/pixel), cross-checked against `phase2_sss_deeptow.geojson`. ATSB Phase-2 overlap inside the 2024 proposed area dropped from `9,783.3 km²` (spurious) to `88.4 km²` (consistent with `atsb_outer = 70.3 km²`), and permanent regression assertions were added to `tests/test_pipeline.py`.
- **Sub-pixel threshold sensitivity:** Our tile rasterizer marks a `0.01°` cell covered when `>= 3/9` (`cov_frac >= 0.33`) subpixels have `alpha > 0`. ATSB `±25 NM` internal holidays vary smoothly with threshold: `802.7 km²` (`>=0.11`), `900.0 km²` (`>=0.33`, baseline), `1,010.1 km²` (`>=0.50`), `1,094.6 km²` (`>=0.66`).

### Attack 2 (FIXED IN R1 REVISION — ATTRIBUTION): Decomposing the `65.3%–67.9%` Already-Searched Posterior Share
- **What broke in R0:** `src/run_unblinded.py` initially labeled `post.posterior[cov_any_55].sum()` as `posterior_share_in_searched_terrain_shadow_pct`, conflating *all* already-searched residual mass with steep-terrain acoustic shadowing.
- **Exact 4-way decomposition & flat-POD counterfactual (fixed in R1):**
  - **Model B (`67.91%` total already-searched):** `14.55%` flat (`<5°`), `27.20%` moderate (`5°–15°`), **`14.02%` steep (`≥15°`)**, and `12.14%` missing-bathymetry (`NaN`, imputed as `8° / TRI = 40 m`).
  - **Model C (`65.28%` total already-searched):** `11.84%` flat (`<5°`), `27.79%` moderate (`5°–15°`), **`15.87%` steep (`≥15°`)**, and `9.79%` missing-bathymetry (`NaN`).
  - **Zero-terrain-degradation counterfactual (`α = 1.0`, constant flat `POD_0 = 0.92–0.95` everywhere):** Already yields **`44.79%`** already-searched posterior share (`remaining_prior_mass = 0.14826`) purely because `1 - POD_0 = 0.05–0.08` integrated over `99.2%` of the high-prior `±25 NM` corridor is comparable to the `8.2%` unsearched prior mass. Terrain-slope degradation adds **`+23.12 pp`** above this flat-POD baseline (raising Model B's already-searched share from `44.79%` to `67.91%`).
  - **Missing bathymetry imputation:** Inside `±40 NM`, `78.03%` of area has valid 150 m AusSeabed bathymetry (`90.24%` inside `±25 NM`). The remaining `21.97%` missing-bathymetry cells inside `±40 NM` use the conservative `8° / TRI = 40 m` fallback (`src/models.py`), contributing `12.14%` (Model B) / `9.79%` (Model C) of posterior mass.

### Attack 3 (DISCLOSED DATA GAP): Proprietary Ocean Infinity AUV Swath, Altitude & Shadow Logs
- **Attack:** Neither OI 2018 (*Seabed Constructor*) nor OI 2025–2026 (*Armada 78-06* / *Armada 86-05*) has published raw AUV navigation, swath-width, altitude, or sonar-backscatter mosaics.
  - For **OI 2018**, we only have the public outer boundary (`Ocean Infinity 2018 search`, 139 vertices). Any internal holiday gaps (~1–3% in rough terrain) are invisible to Model A.
  - For **OI 2025–2026**, we only have **surface vessel AIS tracks** from MH370-CAPTION (`3,313` fixes across Phases 1–4 through `2026-12-13T17:00Z`). Surface AIS tracks do NOT prove an AUV scanned every square kilometer within `R_AUV = 5.5 km` (vessel may be loitering during weather holds or AUV launch/recovery), nor do they rule out AUVs venturing 8–10 km laterally from the mother ship.
- **Quantitative uncertainty bound:** Across `R_AUV ∈ [3.0, 8.0] km` (and 2,000 Monte Carlo draws in Suite 3), OI 2025–2026 newly cleared area spans:
  - `±25 NM`: `47.2 – 161.7 km²` (baseline `94.4 km²`)
  - `±40 NM`: `3,621.0 – 6,272.3 km²` (baseline `5,164.8 km²`)
  - `OI 2024 proposed area (15,825.7 km²)`: `6,599.6 – 8,771.6 km²` (baseline `8,094.2 km²`, `43.5% – 57.3%`)
  - Model B remaining prior mass varies only narrowly (`0.2586` to `0.2521`), showing macro conclusions are robust to `R_AUV`, though **exact kilometer-scale boundaries of pockets adjacent to Armada tracks cannot be verified without proprietary AUV swath logs**.

### Attack 4 (DISCLOSED PRE-REGISTRATION DRIFTS — `FREEZE.md` UNALTERED):
Two minor implementation deviations from `FREEZE.md` (`b81e8ee`, kept unaltered) were identified and quantified in `results/unblinded_summary.json`:
1. **Drift 1 (`FREEZE.md:64` vs `src/models.py`):** `FREEZE.md` specified `f_shadow(x) = (1 - α_min) * (1 - decay)` (`0.65` for `α_min = 0.35`), whereas `src/models.py` uses `f_shadow_max = 0.50` by default. Sensitivity check at `0.65` shifts Model C `remaining_prior_mass` from `0.27571` to `0.28752` (`+0.01181`) and `already_searched_share_pct` from `65.28%` to `66.71%` (`+1.43 pp`), leaving all top pocket rankings unchanged.
2. **Drift 2 (`FREEZE.md:43` vs `src/loaders.py`):** `FREEZE.md` specified `speed <= 6.5 kts (or <= 7.5 kts inside the 2024 proposed / 32°S–39°S operational box)`, whereas `src/loaders.py` applies the stricter `<= 6.5 kts` everywhere (excluding `38` on-station fixes within 120 km of the 7th arc, `40` in-domain total, including the live `7.1 kts` fix). Sensitivity check at `<= 7.5 kts` changes newly cleared area by **`0.0 km²`** in `±25 NM` (`94.4 → 94.4 km²`), **`+46.6 km²` (+0.9%)** in `±40 NM` (`5,164.8 → 5,211.4 km²`), and **`+47.7 km²` (+0.6%)** in the OI 2024 proposed box (`8,094.2 → 8,141.9 km²`) — negligible compared to the `±1,000+ km²` `R_AUV` bracket.

### Attack 5 (DISCLOSED MODEL & CALIBRATION CAVEATS):
1. **Uncalibrated POD-vs-Slope Curve & `ρ_terrain`:** Our terrain-degraded POD formula (`theta0=5°, theta_s=12°, tri_s=120 m`, `α ∈ [0.35, 0.65]`) is physics-motivated and grounded in ATSB's qualitative steep-terrain findings, NOT empirically fitted to proprietary B777 target-injection trials across Broken Ridge. Sweeping `ρ_terrain` from `0.0` to `0.80` shifts Model C's remaining prior mass from `0.23635` to `0.29933` and its already-searched share from `59.50%` (`ρ=0.0`) to `65.28%` (`ρ=0.5`) to `68.02%` (`ρ=0.8`).
2. **Suite 1 Generative Circularity (`src/null_calibration.py`):** Suite 1 draws conditioned non-detection locations using `s_true = res_c.survival.ravel()`. While this validly demonstrates Model A's catastrophic `96.9%` steep-terrain false exclusion vs continuous POD models, Model C's `92.7%` vs Model B's `85.7%` top-20% recovery edge is partly circular because `s_true` is Model C's own survival field.
3. **Pleiades-1A Flotsam Null:** Geoscience Australia Record 2017/13 explicitly warns that 0.5 m Pleiades 1A optical imagery cannot prove the 12 "probably man-made" objects (of 70 total; distinct from the 122-object March 26 French radar report) came from MH370. If they were marine flotsam (`ε_drift → 1`), Model C collapses toward Model B.
4. **Domain Truncation (`32°S–39°S`, `±60 NM`) & Live Phase 4:** Bounded by the 7 AusSeabed 150 m bathymetry tiles; active piloted glides > 60 NM off-arc or impacts north of `32°S` are outside our grid. `tracking_MH370-CAPTION.net.kml` ends at `2026-12-13T17:00Z` with *Armada 86-05* still on station.

### Attack 6 (FIXED IN R1 REVISION — COMPUTE / MEMORY): Peak RSS Reduced >11× (`4.54 GB` → `< 0.4 GB`)
- **What broke in R0:** `slope_hist = np.zeros((ny * nx, 240), dtype=np.uint16)` plus `int64` `np.cumsum` promotion drove peak RSS to `4.46–4.54 GB`, exceeding the `< 0.4 GB` M5 budget.
- **Fix applied:** Streamed `load_ausseabed_terrain` in 50-row bands (`14.4 MB` `uint8` histogram) with 10-row `uint16` `cumsum` sub-slices, fixed-size `(600, 1024)` tile workspace (preventing macOS `libmalloc` fragmentation across varying GeoTIFF sizes), chunked `build_grid` KDTree queries, and sequential POD evaluation. Peak RSS dropped >11× to **`395.0 MiB` (`0.386 GiB`, `pytest`)**, **`398.7 MiB` (`0.389 GiB`, `null_calibration`)**, and **`382.0 MiB` (`0.373 GiB`, `run_unblinded`)**, enforced permanently by `tests/test_pipeline.py::test_peak_rss_under_400mb`, with bit-for-bit identical `residual_pockets.csv` (`sha256=fbfc81376f4111ed`).
