# FREEZE.md — Pre-Registration Protocol (Lead #60: `mh370_armada_residual_map`)

**Freeze Timestamp (UTC):** 2026-12-13T17:58:00Z  
**Status:** FROZEN BEFORE ANY REAL-DATA SCORING OR RESIDUAL POCKET RANKING  
**Blinding Compliance:** Strictly blind to all other lanes' `STATUS.md`, `GRIEF.md`, `src/`, and `results/`. Only public raw datasets (AusSeabed/ATSB bathymetry & Phase 2 sonar GeoJSONs, MH370-CAPTION public KML/KMZ tracks, Geoscience Australia Record 2017/13, CSIRO Part III EP174155, and Davey et al. 2016 DSTG Fig 10.3) are used.  
**Social Embargo:** Strictly private. No public posts, emails, or external outreach.

---

## 1. Scientific Questions (Locked Prior to Unblinding)
1. **Newly Cleared vs Still Unsearched Area (7th Arc, 32°S–39°S):** Quantify in exact km² (equal-area metric projection) how much of the high-probability 7th-arc corridor (±25 NM and ±40 NM from `Arc 7 at 20000ft`) was:
   - Previously covered by ATSB Phase 2 (2014–2017) exact sonar mosaics (excluding internal swath holidays),
   - Previously covered by Ocean Infinity 2018 (*Seabed Constructor*),
   - Newly cleared by Ocean Infinity 2025–2026 (*Armada 78-06* Phases 1–2 and *Armada 86-05* Phases 3–4 through 2026-12-13T17:00Z),
   - Still unsearched as of 2026-12-13T17:00Z.
2. **Remaining Residual Pockets:** Identify and rank the top remaining unsearched and/or terrain-shadowed residual pockets along the 32°S–39°S 7th-arc corridor with exact WGS84 lat/lon bounding boxes, area (km²), 90th-percentile seabed slope, posterior probability mass, and rank stability under parameter perturbation.
3. **Data-Gap Precision Limits:** Quantify how proprietary data gaps (specifically Ocean Infinity AUV lateral swath width/deployment radius around surface AIS tracks, AUV altitude/shadow logs, and uncertainty in whether March 23, 2014 Pleiades 1A objects were MH370 debris) bound residual uncertainty.

---

## 2. Frozen Spatial Domain & Grid
- **Latitude span:** `39.0°S` to `32.0°S` (exact overlap of the 7 AusSeabed 150 m bathymetry GeoTIFFs `bathy_S32_33.tif` .. `bathy_S38_39.tif`).
- **Cross-track corridor:** `±60 NM` (`±111.12 km`) perpendicular to the 7th arc (`Arc 7 at 20000ft` from `Search areas.kmz`), with primary reporting bands at `±25 NM` (`±46.30 km`, ATSB First Principles Review band) and `±40 NM` (`±74.08 km`).
- **Grid spacing:** `0.01° × 0.01°` (~1.11 km N–S × ~0.91 km E–W at 35°S).
- **Metric projection for areas, distances, and slopes:** Local Azimuthal Equidistant (`+proj=aeqd +lat_0=-35.5 +lon_0=92.5 +datum=WGS84 +units=m`) for distances/buffers, and exact ellipsoidal cell area via `pyproj.Geod(ellps="WGS84").polygon_area_perimeter`.
- **Slope & Ruggedness rule (anti-smoothing):** Local slope (Horn's 3×3 gradient in degrees) and Terrain Ruggedness Index (TRI, meters) are computed on the **native ~150 m AusSeabed GeoTIFF pixels** BEFORE aggregating (`mean`, `p90`, `max`) onto each `0.01°` grid cell.

---

## 3. Frozen Data Inputs & Provenance
1. **AusSeabed / ATSB Bathymetry 150 m (2017):** `bathy_S32_33.tif` .. `bathy_S38_39.tif` (7 tiles, EPSG:4326, ~150 m resolution).
2. **AusSeabed / ATSB Phase 2 Exact Sonar Coverage (2014–2017):** `phase2_sss_deeptow.geojson`, `phase2_sas_dhj.geojson`, `phase2_sas_gophoenix.geojson` (CC BY 4.0).
3. **MH370-CAPTION Search Areas & 7th Arc (`Search-areas.kmz_.zip`):**
   - `Arc 7 at 20000ft` (502 vertices)
   - `Ocean Infinity 2018 search` (*Seabed Constructor*, 139 vertices)
   - `Ocean Infinity proposed 2024 area` (2 polygons, 17 vertices each)
   - `Australia/China/Malaysia 2014-2017 search` (outer boundary, 1,469 vertices)
4. **Ocean Infinity 2025–2026 AIS Tracks (MH370-CAPTION / `trise5631`):**
   - Phase 1 (*Armada 78-06*, 2025-02-08 to 2025-03-06, 610 fixes)
   - Phase 2 (*Armada 78-06*, 2025-03-06 to 2025-04-08, 798 fixes)
   - Phase 3 (*Armada 86-05*, 2025-12-23 to 2026-01-28, 857 fixes)
   - Phase 4 / Live (*Armada 86-05*, 2026-11-21 to 2026-12-13T17:00Z, 1,048 fixes)
   - **On-station filter (frozen):** Keep fixes within 120 km of the 7th arc AND speed ≤ 6.5 knots (or inside the 2024 proposed / 32°S–39°S operational box with speed ≤ 7.5 knots) to exclude Fremantle/Mauritius transit legs.
   - **AIS-to-AUV coverage footprint (frozen baseline):** Buffer on-station track segments by `R_AUV = 5.5 km` (sensitivity bracket: `3.0 km` conservative, `8.0 km` optimistic).
5. **7th-Arc Along-Arc Prior:** DSTG Fig 10.3 bottom panel (Davey et al. 2016, *Bayesian Methods in the Search for MH370*, Springer), digitized at 0.25° resolution, interpolated onto `0.01°` grid, combined with cross-track Gaussian `σ_perp = 20 NM (37.04 km)`.
6. **Geoscience Australia Record 2017/13 & CSIRO Part III (Griffin & Oke 2017, EP174155):**
   - Note: Record 2017/13 analyzed 4 Pleiades 1A optical scenes (23 March 2014, PHR_1–PHR_4), identifying 70 objects (12 probably man-made, 28 possibly man-made; distinct from the 122-object March 26 French radar report).
   - CSIRO Part III backward-drift origin likelihood mixture: primary `35.6°S, 92.8°E` (w=0.65, σ=28 km), secondary `34.7°S, 92.6°E` (w=0.20, σ=30 km), `35.3°S, 91.8°E` (w=0.15, σ=30 km), plus flotsam-null floor `ε_drift = 0.05`.

---

## 4. Three Independent Models (Frozen Parameters)
- **Model A (Deterministic Coverage-Gap & Swath-Holiday Subtraction):**
  Binary coverage mask `C_A(x) = C_ATSB_P2(x) OR C_OI2018(x) OR C_OI2526(x)`. Residual prior weight = `π_arc(x) * (1 - C_A(x))`.
- **Model B (Terrain-Slope / Roughness POD Bayesian Update):**
  Terrain-degraded POD per campaign `k`:
  `POD_k(x) = POD_{k,0} * [α_k + (1 - α_k) * exp(- (max(0, θ_90(x) - 5.0)/12.0)^2 - TRI(x)/120.0)]`
  - ATSB Deep-Tow SSS: `POD_0=0.92, α=0.35`
  - ATSB AUV/SAS (DHJ, Go Phoenix): `POD_0=0.95, α=0.55`
  - OI 2018 (*Seabed Constructor* Hugin AUVs): `POD_0=0.95, α=0.60`
  - OI 2025–2026 (*Armada* AUVs, AIS-proxy discounted by `c_AIS=0.85`): `POD_0=0.96 * 0.85 = 0.816, α=0.65`
  Independent survival `S_B(x) = Π_k (1 - POD_k(x))`, posterior `P_B(x) ∝ π_arc(x) * S_B(x)`.
- **Model C (Joint 7th-Arc × Correlated-Terrain POD × Pleiades-1A Backward-Drift Posterior):**
  Incorporates correlated terrain obscuration (`ρ_terrain = 0.5`: a terrain-shadowed fraction `f_shadow(x) = (1 - α_min) * (1 - exp(-...))` has 50% persistent shadow across repeat campaigns) AND multiplies by the CSIRO Part III Pleiades-1A backward-drift likelihood `L_Pleiades(x)`:
  `P_C(x) ∝ π_arc(x) * L_Pleiades(x) * S_C(x)`.

---

## 5. Pre-Unblinding Gate (≥4,000 Synthetic Trials)
Before scoring real target pockets, `src/null_calibration.py` MUST execute **6,000 synthetic trials** (seed `20261213`):
1. **2,000 flat-vs-steep B777 wreckage injection trials:** Verify Model A fails to retain shadowed wreckage (false-exclusion rate > 0 in steep terrain), whereas Models B & C retain positive posterior density and achieve superior top-10% area recovery on steep Broken Ridge terrain.
2. **2,000 scrambled-prior / rotated-coverage null trials:** Verify null calibration (no artificial hotspot inflation).
3. **2,000 AIS-radius & Pleiades-weight perturbation trials:** Quantify pocket rank stability.

Only after all calibration gates and unit tests pass will `src/run_unblinded.py` be executed on the real datasets.
