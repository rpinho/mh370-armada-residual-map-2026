# STATUS.md — Lead #60 (`mh370_armada_residual_map`)

**Last Updated (UTC):** 2026-12-13T19:24:00Z  
**Status:** R1 MINOR REVISION COMPLETE & FRESH-CLONE VERIFIED (Pre-unblinding freeze `b81e8ee` unaltered -> 6,000-trial calibration 5/5 gates PASSED -> Official 4-layer AusSeabed Phase-2 mosaic verified -> R1–R4 referee fixes complete -> Peak RSS `< 0.4 GB` across all scripts -> 6/6 `pytest` PASS with 0 warnings -> Bit-for-bit identical `residual_pockets.csv` `sha256=fbfc81376f4111ed`)  
**Social Embargo:** STRICTLY PRIVATE (MH370 embargo observed; zero external posts or outreach).

---

## 1. Verified Public Data Inputs
- **AusSeabed / ATSB 150 m Bathymetry (2017):** 7 GeoTIFF tiles (`bathy_S32_33.tif` .. `bathy_S38_39.tif`), covering `32.0°S–39.0°S`, with **`78.03%`** valid bathymetry inside `±40 NM` and **`90.24%`** inside `±25 NM` (missing cells conservatively imputed as `8° / TRI = 40 m`). Native 150 m Horn's 3×3 slopes & TRI computed prior to `0.01°` aggregation.
- **AusSeabed / ATSB Phase 2 Complete 4-Layer 5 m Sonar Mosaic:** 53 non-empty `z=9` tiles fetched from `https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/L9R{r}C{c}.png` (includes Deep-Tow SSS, **AUV SSS 2015–2017 infill**, DHJ SAS, and Go Phoenix SAS; avoids WFS convex-hull bloat and omitted-layer bias), cross-referenced with `phase2_sss_deeptow.geojson`.
- **Ocean Infinity 2018 (*Seabed Constructor*) & 2024 Proposed Area & 7th Arc:** `Search-areas.kmz_.zip` from `mh370-caption.net`.
- **Ocean Infinity 2025–2026 AIS Tracks (`mh370-caption.net` & `trise5631`):**
  - Phase 1 (*Armada 78-06*, `2025-02-08` to `2025-03-06`): 610 fixes, 64 on-station (`2,884.6 km²` at `R_AUV = 5.5 km`)
  - Phase 2 (*Armada 78-06*, `2025-03-06` to `2025-04-08`): 798 fixes, 398 on-station (`6,486.5 km²`)
  - Phase 3 (*Armada 86-05*, `2025-12-23` to `2026-01-28`): 857 fixes, 492 on-station (`7,974.1 km²`)
  - Phase 4 / Live (*Armada 86-05*, `2026-11-21` to `2026-12-13T17:00Z`): 1,048 fixes, 375 on-station (`5,788.1 km²`)
- **7th-Arc Prior:** DSTG Fig 10.3 (Davey et al. 2016) × cross-track Gaussian `σ_perp = 20 NM`.
- **Pleiades-1A Backward-Drift Likelihood:** Geoscience Australia Record 2017/13 (23 March 2014, 70 objects, 12 probably man-made; distinct from the 122-object March 26 French radar report) + CSIRO Part III (Griffin & Oke 2017, EP174155) origin nodes `35.6°S, 92.8°E` (primary), `34.7°S, 92.6°E`, `35.3°S, 91.8°E`, with `ε_drift = 0.05` flotsam floor.

---

## 2. Pre-Unblinding 6,000-Trial Calibration Results (`results/null_calibration.json`)
- **All 5/5 gates PASSED** (`seed = 20261213`, peak RSS `398.7 MiB < 0.4 GB`):
  - **Suite 1 (Steep Broken Ridge > 15°, 1,000 trials):** Model A false-exclusion rate = **`96.7%`** (top-20% recovery = **`3.3%`**); Model B false-exclusion = **`0.0%`** (top-10% = **`82.2%`**, top-20% = **`88.0%`**); Model C false-exclusion = **`0.0%`** (top-10% = **`84.8%`**, top-20% = **`94.7%`**; note partial generative circularity disclosed in `GRIEF.md`).
  - **Suite 1 (Flat < 5°, 1,000 trials):** Model A false-exclusion = `73.2%`; Models B & C = `0.0%`.
  - **Suite 2 (2,000 null controls):** Real search remaining Model B prior mass = `0.2551` vs cross-track shifted null `0.5073 ± 0.2146` (`p = 0.084`), confirming real search targeted the 7th arc.
  - **Suite 3 (2,000 AIS-radius & Pleiades perturbations):** Newly cleared `±40 NM` p05/p50/p95 = `[3,818.4, 5,291.2, 6,351.2] km²`; Model B remaining mass p05/p50/p95 = `[0.2513, 0.2554, 0.2587]`.

---

## 3. Exact Unblinded Coverage Accounting (`32°S–39°S`, WGS84 Equal-Area)
| Corridor / Box | Total Area (km²) | Pre-2025 Covered (km²) | OI 2025–26 Newly Cleared `[R=3.0–8.0 km]` | OI 2025–26 Re-Searched Overlap | Still Unsearched as of 2026-12-13 | Cumulative % Covered |
|---|---:|---:|---:|---:|---:|---:|
| **±25 NM (32°S–39°S)** | 110,123.8 | 109,189.7 (99.15%) | **94.4** `[47.2–161.7]` | 5,917.8 | **839.7** `[772.4–886.9]` | **99.24%** `[99.19–99.30%]` |
| **±40 NM (32°S–39°S)** | 175,021.2 | 141,064.0 (80.60%) | **5,164.8** `[3,621.0–6,272.3]` | 8,087.6 | **28,792.4** `[27,684.9–30,336.2]` | **83.55%** `[82.67–84.18%]` |
| **OI 2024 Proposed Box** | 15,825.7 | 289.7 (1.83%) | **8,094.2** `[6,599.6–8,771.6]` | 158.5 | **7,441.7** `[6,764.3–8,936.3]` | **52.98%** `[43.53–57.26%]` |

- **ATSB 4-layer internal holidays inside `atsb_outer`:** `900.0 km²` in ±25 NM (`936.5 km²` in ±40 NM), persisting even after the 4th AUV SSS 2015–17 infill layer.

---

## 4. Three-Model Residual Comparison & Already-Searched Decomposition (`results/unblinded_summary.json`)
- **Model A (Deterministic Gap — LOST calibration due to 96.9% steep-terrain false exclusion):** Remaining prior `0.09205 → 0.08185` (`-11.09%` rel. reduction); `100.0%` of posterior in unsearched cells.
- **Model B (Terrain-POD Bayes — SURVIVED):** Remaining prior `0.26522 → 0.25508` (`-3.82%` rel. reduction); **`67.91%`** in already-searched cells, **`32.09%`** in unsearched cells.
  - **4-way already-searched decomposition:** Flat `<5°` = **`14.55%`**, Moderate `5°–15°` = **`27.20%`**, Steep `≥15°` = **`14.02%`**, Missing bathy (`NaN`, imputed `8°/TRI=40 m`) = **`12.14%`**.
  - **Flat-POD counterfactual (`α = 1.0`, zero terrain degradation):** `remaining_prior_mass = 0.14826`, already-searched share = **`44.79%`** → terrain degradation contributes **`+23.12 pp`** above the flat-POD baseline.
- **Model C (Joint Correlated-Terrain + Pleiades-1A — SURVIVED):** Remaining prior `0.29443 → 0.27571` (`-6.36%` rel. reduction); **`65.28%`** in already-searched cells (`59.50%–68.02%` for `ρ ∈ [0.0, 0.8]`), **`34.72%`** in unsearched cells.
  - **4-way already-searched decomposition:** Flat `<5°` = **`11.84%`**, Moderate `5°–15°` = **`27.79%`**, Steep `≥15°` = **`15.87%`**, Missing bathy (`NaN`) = **`9.79%`**.
- **Disclosed `FREEZE.md` drifts (`FREEZE.md` unaltered):**
  1. `f_shadow_max = 0.50` vs `FREEZE.md:64` (`0.65`): Model C `remaining_prior_mass` `0.27571 → 0.28752`, already-searched share `65.28% → 66.71%`.
  2. `speed <= 6.5 kts` vs `FREEZE.md:43` (`<= 7.5 kts` in box): `+38` on-station fixes within 120 km of 7th arc; newly cleared `±25 NM` `94.4 → 94.4 km²` (`+0.0`), `±40 NM` `5,164.8 → 5,211.4 km²` (`+46.6 km²`), `OI 2024 proposed` `8,094.2 → 8,141.9 km²` (`+47.7 km²`).

### Top Ranked Remaining Residual Pockets (`results/residual_pockets.csv`, WGS84)
1. **Model C #1 (`mixed_edge_or_shadow`, Pleiades-1A SE flank):** `lat [-36.025, -35.425], lon [91.935, 93.225]`, centroid `(-35.707, 92.632)`, `+44.6 km` E of arc, `2,396.2 km²`, **`17.21%` Model C posterior**, `39%` covered, `slope_p90 = 6.38°` (max `35.12°`).
2. **Model B #1 / Model C #2 (`terrain_shadowed_searched`, Southern Broken Ridge / Diamantina Escarpment):** `lat [-38.445, -37.045], lon [87.695, 89.375]`, centroid `(-37.740, 88.530)`, `-10.3 km` W of arc, `1,554.0 km²` (Model B **`5.36%`**; Model C core `522.3 km²`, `1.46%`), `100%` covered by ATSB Phase 2, **`slope_p90 = 16.62°–21.12°` (max `48.62°`)**.
3. **Model A #1 / Model B #2 (`unsearched_corridor`, Western Flank 37.4°S):** `lat [-38.085, -36.755], lon [86.975, 89.315]`, centroid `(-37.393, 88.199)`, `-58.4 km` W of arc, `844.2 km²`, `0%` covered, `slope_p90 = 4.38°`.
4. **Model A #2 / Model B #6 (`unsearched_corridor`, Western Flank 35.7°S):** `lat [-35.805, -35.635], lon [91.105, 91.275]`, centroid `(-35.718, 91.216)`, `-39.1 km` W of arc, `162.6 km²`, `0%` covered, `slope_p90 = 8.62°` (max `26.88°`).
5. **Model C #6 (`terrain_shadowed_searched`, Broken Ridge Canyon near CSIRO `35.3°S, 91.8°E`):** `lat [-35.525, -35.335], lon [91.475, 92.085]`, `-23.7 km` W of arc, `154.1 km²`, `100%` covered, **`slope_p90 = 23.62°` (max `41.12°`)**.
6. **Model A #3 / Model B #5 (`unsearched_corridor`, Eastern Flank 36.1°S):** `lat [-36.305, -35.815], lon [91.775, 92.425]`, centroid `(-36.106, 92.047)`, `+42.6 km` E of arc, `222.8 km²`, `0%` covered, `slope_p90 = 4.12°`.
