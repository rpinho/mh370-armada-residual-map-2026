# LAUNCH_FACTS.md — MH370 Armada 78-06 / 86-05 Residual Probability Map (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-armada-residual-map-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25164899 (Concept DOI: `10.5281/zenodo.25164898`; Record: https://zenodo.org/records/25164899)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`6/6` pytest passed with 0 warnings on full raw dataset; peak RSS `< 0.4 GB` across all scripts; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed prior to unblinding (`b81e8ee`, verified unaltered); R2 audited commit `5a68df9` (Lead #60).
- **Canonical Determinism SHA-256:**
  - `results/residual_pockets.csv`: `fbfc81376f4111ed4bb0a2ae750db6a580b119bd5f241ddad3ddaac07caf7412`
  - `results/unblinded_summary.json`: `6633e80321f367c14059dfb2d4e918065f93cabe349e98dce7e6bd283c9a6769`
  - `results/null_calibration.json`: `50c81fc0b564a275a2d586b54a1e3d2cb16f96d6ab45a4666ce81ff3b3b1137c`
  - `data/manifest.json`: `3f421ed80119d51e403c8c082d72e8d83dc42ce85a6ef25a8dc42b0b81e175ab`

## Verified R2 Headline Numbers

### 1. Verified Public Data Inputs
- **AusSeabed / ATSB Phase 2 Complete 4-Layer 5 m Sonar Mosaic:** 53 non-empty `z=9` tiles (Deep-Tow SSS, AUV SSS 2015–2017 infill, DHJ SAS, Go Phoenix SAS; avoids WFS convex-hull bloat and omitted-layer bias).
- **AusSeabed 150 m Bathymetry (2017):** 7 GeoTIFF tiles covering `32.0°S–39.0°S`, with **`78.03%`** valid bathymetry inside `±40 NM` and **`90.24%`** inside `±25 NM` (missing cells conservatively imputed as `8° / TRI = 40 m`).
- **Ocean Infinity 2018 (*Seabed Constructor*) + 2025–2026 *Armada 78-06* / *86-05* Phases 1–4 Tracks through `2026-12-13`:** 3,313 AIS fixes (1,329 on-station across 4 phases).
- **Priors & Drift Likelihood:** DSTG Fig 10.3 7th-arc prior × cross-track Gaussian `σ_perp = 20 NM` + CSIRO Part III / Geoscience Australia 2017/13 Pleiades-1A backward-drift likelihood (`ε_drift = 0.05` flotsam floor).

### 2. Pre-Unblinding 6,000-Trial Calibration (`results/null_calibration.json`)
- **All 5/5 gates PASSED** (`seed = 20261213`, peak RSS `< 0.4 GB`):
  - **Suite 1 (Steep Broken Ridge `> 15°`, 1,000 trials):** Model A deterministic false-exclusion rate = **`96.7%`** (top-20% recovery = `3.3%`); Models B & C false-exclusion = **`0.0%`** (top-20% recovery = **`88.0%`** Model B / **`94.7%`** Model C).
  - **Suite 1 (Flat `< 5°`, 1,000 trials):** Model A false-exclusion = `73.2%`; Models B & C = `0.0%`.
  - **Suite 2 (2,000 null controls):** Observed remaining Model B prior mass `0.2551` vs cross-track shifted null `0.5073 ± 0.2146` (`p = 0.084`).
  - **Suite 3 (2,000 AIS-radius & Pleiades perturbations):** Newly cleared `±40 NM` p05/p50/p95 = `[3,818.4, 5,291.2, 6,351.2] km²`; Model B remaining mass = `[0.2513, 0.2554, 0.2587]`.

### 3. Unblinded Coverage Accounting (`32°S–39°S`, WGS84 Equal-Area)
- **OI 2024 Proposed Area (`15,825.7 km²`):** OI 2025–26 newly cleared **`8,094.2 km²`** (`52.98%` / `53.0%` cumulative covered including `289.7 km²` pre-2025), leaving **`7,441.7 km²`** unsearched (`[6,764.3–8,936.3] km²` across `R_AUV = 3.0–8.0 km`).
- **`±25 NM` Corridor (`110,123.8 km²`):** `99.15%` pre-2025 covered (`109,189.7 km²`), **`94.4 km²`** newly cleared by OI 2025–26, **`839.7 km²`** still unsearched (`99.24%` cumulative covered).
- **`±40 NM` Corridor (`175,021.2 km²`):** `80.60%` pre-2025 covered (`141,064.0 km²`), **`5,164.8 km²`** newly cleared by OI 2025–26, **`28,792.4 km²`** still unsearched (**`83.55%`** cumulative covered).

### 4. Remaining Bayesian Posterior in Already-Searched Seabed & 4-Way Decomposition
- **Model B (Terrain-POD Bayes):** **`67.91%`** of remaining posterior lies in already-searched seabed (`32.09%` unsearched), decomposed into:
  - Flat (`< 5°`): **`14.55%`**
  - Moderate (`5°–15°`): **`27.20%`**
  - Steep (`≥ 15°`): **`14.02%`**
  - Missing bathymetry (`NaN`, imputed `8° / TRI = 40 m`): **`12.14%`**
  - **Terrain-degradation excess:** **`+23.12 pp`** above the **`44.79%`** zero-terrain flat-POD counterfactual (`α = 1.0`, `remaining_prior_mass = 0.14826`).
- **Model C (Joint Correlated-Terrain + Pleiades-1A):** **`65.28%`** of remaining posterior lies in already-searched seabed (`34.72%` unsearched), decomposed into:
  - Flat (`< 5°`): **`11.84%`**
  - Moderate (`5°–15°`): **`27.79%`**
  - Steep (`≥ 15°`): **`15.87%`**
  - Missing bathymetry (`NaN`): **`9.79%`**
- **Top Model C Remaining Pocket:** Pleiades-1A SE flank (`mixed_edge_or_shadow`), centroid **`35.71°S, 92.63°E`** (`lat [-36.025, -35.425], lon [91.935, 93.225]`, `+44.6 km` E of arc, `2,396.2 km²`), holding **`17.21%`** of Model C posterior at **`39%`** covered (`slope_p90 = 6.38°`, max `35.12°`).
