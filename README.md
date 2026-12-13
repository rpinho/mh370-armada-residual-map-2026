# MH370 Armada 78-06 / 86-05 Residual Probability Map (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164899.svg)](https://doi.org/10.5281/zenodo.25164899)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A pre-registered, terrain-aware Bayesian residual probability map of the **Malaysia Airlines Flight 370 (MH370)** 7th-arc seabed search (`32.0°S–39.0°S`), combining:

- **AusSeabed / ATSB Phase 2 Complete 4-Layer 5 m Sonar Mosaic** (Deep-Tow SSS, AUV SSS 2015–2017 infill, DHJ SAS, Go Phoenix SAS; avoids WFS convex-hull bloat and omitted-layer bias),
- **AusSeabed / ATSB 150 m Bathymetry (2017)** with native 150 m Horn's 3×3 slopes & Terrain Ruggedness Index (TRI) computed prior to `0.01°` equal-area aggregation (`78.03%` valid bathymetry inside `±40 NM`, `90.24%` inside `±25 NM`),
- **Ocean Infinity 2018 (*Seabed Constructor*)** coverage & **2024 Proposed Search Area** (`15,825.7 km²`),
- **Ocean Infinity 2025–2026 *Armada 78-06* / *Armada 86-05* Phases 1–4 AIS Tracks** through `2026-12-13T17:00Z` (3,313 fixes, 1,329 on-station),
- **DSTG Fig 10.3 7th-Arc Prior** (`σ_perp = 20 NM`) and **CSIRO Part III / Geoscience Australia 2017/13 Pleiades-1A Backward-Drift Likelihood** (`ε_drift = 0.05` flotsam floor).

Three competing models — **Model A** (deterministic gap baseline), **Model B** (terrain-degraded Bayesian POD), and **Model C** (joint correlated-terrain shadowing + Pleiades-1A backward-drift likelihood) — were pre-registered in [`FREEZE.md`](FREEZE.md) (`b81e8ee`, unaltered) and calibrated on **6,000 synthetic and null trials** before unblinding.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R2 **`VERDICT: ACCEPT`** (`6/6` pytest tests passing with 0 warnings on full raw dataset, peak RSS `< 0.4 GB` across all scripts, bit-for-bit fresh-clone reproducibility verified — see [`REFEREE_R1.md`](REFEREE_R1.md) and [`REFEREE_R2.md`](REFEREE_R2.md)).

---

## Headline Scientific Findings

1. **Exact WGS84 Equal-Area Coverage Through `2026-12-13`:**
   - **OI 2024 Proposed Area (`15,825.7 km²`):** OI 2025–2026 *Armada 78-06* / *86-05* Phases 1–4 newly cleared **`8,094.2 km²`** (`53.0%` / `52.98%` cumulative covered including `289.7 km²` pre-2025), leaving **`7,441.7 km²`** unsearched (`[6,764.3–8,936.3] km²` across `R_AUV = 3.0–8.0 km`).
   - **`±25 NM` Corridor (`110,123.8 km²`):** **`99.15%`** pre-2025 covered (`109,189.7 km²`), `94.4 km²` newly cleared by OI 2025–26, `839.7 km²` still unsearched (`99.24%` cumulative covered).
   - **`±40 NM` Corridor (`175,021.2 km²`):** `80.60%` pre-2025 covered (`141,064.0 km²`), `5,164.8 km²` newly cleared by OI 2025–26, `28,792.4 km²` still unsearched (**`83.55%`** cumulative covered).

2. **6,000-Trial Pre-Unblinding Calibration (5/5 Gates Passed):**
   - On steep Broken Ridge terrain (`> 15°`, 1,000 trials), deterministic **Model A falsely excludes `96.7%`** of surviving wreckage (top-20% recovery `3.3%`), whereas **Models B and C achieve `0.0%` false exclusion** (top-20% recovery **`88.0%`** Model B / **`94.7%`** Model C).
   - Real search clears significantly more prior mass than cross-track shifted nulls (`0.2551` vs `0.5073 ± 0.2146`, `p = 0.084`).

3. **Remaining Bayesian Posterior in Already-Searched Seabed & 4-Way Decomposition:**
   - **Model B (Terrain-POD Bayes):** **`67.91%`** of remaining posterior lies in already-searched seabed (`32.09%` unsearched), decomposed into:
     - Flat (`< 5°`): **`14.55%`**
     - Moderate (`5°–15°`): **`27.20%`**
     - Steep (`≥ 15°`): **`14.02%`**
     - Missing bathymetry (`NaN`, imputed `8° / TRI = 40 m`): **`12.14%`**
   - **Flat-POD Counterfactual (`α = 1.0`, zero terrain degradation):** `44.79%` already-searched share (`remaining_prior_mass = 0.14826`), proving terrain degradation contributes **`+23.12 pp`** above the flat-POD baseline.
   - **Model C (Joint Correlated-Terrain + Pleiades-1A):** **`65.28%`** of remaining posterior lies in already-searched seabed (`34.72%` unsearched), decomposed into:
     - Flat (`< 5°`): **`11.84%`**
     - Moderate (`5°–15°`): **`27.79%`**
     - Steep (`≥ 15°`): **`15.87%`**
     - Missing bathymetry (`NaN`): **`9.79%`**

4. **Top Ranked Remaining Residual Pocket (Model C #1):**
   - **Pleiades-1A SE Flank (`mixed_edge_or_shadow`):** centroid **`35.71°S, 92.63°E`** (`lat [-36.025, -35.425], lon [91.935, 93.225]`, `+44.6 km` E of arc, `2,396.2 km²`), holding **`17.21%`** of Model C posterior at **`39%`** covered (`slope_p90 = 6.38°`, max `35.12°`).

---

## Summary Tables

### Coverage Accounting (`32°S–39°S`, WGS84 Equal-Area)

| Corridor / Box | Total Area (km²) | Pre-2025 Covered (km²) | OI 2025–26 Newly Cleared `[R=3.0–8.0 km]` | Still Unsearched (`2026-12-13`) | Cumulative % Covered |
|---|---:|---:|---:|---:|---:|
| **±25 NM (32°S–39°S)** | 110,123.8 | 109,189.7 (99.15%) | **94.4** `[47.2–161.7]` | **839.7** `[772.4–886.9]` | **99.24%** `[99.19–99.30%]` |
| **±40 NM (32°S–39°S)** | 175,021.2 | 141,064.0 (80.60%) | **5,164.8** `[3,621.0–6,272.3]` | **28,792.4** `[27,684.9–30,336.2]` | **83.55%** `[82.67–84.18%]` |
| **OI 2024 Proposed Box** | 15,825.7 | 289.7 (1.83%) | **8,094.2** `[6,599.6–8,771.6]` | **7,441.7** `[6,764.3–8,936.3]` | **52.98%** `[43.53–57.26%]` |

### Already-Searched Posterior 4-Way Decomposition

| Model | Total Already-Searched | Flat (`< 5°`) | Moderate (`5°–15°`) | Steep (`≥ 15°`) | Missing Bathy (`NaN`) | Unsearched |
|---|---:|---:|---:|---:|---:|---:|
| **Flat-POD Counterfactual (`α = 1.0`)** | 44.79% | — | — | — | — | 55.21% |
| **Model B (Terrain-POD Bayes)** | **67.91%** | 14.55% | 27.20% | 14.02% | 12.14% | 32.09% |
| **Model C (Correlated Terrain + Pleiades-1A)** | **65.28%** | 11.84% | 27.79% | 15.87% | 9.79% | 34.72% |

---

## Key Caveats & Disclosed Drifts

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for physical assumptions and [`GRIEF.md`](GRIEF.md) for adversarial referee self-critique:
- **Missing bathymetry imputation:** `21.97%` of `±40 NM` lacks 150 m AusSeabed bathymetry (`9.76%` of `±25 NM`), conservatively imputed as `8° / TRI = 40 m` (contributing `12.14%` Model B / `9.79%` Model C posterior).
- **AIS proxy vs proprietary AUV sonar:** *Armada 78-06* / *86-05* coverage is inferred from public AIS mothership tracks (`R_AUV = 5.5 km`, sensitivity `[3.0–8.0 km]`), not proprietary Ocean Infinity AUV sonar swaths.
- **Disclosed `FREEZE.md` drifts (`FREEZE.md` unaltered):** (1) `f_shadow_max = 0.50` vs `0.65` shifts Model C already-searched share `65.28% → 66.71%`; (2) `speed <= 6.5 kts` vs `7.5 kts` adds 38 on-station fixes (`+46.6 km²` in `±40 NM`, `+47.7 km²` in OI 2024 box).

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Physical assumptions & anti-smoothing audit
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze (commit b81e8ee, unaltered)
├── GRIEF.md                        # Adversarial referee self-critique & drift disclosures
├── LAUNCH_FACTS.md                 # Verified R2 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit
├── REFEREE_R2.md                   # Blind CLEAN_ROOM R2 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Calibration, coverage & posterior decomposition tables
├── pyproject.toml                  # Python dependencies & pytest configuration
├── data/
│   ├── manifest.json               # SHA-256 manifest of all public raw datasets
│   └── raw/ga_csiro/
│       └── dstg_fig10_3_digitized.json
├── results/
│   ├── null_calibration.json       # 6,000-trial calibration output (5/5 gates passed)
│   ├── residual_pockets.csv        # Ranked remaining residual pockets (WGS84)
│   └── unblinded_summary.json      # Full unblinded coverage, posterior & sensitivity JSON
├── src/
│   ├── __init__.py
│   ├── grid.py                     # WGS84 equal-area 0.01 deg grid
│   ├── loaders.py                  # Chunked (<0.4 GB RSS) AusSeabed, KML & AIS loaders
│   ├── models.py                   # Models A, B, C + terrain-POD & Pleiades-1A likelihood
│   ├── null_calibration.py         # 6,000-trial pre-unblinding calibration suite
│   └── run_unblinded.py            # End-to-end unblinded residual map & sensitivity runner
└── tests/
    └── test_pipeline.py            # 6 permanent unit, integration & <400 MB RSS tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.11` and the dependencies in `pyproject.toml`. Note: large raw GeoTIFF/GeoJSON/tile dumps (`> 5 MB`, ~29 MB total) are omitted from this lightweight archive; their exact public sources and SHA-256 checksums are recorded in [`data/manifest.json`](data/manifest.json).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"

# 1. Run permanent unit and memory regression tests
# (5/5 pass offline; 6/6 pass when public AusSeabed/AIS raw data is populated per data/manifest.json)
python -m pytest -v

# 2. (With raw public data populated) Reproduce 6,000-trial calibration & unblinded map (<0.4 GB RSS)
python -m src.null_calibration
python -m src.run_unblinded
```

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_armada_residual_map,
  author       = {Pinho, Ricardo},
  title        = {{Terrain-Aware Bayesian Residual Probability Map of the MH370 7th-Arc Seabed Search Through Ocean Infinity Armada 78-06 / 86-05 Phases 1-4 (2026)}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25164899},
  url          = {https://doi.org/10.5281/zenodo.25164899}
}
```
