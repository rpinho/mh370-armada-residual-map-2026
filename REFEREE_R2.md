# REFEREE_R2.md — Final Blind CLEAN_ROOM Verification (Lead #60: `mh370_armada_residual_map`)

**Audited Commit:** `5a68df9` (`HEAD -> main`, 2026-12-13)  
**Pre-Registration Freeze:** `b81e8ee` (`FREEZE.md` verified unaltered via `git log --oneline -- FREEZE.md`)  
**Social Embargo:** Observed (GitHub + Zenodo only after `ACCEPT`; strictly NO X/social).  

## VERDICT: ACCEPT

All four required R1 revisions (R1–R4) and all four minor observations from `REFEREE_R1.md` have been rigorously addressed, independently executed from a fresh clone, and verified. No fatal or blocking issues remain.

---

## 1. R2 Verification Matrix

| Revision | Verification Result | Independent Referee Evidence (`5a68df9`) |
|---|---|---|
| **R1** (Relabel `65–68%` + 4-way slope/NaN decomposition + flat-POD counterfactual) | **VERIFIED PASS** | `results/unblinded_summary.json:264-270,463-469,658-662`, `STATUS.md:45-49`, and `GRIEF.md:14-20` relabel to `posterior_share_in_already_searched_pct` and report exact 4-way decomposition: **Model B (`67.91%`)** = `14.55%` flat (`<5°`) + `27.20%` moderate (`5°–15°`) + `14.02%` steep (`≥15°`) + `12.14%` NaN-imputed (`8°/TRI=40 m`); **Model C (`65.28%`)** = `11.84%` flat + `27.79%` moderate + `15.87%` steep + `9.79%` NaN-imputed. Flat-POD counterfactual (`α = 1.0`) confirmed at `44.79%` (`remaining_prior_mass = 0.14826`), isolating terrain-degradation excess at **`+23.12 pp`**. |
| **R2** (Peak RAM `< 0.4 GB` + permanent regression test + bit-for-bit fresh-clone reproducibility) | **VERIFIED PASS** | Independent `/usr/bin/time -l` measurements on M5:<br>• `pytest -v`: **6/6 PASSED, 0 warnings** (`8.36 s`), peak RSS = **`385.4 MiB` (`0.376 GiB`)**, peak footprint = **`349.1 MiB` (`0.341 GiB`)**.<br>• Fresh-clone `src.null_calibration`: `9.00 s`, peak RSS = **`402.2 MiB` (`0.393 GiB < 0.4 GiB`)**, peak footprint = **`365.9 MiB` (`0.357 GiB`)**; JSON **100% identical** except `elapsed_sec` (`7.7` vs `8.68 s`).<br>• Fresh-clone `src.run_unblinded`: `9.48 s`, peak RSS = **`374.7 MiB` (`0.366 GiB < 0.4 GiB`)**, peak footprint = **`338.6 MiB` (`0.331 GiB`)**; JSON **100% identical** except `elapsed_sec` (`9.06` vs `9.21 s`); `results/residual_pockets.csv` **bit-for-bit identical** (`sha256=fbfc81376f4111ed4bb0a2ae750db6a580b119bd5f241ddad3ddaac07caf7412`).<br>• Permanent regression test `tests/test_pipeline.py::test_peak_rss_under_400mb` verified. |
| **R3** (`STATUS.md:10` bathymetry coverage contradiction) | **VERIFIED PASS** | `STATUS.md:10` updated to **`78.03%`** valid bathymetry inside `±40 NM` and **`90.24%`** inside `±25 NM`, matching `results/unblinded_summary.json:4-5`. Missing-bathymetry imputation contribution (`12.14%` Model B / `9.79%` Model C) disclosed in `GRIEF.md:20`. |
| **R4** (`FREEZE.md` immutability + two drift disclosures) | **VERIFIED PASS** | `FREEZE.md` untouched since `b81e8ee`. Both drifts quantified in `results/unblinded_summary.json:682-706`, `GRIEF.md:32-35`, and `STATUS.md:50-52`: (1) `f_shadow_max = 0.50` vs `0.65` shifts Model C `remaining_prior_mass` `0.27571 → 0.28752` and already-searched share `65.28% → 66.71%`; (2) `speed <= 6.5` vs `7.5 kts` adds `38` on-station fixes (`+0.0 km²` in `±25 NM`, `+46.6 km²` in `±40 NM`, `+47.7 km²` in OI 2024 box). |
| **Minor 1–4** (Suite 1 circularity, tile threshold sensitivity, `ASSUMPTIONS.md` test paths, 0 Shapely warnings) | **VERIFIED PASS** | Suite 1 generative circularity disclosed (`GRIEF.md:39`, `STATUS.md:25`) and unused `u` removed (`src/null_calibration.py`); tile sub-pixel threshold sensitivity disclosed (`GRIEF.md:12`); `ASSUMPTIONS.md:8,10,14` updated to `tests/test_pipeline.py`; `0` Shapely warnings in `pytest`. |

---

## 2. Non-Blocking Editorial Note (Optional Polish Before Packaging)
- Removing the unused `u = rng.random(n_trials)` call in `src/null_calibration.py` shifted the downstream RNG stream for Suite 1 (steep), Suite 2, and Suite 3 in `results/null_calibration.json` (all 5/5 gates still pass; e.g., steep Model A false exclusion `96.7%`, Model B top-20% `88.0%`, Model C top-20% `94.7%`, Suite 3 `±40 NM` `[3,818.4, 5,291.2, 6,351.2] km²`), while `STATUS.md:25-28` still quotes the pre-cleanup Monte Carlo draws (`96.9% / 85.7% / 92.7%` and `[3,808.1, 5,326.8, 6,364.6] km²`). Updating those four prose numbers in `STATUS.md:25-28` before packaging the release bundle is recommended for exact 1-to-1 prose/JSON harmony, though it has zero effect on any unblinded result or conclusion.

**Final Decision:** **`VERDICT: ACCEPT`** (eligible for private/clean GitHub + Zenodo archival under the MH370 **SOCIAL EMBARGO** — NO X/social posts).
