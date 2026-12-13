# LAUNCH_FACTS.md — MH370 Sunrise Ditching Physics & Bayesian Test (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-sunrise-ditching-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25163950 (Concept DOI: `10.5281/zenodo.25163949`; Record: https://zenodo.org/records/25163950)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 `VERDICT: ACCEPT` (`10/10` pytest passed, independent 3rd-ephemeris NOAA cross-check, closed-form analytical RK4 glide verification, bit-for-bit fresh-clone reproducibility verified — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed prior to unblinding (`50fa55ed8197f32c69de21f34fd942d0a34340ca`); R1 audited commit `fb1bd7220acd654c4fe9afa06e2485d469bf8719` (Lead #52).
- **Canonical Determinism SHA-256 (`results/summary.json`):** `6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2`.

## Verified R1 Headline Numbers (Bit-for-Bit Reproduced)

### 1. Study Design (Three Independent Physical & Statistical Models)
- **Model A (Dual Solar Ephemeris + Refraction + FL350 Dip):** Independent Meeus/NOAA (`A1`) and 3D ECI→ECEF→WGS-84 ENU (`A2`) solar ephemerides along the MH370 7th arc (`20°S–40°S`, `d0 = 37,850.26 km`), agreeing to `0.00032°` (`1.15"`), cross-checked against a third independent NOAA spreadsheet ephemeris (`|A1 - NOAA| = 0.0025°`).
- **Model B (RK4 B777-200ER Unpowered Glide):** 4th-order Runge–Kutta coupled glide simulation from FL350 (`10,668 m`) across four aerodynamic configurations (`Clean L/D=19.0`, `RAT L/D=16.5`, `Flaps/Ditching L/D=12.0`, `High-Drag L/D=8.0`) and March-8 westerly wind profiles (`still air` to `+30 kt`), analytically verified to `< 1e-6 min`.
- **Model C (Hierarchical Bayesian Compatibility):** Bayes factor $\ln \text{BF}_{10}$ comparing controlled sunrise ditching ($H_1$) against uncontrolled steep impact ($H_0$), calibrated on **4,500 synthetic & null control trials** (`1,500` planted injections: `TPR = 1.000`, `FPR = 0.000`, sunrise latitude recovery RMS `0.057° < 0.15°`; `1,500` shuffled-epoch nulls; `1,500` shifted-longitude nulls) and **4 historical water-impact benchmarks** (`US1549`, `ET961`, `ALM980`, `AF447` — `4/4 PASSED`).

### 2. Core Astronomical Finding (7th Arc at `2014-03-08 00:19:29 UTC`)
- **Sea-level full sunrise (`-0.833°`):** **`40.663° S`** (`82.444° E`) — **south** of the entire `20°S–40°S` 7th-arc corridor.
- **100% of the `20°S–40°S` 7th arc was already in full sea-level daylight at `00:19:29 UTC`:**
  - `20.0° S (104.535° E)`: $\alpha_{\text{geom}} = +17.364^\circ$ (`+17.416°` apparent)
  - `34.234° S (93.787° E)`: $\alpha_{\text{geom}} = +7.705^\circ$ (`+7.817°` apparent)
  - `35.6° S (92.004° E)`: $\alpha_{\text{geom}} = +6.273^\circ$ (`+6.406°` apparent)
  - `40.0° S (84.114° E)`: $\alpha_{\text{geom}} = +0.353^\circ$ (`+0.781°` apparent — already past sunrise)
- **Visual swell (`+2.0°`) threshold at `00:19:29 UTC`:** `38.963° S` (`41.170° S` by `00:40:00 UTC`).
- **Marine overcast (`+6.0°`) threshold at `00:19:29 UTC`:** `35.846° S` (`38.949° S` by `00:40:00 UTC`).

### 3. Coupled Glide-to-Sunrise Reachability (from `00:19:29 UTC`, FL350)
- **Nominal RAT Deployed (`L/D = 16.5`, `230 kt IAS`):** `19.05 min` glide, `103.8 NM` eastward ground range at `35°S`; touchdown solar elevation = **`+13.36°`** at `34.234°S`, **`+11.88°`** at `35.6°S`, **`+5.78°`** at `40.0°S`. March-8 wind sensitivity shifts touchdown elevation by only `±0.12°`.
- Full sunrise and `+2°` visual swell illumination are reached across **100% of `20°S–40°S`** for all four drag configurations (`Clean`, `RAT`, `Flaps/Ditching`, `High-Drag`).

### 4. Bayesian Compatibility ($\ln \text{BF}_{10}$: Controlled Sunrise Ditching $H_1$ vs Uncontrolled Steep Impact $H_0$)
- **Lighting alone:** **`ln BF_light = +0.620` (`40°S`) to `+0.649` (`20°S–35.6°S`)** — flat across the entire corridor (**zero latitude discrimination**).
- **Lighting + Marine Overcast + Retracted Outboard Flap Debris (BFO omitted):** `ln BF = -0.886` to `-0.915` (`P(ditching) ≈ 29%`).
- **Full Joint (+ Final BFO Rapid Descent):** **`ln BF = -2.496` to `-2.524`** (`-2.50` nominal, **`P(ditching) ≈ 7.6%`**) — strongly favors uncontrolled steep impact ($H_0$).
- **Best-Case Grief Counterexample (Clear Sky + RAT Hydraulic Failure Neutral Flap + No BFO):** `ln BF = +0.625` (`P(ditching) ≈ 65%`) — still below the pre-registered `+2.0` strong-support threshold and zero latitude localization.
