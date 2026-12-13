# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Audit (Lead #52: `mh370_sunrise_ditching`)

**Target Repository:** `mh370-sunrise-ditching-2026` (development workspace `mh370_sunrise_ditching`)  
**Audited Commit (`HEAD`):** `fb1bd7220acd654c4fe9afa06e2485d469bf8719`  
**Pre-Registration Freeze Commit:** `50fa55ed8197f32c69de21f34fd942d0a34340ca`  
**Audit Standard:** `SWARM_IT_RULES.md` (pre-registration, dual-model verification, null controls, adversarial critique, fresh-clone reproducibility)  
**Social Embargo:** STRICT PRIVATE (MH370 GitHub + Zenodo only after `VERDICT: ACCEPT`; NO X/social).  
**Audit Date (UTC):** 2026-12-13  

## **VERDICT: ACCEPT**

---

## 1. Git Pre-Registration & Blinding Audit

Commit history (`git log --stat --format=fuller`) confirms strict pre-registration before unblinding:

1. **`50fa55ed` (`2026-12-13 13:04:12 -0500`) — Pre-Unblinding Freeze:** Committed `FREEZE.md`, `ASSUMPTIONS.md`, `pyproject.toml`, all three independent models (`model_a_ephemeris.py`, `model_b_glide.py`, `model_c_bayesian.py`), `geometry.py`, `controls.py`, `run_pipeline.py`, and `tests/` prior to generating any target results (`results/summary.json` did not exist).
2. **`5832c06a` (`2026-12-13 13:04:46 -0500`) — Pre-Unblinding Regression Test:** Added regression test in `tests/test_assumptions.py:50-57` distinguishing sea-level refraction at the apparent horizon (`true_el = -0.567°` → `~34'`) from `true_el = 0.0°` (`~28.6'`).
3. **`f01fac5a` (`2026-12-13 13:08:22 -0500`) — Unblinding + Domain-Bracket Bugfix:** Generated `results/summary.json`, `GRIEF.md`, `STATUS.md`, and modified two default bracket arguments in `src/mh370_sunrise/model_a_ephemeris.py:330-331` (`lat_min_deg: -45.0 -> -41.5`, `lat_max_deg: -10.0 -> -15.0`) with a permanent regression test (`tests/test_assumptions.py:83-91`).
   - **Referee Inspection of Post-Freeze Diff:** Independently verified via `arc7_longitude_for_latitude` that the 7th-arc slant-range sphere (`d0 = 37,850.26 km`) terminates at a southern tangent near `~43.0°S`; querying `-45.0°` raises `ValueError` in `brentq`. Tightening the default root-finding bracket to `[-41.5°, -15.0°]` is a legitimate domain-boundary bugfix and does not alter any pre-registered hypothesis, threshold, or physical constant.
4. **`fb1bd722` (`2026-12-13 13:10:47 -0500`) — Fresh-Clone Metadata:** Updated `STATUS.md:4` with fresh-clone SHA-256 and peak RSS.

**Result:** PASS.

---

## 2. Pytest Suite, Fresh-Clone Byte-for-Byte Match & Resource Bounds

- **In-place `pytest -v`:** `10 passed in 0.95s` (all assumption checks, 2 regression tests, 4 historical controls, 4,500-trial swarm, drag ordering, and Bayesian monotonicity).
- **Fresh-clone verification** (`git clone` → `git checkout fb1bd722`, deleted `results/summary.json`, executed `PYTHONPATH=<clone>/src python -m mh370_sunrise.run_pipeline` under `/usr/bin/time -l`):
  - **Original `results/summary.json` SHA-256:** `6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2`
  - **Fresh-clone `results/summary.json` SHA-256:** `6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2`
  - **`diff -u`:** 0 bytes (exact byte-for-byte match).
  - **Peak RSS:** `79,413,248 bytes` (`75.73 MiB` / `79.41 MB`), peak memory footprint `56,607,416 bytes` (`53.99 MiB`) — well below the `< 0.3 GB` budget.
  - **Fresh-clone `pytest -q`:** `10 passed in 0.72s`.

**Result:** PASS.

---

## 3. Critical Technical Audit of Models A, B, and C

### 3(a). Dual Solar Ephemeris & 7th-Arc Geometry (`geometry.py`, `model_a_ephemeris.py`)

- **7th-Arc Anchor & Slant Range (`geometry.py:14-69`, `FREEZE.md:25-26`):** Independently verified `d0 = 37,850.26 km` and Inmarsat-3F1 elevation angle `38.94°` at `(-34.234° S, 93.787° E, FL350)` — exact match to `FREEZE.md:26`.
- **Dual Ephemeris Independence (`model_a_ephemeris.py:107-229`):** Model A1 implements Meeus Ch. 25 spherical astronomy (with nutation, aberration, GAST, and `ΔT`), while Model A2 implements the USNO low-precision almanac via 3D ECI→ECEF rotation (`Rz(GMST)`) projected onto the WGS-84 ENU frame. These are genuinely independent code paths.
- **Independent 3rd-Ephemeris Cross-Check (NOAA Solar Spreadsheet Equations):**
  - At `2014-03-08 00:19:29 UTC`, `find_arc7_threshold_latitude` places sea-level full sunrise (`α_geom = -0.833333°`) at **`40.663495° S, 82.443866° E`** (`results/summary.json:76`).
  - Independent evaluation at `(-40.663495°, 82.443866°)`: `A1 = -0.833319°`, `A2 = -0.832981°` (`|A1 - A2| = 0.000338°`; max across `20°S–40°S` reference grid is `0.000321°` per `results/summary.json:70`), independent `NOAA = -0.830810°` (`|A1 - NOAA| = 0.00251°`, accounted for entirely by NOAA's omission of `ΔT = 67.3 s`, with solar declination `-4.9964°` and EoT `-10.901 min`).
  - Confirms the core astronomical finding: every latitude in `20°S–40°S` on the 7th arc was already past sea-level sunrise at `00:19:29 UTC` (`+0.353°` geometric / `+0.781°` apparent at `40.0°S`; `+7.705°` at `34.234°S`, `results/summary.json:193-243`).

**Result:** PASS (bulletproof).

### 3(b). RK4 B777-200ER Glide Kinematics & March-8 Wind Sensitivity (`model_b_glide.py`)

- **Closed-Form Analytical Verification:** For constant $V_{\text{IAS}}$ and $L/D$ through the ISA troposphere ($\rho/\rho_0 = (1 - a h)^n$ with $a = 0.0065/288.15\text{ m}^{-1}$ and $n = g_0/(R_{\text{air}} L) - 1 = 4.255880$), the exact analytical glide duration from $h_0 = 10,668\text{ m}$ to sea level is
  $$T_{\text{exact}} = \frac{1}{V_{\text{IAS}} \sin\gamma} \cdot \frac{1 - (1 - a h_0)^{n/2 + 1}}{a(n/2 + 1)}, \qquad R_{\text{air,exact}} = h_0 \cdot (L/D).$$
  Comparing `simulate_glide_rk4` (`model_b_glide.py:89-220`) against $T_{\text{exact}}$ and $R_{\text{air,exact}}$:
  - `clean` (`L/D=19.0, 235 kt`): `21.4606 min` exact vs `21.4606 min` RK4 (`|ΔT| < 1e-6 min`), `109.445 NM` exact vs `109.445 NM` RK4.
  - `rat` (`L/D=16.5, 230 kt`): `19.0505 min` exact vs `19.0505 min` RK4 (`|ΔT| < 1e-6 min`), `95.044 NM` exact vs `95.044 NM` RK4.
  - `flaps_ditching` (`L/D=12.0, 185 kt`): `17.2531 min` exact vs `17.2531 min` RK4 (`|ΔT| < 1e-6 min`), `69.123 NM` exact vs `69.123 NM` RK4.
  - `high_drag` (`L/D=8.0, 170 kt`): `12.5708 min` exact vs `12.5708 min` RK4 (`|ΔT| < 1e-6 min`), `46.082 NM` exact vs `46.082 NM` RK4.
- **March-8 Wind Sensitivity (`model_b_glide.py:40-67`, `results/summary.json:298-323`):** Across `still_air`, `minus_30kt`, `nominal_20140308`, and `plus_30kt`, optimal-heading touchdown solar elevation shifts from `13.217°` to `13.451°` at `34.234°S` (half-range `±0.117°`) and `11.721°` to `11.972°` at `35.60°S` (half-range `±0.126°`), confirming the `±0.12°` bracket reported in `STATUS.md:50`.
- **Non-Blocking Physics Note:** `model_b_glide.py:135` approximates `EAS ≈ IAS` (neglecting compressibility at FL350, `M ≈ 0.65`, where `EAS ≈ 0.97 IAS`). Including compressibility would lengthen RAT glide time by `~3%` (`~0.6 min`) and raise touchdown solar elevation by `~+0.15°`, which only strengthens the conclusion that daylight was abundant everywhere in `20°S–40°S`.

**Result:** PASS.

### 3(c). Historical Controls & Bayesian Likelihood Math (`controls.py`, `model_c_bayesian.py`)

- **Historical Controls (`controls.py:39-174`, `results/summary.json:2-51`):** All 4 benchmarks independently cross-checked against NOAA (`|A1 - NOAA| < 0.003°`):
  - `US1549`: `A1 = +12.043°` (`NOAA = +12.042°`), `ln BF = +5.57` (`> +2.0`).
  - `ET961`: `A1 = +39.755°` (`NOAA = +39.752°`), `ln BF = +2.46` (`> +1.0`).
  - `ALM980`: `A1 = +37.431°` (`NOAA = +37.431°`), `ln BF = +2.48` (`> +1.5`).
  - `AF447`: `A1 = -64.647°` (`NOAA = -64.647°`), `ln BF = -6.32` (`< -3.0`).
- **Pre-Unblinding Swarm (`controls.py:177-300`, `results/summary.json:52-66`):** `4,500` trials (`1,500` injections: `TPR = 1.000`, `FPR = 0.000`, sunrise latitude recovery RMS = `0.0572° < 0.15°`; `1,500` shuffled-epoch nulls: mean daylight fraction `0.4956`; `1,500` shifted-longitude nulls: mean daylight fraction `0.5101`).
- **Bayesian Likelihood Math (`model_c_bayesian.py:32-135`):**
  - The Bayes factor factorization $\ln \text{BF}_{10} = \ln(p_{\text{vis}}(\alpha)/Z_1) + \ln(P(D_{\text{debris}}\mid H_1)/P(D_{\text{debris}}\mid H_0)) + \ln(P(D_{\text{bfo}}\mid H_1)/P(D_{\text{bfo}}\mid H_0))$ is algebraically sound.
  - Numerically verified at `34.234°S` (`td_geom_el = +13.355°`, `results/summary.json:490-500`): `ln_bf_light = +0.6489`, `ln_bf_debris = ln(0.14/0.65) = -1.5353`, `ln_bf_bfo = ln(0.15/0.75) = -1.6094` → `ln_bf_light_debris = -0.8864` (`P(H1) = 29.19%`), `ln_bf_full = -2.4958` (`P(H1) = 7.62%`).
  - **Non-Blocking Critique 1 — Fixed Equinoctial `Z1` (`model_c_bayesian.py:52-75`):** `diurnal_normalization_z1` evaluates the diurnal average at a fixed mid-latitude equinox (`lat = 30°, dec = 0°`, yielding `Z1 = 0.52246` marine / `0.53540` clear) rather than the event-specific `(lat, dec)`. Independently integrating the exact diurnal cycle at each event's true `(lat, dec)` yields:
    - MH370 (`dec = -5.00°`, late Southern summer): `Z1_exact = 0.53189` (`20°S`), `0.54113` (`35°S`), `0.54501` (`40°S`) → shifts `ln BF_light` by `-0.018` to `-0.042` (`ln BF_full = -2.53` vs `-2.50`).
    - US1549 (`40.77°N, dec = -20.98°`, Northern winter): `Z1_exact = 0.43631` → shifts `ln BF` by `+0.205` (`+5.77` vs `+5.57`).
    - No gate, threshold, or qualitative conclusion is affected.
  - **Non-Blocking Critique 2 — Subjective Priors in `DEBRIS_LIKELIHOODS` and `bfo_p_h1/h0` (`model_c_bayesian.py:23-29, 96-97`):** The strong negative score (`ln BF_full = -2.50`) is driven by expert-elicited likelihood ratios for the retracted outboard flap and final BFO, not by solar illumination (which is flat at `+0.620` to `+0.649`). Crucially, these values were pre-registered before unblinding (`50fa55ed`), and `GRIEF.md:42-61` explicitly discloses this dependence and evaluates the maximally favorable counterexample (`debris = 0, bfo = 0, clear sky`), which still gives `ln BF = +0.625` (below `+2.0`) and zero latitude discrimination.
  - **Non-Blocking Critique 3 — US1549 Point-Mass Glide (`controls.py:58-74`):** Model B produces `1.95 min` vs the historical `3.53 min` because the constant-speed descent omits the post-bird-strike climb to 3,060 ft, deceleration from 210→150 kt, and residual idle thrust; the pre-registered bracket `[1.5, 4.5] min` passes and the physical reason is well understood.

**Result:** PASS.

---

## 4. Final Referee Conclusion

All `SWARM_IT_RULES.md` requirements are satisfied: strict pre-registration (`50fa55ed`), 3 genuinely independent models (plus dual ephemerides within `A`), 4,500-trial pre-unblinding null/injection swarm + 4 historical controls, explicit assumption audit (`ASSUMPTIONS.md`), adversarial self-critique (`GRIEF.md`), permanent pytest regression tests (`10/10` passing), and verified fresh-clone byte-for-byte reproducibility (`SHA-256 = 6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2`, peak RSS `75.73 MiB`).

**VERDICT: ACCEPT**
