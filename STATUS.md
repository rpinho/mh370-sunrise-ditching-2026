# STATUS.md — Lead #52: `mh370_sunrise_ditching`

**Last Updated (UTC):** 2026-12-13T18:11:00Z  
**Status:** COMPLETE & FRESH-CLONE VERIFIED — Pre-unblinding freeze committed (`50fa55e`), 4,500-trial swarm & 4 historical controls PASSED, unblinded Models A/B/C complete, `GRIEF.md` written, fresh-clone SHA-256 byte-for-byte match (`6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2`), peak RSS `78.97 MB` (`< 0.4 GB`).  
**Social Embargo:** STRICT PRIVATE (no external posts/outreach).

---

## 1. Pre-Unblinding Gate Results (Committed Before Unblinding)

- **Freeze Commit:** `50fa55ed8197f32c69de21f34fd942d0a34340ca` (`FREEZE.md`, `ASSUMPTIONS.md`, `src/`, `tests/`)
- **Historical Controls (`4/4 PASSED`):**
  - **US Airways 1549** (`2009-01-15 20:30:43 UTC`, `40.7695°N, -74.0046°W`): $\alpha_{\text{A1}} = +12.043^\circ$, $|\text{A1}-\text{A2}| = 0.00005^\circ$, $\ln \text{BF}_{10} = +5.57$, A320 glide = `1.95 min` (**PASS**)
  - **Ethiopian Airlines 961** (`1996-11-23 12:19:41 UTC`, `-11.3728°S, 43.3069°E`): $\alpha_{\text{A1}} = +39.755^\circ$, $|\text{A1}-\text{A2}| = 0.00127^\circ$, $\ln \text{BF}_{10} = +2.46$ (**PASS**)
  - **ALM Flight 980** (`1970-05-02 19:49:00 UTC`, `17.50°N, -63.05°W`): $\alpha_{\text{A1}} = +37.431^\circ$, $|\text{A1}-\text{A2}| = 0.00204^\circ$, $\ln \text{BF}_{10} = +2.48$ (**PASS**)
  - **Air France 447** (`2009-06-01 02:14:28 UTC`, `3.05°N, -30.56°W`): $\alpha_{\text{A1}} = -64.647^\circ$, $|\text{A1}-\text{A2}| = 0.00221^\circ$, $\ln \text{BF}_{10} = -6.32$ (**PASS**)
- **Synthetic & Null Swarm (`4,500 trials`, `gate_passed = True`):**
  - Planted injections (`1,500` trials): `TPR(H1) = 1.000`, `FPR(H0) = 0.000`, sunrise latitude recovery RMS = `0.057°` (`< 0.15°` gate)
  - Shuffled-epoch nulls (`1,500` trials): mean daylight fraction = `0.4956`, straddles-sunrise fraction = `0.1140`
  - Shifted-longitude nulls (`1,500` trials): mean daylight fraction = `0.5101`, straddles-sunrise fraction = `0.1060`
- **Pytest Suite:** `10 passed in 1.04s` (including 2 permanent regression tests for bugs caught during development).

---

## 2. Unblinded Results — Exact Latitude Thresholds Along the 7th Arc (`20°S` to `40°S`)

### Model A: Dual-Ephemeris Solar Geometry + Refraction + FL350 Altitude Dip
- Max discrepancy between independent ephemerides **A1** (Meeus/NOAA) and **A2** (3D ECI→ECEF→WGS-84 ENU): **`0.00032°`** (`1.15"`).
- FL350 effective refracted horizon dip ($k=0.13$): **`3.092°`** (geometric dip `3.314°`; cockpit upper-limb sunrise criterion $\alpha_{\text{geom}} = -3.925^\circ$).

| Epoch (UTC, 2014-03-08) | Nautical Twilight (`-12°`) | Civil Twilight (`-6°`) | FL350 Cockpit Sunrise (`-3.925°`) | Sea-Level Full Sunrise (`-0.833°`) | Visual Swell `+2.0°` | Marine Overcast `+6.0°` |
|---|---|---|---|---|---|---|
| **00:19:29** | South of 7th-arc domain (`< -41.5°S`) | South of domain | South of domain | **`40.663° S`** | **`38.963° S`** | **`35.846° S`** |
| **00:30:00** | South of domain | South of domain | South of domain | South of domain | **`40.202° S`** | **`37.577° S`** |
| **00:37:00** | South of domain | South of domain | South of domain | South of domain | **`40.899° S`** | **`38.562° S`** |
| **00:40:00** | South of domain | South of domain | South of domain | South of domain | **`41.170° S`** | **`38.949° S`** |
| **00:45:00** | South of domain | South of domain | South of domain | South of domain | South of domain | **`39.549° S`** |

**Key Solar Elevations at `00:19:29 UTC` (FL350):**
- `20.0° S (104.535° E)`: $\alpha_{\text{geom}} = +17.364^\circ$ (`+17.416°` apparent sea-level)
- `25.0° S (101.889° E)`: $\alpha_{\text{geom}} = +14.816^\circ$
- `30.0° S (98.182° E)`: $\alpha_{\text{geom}} = +11.430^\circ$
- `34.234° S (93.787° E)`: $\alpha_{\text{geom}} = +7.705^\circ$ (`+7.817°` apparent sea-level, `+11.630°` cockpit margin)
- `35.6° S (92.004° E)`: $\alpha_{\text{geom}} = +6.273^\circ$ (`+6.406°` apparent sea-level)
- `38.0° S (88.224° E)`: $\alpha_{\text{geom}} = +3.361^\circ$
- `40.0° S (84.114° E)`: $\alpha_{\text{geom}} = +0.353^\circ$ (`+0.781°` apparent sea-level — **already past sunrise!**)

### Model B: Coupled B777-200ER Unpowered Glide-to-Sunrise Reachability (from `00:19:29 UTC`, FL350)
- **Clean ($L/D = 19.0$, 235 kt IAS):** `21.46 min` glide, `119.3 NM` eastward ground range at `35°S`; full sunrise & `+2°` reached at **all latitudes `20°S–40°S`**.
- **RAT Deployed ($L/D = 16.5$, 230 kt IAS — nominal):** `19.05 min` glide, `103.8 NM` eastward ground range at `35°S`; touchdown solar elevation = **`+13.36°`** at `34.23°S`, **`+11.88°`** at `35.6°S`, **`+5.78°`** at `40.0°S`. Wind sensitivity (`still air` to `+30 kt` westerly) shifts touchdown elevation by only `±0.12°`.
- **Flaps/Ditching ($L/D = 12.0$, 185 kt IAS):** `17.25 min` glide, `77.1 NM` at `35°S`; full sunrise reached everywhere `20°S–40°S`.
- **High-Drag/Gear+Flaps ($L/D = 8.0$, 170 kt IAS):** `12.57 min` glide, `51.9 NM` at `35°S`; full sunrise reached everywhere `20°S–40°S`.

### Model C: Hierarchical Bayesian Compatibility ($\ln \text{BF}_{10}$: Sunrise Ditching $H_1$ vs Steep Impact $H_0$)
- **Lighting Only:** $\ln \text{BF}_{\text{light}} = +0.620$ (`40°S`) to $+0.649$ (`20°S–35.6°S`) — **flat & non-discriminating** across the entire 7th arc.
- **Lighting + Marine Overcast + Retracted Flap/Flaperon Debris (BFO omitted):** $\ln \text{BF}_{\text{light+debris}} = -0.886$ to $-0.915$ ($P(H_1) \approx 29\%$) — tilts against controlled ditching.
- **Full Joint (+ Final BFO Rapid Descent):** $\ln \text{BF}_{\text{full}} = -2.496$ to $-2.524$ ($P(H_1) \approx 7.6\%$) — strongly favors uncontrolled steep impact ($H_0$).
- **Best-Case Grief Counterexample (Clear Sky + RAT Hydraulic Failure Neutral Flap + No BFO):** $\ln \text{BF} = +0.625$ ($P(H_1) \approx 65\%$) — still below pre-registered `+2.0` strong-support threshold and zero latitude localization.

---

## 3. Conclusion

1. **Every point on the `20°S–40°S` 7th arc was ALREADY in full sea-level daylight at `2014-03-08 00:19:29 UTC`** (exact sea-level sunrise was at **`40.663° S`**).
2. Therefore, the Sunrise Ditching hypothesis **does not provide a discriminating latitude constraint** inside `20°S–40°S` — daylight was permissive everywhere, and physical discrimination rests entirely on the retracted outboard flap (`ln_bf = -0.89`) and final BFO descent rate (`ln_bf = -2.50`), both of which favor uncontrolled steep impact ($H_0$).
