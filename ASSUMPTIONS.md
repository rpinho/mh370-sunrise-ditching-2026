# ASSUMPTIONS.md — Implicit Assumptions Audit (`mh370_sunrise_ditching`)

Per `SWARM_IT_RULES.md` (Rule 3: Effort Max), every implicit physical, astronomical, aerodynamic, and statistical assumption is cataloged below. Each assumption is either verified mathematically/numerically by executable tests (`tests/test_assumptions.py`) or paired with an explicit counterexample / sensitivity bound.

---

## A1. Solar Ephemeris Accuracy (Meeus/NOAA vs 3D ECEF Vector Model)
- **Assumption:** Analytical solar ephemeris (Meeus 2nd Ed. with $\Delta T = 67.3\text{ s}$) agrees with an independent 3D ECI→ECEF vector transform onto WGS-84 ENU to `< 0.05°` across 1970–2030.
- **Verification:** Numerically cross-checked across 1,000 random epochs & coordinates in `tests/test_assumptions.py` and against USNO/NOAA reference values for US1549 and ET961.
- **Residual Error Bound:** `< 0.02°` (equivalent to `< 5 s` of sunrise time or `< 0.03°` latitude along the 7th arc).

## A2. Atmospheric Refraction & Altitude-Dip Horizon Geometry
- **Assumption:** Standard sea-level refraction at the horizon is `34'` (`0.567°`), solar semi-diameter on March 8 is `16.1'` (`0.268°`, total standard sunrise criterion $\alpha_{\text{geom}} = -0.833^\circ$), and standard terrestrial ray-bending coefficient is $k = 0.13$ (effective Earth radius $R_{\text{eff}} = R_E / (1 - k)$).
- **Counterexample / Failure Mode:** Marine boundary-layer temperature inversions or abnormal lapse rates over the Southern Indian Ocean can shift horizon refraction by $\pm 0.15^\circ$ to $\pm 0.30^\circ$, and $k \in [0.0, 0.20]$ shifts FL350 horizon dip from $3.31^\circ$ ($k=0$) to $2.96^\circ$ ($k=0.20$).
- **Crucial Physical Distinction (Counterexample to Naive "FL350 Sunrise" Claim):** Seeing the Sun from FL350 (`~3.1°` earlier due to altitude dip) **does not illuminate the ocean surface directly beneath the aircraft**. The ocean surface at `(lat, lon)` receives direct sunlight only when $\alpha_{\text{geom}} \ge -0.833^\circ$. As the aircraft descends from FL350 to sea level, the Sun *sets back below the horizon* if $\alpha_{\text{geom}}$ has not caught up to `-0.833°` by touchdown!

## A3. 7th Arc WGS-84 Slant-Range Geometry & Inmarsat-3F1 Sub-Satellite Point
- **Assumption:** At `2014-03-08 00:19:29 UTC`, Inmarsat-3F1 was at $\phi_{\text{sat}} = +0.56^\circ\text{ N}$, $\lambda_{\text{sat}} = +64.51^\circ\text{ E}$, $R_{\text{sat}} = 42,165.0\text{ km}$, and the 7th arc has constant slant range $d_0 = 37,850.26\text{ km}$ anchored at `(-34.234° S, 93.787° E, FL350)`.
- **Counterexample / Sensitivity Bound:** If Inmarsat-3F1 sub-satellite latitude is perturbed across `[0.0°, 1.6°]` or BTO slant range is perturbed by `±40 km` (covering BTO noise `±25 µs` and altitude uncertainty `0–12 km`), the 7th arc longitude at any given latitude shifts by at most `±0.45°` (`±1.8 min` local solar time, shifting sunrise latitude by `< 0.6°`). Tested explicitly in `tests/test_assumptions.py`.

## A4. B777-200ER Unpowered Glide Kinematics (ISA Atmosphere, Constant IAS)
- **Assumption:** Unpowered glide from FL350 (`10,668 m`) to sea level follows quasi-steady point-mass equilibrium ($\gamma = -\arctan(1/(L/D))$, $V_{\text{TAS}}(h) = V_{\text{IAS}}\sqrt{\rho_0/\rho(h)}$) integrated via RK4 over the ISA density profile.
- **Counterexample / Failure Mode:**
  1. Actual B777-200ER fuel exhaustion occurs sequentially (first engine flames out ~10–15 min before second engine if crossfeed is closed, or simultaneously if open), and APU auto-start takes ~60 s to restore electrical/hydraulic power (the 00:19:29 UTC SDU log-on is consistent with APU or RAT power restoration).
  2. If the pilot flies faster than best-glide speed (e.g., `M0.84` / `300 kt IAS`) or banks/turns repeatedly, glide duration shrinks from `~20 min` to `~10–14 min`.
  3. Conversely, if the aircraft was already descending below FL350 at `00:19:29 UTC` (e.g., FL250 or FL200), glide time and eastward reachability shrink proportionally. Explicitly tested in `GRIEF.md`.

## A5. 2014-03-08 Southern Indian Ocean Wind Profile
- **Assumption:** Zonal winds along `20°S–40°S, 84°E–105°E` on March 8, 2014 follow the climatological late-summer Southern Indian Ocean profile: weak easterlies/light winds near `20°S` (`-5 kt` to `+5 kt`), strengthening westerlies south of `28°S` (`+25 kt` at `30°S`, `+45 kt` at `35°S`, `+65 kt` at `40°S` at FL350, decaying linearly with altitude to 30% at the surface).
- **Counterexample / Sensitivity Bound:** Synoptic jet-stream streaks on a specific day can deviate by `±30 kt` at FL350. Model B runs a full wind-sensitivity bracket (`0 kt` still air, nominal March-8 westerlies, and `±30 kt` perturbations).

## A6. Visual Ditching Illumination Threshold & Cloud-Deck Extinction
- **Assumption:** Visual judgment of open-ocean swell height, wavelength, and crest orientation requires at least civil twilight ($\alpha \ge -6^\circ$) under clear skies, and effectively $\alpha \ge -2^\circ$ to $+2^\circ$ under broken/overcast marine stratocumulus (which reduces downwelling illuminance by 1–2 orders of magnitude, equivalent to `2°–4°` lower solar elevation).
- **Counterexample (Instrument Ditching):** A highly trained pilot could attempt an *instrument-only* ditching in pitch darkness using the radio altimeter and PFD pitch/roll attitude (assuming RAT/APU powers the standby/left PFD and radar altimeter). However, without visual swell alignment, landing perpendicular to 3 m Southern Ocean swells greatly increases wing-dig-in / cartwheel probability (cf. Ethiopian 961 even in full daylight). Explicitly addressed in `GRIEF.md`.

## A7. Flaperon / Outboard Flap Damage & Final BFO Likelihoods
- **Assumption:** The Réunion flaperon and Tanzania outboard right flap (ATSB 2016: found retracted, not in ditching flap configuration) + final BFO shift (`+182 Hz` at `00:19:29` → `-2 Hz` at `00:19:37`, implying high downward acceleration if not SDU warm-up drift) are conditionally informative about $H_1$ vs $H_0$.
- **Counterexample:**
  1. Some independent analysts argue the 00:19:29/00:19:37 BFOs are contaminated by SDU oven-controlled crystal oscillator (OCXO) warm-up after power loss. Therefore, Model C reports **both** `C-LightDebris` (BFO omitted) and `C-Full` (BFO included).
  2. A botched high-speed ditching with flaps retracted (due to loss of hydraulic/electrical flap actuation on RAT-only power — B777 primary flaps require center hydraulic system / electric alternate flaps!) could leave the outboard flap retracted! We explicitly test this counterexample in `GRIEF.md`.
