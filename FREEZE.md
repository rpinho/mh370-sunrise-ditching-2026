# FREEZE.md — Pre-Registration & Analysis Freeze (Lead #52: `mh370_sunrise_ditching`)

**Status:** FROZEN BEFORE CONTROLS & BEFORE UNBLINDING  
**Lane:** `mh370_sunrise_ditching` (Blind Research Worker — SWARM_IT_RULES.md)  
**Social Embargo:** STRICT PRIVATE — No external posts, emails, or outreach.

---

## 1. Scientific Hypothesis Under Test

**Sunrise Ditching Hypothesis ($H_1$):**  
Following dual-engine fuel exhaustion near the 7th arc at **2014-03-08 00:19:29 UTC**, a live pilot glided the B777-200ER (9M-MRO) from FL350 (`10,668 m`) to sea level (touchdown between ~`00:35` and `00:45 UTC`) intending to execute a controlled visual water ditching near or after local civil twilight / sunrise.

**Alternative / Null Hypothesis ($H_0$):**  
An uncontrolled high-energy descent / steep impact (incapacitated crew or unpiloted spiral dive) occurring near the 7th arc independently of local solar illumination.

---

## 2. Frozen Primary Parameters & Coordinate Definitions

1. **Target Epoch:** `t_0 = 2014-03-08 00:19:29 UTC` (Julian Day `JD = 2456724.5135300926`, $\Delta T = 67.3\text{ s}$).
2. **Post-Flameout Glide Window:** `00:19:29 UTC` through `00:45:00 UTC` (up to `25.5 min` glide duration).
3. **7th Arc Geometry (WGS-84 Ellipsoid):**
   - WGS-84 semi-major axis $a = 6378.137\text{ km}$, flattening $f = 1/298.257223563$.
   - Inmarsat-3F1 (IOR) sub-satellite point at `00:19:29 UTC`: $\phi_{\text{sat}} = +0.56^\circ\text{ N}$, $\lambda_{\text{sat}} = +64.51^\circ\text{ E}$, geocentric radius $R_{\text{sat}} = 42,165.0\text{ km}$.
   - Slant range anchored at published 7th-arc reference `(-34.234° S, 93.787° E, FL350)`: $d_0 = 37,850.26\text{ km}$ (elevation angle $38.94^\circ$).
   - Latitude domain evaluated: $\phi \in [-40.0^\circ, -20.0^\circ]$ in $0.1^\circ$ steps.
4. **Solar Illumination Thresholds (Frozen):**
   - **Nautical Twilight (sea level):** true geometric solar elevation $\alpha_{\text{geom}} = -12.0^\circ$.
   - **Civil Twilight (sea level):** $\alpha_{\text{geom}} = -6.0^\circ$.
   - **FL350 Cockpit Sunrise:** upper solar limb clears refracted FL350 horizon ($\alpha_{\text{geom}} = -0.833^\circ - \delta_{\text{eff}}(\text{FL350})$).
   - **Sea-Level Full Sunrise:** upper solar limb clears sea-level horizon with standard refraction ($34'$) + solar semi-diameter ($16'$): $\alpha_{\text{geom}} = -0.833^\circ$.
   - **Operational Visual Swell-Judgment Threshold:** $\alpha_{\text{geom}} = +2.0^\circ$ (clear sky) and $+6.0^\circ$ (marine stratocumulus overcast).

---

## 3. Three Genuinely Independent Models (Frozen Specifications)

1. **Model A (`model_a_ephemeris.py`) — Exact Solar Ephemeris + Refraction + Altitude Dip:**
   - Dual independent implementations: **A1** (Meeus/NOAA ecliptic-to-equatorial spherical astronomy) and **A2** (3D ECI-to-ECEF vector transform onto WGS-84 ENU frame). Cross-check tolerance: `< 0.05°` everywhere.
   - Standard Bennett/Sæmundsson atmospheric refraction + refracted geometric dip $\delta_{\text{eff}}(h) = \arccos(R_{\text{eff}} / (R_{\text{eff}} + h))$ with $k = 0.13$ (sensitivity swept over $k \in [0.0, 0.20]$).
2. **Model B (`model_b_glide.py`) — Coupled B777-200ER Unpowered Glide-to-Sunrise Reachability:**
   - RK4 vertical integration through ISA atmosphere from FL350 (`10,668 m`) to `0 m` across 4 configurations:
     - Clean ($L/D = 19.0$, $V_{\text{IAS}} = 235\text{ kt}$)
     - RAT Deployed ($L/D = 16.5$, $V_{\text{IAS}} = 230\text{ kt}$)
     - Flaps / Ditching Config ($L/D = 12.0$, $V_{\text{IAS}} = 185\text{ kt}$)
     - High-Drag / Gear+Flaps ($L/D = 8.0$, $V_{\text{IAS}} = 170\text{ kt}$)
   - Coupled latitude-dependent March 8, 2014 Southern Indian Ocean zonal wind profile (westerly jet increasing south of `25°S`) and heading optimization $\psi \in \{0^\circ, 45^\circ, 90^\circ, 135^\circ, 180^\circ, 225^\circ, 270^\circ, 315^\circ\}$ plus exact optimal heading.
3. **Model C (`model_c_bayesian.py`) — Hierarchical Bayesian Compatibility ($\ln \text{BF}_{10}$):**
   - Evaluates $\ln \text{BF}_{10}(\phi)$ along the 7th arc under two pre-registered evidence sets:
     - **C-LightDebris:** Visual illumination + cloud-deck extinction + ocean swell + flaperon/outboard-flap damage signature (treating final BFO as uncertain/warm-up).
     - **C-Full:** Adds the 00:19:29 → 00:19:37 UTC BFO rapid-descent likelihood term.

---

## 4. Pre-Unblinding Gate (Controls & Null Swarm — ≥4,000 Trials)

Before running any statistics on the real `2014-03-08 00:19:29 UTC` 7th-arc target:
1. **Historical Ditching & Night-Impact Controls (4 benchmarks):**
   - US Airways 1549 (`2009-01-15 20:30:43 UTC`, `40.7695°N, -74.0046°W`): Must recover daylight ($\alpha > +10^\circ$) and $\ln \text{BF}_{10} > +2.0$.
   - Ethiopian Airlines 961 (`1996-11-23 12:19:41 UTC`, `-11.3728°S, 43.3069°E`): Must recover daylight ($\alpha > +30^\circ$) and $\ln \text{BF}_{10} > +1.0$.
   - ALM Flight 980 (`1970-05-02 19:49:00 UTC`, `17.50°N, -63.05°W`): Must recover daylight ($\alpha > +20^\circ$) and $\ln \text{BF}_{10} > +1.5$.
   - Air France 447 (`2009-06-01 02:14:28 UTC`, `3.05°N, -30.56°W`): Must recover astronomical night ($\alpha < -18^\circ$) and $\ln \text{BF}_{10} < -3.0$.
2. **Planted Synthetic Injections (`N = 1,500` trials):** Recover planted sunrise latitude within `< 0.15°` RMS and achieve `> 95%` true-positive / `< 5%` false-positive classification on daylight-ditching vs night-steep-impact injections.
3. **Shuffled-Epoch Nulls (`N = 1,500` trials):** Randomize UTC time-of-day and day-of-year; verify unbiased null distribution.
4. **Shifted-Longitude Nulls (`N = 1,500` trials):** Shift 7th-arc longitude uniformly over `[-180°, +180°)`; verify null rejection of terminator coincidence.

**Total pre-unblinding trials:** `4,500` synthetic/null trials + `4` historical controls.

---

## 5. Decision Criteria (Pre-Registered)

- **Strong Support for Sunrise Ditching Window at latitude $\phi$:** $\alpha_{\text{td}}(\phi) \ge -0.833^\circ$ (full sunrise at sea level) AND $\ln \text{BF}_{10}(\phi) > +2.0$.
- **Marginal / Twilight-Only Window:** $-6.0^\circ \le \alpha_{\text{td}}(\phi) < -0.833^\circ$ (civil twilight only; sea-surface swell poorly resolved under marine cloud cover).
- **Refuted / Dark-Sea Regime:** $\alpha_{\text{td}}(\phi) < -6.0^\circ$ (nautical twilight or darker at touchdown) OR $\ln \text{BF}_{10}(\phi) < -2.0$.
