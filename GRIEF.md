# GRIEF.md — Harsh Referee Critique & Counterexample Stress Test (`mh370_sunrise_ditching`)

Per `SWARM_IT_RULES.md` (Rule 6: Grief your own result), this document attacks our own findings from the perspective of the harshest possible referee. Every failure mode, counterexample, and sensitivity bound is quantified explicitly.

---

## 1. Fatal Critique of the "Sunrise Latitude Constraint" Framing

**Referee Attack:**  
The popular "Sunrise Ditching" hypothesis claims that solar geometry narrows MH370's likely ditching zone along the 7th arc to a specific latitude band where twilight/sunrise cleared the horizon. **Does our result actually support that?**

**Verdict — NO. The Sunrise Latitude Constraint Is Refuted as a Discriminator:**
- At `2014-03-08 00:19:29 UTC`, exact dual-ephemeris astronomy (`A1` Meeus vs `A2` 3D ECEF agreeing to `0.00032°`) places sea-level full sunrise (`α_geom = -0.833°`) at **`40.663° S` (`~82.4° E`)** — *south* of the entire `20°S–40°S` search corridor.
- Even at `40.0° S (84.11° E)`, the Sun was already `+0.35°` geometrically above the horizon (`+0.78°` apparent sea-level elevation), and at `34.234° S (93.79° E)` it was `+7.71°` (`+7.82°` apparent).
- Consequently, **solar illumination provides essentially zero latitude discrimination across `20°S–38°S`**: `ln(BF_light_only)` varies by less than `0.004` (`+0.649` at `20°S` vs `+0.645` at `38°S`) after a nominal RAT glide.
- **Disclosure:** Anyone citing "sunrise" to argue for `25°S` over `35°S` (or vice versa) is committing a geometric error. Daylight was already available everywhere north of `40.66°S`.

---

## 2. Counterexample 1: Marine Cloud-Deck Extinction & Eastward Sun-Glare Paradox

**Referee Attack:**  
Model B optimizes heading to maximize touchdown solar elevation (`hdg ≈ 086°–092°`, nearly due east). In reality, gliding directly into a `+6°` to `+13°` rising sun over a choppy Southern Indian Ocean creates **severe forward specular glare** on the water surface, degrading depth perception during flare. Meanwhile, the Southern Ocean (`35°S–40°S`) frequently has dense marine stratocumulus overcast, which attenuates illuminance by 1–2 orders of magnitude (`2°–4°` equivalent elevation penalty).

**Quantitative Impact:**
- Under thick overcast (`4°` penalty), effective visual swell judgment (`α_geom >= +6.0°`) at `00:19:29 UTC` is restricted to north of **`35.85° S`** (and north of **`38.95° S`** by `00:40:00 UTC`).
- Flying **southbound (`185°`)** instead of eastward avoids forward sun glare while still achieving full daylight (`α_td > +4°` everywhere north of `40°S` after a 19-minute RAT glide). Thus, eastward sunrise-seeking is *unnecessary* and potentially counterproductive for flare visibility.

---

## 3. Counterexample 2: Dark-Cockpit / Instrument-Only Ditching

**Referee Attack:**  
Model C assumes controlled ditching strongly prefers visual illumination (`eps_instrument = 0.04`). What if a determined pilot planned an instrument-only ditching using the standby PFD and radio altimeter regardless of darkness?

**Quantitative Impact:**
- Increasing `eps_instrument` from `0.04` to `0.25` reduces the daylight lighting Bayes factor `ln(BF_light_only)` from `+0.65` to `+0.47` (making daylight even *less* informative).
- Regardless, since the entire `20°S–40°S` corridor was already in daylight, instrument-only ditching is moot for `20°S–40°S`; it only matters south of `41°S` (beyond the primary search zone).

---

## 4. Counterexample 3: Final BFO Rapid-Descent Conflict (`00:19:29` → `00:19:37 UTC`)

**Referee Attack:**  
The 00:19:29 UTC (`+182 Hz`) and 00:19:37 UTC (`-2 Hz`) BFO measurements imply rapid downward acceleration (`~5,000–15,000 fpm`) if interpreted as Doppler shift (ATSB/DSTG 2016). A stabilized RAT unpowered glide (`L/D ≈ 16.5`, `230 kt IAS`) has a vertical sink rate of only `~1,840 fpm` (`10,668 m / 19.05 min`). How can Model B's 19-minute glide coexist with a `-184 Hz` BFO drop?

**Quantitative Impact:**
- Including the BFO rapid-descent likelihood (`ln_bf_bfo = -1.609`) drives the full Bayesian score to **`ln(BF_10) = -2.50`** (`P(H1) = 7.6%`) across the entire `20°S–40°S` arc, strongly refuting controlled sunrise ditching.
- **Only escape hatch for $H_1$:** Attributing the 00:19:29/00:19:37 BFOs to SDU oven-controlled crystal oscillator (OCXO) warm-up drift following power loss. Even when `ln_bf_bfo` is set to `0.0`, `ln(BF_light_debris)` remains negative (`-0.89`, `P(H1) = 29%`) due to the retracted outboard flap.

---

## 5. Counterexample 4: Retracted Outboard Flap Under RAT-Only Hydraulic Failure

**Referee Attack:**  
Model C penalizes $H_1$ by `ln_bf_debris = -1.535` because the Tanzania outboard right flap was found retracted (ATSB 2016). However, on a B777-200ER after dual engine flameout without APU electrical power, primary hydraulic flap actuation is lost and alternate electric flap extension may be unavailable or uncommanded. Could a controlled RAT-only ditching *inevitably* occur flaps-up?

**Quantitative Impact:**
- We explicitly evaluated this counterexample in `results/summary.json` (`best_case_clear_rat_no_bfo`: clear sky + `ln_bf_debris = 0.0` + `ln_bf_bfo = 0.0`).
- Even under this maximally favorable counterexample, `ln(BF_10) = +0.62` (`P(H1) = 65%`) — **below** our pre-registered strong-support threshold (`ln(BF_10) > +2.0`), and still completely flat across `20°S–40°S`.

---

## 6. Counterexample 5: Pre-Flameout Descent Altitude (`< FL350` at `00:19:29 UTC`)

**Referee Attack:**  
Model B starts at FL350 (`10,668 m`). If MH370 had already descended to FL200 (`6,096 m`) or FL100 (`3,048 m`) by `00:19:29 UTC`, glide duration drops to `~10.9 min` or `~5.4 min`.

**Quantitative Impact:**
- Even with **zero glide time** (immediate touchdown at `00:19:29 UTC`), sea-level sunrise is still at `40.663° S` and every point north of `40.663° S` is already in full sea-level daylight. Thus, initial altitude uncertainty does not alter our primary conclusion.

---

## 7. Summary of What Survives Referee Attack

1. **Bulletproof Astronomical Fact:** At `2014-03-08 00:19:29 UTC`, sea-level full sunrise on the 7th arc was at **`40.663° S`**. The entire `20°S–40°S` 7th arc was already in full daylight (`+0.35°` at `40°S`, `+7.71°` at `34.23°S`, `+17.36°` at `20°S`), verified by two independent ephemeris engines agreeing to `0.00032°`.
2. **Bulletproof Kinematic Fact:** A B777-200ER RAT glide from FL350 lasts `19.05 min` (`103.8 NM` ground range eastward at `35°S` in March-8 westerlies), lifting touchdown solar elevation to `+5.78°` at `40°S` and `+13.36°` at `34.23°S` (matching US Airways 1549's `+12.04°`).
3. **Bulletproof Statistical Conclusion:** Because daylight was ubiquitous across `20°S–40°S`, the Sunrise Ditching hypothesis **cannot** serve as a latitude-narrowing constraint, and when coupled with the retracted-flap debris (`ln_bf = -0.89`) and final BFO (`ln_bf = -2.50`), the physical evidence favors uncontrolled steep impact ($H_0$) over controlled sunrise ditching ($H_1$).
