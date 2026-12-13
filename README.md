# MH370 Sunrise Ditching Physics & Bayesian Test (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163950.svg)](https://doi.org/10.5281/zenodo.25163950)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A pre-registered physical and hierarchical Bayesian test of the **Malaysia Airlines Flight 370 (MH370) Sunrise Ditching hypothesis** along the `20°S–40°S` 7th arc at `2014-03-08 00:19:29 UTC`. Three independent models — **Model A** (dual solar ephemeris + refraction + FL350 horizon dip), **Model B** (RK4 Boeing 777-200ER unpowered glide kinematics with March-8 wind sensitivity), and **Model C** (hierarchical Bayesian compatibility) — are calibrated on **4,500 synthetic & null control trials** and **four historical water-impact benchmarks** (`US1549`, `ET961`, `ALM980`, `AF447`).

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1) performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R1 **`VERDICT: ACCEPT`** (`10/10` pytest tests passing, independent 3rd-ephemeris NOAA cross-check, closed-form analytical RK4 glide verification, bit-for-bit fresh-clone reproducibility verified — see [`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Scientific Findings

1. **100% of the `20°S–40°S` 7th Arc Was Already in Full Sea-Level Daylight at `00:19:29 UTC`:**
   Independent Meeus/NOAA (`A1`) and 3D ECI→ECEF→WGS-84 ENU (`A2`) solar ephemerides agree to **`0.00032°`** (`1.15"`) and place sea-level full sunrise (`-0.833°`) at **`40.663° S` (`82.444° E`)** — south of the entire `20°S–40°S` corridor. At `00:19:29 UTC`, the Sun was already `+0.353°` geometric (`+0.781°` apparent) at `40.0°S`, `+6.273°` at `35.6°S`, `+7.705°` at `34.234°S`, and `+17.364°` at `20.0°S`.
2. **Solar Illumination Gives Zero Latitude Discrimination Along `20°S–40°S`:**
   Because daylight was permissive everywhere north of `40.663°S`, lighting alone produces a flat Bayes factor across the entire corridor: **`ln BF_light = +0.620` (`40°S`) to `+0.649` (`20°S–35.6°S`)**. Sunrise geometry cannot narrow the MH370 search latitude inside `20°S–40°S`.
3. **B777-200ER Unpowered Glide Reaches Bright Daylight Everywhere (`20°S–40°S`):**
   A nominal RAT-deployed glide (`L/D = 16.5`, `230 kt IAS`) from FL350 lasts **`19.05 min`** (`103.8 NM` eastward ground range at `35°S`), lifting touchdown solar elevation to **`+13.36°`** at `34.234°S`, **`+11.88°`** at `35.6°S`, and **`+5.78°`** at `40.0°S` (wind sensitivity `±0.12°` across `still air` to `+30 kt` westerlies).
4. **Joint Physical Evidence Favors Uncontrolled Steep Impact Over Controlled Ditching:**
   Combining lighting with the retracted outboard flap debris (`ln BF_light+debris = -0.89`, `P(ditching) ≈ 29%`) and the final BFO rapid descent rate yields **`ln BF = -2.50`** (`-2.496` to `-2.524`, **`P(ditching) ≈ 7.6%`**), strongly favoring uncontrolled steep impact ($H_0$). Even the maximally favorable grief counterexample (clear sky + neutral flap under RAT hydraulic failure + BFO omitted) yields only `ln BF = +0.625` (`P(ditching) ≈ 65%`), below the pre-registered `+2.0` strong-support threshold and with zero latitude localization.

---

## Summary Tables

### 1. Exact Solar Illumination Latitude Thresholds Along the 7th Arc (`2014-03-08`)

| Epoch (UTC) | Nautical Twilight (`-12°`) | Civil Twilight (`-6°`) | FL350 Cockpit Sunrise (`-3.925°`) | Sea-Level Full Sunrise (`-0.833°`) | Visual Swell (`+2.0°`) | Marine Overcast (`+6.0°`) |
|---|---|---|---|---|---|---|
| **00:19:29** | South of domain (`< -41.5°S`) | South of domain | South of domain | **`40.663° S`** | **`38.963° S`** | **`35.846° S`** |
| **00:30:00** | South of domain | South of domain | South of domain | South of domain | **`40.202° S`** | **`37.577° S`** |
| **00:37:00** | South of domain | South of domain | South of domain | South of domain | **`40.899° S`** | **`38.562° S`** |
| **00:40:00** | South of domain | South of domain | South of domain | South of domain | **`41.170° S`** | **`38.949° S`** |
| **00:45:00** | South of domain | South of domain | South of domain | South of domain | South of domain | **`39.549° S`** |

### 2. Pre-Unblinding Calibration & Historical Benchmarks (`4/4 PASSED` + `4,500` Swarm Trials)

| Benchmark / Suite | Metric | Result | Pre-Registered Gate |
|---|---|---|---|
| **US Airways 1549** (`2009-01-15 20:30:43 UTC`) | $\alpha_{\text{A1}}$, $\ln \text{BF}_{10}$, A320 glide | `+12.043°`, `+5.57`, `1.95 min` | **PASS** |
| **Ethiopian Airlines 961** (`1996-11-23 12:19:41 UTC`) | $\alpha_{\text{A1}}$, $\ln \text{BF}_{10}$ | `+39.755°`, `+2.46` | **PASS** |
| **ALM Flight 980** (`1970-05-02 19:49:00 UTC`) | $\alpha_{\text{A1}}$, $\ln \text{BF}_{10}$ | `+37.431°`, `+2.48` | **PASS** |
| **Air France 447** (`2009-06-01 02:14:28 UTC`) | $\alpha_{\text{A1}}$, $\ln \text{BF}_{10}$ | `-64.647°`, `-6.32` | **PASS** |
| **Planted Injections** (`1,500` trials) | TPR / FPR / sunrise lat RMS | `1.000` / `0.000` / `0.057°` | **PASS** (`< 0.15°`) |
| **Shuffled-Epoch Nulls** (`1,500` trials) | Mean daylight / straddle frac | `0.4956` / `0.1140` | **PASS** |
| **Shifted-Longitude Nulls** (`1,500` trials) | Mean daylight / straddle frac | `0.5101` / `0.1060` | **PASS** |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for physical derivations and [`GRIEF.md`](GRIEF.md) for five quantitative adversarial counterexamples:
- **Subjective likelihood ratios for debris & BFO:** The negative joint score (`ln BF = -2.50`) is driven by pre-registered likelihood ratios for the retracted outboard flap and final BFO rapid descent, not by solar geometry. Setting both to neutral still leaves `ln BF = +0.625` with zero latitude discrimination.
- **Marine overcast & forward glare:** Thick stratocumulus overcast (`+6°` effective threshold) shifts clear visual swell judgment to north of `35.85°S` at `00:19:29 UTC` (`38.95°S` by `00:40:00 UTC`), while gliding due east into a low rising sun induces specular glare (southbound glide still finishes in `> +4°` daylight).
- **Point-mass glide approximation:** Constant `EAS ≈ IAS` omits compressibility at FL350 (`M ≈ 0.65`, `~3%` longer glide / `+0.15°` higher touchdown Sun), which only strengthens the daylight abundance finding.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Physical derivations & assumption audit
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze (commit 50fa55ed)
├── GRIEF.md                        # Adversarial referee self-critique & 5 counterexamples
├── LAUNCH_FACTS.md                 # Verified R1 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Full tables & fresh-clone verification log
├── pyproject.toml                  # Python dependencies & pytest configuration
├── results/
│   └── summary.json                # Canonical output (sha256: 6c2bf03d...)
├── src/mh370_sunrise/
│   ├── __init__.py
│   ├── controls.py                 # 4 historical benchmarks + 4,500-trial null/injection swarm
│   ├── geometry.py                 # WGS-84 geodesy & Inmarsat-3F1 7th-arc slant range
│   ├── model_a_ephemeris.py        # Dual solar ephemeris (Meeus A1 + 3D ECEF A2) & refraction
│   ├── model_b_glide.py            # RK4 B777-200ER unpowered glide & March-8 wind profiles
│   ├── model_c_bayesian.py         # Hierarchical Bayesian compatibility model
│   └── run_pipeline.py             # End-to-end deterministic pipeline
└── tests/
    ├── test_assumptions.py         # Physical assumption checks & 2 permanent regression tests
    └── test_controls_and_models.py # Historical benchmarks, swarm, glide & Bayesian tests (10 total)
```

---

## Reproducing From Scratch

Requires Python `>= 3.11`, `numpy`, `scipy`, and `pytest` (declared in `pyproject.toml`).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run all 10 permanent unit, calibration, and regression tests
python -m pytest -v

# 2. Reproduce full pipeline (exact SHA-256 match: 6c2bf03d4e5c83b924723cea4c4e4b59a8a259ef33a966b0f459a305ee5dcdb2)
PYTHONPATH=src python -m mh370_sunrise.run_pipeline
```

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_sunrise_ditching,
  author       = {Pinho, Ricardo},
  title        = {{Physical and Bayesian Test of the MH370 Sunrise Ditching Hypothesis Along the 7th Arc}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25163950},
  url          = {https://doi.org/10.5281/zenodo.25163950}
}
```
