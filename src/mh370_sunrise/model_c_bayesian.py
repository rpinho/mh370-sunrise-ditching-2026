"""Model C: Hierarchical Bayesian Compatibility of Sunrise Ditching (H1) vs Steep Impact (H0)."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


def _sigmoid(x: float | np.ndarray) -> float | np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -40.0, 40.0)))


# Cloud-deck optical extinction priors (equivalent solar elevation penalty in deg, weight)
MARINE_STRATOCUMULUS_CLOUD_PRIOR: tuple[tuple[float, float], ...] = (
    (0.0, 0.25),  # Clear sky / thin cirrus
    (2.0, 0.45),  # Broken marine stratocumulus
    (4.0, 0.30),  # Overcast Southern Ocean deck
)

CLEAR_SKY_PRIOR: tuple[tuple[float, float], ...] = ((0.0, 1.0),)

# Debris signature likelihood ratios: (P(D|H1_controlled_ditching), P(D|H0_steep_impact))
DEBRIS_LIKELIHOODS: dict[str, tuple[float, float]] = {
    "intact_ditching": (0.70, 0.005),  # US Airways 1549
    "partial_breakup_ditching": (0.25, 0.04),  # Ethiopian 961, ALM 980
    "mh370_retracted_flap": (0.14, 0.65),  # ATSB 2016: retracted outboard flap + flaperon damage
    "mh370_rat_no_flaps_neutral": (0.35, 0.35),  # Counterexample: RAT hydraulic loss prevents flaps
    "total_fragmentation": (0.02, 0.85),  # Air France 447
}


def visual_ditching_prob(
    td_geom_el_deg: float | np.ndarray,
    cloud_prior: tuple[tuple[float, float], ...] = MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    alpha_50_deg: float = -2.5,
    width_deg: float = 1.6,
    eps_instrument: float = 0.04,
) -> float | np.ndarray:
    """
    Probability that illumination supports a visual controlled ditching,
    marginalized over cloud-deck optical extinction.
    """
    el = np.asarray(td_geom_el_deg, dtype=float)
    p_total = np.zeros_like(el, dtype=float)
    for delta_cloud, weight in cloud_prior:
        alpha_eff = el - delta_cloud
        p_c = eps_instrument + (1.0 - eps_instrument) * _sigmoid((alpha_eff - alpha_50_deg) / width_deg)
        p_total = p_total + weight * p_c
    return float(p_total) if np.ndim(td_geom_el_deg) == 0 else p_total


def diurnal_normalization_z1(
    cloud_prior: tuple[tuple[float, float], ...] = MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    alpha_50_deg: float = -2.5,
    width_deg: float = 1.6,
    eps_instrument: float = 0.04,
) -> float:
    """
    Exact diurnal normalization constant Z1 = E_diurnal[p_vis(alpha)] for a mid-latitude
    equinoctial solar cycle (alpha(h) = arcsin(cos(lat)*cos(h)) over h in [0, 2*pi]).
    """
    h = np.linspace(0.0, 2.0 * np.pi, 720, endpoint=False)
    # Mid-latitude (~30 deg) equinoctial elevation distribution
    alpha = np.degrees(np.arcsin(np.cos(np.radians(30.0)) * np.cos(h)))
    return float(
        np.mean(
            visual_ditching_prob(
                alpha,
                cloud_prior=cloud_prior,
                alpha_50_deg=alpha_50_deg,
                width_deg=width_deg,
                eps_instrument=eps_instrument,
            )
        )
    )


@dataclass(frozen=True)
class BayesianScore:
    td_geom_el_deg: float
    p_visual: float
    ln_bf_light_only: float
    ln_bf_debris: float
    ln_bf_bfo: float
    ln_bf_light_debris: float
    ln_bf_full: float
    posterior_h1_light_debris: float
    posterior_h1_full: float


def score_bayesian_compatibility(
    td_geom_el_deg: float,
    debris_mode: str = "mh370_retracted_flap",
    cloud_prior: tuple[tuple[float, float], ...] = MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    include_bfo_penalty: bool = True,
    bfo_p_h1: float = 0.15,
    bfo_p_h0: float = 0.75,
    eps_instrument: float = 0.04,
    prior_h1: float = 0.50,
) -> BayesianScore:
    """
    Compute exact log-Bayes factors ln(BF_10) for Controlled Sunrise Ditching (H1)
    vs Uncontrolled Steep Impact (H0).
    """
    p_vis = float(
        visual_ditching_prob(
            td_geom_el_deg, cloud_prior=cloud_prior, eps_instrument=eps_instrument
        )
    )
    z1 = diurnal_normalization_z1(cloud_prior=cloud_prior, eps_instrument=eps_instrument)
    ln_bf_light = float(np.log(max(p_vis, 1e-12) / max(z1, 1e-12)))

    p_d_h1, p_d_h0 = DEBRIS_LIKELIHOODS[debris_mode]
    ln_bf_debris = float(np.log(p_d_h1 / p_d_h0))

    ln_bf_bfo = float(np.log(bfo_p_h1 / bfo_p_h0)) if include_bfo_penalty else 0.0

    ln_bf_ld = ln_bf_light + ln_bf_debris
    ln_bf_full = ln_bf_ld + ln_bf_bfo

    ln_prior_odds = float(np.log(prior_h1 / (1.0 - prior_h1)))
    post_ld = float(_sigmoid(ln_prior_odds + ln_bf_ld))
    post_full = float(_sigmoid(ln_prior_odds + ln_bf_full))

    return BayesianScore(
        td_geom_el_deg=float(td_geom_el_deg),
        p_visual=p_vis,
        ln_bf_light_only=ln_bf_light,
        ln_bf_debris=ln_bf_debris,
        ln_bf_bfo=ln_bf_bfo,
        ln_bf_light_debris=ln_bf_ld,
        ln_bf_full=ln_bf_full,
        posterior_h1_light_debris=post_ld,
        posterior_h1_full=post_full,
    )
