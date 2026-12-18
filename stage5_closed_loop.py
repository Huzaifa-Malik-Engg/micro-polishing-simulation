"""
Stage 5: Closed-loop wear compensation from a simulated force signal.

The normal force is measured during polishing. Under a fixed machine
position, Hertz theory gives F proportional to d^1.5, so the current
offset can be estimated as d = d0 * (F / F_ref)^(2/3). The feed is then
set from the estimated offset with the model-based law of Stage 4.
Open-loop compensation uses an assumed wear rate instead.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import params as P
from stage1_contact import effective_modulus, hertz_contact, modulus_from_force
from stage2_footprint import calibrate_k
from stage3_path import footprint, H
from stage4_wear import removal_ratio_table, x_profile, variation_over_window

# Sensor and filter settings (ASSUMED)
FORCE_NOISE_REL = 0.02    # standard deviation of force noise per sample, as a fraction of the nominal force (ASSUMED)
FILTER_TAU = 60.0         # time constant of the low-pass filter [s]
REF_SAMPLES = 200         # samples averaged for the reference force before polishing
SEED = 1


class ForceFeedbackController:
    """Estimates the offset from a noisy force signal and sets the feed."""

    def __init__(self, F_ref, f0, d_grid, ratio):
        self.F_ref = F_ref          # measured force at the known initial offset
        self.F_filt = F_ref         # low-pass filtered force
        self.f0, self.d_grid, self.ratio = f0, d_grid, ratio

    def update(self, F_meas, dt):
        """Filter the new force sample and return (estimated offset, feed)."""
        alpha = dt / (FILTER_TAU + dt)                 # first-order low-pass filter
        self.F_filt += alpha * (F_meas - self.F_filt)
        ratio_F = max(self.F_filt / self.F_ref, 0.0)   # guard against negative noise spikes
        d_est = P.OFFSET_0 * ratio_F ** (2.0 / 3.0)
        feed = self.f0 * np.interp(d_est, self.d_grid, self.ratio)
        return d_est, feed


def simulate(mode, true_wear_rate, E_star, k, d_grid, ratio, rng, m_extra=0.0, h=H):
    """Raster wear test (same geometry as Stage 4) with one feed mode:
    'none'      constant feed
    'linear'    paper's linear feed moderation from the ASSUMED wear rate
    'open'      model-based feed from the ASSUMED wear rate (Stage 4)
    'closed'    model-based feed from the force-estimated offset
    The tool wears at true_wear_rate, which may differ from the assumed rate.
    m_extra changes how sensitive the TRUE removal is to the offset:
    true rate = model rate * (d / d0)^m_extra. m_extra > 0 means more
    sensitive, m_extra < 0 less sensitive. The force is unchanged,
    and the controllers still use the model."""
    f0, s = P.FEED_WEAR_TEST, P.STEP_OVER
    n_lines = int(round(P.WEAR_TEST_X_EXTENT / s))
    line_length = f0 * P.WEAR_TEST_TIME / n_lines
    x_lines = P.WEAR_TEST_X_EXTENT / 2 - np.arange(n_lines) * s
    y_pts = np.arange(0.0, line_length + 1e-12, h)

    _, n = footprint(P.OFFSET_0, E_star, k, h)
    pad = (n + 2) * h
    x_ax = np.arange(x_lines.min() - pad, x_lines.max() + pad + 1e-12, h)
    y_ax = np.arange(-pad, line_length + pad + 1e-12, h)
    depth = np.zeros((y_ax.size, x_ax.size))

    def true_offset(t):
        return P.OFFSET_0 - true_wear_rate * t

    def true_force(d):
        return hertz_contact(P.R_TOOL, d, E_star)[1]

    noise_sd = FORCE_NOISE_REL * true_force(P.OFFSET_0)     # absolute noise level [N]

    # Reference force: tool held at the known initial offset before polishing
    F_ref = np.mean(true_force(P.OFFSET_0) + noise_sd * rng.standard_normal(REF_SAMPLES))
    ctrl = ForceFeedbackController(F_ref, f0, d_grid, ratio)

    t, f = 0.0, f0
    log = []                                  # time, true offset, estimated offset, feed
    for i, xl in enumerate(x_lines):
        d_line = true_offset(t)
        rate, n = footprint(d_line, E_star, k, h)
        rate = rate * (d_line / P.OFFSET_0) ** m_extra     # true removal (mismatch)
        ix = int(round((xl - x_ax[0]) / h))
        ys = y_pts if i % 2 == 0 else y_pts[::-1]
        for yp in ys:
            iy = int(round((yp - y_ax[0]) / h))
            d_true = true_offset(t)
            if mode == "none":
                f, d_est = f0, np.nan
            elif mode == "linear":
                d_est = P.OFFSET_0 - P.WEAR_RATE * t        # assumed wear rate
                f = f0 * d_est / P.OFFSET_0
            elif mode == "open":
                d_est = P.OFFSET_0 - P.WEAR_RATE * t        # assumed wear rate
                f = f0 * np.interp(d_est, d_grid, ratio)
            elif mode == "closed":
                F_meas = true_force(d_true) + noise_sd * rng.standard_normal()
                d_est, f = ctrl.update(F_meas, h / f)
            dt = h / f
            depth[iy - n:iy + n + 1, ix - n:ix + n + 1] += rate * dt
            t += dt
            log.append((t, d_true, d_est, f))
    return x_ax, x_profile(x_ax, y_ax, depth, line_length), np.array(log)

def main():
    os.makedirs("figures", exist_ok=True)
    R, d0, nu = P.R_TOOL, P.OFFSET_0, P.NU_TOOL
    E_star = effective_modulus(modulus_from_force(R, P.OFFSET_RELAX, P.F_RELAXED, nu), nu)
    d_grid, ratio = removal_ratio_table(E_star, d_min=5e-6)
    pv0 = footprint(d0, E_star, 1.0)[0].sum() * H * H
    k = calibrate_k(P.DEPTH_WEAR_INITIAL * P.FEED_WEAR_TEST, P.STEP_OVER, pv0)

    wear_cases = {"true wear = assumed (83 nm/min)": P.WEAR_RATE,
                  "true wear 30% lower (58 nm/min)": 0.7 * P.WEAR_RATE}
    modes = {"none": "No compensation", "open": "Open loop (assumed wear rate)",
             "closed": "Closed loop (force feedback)"}
    x_start = P.WEAR_TEST_X_EXTENT / 2 - 0.2e-3

    # Limit of feed-only compensation: the tool wears out before the path ends
    n_eff = np.log(np.interp(20e-6, d_grid, ratio)) / np.log(20e-6 / d0)
    path = P.FEED_WEAR_TEST * P.WEAR_TEST_TIME
    w_max = P.FEED_WEAR_TEST * d0 / ((n_eff + 1.0) * path)
    print(f"Feed-only compensation cannot finish the {path*1e3:.0f} mm path "
          f"if the wear rate exceeds about {w_max*60e9:.0f} nm/min\n")

    rng = np.random.default_rng(SEED)
    results = {}
    print("Case                                 Mode    time [min]  variation over 3 mm [nm]")
    for case, w_true in wear_cases.items():
        for mode in modes:
            x_ax, prof, log = simulate(mode, w_true, E_star, k, d_grid, ratio, rng)
            results[(case, mode)] = (x_ax, prof, log)
            dv = variation_over_window(x_ax, prof, x_start)
            print(f"{case:36s} {mode:6s} {log[-1,0]/60:10.0f}  {dv*1e9:12.1f}")

    # Figure 1: cross sections for both wear cases
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, case in zip(axs, wear_cases):
        for mode, label in modes.items():
            x_ax, prof, _ = results[(case, mode)]
            ax.plot(x_ax * 1e3, -prof * 1e9, label=label)
        ax.axvspan((x_start - 3e-3) * 1e3, x_start * 1e3, color="grey", alpha=0.1)
        ax.invert_xaxis()
        ax.set_title(case)
        ax.set_xlabel("X [mm] (polishing starts at +X)")
    axs[0].set_ylabel("Z [nm]")
    axs[0].legend(fontsize=8, loc="upper center")
    fig.tight_layout()
    fig.savefig("figures/stage5_cross_sections.png", dpi=150)

    # Figure 2: offset estimate from the force signal (lower-wear case)
    case = list(wear_cases)[1]
    _, _, log_c = results[(case, "closed")]
    _, _, log_o = results[(case, "open")]
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(log_c[:, 0] / 60, log_c[:, 1] * 1e6, "k-", label="True offset")
    ax.plot(log_c[:, 0] / 60, log_c[:, 2] * 1e6, "--", label="Estimated from force (closed loop)")
    ax.plot(log_o[:, 0] / 60, log_o[:, 2] * 1e6, ":", label="Assumed (open loop)")
    ax.set_xlabel("Polishing time [min]")
    ax.set_ylabel("Tool offset [um]")
    ax.set_title(case)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage5_offset_estimate.png", dpi=150)

    mismatch_test(E_star, k, d_grid, ratio, x_start)
    plt.show()

def mismatch_test(E_star, k, d_grid, ratio, x_start,
                  paper_none=50e-9, paper_linear=15e-9):
    """Test the closed loop when the TRUE removal law differs from the model.

    The true removal is written as: model rate * (d / d0)^m_extra.
    The paper gives two drifts over 3 mm: about 50 nm without compensation
    and about 15 nm with linear feed moderation. Their RATIO does not depend
    on k or on the absolute depth, so it is used to fit m_extra. The absolute
    50 nm then sets the depth level, which is compared with Fig. 5a."""
    rng = np.random.default_rng(SEED)

    def drifts(m, k_used):
        out = {}
        for mode in ("none", "linear"):
            x_ax, prof, _ = simulate(mode, P.WEAR_RATE, E_star, k_used, d_grid, ratio, rng, m)
            out[mode] = variation_over_window(x_ax, prof, x_start)
        return out

    target = paper_none / paper_linear
    d0_ = drifts(0.0, k)
    print(f"\nMismatch test")
    print(f"Paper ratio (none / linear): {target:.2f}")
    print(f"Model ratio with Hertz (m = 0): {d0_['none']/d0_['linear']:.2f}")

    lo, hi = -1.0, 1.0                     # ratio falls as m rises; bisection on m
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        r = drifts(mid, k)
        lo, hi = (mid, hi) if r["none"] / r["linear"] > target else (lo, mid)
    m_fit = 0.5 * (lo + hi)
    r = drifts(m_fit, k)
    scale = paper_none / r["none"]         # depth scales linearly with k
    k_fit = k * scale
    print(f"Fitted extra exponent m = {m_fit:+.2f}: true removal scales as d^{1.46 + m_fit:.2f} "
          "(controllers assume d^1.46)")
    print(f"Initial depth needed for a 50 nm drift: {P.DEPTH_WEAR_INITIAL*scale*1e9:.0f} nm "
          f"(read from Fig. 5a: about {P.DEPTH_WEAR_INITIAL*1e9:.0f} nm)")

    modes = {"none": ("No compensation", "about 50 nm (fitted)"),
             "linear": ("Linear feed moderation (paper)", "about 15 nm (fitted)"),
             "open": ("Open loop, model-based", "not tested"),
             "closed": ("Closed loop, force feedback", "not tested")}
    print("Mode                              time [min]  variation over 3 mm [nm]  paper")
    fig, ax = plt.subplots(figsize=(7, 4))
    for mode, (label, paper) in modes.items():
        x_ax, prof, log = simulate(mode, P.WEAR_RATE, E_star, k_fit, d_grid, ratio, rng, m_fit)
        dv = variation_over_window(x_ax, prof, x_start)
        print(f"{label:33s} {log[-1,0]/60:10.0f}  {dv*1e9:12.1f}              {paper}")
        ax.plot(x_ax * 1e3, -prof * 1e9, label=label)
    ax.axvspan((x_start - 3e-3) * 1e3, x_start * 1e3, color="grey", alpha=0.1)
    ax.invert_xaxis()
    ax.set_xlabel("X [mm] (polishing starts at +X)")
    ax.set_ylabel("Z [nm]")
    ax.set_title(f"Mismatch test: true removal ~ d^{1.46 + m_fit:.2f}, controllers assume d^1.46")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage5_mismatch.png", dpi=150)

if __name__ == "__main__":
    main()