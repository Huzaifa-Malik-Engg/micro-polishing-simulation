"""
Stage 4: Tool wear and feed compensation.

Simulates the paper's wear test: a raster with lines along Y and
step-over in X, so that position along X follows polishing time.
The tool offset falls linearly with time. Three feed strategies are
compared: constant feed, linear feed moderation (paper), and
model-based feed moderation (Hertz + Preston, this model).
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import params as P
from stage1_contact import effective_modulus, modulus_from_force
from stage2_footprint import calibrate_k
from stage3_path import footprint, calibrated_k, H


def offset_at(t):
    """Effective tool offset [m] after polishing time t [s]."""
    return P.OFFSET_0 - P.WEAR_RATE * t


def removal_ratio_table(E_star, d_min=15e-6, n=61):
    """Volume removal rate V(d) / V(d0) from the footprint, on a grid of offsets."""
    d_grid = np.linspace(d_min, P.OFFSET_0, n)
    pv = np.array([footprint(d, E_star, 1.0)[0].sum() for d in d_grid])
    return d_grid, pv / pv[-1]


def feed_law(name, t, f0, d_grid, ratio):
    """Feed [m/s] at time t for the chosen compensation strategy."""
    d = offset_at(t)
    if name == "none":
        return f0
    if name == "linear":                      # paper: feed follows offset linearly
        return f0 * d / P.OFFSET_0
    if name == "model":                       # this model: feed follows V(d)
        return f0 * np.interp(d, d_grid, ratio)
    raise ValueError(name)


def simulate_wear_test(strategy, E_star, k, d_grid, ratio, h=H):
    """Depth map [m] of the raster wear test for one feed strategy.
    Returns the x and y axes, the depth map and the time history."""
    f0 = P.FEED_WEAR_TEST
    s = P.STEP_OVER
    n_lines = int(round(P.WEAR_TEST_X_EXTENT / s))
    line_length = f0 * P.WEAR_TEST_TIME / n_lines   # path length fixed by the paper's 120 min
    x_lines = P.WEAR_TEST_X_EXTENT / 2 - np.arange(n_lines) * s   # start at +X, as in Fig. 5a
    y_pts = np.arange(0.0, line_length + 1e-12, h)

    _, n = footprint(P.OFFSET_0, E_star, k, h)
    pad = (n + 2) * h
    x_ax = np.arange(x_lines.min() - pad, x_lines.max() + pad + 1e-12, h)
    y_ax = np.arange(-pad, line_length + pad + 1e-12, h)
    depth = np.zeros((y_ax.size, x_ax.size))

    t = 0.0
    history = [(x_lines[0], 0.0, P.OFFSET_0, feed_law(strategy, 0.0, f0, d_grid, ratio))]
    for i, xl in enumerate(x_lines):
        rate, n = footprint(offset_at(t), E_star, k, h)   # footprint updated once per line
        ix = int(round((xl - x_ax[0]) / h))
        ys = y_pts if i % 2 == 0 else y_pts[::-1]          # zig-zag path
        for yp in ys:
            iy = int(round((yp - y_ax[0]) / h))
            f = feed_law(strategy, t, f0, d_grid, ratio)
            dt = h / f
            depth[iy - n:iy + n + 1, ix - n:ix + n + 1] += rate * dt
            t += dt
        history.append((xl, t, offset_at(t), f))
    return x_ax, y_ax, depth, np.array(history), line_length


def x_profile(x_ax, y_ax, depth, line_length, s=P.STEP_OVER, h=H):
    """Depth along X: mean over the central half of the lines in Y,
    then a moving average over one step-over to remove the raster ripple."""
    sel = (y_ax > 0.25 * line_length) & (y_ax < 0.75 * line_length)
    prof = depth[sel, :].mean(axis=0)
    w = int(round(s / h))
    return np.convolve(prof, np.ones(w) / w, mode="same")


def variation_over_window(x_ax, prof, x_start, length=3e-3):
    """Peak-to-valley depth variation inside an X window."""
    sel = (x_ax <= x_start) & (x_ax >= x_start - length)
    return prof[sel].max() - prof[sel].min()


def main():
    os.makedirs("figures", exist_ok=True)
    R, d0, nu = P.R_TOOL, P.OFFSET_0, P.NU_TOOL
    E_star = effective_modulus(modulus_from_force(R, P.OFFSET_RELAX, P.F_RELAXED, nu), nu)

    # Removal rate against offset, and its effective exponent
    d_grid, ratio = removal_ratio_table(E_star)
    d_end = offset_at(P.WEAR_TEST_TIME)
    r_end = np.interp(d_end, d_grid, ratio)
    n_eff = np.log(r_end) / np.log(d_end / d0)
    print(f"Offset after 120 min: {d_end*1e6:.1f} um")
    print(f"Removal rate V(d)/V(d0) at that offset: {r_end:.3f} "
          f"(effective exponent {n_eff:.2f}; Hertz force alone gives 1.5)")

    # Prediction with k from the square tests (offset 100 um, printed 2000 rpm)
    pv0 = footprint(d0, E_star, 1.0)[0].sum() * H * H
    for rpm_sq, note in [(P.SQUARE_RPM, "as printed"), (P.SQUARE_RPM_ALT, "sensitivity case")]:
        k_sq = calibrated_k(E_star, rpm=rpm_sq)
        h_pred = k_sq * pv0 / (P.FEED_WEAR_TEST * P.STEP_OVER)
        print(f"Square-test k at {rpm_sq:.0f} rpm ({note}): predicted wear-test depth "
              f"{h_pred*1e9:.0f} nm, factor {h_pred/P.DEPTH_WEAR_INITIAL:.0f} above Fig. 5a")

    # Preston constant recalibrated to the initial depth of the wear test (Fig. 5a)
    k = calibrate_k(P.DEPTH_WEAR_INITIAL * P.FEED_WEAR_TEST, P.STEP_OVER, pv0)
    print(f"Preston constant for the wear test: {k:.3e} 1/Pa")

    results = {}
    for strategy in ["none", "linear", "model"]:
        x_ax, y_ax, depth, hist, Ly = simulate_wear_test(strategy, E_star, k, d_grid, ratio)
        prof = x_profile(x_ax, y_ax, depth, Ly)
        results[strategy] = (x_ax, prof, hist)
    print(f"Line length (derived): {Ly*1e3:.2f} mm")

    # Depth variation over 3 mm, starting one footprint after the first line
    x_start = P.WEAR_TEST_X_EXTENT / 2 - 0.2e-3
    paper = {"none": "about 50 nm", "linear": "about 15 nm", "model": "not tested"}
    print("\nStrategy  total time [min]  variation over 3 mm [nm]  paper")
    for name, (x_ax, prof, hist) in results.items():
        dv = variation_over_window(x_ax, prof, x_start)
        print(f"{name:8s}  {hist[-1,1]/60:15.0f}  {dv*1e9:24.1f}  {paper[name]}")

    labels = {"none": "No compensation", "linear": "Linear feed moderation (paper)",
              "model": "Model-based feed moderation"}

    # Figure 1: depth along X
    fig, ax = plt.subplots(figsize=(7, 4))
    for name, (x_ax, prof, _) in results.items():
        ax.plot(x_ax * 1e3, -prof * 1e9, label=labels[name])
    ax.axvspan((x_start - 3e-3) * 1e3, x_start * 1e3, color="grey", alpha=0.1,
               label="3 mm evaluation window")
    ax.invert_xaxis()                         # polishing starts at +X, as in Fig. 5a
    ax.set_xlabel("X [mm] (polishing starts at +X)")
    ax.set_ylabel("Z [nm]")
    ax.set_title("Simulated cross section along X")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage4_cross_section.png", dpi=150)

    # Figure 2: feed and offset against time
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    for name, (_, _, hist) in results.items():
        ax1.plot(hist[:, 1] / 60, hist[:, 3] / P.FEED_WEAR_TEST, label=labels[name])
    ax1.set_ylabel("Feed / initial feed [-]")
    ax1.set_title("Feed strategies and tool offset")
    ax1.legend(fontsize=8)
    t_plot = np.linspace(0, results["model"][2][-1, 1], 200)
    ax2.plot(t_plot / 60, offset_at(t_plot) * 1e6, "k-")
    ax2.axvline(P.WEAR_TEST_TIME / 60, color="grey", ls=":", label="120 min")
    ax2.set_xlabel("Polishing time [min]")
    ax2.set_ylabel("Tool offset [um]")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage4_feed.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()