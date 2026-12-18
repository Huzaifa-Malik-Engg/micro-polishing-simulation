"""
Stage 3: Raster path simulation.

The tool moves along straight lines in y (feed direction), stepping over
in x between lines. At each tool position, the removal footprint from
Stage 2 is added to the depth map, multiplied by the dwell time.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import params as P
from stage1_contact import effective_modulus, hertz_contact, modulus_from_force
from stage2_footprint import pressure_map, sliding_speed, calibrate_k

H = 2e-6        # grid spacing of the depth map and footprint [m]
L = 1.0e-3      # side length of the square evaluation area [m]


def footprint(d, E_star, k, h=H, tilt_deg=P.TILT_DEG, rpm=P.RPM):
    """Removal-rate footprint [m/s] on a square grid with spacing h.
    Returns the footprint array and its half-width n in grid points."""
    a, _, _ = hertz_contact(P.R_TOOL, d, E_star)
    n = int(np.ceil(a / h))
    x = np.arange(-n, n + 1) * h
    X, Y = np.meshgrid(x, x)
    p = pressure_map(X, Y, d, E_star)
    v = sliding_speed(X, Y, d, tilt_deg, rpm=rpm)
    return k * p * v, n


def calibrated_k(E_star, rpm=P.SQUARE_RPM, h=H):
    """Preston constant from the square tests, at their offset and speed (PAPER, section 4)."""
    rate_unit, _ = footprint(P.SQUARE_OFFSET, E_star, 1.0, h, rpm=rpm)
    pv_integral = rate_unit.sum() * h * h
    dxf = (P.SQUARE_DEPTHS_MEASURED * P.SQUARE_FEEDS).mean()
    return calibrate_k(dxf, P.SQUARE_STEP_OVER, pv_integral)


def simulate_raster(feed, E_star, k, L=L, step_over=P.STEP_OVER, h=H,
                    d=P.SQUARE_OFFSET, rpm=P.SQUARE_RPM):
    """Depth map [m] after one raster pass at constant feed [m/s]."""
    rate, n = footprint(d, E_star, k, h, rpm=rpm)
    margin = (n + 1) * h
    x_lines = np.arange(-margin, L + margin + 1e-12, step_over)  # line positions in x
    y_pts = np.arange(-margin, L + margin + 1e-12, h)            # tool positions along a line

    pad = n + 2
    x_map = np.arange(-margin - pad * h, L + margin + pad * h + 1e-12, h)
    depth = np.zeros((x_map.size, x_map.size))     # rows = y, columns = x

    dt = h / feed                                  # dwell time per tool position [s]
    for xl in x_lines:
        ix = int(round((xl - x_map[0]) / h))
        for yp in y_pts:
            iy = int(round((yp - x_map[0]) / h))
            depth[iy - n:iy + n + 1, ix - n:ix + n + 1] += rate * dt
    return x_map, depth


def central_region(x_map, depth, L=L):
    """Part of the depth map inside the evaluation area 0..L in x and y."""
    sel = (x_map >= 0) & (x_map <= L)
    return depth[np.ix_(sel, sel)]


def main():
    os.makedirs("figures", exist_ok=True)
    R, d, nu = P.R_TOOL, P.OFFSET_0, P.NU_TOOL
    E_star = effective_modulus(modulus_from_force(R, P.OFFSET_RELAX, P.F_RELAXED, nu), nu)
    k = calibrated_k(E_star)
    print(f"Preston constant k: {k:.3e} 1/Pa")

    # 1. The three square-test feeds
    print("\nFeed [mm/min]  mean depth [nm]  paper [nm]  ripple p-v [nm]  depth x feed")
    maps = {}
    for f, h_paper in zip(P.SQUARE_FEEDS, P.SQUARE_DEPTHS_MEASURED):
        x_map, depth = simulate_raster(f, E_star, k)
        c = central_region(x_map, depth)
        maps[f] = depth
        print(f"{f*60e3:10.0f}  {c.mean()*1e9:14.1f}  {h_paper*1e9:10.0f}"
              f"  {(c.max()-c.min())*1e9:14.1f}  {c.mean()*1e9*f*60e3:10.0f}")

    # 2. Feed sweep: depth should follow 1/feed
    feeds = np.linspace(20, 80, 7) / 60e3
    mean_depths = np.array([central_region(*simulate_raster(f, E_star, k)).mean()
                            for f in feeds])
    dxf = (P.SQUARE_DEPTHS_MEASURED * P.SQUARE_FEEDS).mean()

    # Figure 1: depth map at 60 mm/min
    f0 = P.SQUARE_FEEDS[0]
    ext = [x_map[0] * 1e3, x_map[-1] * 1e3, x_map[0] * 1e3, x_map[-1] * 1e3]
    fig, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(maps[f0] * 1e9, extent=ext, origin="lower", cmap="viridis")
    ax.plot([0, L*1e3, L*1e3, 0, 0], [0, 0, L*1e3, L*1e3, 0], "w--", lw=1,
            label="Evaluation area")
    ax.set_xlabel("x [mm] (step-over direction)")
    ax.set_ylabel("y [mm] (feed direction)")
    ax.set_title(f"Removed depth, feed {f0*60e3:.0f} mm/min")
    ax.legend(loc="upper right", fontsize=8)
    fig.colorbar(im, ax=ax, label="Depth [nm]")
    fig.tight_layout()
    fig.savefig("figures/stage3_depth_map.png", dpi=150)

    # Figure 2: section across the raster lines (constant y, middle of the area)
    iy = np.argmin(np.abs(x_map - L / 2))
    fig, ax = plt.subplots(figsize=(7, 4))
    for f in P.SQUARE_FEEDS:
        ax.plot(x_map * 1e3, maps[f][iy, :] * 1e9, label=f"{f*60e3:.0f} mm/min")
    ax.axvspan(0, L * 1e3, color="grey", alpha=0.1, label="Evaluation area")
    ax.set_xlabel("x [mm] (step-over direction)")
    ax.set_ylabel("Depth [nm]")
    ax.set_title("Section across the raster lines")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage3_section.png", dpi=150)

    # Figure 3: mean depth against feed
    f_fine = np.linspace(15, 85, 200) / 60e3
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(f_fine * 60e3, dxf / f_fine * 1e9, "k-", label="depth = constant / feed")
    ax.plot(feeds * 60e3, mean_depths * 1e9, "o", label="Simulated mean depth")
    ax.plot(P.SQUARE_FEEDS * 60e3, P.SQUARE_DEPTHS_MEASURED * 1e9, "rs", mfc="none",
            ms=10, label="Paper square tests, measured (calibration data)")
    ax.set_xlabel("Feed [mm/min]")
    ax.set_ylabel("Mean depth [nm]")
    ax.set_title("Mean depth is inversely proportional to feed")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage3_depth_vs_feed.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()