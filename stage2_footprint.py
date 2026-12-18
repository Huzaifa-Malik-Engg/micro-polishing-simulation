"""
Stage 2: Removal footprint with Preston's law, including tool tilt.

Removal rate at each contact point: dh/dt = k * p * v
p from the Hertz model (Stage 1), v from the rigid rotation of the tilted tool.
k is calibrated so that raster depths match the paper's square tests.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import params as P
from stage1_contact import (effective_modulus, hertz_contact,
                            hertz_pressure, modulus_from_force)


def contact_grid(a, n=401):
    """Square grid of points covering the contact circle of radius a."""
    x = np.linspace(-a, a, n)
    X, Y = np.meshgrid(x, x)
    dA = (x[1] - x[0]) ** 2
    return X, Y, dA


def pressure_map(X, Y, d, E_star, R=P.R_TOOL):
    """Hertz pressure at each grid point for offset d."""
    a, _, p0 = hertz_contact(R, d, E_star)
    r = np.sqrt(X**2 + Y**2)
    return hertz_pressure(r, a, p0)


def sliding_speed(X, Y, d, tilt_deg, rpm=P.RPM, R=P.R_TOOL):
    """In-plane sliding speed of the tool surface at each contact point.
    The tool rotates about its own axis, which passes through the sphere
    centre. The axis is tilted by tilt_deg from the surface normal, in the
    x-z plane. The sphere centre sits at height R - d above the surface.
    Feed speed is ignored (below 0.5% of the spin speed)."""
    omega = rpm * 2.0 * np.pi / 60.0
    t = np.radians(tilt_deg)
    h_c = R - d
    vx = -omega * Y * np.cos(t)
    vy = omega * (X * np.cos(t) + h_c * np.sin(t))
    return np.sqrt(vx**2 + vy**2)


def calibrate_k(depth_times_feed, step_over, pv_integral):
    """Preston constant from the square tests.
    Mean raster depth = removal volume rate / (feed * step-over),
    with removal volume rate = k * integral(p * v dA)."""
    return depth_times_feed * step_over / pv_integral

def pv_integral(d, E_star, rpm, tilt_deg=P.TILT_DEG):
    """Integral of p*v over the contact for offset d and spindle speed rpm."""
    a, _, _ = hertz_contact(P.R_TOOL, d, E_star)
    X, Y, dA = contact_grid(a)
    p = pressure_map(X, Y, d, E_star)
    v = sliding_speed(X, Y, d, tilt_deg, rpm=rpm)
    return np.sum(p * v) * dA

def main():
    os.makedirs("figures", exist_ok=True)
    R, d, nu = P.R_TOOL, P.OFFSET_0, P.NU_TOOL

    # Main-case modulus from Stage 1 (relaxed load)
    E_main = modulus_from_force(R, P.OFFSET_RELAX, P.F_RELAXED, nu)
    E_star = effective_modulus(E_main, nu)
    a, _, _ = hertz_contact(R, d, E_star)

    X, Y, dA = contact_grid(a)
    p = pressure_map(X, Y, d, E_star)
    inside = p > 0

    # Sliding speed with and without tilt
    v0 = sliding_speed(X, Y, d, 0.0)
    v30 = sliding_speed(X, Y, d, P.TILT_DEG)
    print("Sliding speed in the contact [m/s]:")
    print(f"  0 deg tilt:  min {v0[inside].min():.3f}, max {v0[inside].max():.3f}")
    print(f" 30 deg tilt:  min {v30[inside].min():.3f}, max {v30[inside].max():.3f}")
    omega = P.RPM * 2 * np.pi / 60
    print(f" 30 deg centre speed (R-d)*sin(tilt)*omega: "
          f"{omega*(R-d)*np.sin(np.radians(P.TILT_DEG)):.3f}")

    # Calibrate k at the square-test conditions (PAPER, section 4)
    dxf = P.SQUARE_DEPTHS_MEASURED * P.SQUARE_FEEDS
    dxf_mean = dxf.mean()
    pv_sq = pv_integral(P.SQUARE_OFFSET, E_star, P.SQUARE_RPM)
    k = calibrate_k(dxf_mean, P.SQUARE_STEP_OVER, pv_sq)
    print(f"\nSquare tests: offset {P.SQUARE_OFFSET*1e6:.0f} um, {P.SQUARE_RPM:.0f} rpm")
    print(f"Measured depth x feed [nm mm/min]: {dxf / (1e-9 * 1e-3 / 60)}")
    print(f"Calibrated Preston constant k: {k:.3e} 1/Pa")
    V_sq = k * pv_sq
    for f, h_m, h_t in zip(P.SQUARE_FEEDS, P.SQUARE_DEPTHS_MEASURED, P.SQUARE_DEPTHS):
        h_pred = V_sq / (f * P.SQUARE_STEP_OVER)
        print(f"  feed {f*60e3:4.0f} mm/min: predicted {h_pred*1e9:5.1f} nm, "
              f"measured {h_m*1e9:4.0f} nm (target {h_t*1e9:.0f})")

    # Show that k*p does not depend on the modulus
    for label, F in [("relaxed", P.F_RELAXED), ("initial", P.F_INITIAL)]:
        Es = effective_modulus(modulus_from_force(R, P.OFFSET_RELAX, F, nu), nu)
        k_E = calibrate_k(dxf_mean, P.SQUARE_STEP_OVER,
                          pv_integral(P.SQUARE_OFFSET, Es, P.SQUARE_RPM))
        p_E = pressure_map(X, Y, d, Es)
        print(f"  {label}: k = {k_E:.3e} 1/Pa, k*p0 = {k_E*p_E.max():.4e} (dimensionless)")

    # Removal rate maps
    rate0 = k * p * v0
    rate30 = k * p * v30
    print(f"\nPeak removal rate: {rate30.max()*1e9:.1f} nm/s (30 deg), "
          f"{rate0.max()*1e9:.1f} nm/s (0 deg, same k)")

    # Figure 1: speed and removal-rate maps, 0 vs 30 deg
    ext = [-a * 1e6, a * 1e6, -a * 1e6, a * 1e6]
    mask = lambda Z: np.where(inside, Z, np.nan)
    fig, axs = plt.subplots(2, 2, figsize=(9, 7.5))
    panels = [(v0, "Sliding speed, 0 deg [m/s]", 1.0),
              (v30, "Sliding speed, 30 deg [m/s]", 1.0),
              (rate0, "Removal rate, 0 deg [nm/s]", 1e9),
              (rate30, "Removal rate, 30 deg [nm/s]", 1e9)]
    vmax_rate = rate30.max() * 1e9
    vmax_speed = v30[inside].max()
    for ax, (Z, title, scale) in zip(axs.flat, panels):
        vmax = vmax_speed if scale == 1.0 else vmax_rate
        im = ax.imshow(mask(Z) * scale, extent=ext, origin="lower",
                       vmin=0, vmax=vmax, cmap="viridis")
        ax.set_title(title)
        ax.set_xlabel("x [um] (tilt direction)")
        ax.set_ylabel("y [um]")
        fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig("figures/stage2_maps.png", dpi=150)

    # Figure 2: removal rate along the x axis (y = 0)
    mid = X.shape[0] // 2
    x_um = X[mid, :] * 1e6
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(x_um, rate30[mid, :] * 1e9, label="30 deg tilt")
    ax.plot(x_um, rate0[mid, :] * 1e9, label="0 deg tilt (dead spot at centre)")
    ax.set_xlabel("x [um] (tilt direction)")
    ax.set_ylabel("Removal rate [nm/s]")
    ax.set_title("Removal footprint, section at y = 0")
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/stage2_section.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()