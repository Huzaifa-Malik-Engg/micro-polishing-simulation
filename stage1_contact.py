"""
Stage 1: Contact model of a spherical polymer tool on a flat workpiece.

Compares the geometric contact radius with the Hertz solution,
computes force and pressure for assumed TPU moduli, and back-calculates
the modulus that matches the force measured in the paper.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import params as P


def effective_modulus(E, nu):
    """Effective modulus for an elastic sphere on a rigid flat."""
    return E / (1.0 - nu**2)


def geometric_contact_radius(R, d):
    """Radius of the circle where an undeformed sphere cuts a plane at depth d."""
    return np.sqrt(2.0 * R * d - d**2)


def hertz_contact(R, d, E_star):
    """Hertz sphere-on-flat under displacement control.
    Returns contact radius a, normal force F and peak pressure p0."""
    a = np.sqrt(R * d)
    F = (4.0 / 3.0) * E_star * np.sqrt(R) * d**1.5
    p0 = (2.0 * E_star / np.pi) * np.sqrt(d / R)
    return a, F, p0


def hertz_pressure(r, a, p0):
    """Hertz pressure distribution p(r). Zero outside the contact."""
    p = np.zeros_like(r)
    inside = r < a
    p[inside] = p0 * np.sqrt(1.0 - (r[inside] / a) ** 2)
    return p


def modulus_from_force(R, d, F, nu):
    """Invert the Hertz force equation to find the Young's modulus."""
    E_star = 3.0 * F / (4.0 * np.sqrt(R) * d**1.5)
    return E_star * (1.0 - nu**2)


def main():
    os.makedirs("figures", exist_ok=True)
    R, d, nu = P.R_TOOL, P.OFFSET_0, P.NU_TOOL

    # Geometry check against the paper's nominal 150 um
    a_geo = geometric_contact_radius(R, d)
    a_h = np.sqrt(R * d)
    print(f"Geometric contact radius: {a_geo*1e6:.1f} um (paper: about 150 um)")
    print(f"Hertz contact radius:     {a_h*1e6:.1f} um (independent of E)")
    print(f"a/R ratio: {a_h/R:.3f} (Hertz assumes a << R)")
    print(f"a/R at relaxation-test offset {P.OFFSET_RELAX*1e6:.0f} um: "
          f"{np.sqrt(R*P.OFFSET_RELAX)/R:.3f}")

    # Apparent moduli fitted at the offset of the relaxation test (100 um)
    E_initial = modulus_from_force(R, P.OFFSET_RELAX, P.F_INITIAL, nu)
    E_relaxed = modulus_from_force(R, P.OFFSET_RELAX, P.F_RELAXED, nu)

    # The three cases shown in Figure 1: (label, E, colour, line style)
    cases = [
        (f"Fitted to initial load {P.F_INITIAL} N", E_initial, "tab:red", "-"),
        (f"Fitted to relaxed load {P.F_RELAXED} N (main case)", E_relaxed, "k", "-"),
        (P.E_DATASHEET_LABEL, P.E_DATASHEET, "tab:blue", "--"),
    ]

    print(f"\nModuli fitted at {P.OFFSET_RELAX*1e6:.0f} um, evaluated at {d*1e6:.0f} um:")
    print("Case                                       E [MPa]  F at 30 um [N]  p0 [MPa]")
    for label, E, _, _ in cases:
        _, F, p0 = hertz_contact(R, d, effective_modulus(E, nu))
        print(f"{label:42s} {E/1e6:7.1f}  {F:14.3f}  {p0/1e6:7.2f}")

    # Figure 1: pressure profiles for the three cases
    r = np.linspace(0.0, 1.2 * a_geo, 500)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for label, E, colour, style in cases:
        _, _, p0 = hertz_contact(R, d, effective_modulus(E, nu))
        ax.plot(r * 1e6, hertz_pressure(r, a_h, p0) / 1e6, color=colour, ls=style,
                label=f"{label}, E = {E/1e6:.0f} MPa")
    ax.axvline(a_geo * 1e6, color="grey", ls=":", label="Geometric contact radius")
    ax.set_xlabel("Radial position r [um]")
    ax.set_ylabel("Contact pressure [MPa]")
    ax.set_title("Hertz pressure distribution, offset 30 um")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/stage1_pressure.png", dpi=150)

    # Figure 2: scaling with offset (ratios, so E cancels)
    d_range = np.linspace(10e-6, 30e-6, 100)
    E_star = effective_modulus(E_relaxed, nu)
    a_d, F_d, p0_d = hertz_contact(R, d_range, E_star)
    _, F_ref, p0_ref = hertz_contact(R, d, E_star)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(d_range * 1e6, a_d / a_h, lw=4, alpha=0.5, label="Contact radius a / a0")
    ax.plot(d_range * 1e6, F_d / F_ref, label="Force F / F0")
    ax.plot(d_range * 1e6, p0_d / p0_ref, ls="--", lw=1.5, label="Peak pressure p0 / p0,0")
    ax.set_xlabel("Offset d [um]")
    ax.set_ylabel("Normalised value [-]")
    ax.set_title("Hertz scaling with offset (independent of E)")
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/stage1_scaling.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()