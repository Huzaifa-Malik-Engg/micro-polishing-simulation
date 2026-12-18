"""
Shared parameters for the polishing simulation.

Values marked PAPER are from Ben Achour, Bissacco, Beaucamp and De Chiffre,
"Deterministic polishing of micro geometries", CIRP Annals 69 (2020) 305-308.
Values marked ASSUMED are not from the paper.
All quantities are in SI units (m, s, N, Pa) unless the name says otherwise.
"""
import numpy as np

# Tool geometry and kinematics (PAPER)
R_TOOL = 400e-6            # tool tip radius [m]
OFFSET_0 = 30e-6           # initial tool offset (indentation) [m]
RPM = 16000.0              # spindle speed [rev/min]
TILT_DEG = 30.0            # tool tilt angle [deg]
STEP_OVER = 100e-6         # raster step-over [m]
FEED_WEAR_TEST = 0.5e-3 / 60.0   # feed in the wear test [m/s]

# Square tests (PAPER): target depth [m] and feed [m/s]
SQUARE_DEPTHS = np.array([20e-9, 30e-9, 40e-9])
SQUARE_FEEDS = np.array([60e-3, 40e-3, 30e-3]) / 60.0
SQUARE_STEP_OVER = 100e-6  # step-over in the square tests [m] (ASSUMED, same as the wear test)

# Square-test conditions (PAPER, section 4)
SQUARE_OFFSET = 100e-6                               # tool offset in the square tests [m]
SQUARE_RPM = 2000.0                                  # spindle speed as printed in the paper [rpm]
SQUARE_RPM_ALT = 20000.0                             # sensitivity case only (possible typo, not confirmed)
SQUARE_DEPTHS_MEASURED = np.array([21e-9, 25e-9, 39e-9])   # measured average depths [m]

# Tool wear (PAPER)
WEAR_RATE = 83e-9 / 60.0   # linear radial wear rate [m/s]

# Measured load (PAPER)
F_INITIAL = 1.2            # initial normal load [N]
F_RELAXED = 0.9            # load after stress relaxation [N]

# Tool material
NU_TOOL = 0.48             # Poisson's ratio [-] (ASSUMED)

OFFSET_RELAX = 100e-6      # offset of the relaxation test where 1.2 N and 0.9 N were measured [m] (PAPER, section 3.2)

# Datasheet reference for grade comparison (NOT from the paper)
# Polymaker PolyFlex TPU95, Shore 95A, Young's modulus 33.6 MPa
E_DATASHEET = 33.6e6
E_DATASHEET_LABEL = "Reference: datasheet TPU, Shore 95A"

# Wear test geometry and depth (read from the paper's Fig. 5a, approximate)
WEAR_TEST_TIME = 120 * 60.0       # duration of the uncompensated wear test [s] (PAPER)
WEAR_TEST_X_EXTENT = 5e-3       # polished length along X [m] (READ FROM FIG. 5a)
DEPTH_WEAR_INITIAL = 80e-9        # initial removed depth [m] (READ FROM FIG. 5a)