# Simulation of deterministic micro polishing with tool wear compensation

**Self-study project.** A simplified simulation built on the published approach and values of:

> S. Ben Achour, G. Bissacco, A. Beaucamp, L. De Chiffre, "Deterministic polishing of micro geometries", *CIRP Annals* 69 (2020) 305–308. https://doi.org/10.1016/j.cirp.2020.04.094

This is not experimental work and not a reproduction of the authors' results. All results are model outputs. Where they are compared with the paper, the comparison is stated explicitly, together with its limits.

## Aim

To build, step by step, a physics-based model of micro polishing with a compliant spherical tool, from contact mechanics to a closed control loop:

1. Contact between a polymer tool tip and a flat workpiece
2. Material removal footprint
3. Material removal along a raster path
4. Tool wear and feed compensation
5. Closed-loop compensation from a simulated force signal

## Key results

- When the true wear rate differs from the assumed one (58 instead of 83 nm/min), open-loop compensation leaves a 12.7 nm depth variation, while force feedback keeps it at 0.3 nm.
- Feed-only compensation cannot finish the 60 mm path if the tool wears faster than about 102 nm/min.
- Feedback corrects a wrong wear rate, but not a wrong removal law, which needs calibration against measured removal.
- The model reproduces the trends of the paper's wear test, but not all magnitudes (see Limitations).

## Repository structure

```
params.py               shared parameters, each marked PAPER, ASSUMED or READ FROM FIGURE
stage1_contact.py       Hertz contact model and apparent modulus
stage2_footprint.py     Preston removal footprint with tool tilt
stage3_path.py          raster path simulation (dwell-time model)
stage4_wear.py          tool wear and feed compensation
stage5_closed_loop.py   force-feedback control and mismatch test
figures/                output figures
```

Requirements: Python 3, NumPy, Matplotlib. Each stage runs on its own, for example `python stage1_contact.py`. Stage 5 takes about 25 s; the others take a few seconds.

## Parameters

| Parameter | Value | Source |
|---|---|---|
| Tool radius R | 400 µm | Paper |
| Tool offset, wear test | 30 µm | Paper, Table 1 |
| Spindle speed, wear test | 16,000 rpm | Paper, Table 1 |
| Tilt angle | 30° | Paper, Table 1 |
| Feed, wear test | 0.5 mm/min | Paper, Table 1 |
| Raster step-over | 100 µm | Paper |
| Wear rate | 83 nm/min, linear | Paper, Fig. 4 |
| Load in relaxation test | 1.2 N falling to 0.9 N, at 100 µm offset | Paper, section 3.2 |
| Square tests | 100 µm offset, 2000 rpm, measured depths 21/25/39 nm at 60/40/30 mm/min | Paper, section 4 |
| Poisson's ratio | 0.48 | Assumed |
| Initial wear-test depth | about 80 nm | Read from Fig. 5a |
| Polished length along X | about 5 mm | Read from Fig. 5a |
| Force noise | 2% of nominal force | Assumed |
| Filter time constant | 60 s | Assumed |

---

## Stage 1: Contact model

### Model

The machine positions the tool, so the offset d is the input (displacement control). For a sphere on a rigid flat, Hertz theory gives:

```
a  = sqrt(R d)                     contact radius
F  = (4/3) E* sqrt(R) d^1.5        normal force
p0 = (2 E*/pi) sqrt(d/R)           peak pressure
p(r) = p0 sqrt(1 - r^2/a^2)        pressure distribution
E* = E / (1 - nu^2)                effective modulus, rigid workpiece
```

### Results

- The geometric contact radius, sqrt(2Rd − d²) = 152 µm, matches the paper's nominal 150 µm. The Hertz radius is smaller, 109.5 µm, because the surface around the contact sinks in. Under displacement control it does not depend on the modulus.
- The paper does not give the tool modulus. Typical soft TPU values were tried first. The modulus was then back-calculated from the paper's relaxation test, at its 100 µm offset. This gives an **apparent Hertz modulus** of 26 MPa (relaxed load, 0.9 N, main case) and 35 MPa (initial load, 1.2 N).
- These values agree with a datasheet value for a Shore 95A TPU (33.6 MPa). The fitted values are apparent moduli: they include all effects that Hertz theory leaves out.
- The relaxed value is used because the load is stable after about 60 s, a small fraction of the polishing time.
- With this modulus, the contact force at the 30 µm polishing offset is about 0.15 N.

![Pressure distribution](figures/stage1_pressure.png)

The contact quantities scale with the offset independently of the modulus: a and p0 as d^0.5, F as d^1.5. At d = 20 µm, the force falls to 54%. This scaling drives the wear effect in Stage 4.

![Scaling with offset](figures/stage1_scaling.png)

*The contact radius and peak pressure curves overlap, because both scale with the square root of the offset.*

---

## Stage 2: Removal footprint

### Model

Removal follows Preston's law:

```
dh/dt = k p v
```

The sliding speed v comes from the rigid rotation of the tool about its tilted axis. The sphere centre sits at height R − d above the surface:

```
vx = -omega y cos(theta)
vy =  omega (x cos(theta) + (R - d) sin(theta))
```

The volume removal rate is V = ∫∫ k p v dA. For a raster, the mean depth follows from volume bookkeeping:

```
mean depth = V / (f s)
```

So depth × feed is constant at a fixed step-over s. The Preston constant k is calibrated to the paper's square tests, at their own conditions (100 µm offset, 2000 rpm), using the measured depths.

### Results

- Without tilt, the contact centre lies on the rotation axis. Its speed is zero exactly where the pressure is highest, so the footprint has a dead spot and is ring-shaped. Total removal is about 3 times lower.
- At 30° tilt, the centre speed is 0.31 m/s, and the speed ranges from 0.15 to 0.47 m/s across the contact. This is consistent with the paper's stated surface speed. No point in the contact is at rest. The footprint peak shifts towards the faster side.
- The calibrated k gives 19.1, 28.6 and 38.1 nm, against measured 21, 25 and 39 nm. The scatter is the experimental variation in the paper's data.
- k scales as 1/E*, so the product k·p, and therefore the removal, does not depend on the assumed modulus.

![Footprint maps](figures/stage2_maps.png)
![Footprint section](figures/stage2_section.png)

---

## Stage 3: Raster path

### Model

Continuous tool motion is replaced by stops spaced h apart. Each stop stands for a path segment of length h, which the tool needs h/f to cover:

```
depth(x, y) = sum over stops of footprint(x - x_j, y - y_j) * h / f
```

### Results

- The simulated mean depth follows 1/feed exactly.
- Overlapping lines leave a ripple with a period equal to the step-over. At the square-test offset of 100 µm, the footprint is about four step-overs wide and the ripple is about 9% of the mean depth. At 30 µm, it would be about 25%. The ripple is a model result, not a prediction of the measured surface.

![Depth map](figures/stage3_depth_map.png)
![Raster section](figures/stage3_section.png)
![Depth against feed](figures/stage3_depth_vs_feed.png)

---

## Stage 4: Tool wear and feed compensation

### Model

The paper's wear test is simulated: a 120 min raster with lines along Y and step-over in X, so the position along X follows polishing time. The offset falls linearly:

```
d(t) = d0 - w t
```

The removal rate against offset is computed from the footprint. It scales approximately as V ∝ d^n with n = 1.46: the force scales as d^1.5, slightly offset by the faster sliding speed as the sphere centre rises.

Three feed strategies are compared:

```
none:          f = f0
linear:        f = f0 d/d0           (the paper's method, as interpreted here)
model-based:   f = f0 V(d)/V(d0)     (from this model)
```

The paper states that the feed is decreased "with the same angular coefficient" as the wear. The relative form above is the only unit-consistent reading, and it is used as an interpretation.

### Calibration discrepancy

With k from the square tests, the model predicts a wear-test depth of about 3.3 µm. Fig. 5a shows about 80 nm, a factor of **42**. At 20,000 rpm instead of the printed 2000 rpm, the factor would be about 4. The model uses the printed value; the 20,000 rpm case is shown only as a sensitivity check. For this stage, k is recalibrated to the initial wear-test depth of 80 nm. The results below are about the relative change in depth, which does not depend on k.

### Results

| Strategy | Run time | Depth variation over 3 mm | Paper |
|---|---|---|---|
| No compensation | 120 min | 21.9 nm | about 50 nm |
| Linear feed moderation | 152 min | 8.9 nm | about 15 nm |
| Model-based feed moderation | 180 min | 0.5 nm | not tested |

- The trend matches the paper. The size of the drift does not: the model predicts less than half of the measured value.
- In this model, removal falls faster than linearly with the offset, so a linear feed law leaves a residual drift. This is consistent in direction with the residual error reported in the paper. The remaining error scales approximately as (d/d0)^(n−1).
- Compensation slows the tool, so the same path takes longer. Beyond 120 min, the wear is extrapolated outside the paper's measured range.

![Wear test cross section](figures/stage4_cross_section.png)
![Feed strategies](figures/stage4_feed.png)

---

## Stage 5: Closed-loop compensation

### Model

The contact force is measured during polishing. Taking its ratio to a reference force at the known initial offset cancels the modulus:

```
F / F_ref = (d / d0)^1.5    so    d_est = d0 (F / F_ref)^(2/3)
```

The simulated force signal has Gaussian noise of 2% of the nominal force. It is smoothed with a first-order low-pass filter (time constant 60 s), which causes a lag of about 0.08 µm in the offset estimate. The feed is then set with the model-based law from the estimated offset.

### Results

| Case | Open loop (assumed wear rate) | Closed loop (force feedback) |
|---|---|---|
| True wear = assumed (83 nm/min) | 0.5 nm, 180 min | 0.4 nm, 179 min |
| True wear 30% lower (58 nm/min, test scenario) | 12.7 nm, 180 min | 0.3 nm, 150 min |

- When the wear rate is known, feedback adds nothing. When it is not, open loop slows the tool too much and over-compensates, while closed loop follows the actual wear.
- **Limit of feed-only compensation.** Slowing down uses up tool life. With f = f0 (d/d0)^n, the longest path a tool can complete before it is worn out is f0 d0 / ((n+1) w). For the paper's 60 mm path, feed-only compensation fails above a wear rate of about 102 nm/min.
- **Caveat.** The controller inverts the same Hertz law that generates the simulated force. This is the best case for the closed loop.

![Closed loop cross sections](figures/stage5_cross_sections.png)
![Offset estimate](figures/stage5_offset_estimate.png)

### Mismatch test

To test the controllers against a removal law that differs from the model, the true removal is written as V_model (d/d0)^m.

- A first attempt tuned m so that the uncompensated drift equals the paper's 50 nm. This needed removal scaling as d^4.9, which would leave 49 nm after linear compensation instead of the measured 15 nm. So a much stronger offset sensitivity cannot explain the paper's data.
- The ratio of the paper's two drift values, 50/15 = 3.33, depends only on the shape of the removal law, not on k or the depth level. Fitting this ratio gives a true law of about **d^1.31**, between the paper's linear assumption and Hertz (d^1.46).
- To produce a 50 nm drift, this law needs an initial depth of about 200 nm, against about 80 nm read from Fig. 5a. This inconsistency within the model is unresolved. It may come from how values were read from Fig. 5a, from the time-to-position mapping used here, or from the initial stabilisation the paper mentions.
- With the true law d^1.31, the model-based controllers, which assume d^1.46, over-correct and leave about 10 nm. That is better than linear compensation (15 nm), but far from the ideal case.

**Feedback corrects a wrong wear rate. It does not correct a wrong removal law. That requires calibration against measured removal.**

![Mismatch test](figures/stage5_mismatch.png)

---

## Limitations

- The tool modulus is an apparent value, fitted at a/R = 0.5 and extrapolated to the 30 µm polishing offset. Hertz theory assumes a << R.
- The tool tip is modelled as a homogeneous elastic sphere on a rigid flat. Viscoelasticity, stress relaxation and heating are not modelled.
- No slurry, hydrodynamic or centrifugal effects.
- In this model, a single Preston constant does not fit both the square tests and the wear test (factor of 42 at the printed spindle speed).
- Several values were read by eye from the paper's figures: the initial wear-test depth (80 nm) and the polished length (5 mm).
- Wear is extrapolated beyond the 120 min measured in the paper.
- The change in tip shape with wear is not modelled.
- The simulated force sensor is idealised.
- No experimental validation.

## Ideas for extension

These are proposals only. They are not implemented, because the paper gives no data to test them.

1. **Force-proportional feed.** In the model, removal scales almost exactly with force (V ∝ F^0.97). A feed law f = f0 F/F_ref would need only Preston's law, not a contact model.
2. **Offset moderation and force control.** Moving the tool towards the surface as it wears, alone or combined with feed moderation, would avoid the time penalty and the wear-rate limit of feed-only compensation. Risks include the changing shape of the worn tip and sensor drift.
3. **Tilt switching.** Wear forms a ring on the rotating sphere at the tilt angle, so +30° and −30° use the same ring. A second tilt near 70°, with the spindle speed reduced to keep the surface speed, could expose a fresh band and roughly double tool life within one run. This needs a 5-axis machine, or a manual tilt change.
4. **State observer.** A Kalman filter could combine the model's wear prediction with the force signal, and estimate the wear rate online.

## Note on development

The code was developed with the help of an AI assistant. All modelling choices were reviewed, tested and understood by the author. Parameter values were checked against the original paper.
