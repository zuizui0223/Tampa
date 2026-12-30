# 374 | Distributed bending and local relative motion

## Mechanics and benchmark

The C++ solver uses a planar inextensible Euler–Bernoulli elastica with a clamped base and free end. Curvature is expanded in shifted orthonormal Legendre polynomials. Integrating gives the angle θ from vertical. The centerline tangent is (sin θ, cos θ). Midpoint quadrature along the moving centerline gives the position Jacobian J, velocity Jq̇ and acceleration Jq̈ plus centripetal terms. The projected mass combines material inertia and normal added mass. Normal drag depends on instantaneous relative velocity. Other terms include fluid acceleration on the displaced volume, buoyancy minus weight, elastic restoring moments and curvature-rate damping. The reference damping coefficient is 2ζ EI / ω₁, with ζ = 0.02 and ω₁ based on the linear submerged, neutrally buoyant cantilever. This is assumed, not measured. The linearly implicit midpoint step predicts geometry, treats stiffness and damping implicitly and linearizes quadratic drag in the midpoint velocity. The output for total force integrates horizontal hydrodynamic load, not base reaction.

Use uniform sinusoidal horizontal flow, CD=2, added mass coefficient 1 and 12 cycles. Compare five curvature modes, 40 quadrature intervals and 300 steps per cycle against seven modes, 56 intervals and 600 steps. Reject runs with any last-cycle sampled angle reaching 90 degrees or final-cycle drift in the generalized coordinates and angular rates scaled by forcing frequency ≥0.01. The latter screen depends on the chosen basis. Failure does not prove physical instability. No turbulence, wake dynamics, bed contact, interaction among blades or animal feedback. The solver is a reduced model, not a resolved fluid simulation.

The eight forcing pairs and Fig. 11 readings follow [v366](FLEX_366.md) and [Luhar & Nepf](https://doi.org/10.1016/j.jfluidstructs.2015.11.007). Compare medians only, as the digitized observations cannot be assigned reliably to individual wave settings. The experimental reference is estimated with measured velocities. The model uses an idealized fixed strip in the same sinusoid. The HDPE 10 cm comparison is complete in both resolutions. The raw eight-setting medians for Foam 10 and 15 include one angle failure each and should not be used as validated comparisons.

The second panel crosses the eight wave settings with 86 independent-source geometry and EI records from 25 plants in [Vettori & Marjoribanks](https://doi.org/10.5281/zenodo.3755315). These are scenario combinations with imposed 15 cm length and neutral buoyancy. They do not represent 688 independent observations. The wave conditions and leaf specimens were not measured jointly.

## Different quantities

* Force ratio is RMS horizontal fluid force integrated over the blade divided by that of a fixed upright blade.
* Animal drag ratio is maximum squared water velocity relative to the blade at 25%, 50% or 100% of arclength divided by squared free-stream amplitude. A passive animal with constant projected area 10 mm² and CD=1 would experience peak drag 5 U² times this ratio in mN. Peak acceleration is exported separately. Lift, acceleration loads on the animal, boundary-layer shelter, claw geometry, movement and fatigue are omitted. The assumed grip threshold 0.05 mN is illustrative.

## Results

At 10 cm HDPE the Fig. 11 median is approximately 1.268. The old hinge gave 0.88. The distributed model gives 0.83300 in both resolutions. CD=1 instead of 2 raises this to 1.072. Changing the damping parameter from .005 to .05 gives 0.835 to 0.829. Increasing the added mass coefficient to 2 gives 0.634. Numerical refinement alone does not resolve this mismatch. No calibration or conclusion of resonance.

At U=0.066 m/s and T=1.1 s for this artificial strip the base force ratio is 0.907, while local drag ratios are 0.858, 0.968 and 3.286. Even this peak corresponds to only 0.0716 mN under the illustrative animal assumptions. The artificial strip result does not transfer directly to eelgrass.

| Eelgrass scenario | Quarter | Middle | Tip |
|---|---:|---:|---:|
| Median peak drag ratio, five modes | .628 | .229 | .344 |
| Median peak drag ratio, seven modes | .627 | .229 | .343 |
| Above illustrative 0.05 mN, either resolution (same counts) | 69 | 52 | 64 |

302/688 and 300/688 runs pass the respective screens. Only the common 296 enter this table. Of these 293 minimize drag at the middle of the three positions at both resolutions. None has tip amplification above 10%. Base exclusions include 304 drift alone, 63 angle alone and 19 both. The joint sample ranges from 4/86 to 86/86 by wave. Large selection effects are possible. At 0.066 m/s and 1.1 s all 86 pass the base check and 83 minimize at midspan. For 10 cm and 20 cm imposed lengths the corresponding counts are 78/78 and 82/85 among valid runs. Doubling integration to 24 cycles gives 83/86 at 15 cm for this wave. These three sampled positions cannot locate a continuous optimum or establish animal preference.

[Actions run](https://github.com/zuizui0223/Tampa/actions/runs/52654659193) compiles analysis/374_beam.cpp and runs analysis/374_test.py. Run python analysis/374_position.py from the same directory with the executable and CSV outputs for the additional local checks. [Results](../results/beam374.json) combine Actions output and these local checks. Local sensitivity arrays give valid n, middle-minimum n and three median ratios.
