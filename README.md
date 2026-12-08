# 6-DOF Simulation – Orbit & Attitude Tracking (C++)

A 6-DOF spacecraft orbit and attitude simulation with a closed-loop control
system made of:

* a **Lyapunov MRP attitude-tracking controller** (body +z along the orbital
  velocity, body +y along the orbit normal),
* a **Lyapunov Cartesian orbit-tracking controller** with Keplerian feed-forward,
* a **thruster-voting + SIMPS "strategy simplex" allocator** that turns the
  torque/force commands into per-thruster burn fractions,
* a **PWPF (pulse-width pulse-frequency) modulator** that turns burn fractions
  into 1 ms on/off pulse trains,
* **coupled orbit/attitude dynamics** in the heliocentric ecliptic J2000 frame
  (Sun + patched Earth/Moon/Mars gravity with Thiele-Innes Keplerian
  ephemerides), integrated with an adaptive Dormand-Prince RK5(4) (the
  algorithm behind MATLAB's `ode45`).

The only attitude actuators are RCS thrusters (24 × 200 N in the default
configuration). The default scenario is the one from the original MATLAB
code: velocity-vector attitude tracking during a perigee pass (true anomaly
-30° to +30°) of a highly eccentric Earth orbit starting 1 July 2039.

The simulation was originally written in MATLAB; it now lives in C++17 with no
third-party dependencies. The MATLAB sources (`6DOF_RCS_Sim/`) have been removed from the tree.
Everything in them is ported or accounted for (see [Code layout](#code-layout)),
and they remain in the git history. To get them back:

```sh
git checkout 66f2e41 -- 6DOF_RCS_Sim     # restore the folder into the working tree
git show 66f2e41:6DOF_RCS_Sim/simps.m    # or view a single file
```

## Build, test, run

```sh
cmake -S . -B build              # Release by default
cmake --build build -j
./build/sim6dof_tests            # unit + closed-loop tests
./build/sim6dof                  # default scenario, logs to output/
```

Run it from the repository root (the thruster table path is relative), or set
`thruster_file=` to an absolute path.

Every parameter can be changed from a config file and/or `key=value`
arguments (later ones win):

```sh
./build/sim6dof config/default.cfg K=20000 "att_error0_321_deg=40,-25,60"
./build/sim6dof mode=translate alt_pen=1e5 "pos_error0=200,-150,100" nu_stop_deg=1000 max_time=4000
```

[`config/default.cfg`](config/default.cfg) lists every key with its default
value and units. The default scenario runs in about 0.03 s.

The build also produces two utility programs:

```sh
./build/thruster_placement config/placement_sc.cfg   # RCS thruster placement tool
./build/planet_orbits                                 # Earth/Moon/Mars orbit samples
```

### Output

`output_dir` (default `output/`) receives:

* `telemetry.csv`: one row per control period: quaternion, body rates,
  attitude error (quaternion, MRP, principal angle), raw/saturated/applied
  torque, commanded/applied force, position/velocity tracking errors,
  Earth-relative positions, osculating elements, propellant used.
* `thrusters.csv`: per-thruster on-time (ms) in each control period.
* `thrusters_ms.csv`: the full 1 ms on/off matrix (only with `log_thruster_ms=true`).

`python3 tools/plot_results.py output [--save]` reproduces the figures of
`control_performance_visualization.m` (needs numpy + matplotlib).

## Thruster tables

Every table is an 8-column CSV with a `# format:` header line. Pick one with
`thruster_file=` (and `thruster_format=` to override the header):

| Format | Columns | Position |
| --- | --- | --- |
| `ring` | label, number, azimuth_deg, height_m, dir_x, dir_y, dir_z, force_N | on a cylinder of radius `thruster_radius`; the CG is subtracted |
| `body` | id, x, y, z, dir_x, dir_y, dir_z, force_N | body frame from the vehicle origin; the CG is subtracted |
| `body_cg` | id, x, y, z, dir_x, dir_y, dir_z, force_N | already relative to the CG |

All of the MATLAB tables are converted into [`data/`](data). Each file's
header says which radius, CG and inertia it belongs to.

| File | From | Thrusters |
| --- | --- | --- |
| `sc_thrusterdatagood.csv` (default) | `sc_thrusterdatagood.mat` | 24 × 200 N, `ring`, R = 4 |
| `thrusterdatanew.csv` | `thrusterdatanew.mat` | 48 × 25 N, `ring`, R = 1 |
| `double_thruster4simplex.csv` | `double_thruster4simplex.mat` | the same 48, `body_cg` |
| `thruster_plac_data.csv` | `thruster_plac_data.mat` | 48 × 10 N, `ring`, R = 1 (labels "ring 1..3") |
| `T_table.csv` | `T_table.csv` | 32 × 1 N, `body` |

`tools/convert_mat_tables.py` regenerates them from the `.mat` files. It
needs scipy, plus `pip install mat-io` for `thruster_plac_data.mat`, which
holds a MATLAB `string` array that scipy can't read.

## Thruster placement tool

`thruster_placement` is the C++ port of `thrusterplacement.m`. A placement
file defines ring templates (azimuth + firing direction per thruster) and then
a sequence of operations:

```
radius = 4.0
com = 0, 0, 5.5
inertia_diag = 1.34e5, 7.6e4, 2.82e4
default_force = 200
thruster.lower = 45  1 0 0          # template "lower": azimuth, direction
...
ring = 0.5 lower                    # -> "ring 1"
ring_heights = 2, 4, 6              # one ring per height from the default template
move       = ring 2 17.0
duplicate  = ring 1 9.0             # -> next free "ring N"
edit_force = ring 1 3 150
custom     = custom1 90 9.0 0 0 1 100
remove     = ring 2 5
combo_size = 4
```

It writes `thruster_table.csv` in `ring` format, ready for `thruster_file=`.
It also writes `thrusters_body.csv`, and `torque_envelope.csv`: for every
torque direction (azimuth/elevation), the largest torque that any
`combo_size` thrusters firing together can produce, plus the body rate after a
10 ms and a 1 s burn. `python3 tools/plot_placement.py placement_output`
draws the layout on the cylinder and the three azimuth/elevation maps.

[`config/placement_sc.cfg`](config/placement_sc.cfg) and
[`config/placement_3ring.cfg`](config/placement_3ring.cfg) rebuild
`sc_thrusterdatagood` and `thruster_plac_data` exactly (a test checks this).

Changes from the MATLAB tool:

* `moveRing` copied only the label column of the ring and then wrote the
  height into it. The `move` option also read the height from the label
  token. Moving a ring now works.
* `dupRing` always named the copy `noRings + 1`, so a second duplicate reused
  the same name. Copies now get the next unused ring number.
* Edits only applied to rings created in the same call. They now apply to any
  table, including one loaded with `input_table =`.
* Operations run in the order written, any number of times, and `remove` is new.
* The angular-velocity maps were labelled deg/s but plotted rad/s. They are
  now in deg/s.
* Torque directions are grouped with a 1e-9 N·m snap, so floating-point noise
  can't split one direction into several. The MATLAB tool compared angles for
  exact equality. The MATLAB first-row test used `&&` where it needed `||`;
  directions are now grouped explicitly.

## Other utilities

* `planet_orbits [config] [days=N] [step_days=S]` samples the Earth, Moon and
  Mars orbits used by the dynamics (the commented-out orbit plot in
  `Control_Loop_ODE45_Orbit.m`). Plot the samples with `tools/plot_orbits.py`.
* `quat2eul(q, ZYX|ZYZ)` (`quat2eul.m`) and `cartesianToMeanElements`
  (`coord_set_convert (1).m`, the copy that returns the mean anomaly) are in
  the library.

## Code layout

| C++ | MATLAB origin |
| --- | --- |
| `include/sim6dof/linalg.hpp` | built-in vector/matrix maths |
| `attitude.{hpp,cpp}` | `quat2dcm`, `dcm2quat`, `quat2mrp.m`, `Euler3212EP.m`, quaternion kinematics |
| `orbit.{hpp,cpp}` | `ABfunc.m`, `Mfunc.m`, `invertKepler.m`, `rfunc.m`, `vfunc.m`, `coord_set_convert.m`, `keplerian2ijk`/`ijk2keplerian`, `juliandate` |
| `model.{hpp,cpp}` | `Earth/Moon/Mars{r,v}func.m`, `azim2cartbody.m`, thruster table, the `IC` struct (`SimConfig`) |
| `control.{hpp,cpp}` | `attitude_controller_rntref.m`, `orbit_controller.m` |
| `allocation.{hpp,cpp}` | `simplexrunner.m`, `simps.m`, `T_CONSTRAINT.m` |
| `pwpf.{hpp,cpp}` | `PWPF_Run.m` |
| `dynamics.{hpp,cpp}` | `orbit_attitude_numint_VEL_FIRE.m`, `timedburn.m`, `ode45` |
| `simulation.{hpp,cpp}`, `apps/main.cpp` | `Control_Loop_ODE45_Orbit.m` |
| `placement.{hpp,cpp}`, `apps/thruster_placement.cpp` | `thrusterplacement.m` |
| `apps/planet_orbits.cpp`, `tools/plot_orbits.py` | orbit plot in `Control_Loop_ODE45_Orbit.m` |
| `tools/plot_results.py`, `tools/plot_placement.py` | `control_performance_visualization.m`, `thrusterplacement.m` figures |
| `data/*.csv`, `tools/convert_mat_tables.py` | `*.mat`, `T_table.csv` |

Every MATLAB file is accounted for. The following were not ported, on purpose:

* `attitude_controller.m`: an earlier version of
  `attitude_controller_rntref.m` that the main loop had commented out. It used
  a different reference-frame layout and mixed inertial and reference-frame
  components.
* `attitude_dynamics_modelode5.m`: an attitude-only model that calls an `ode5`
  which is not in the repository. Its equations are the attitude half of
  `dynamics.cpp`.
* `orbit_attitude_numint.m`: identical to `orbit_attitude_numint_VEL_FIRE.m`
  with the burn disabled, so use `burn_force_body = 0,0,0` (the default).
* `Moonfunc.m` (an accidental copy of the Earth ephemeris named `Moonrfunc`)
  and `Control_Loop_ODE45.asv` (an editor autosave).

The state vector is the MATLAB one:
`z = [q0..q3, w1..w3, r(3), v(3), r_des(3), v_des(3)]`, with heliocentric
positions/velocities of the spacecraft and of the desired ("reference
deputy") trajectory.

### Conventions

* Quaternions are scalar-first, and `quat2dcm(q_BN) = [BN]` maps inertial
  components into body components (MATLAB Aerospace Toolbox / Schaub &
  Junkins). The attitude state is `q_BN`, propagated with
  `qdot = ½ Ω(ω) q`.
* The reference frame is `[NR] = [θ̂, ĥ, v̂]` (columns), with the velocity
  taken relative to the Earth.
* Time is kept as seconds past the epoch (`epoch_jd + t/86400`), which keeps
  the ephemerides precise to well below a millimetre.

## Differences from the MATLAB version

The port keeps the same architecture, equations and orbit/attitude maths, but
it fixes the following problems. Each one either broke the closed loop or made
a number wrong.

**Bugs fixed**

1. **Inconsistent quaternion convention.** The initial condition and both
   controllers treated `quat2dcm(q)` as `[NB]`, while the dynamics (kinematic
   equation, burn and gravity-gradient rotation) treated it as `[BN]`. Now
   `[BN]` is used everywhere, so the attitude error and tracking-rate error
   are computed in the correct frames.
2. **Thruster forces were never rotated to inertial.** The body-frame thruster
   force was added directly to the inertial acceleration. It is now rotated
   with `[NB]`.
3. **CG subtracted twice in the allocator.** The thruster positions given to
   `simplexrunner` were already relative to the CG, and `simplexrunner`
   subtracted the CG again, so its torque model was wrong by 5.5 m of lever
   arm. Positions are now relative to the CG exactly once.
4. **Reference angular acceleration.** The derivative of the
   velocity-direction rate factor had the wrong sign, and `ν̈ = -2(ṙ/r)ν̇` used
   `|v|` in place of the radial velocity `ṙ`. Both are now correct; a test
   checks them against finite differences of the reference frame.
5. **Initial reference rate** used the true anomaly of the input state rather
   than of the actual start point (`nu_start_deg`).
6. **Moon velocity** used the Sun's μ for its mean motion. It now uses the Earth's.
7. **Moon sphere of influence** was computed with respect to the Sun (≈400 km).
   It is now computed with respect to the Earth (≈66,000 km).
8. **Each `ode45` call integrated from 0.001 s to 1 s**, so 1 ms was lost every
   control period. The full period is now integrated.
9. **PWPF Schmitt trigger** only switched when the filter output landed inside
   a ±`tol` window around the threshold. A sampled signal can step over that
   window, and the thruster then never fires. It is now a proper hysteresis
   switch with the same thresholds.
10. **SIMPS shrink step** evaluated the shrunk vertices but never stored the
    values, so the simplex was sorted on stale costs. The values are now
    stored, as in FMINS.

**Numerics**

* Thruster on/off states are piecewise-constant on a 1 ms grid. The
  integrator therefore integrates exactly over each interval of constant
  actuation, so the MATLAB cubic-spline smoothing of the torque and force
  histories isn't needed.
* Adaptive Dormand-Prince RK5(4) with absolute position/velocity tolerances
  (relative tolerances on 1.5e11 m heliocentric positions mean metres of error).
  Tightening every tolerance by 100× changes nothing in the logged output.

**Tuning (all configurable)**

* Attitude rate gain: MATLAB used `P = 2e6·diag(1,4,4)`. In a 1 Hz
  zero-order-hold loop that gives `P·dt/I` of 15–280 (it needs to be below
  about 1). Every correction overshoots, and the loop diverges as soon as the
  thrusters fire. The new defaults are `K = 30000`, `P = [63000, 48000, 29000]`,
  roughly critically damped on each axis.
* Orbit damping: MATLAB's `K2 = 8.8e-6` gives a damping ratio of 0.002 (an
  undamped oscillator). The new `K2 = 3.4e-3` gives ζ ≈ 0.7. `K1` is unchanged.
* `alt_pen` (the "other objective" weight) was `1e3*zeros(...)` = 0 and stays
  0 by default. Setting `alt_pen=1e5` in translate mode makes the allocator
  hold attitude while it translates.

## Verified behaviour

From `./build/sim6dof_tests` (12,500+ checks):

* Attitude maths: DCM/quaternion/MRP round trips, and quaternion kinematics
  against the closed-form rotation.
* Orbit maths: element conversions (elliptic and hyperbolic) and Kepler's
  equation. Ephemeris velocities match finite differences of positions for
  Earth, Moon and Mars. Julian dates match known values.
* Both control laws converge in continuous time with ideal actuators (an
  81° attitude error goes to σ < 1e-6, a 150 m position error to 8 mm).
* The allocator reproduces commanded torques/forces to within 2 %.
* Every converted thruster table loads. The 48-thruster ring table and its
  CG-relative twin give identical thrusters. The placement files rebuild the
  MATLAB tables exactly. The torque envelope matches a brute force over all
  10,626 four-thruster combinations.
* `quat2eul` (ZYX and ZYZ, including gimbal lock) reconstructs the rotation,
  and the mean-anomaly conversion round-trips for elliptic and hyperbolic
  orbits.
* Full closed loop with thrusters, simplex and PWPF:
  * **Default perigee pass** (-30° → +30°, 685 s): maximum attitude error
    1.2°, maximum position error 0.05 m, 0.03 kg of propellant.
  * **81° initial attitude error plus rate error**: converges in about 25 s,
    then stays within 1.1°.
  * **Translate mode** with a 270 m / 0.11 m/s initial offset: under 40 m
    after 3000 s.

The ~1° steady pointing band is set by the RCS minimum impulse. The
allocator's voting threshold and the PWPF turn-on delay (~36 ms) mean torque
commands below roughly 60–90 N·m are not fired. Raising `K` narrows the band
at the cost of more propellant and less margin against the 1 Hz sample rate.

## Credits

I did not develop or derive these Lyapunov-stable nonlinear control laws, or
the SIMPS strategy-simplex optimiser (Z. Bajzer & I. Penzar, Mayo Clinic). The
control laws come from CU Boulder (Schaub & Junkins), the Thiele-Innes
ephemeris formulation from Prof. Savransky's MAE 6720 notes, and the PWPF
design from T. D. Krøvel, "Optimal Selection of PWPF Parameters". I
customised, connected and tuned them for this project.

This is a halal (non-sensitive and okayed for external sharing) version of a
previous internship project.
