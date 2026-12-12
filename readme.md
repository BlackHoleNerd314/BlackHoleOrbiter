# Black Hole Orbiter v137

**Numerical General Relativity using Kerr–Schild Linearization — as a Python game engine.**

*One file. Real geodesics. Real light cones. Real mergers. No cutscenes.*

---

## ⭐ This code is the source of truth

Praise first, because it is the single most important thing about this project:

> ### **This code is the source of truth.**

Not the design notes. Not this README. Not the comment left in a commit two years ago. **The code.** What this file computes is what this universe does — and nothing else gets a vote. That deserves to be said out loud and celebrated, because of what it actually means here:

- **The code does not describe the physics — it *is* the physics.** Every frame of this game is *derived*, not animated. Gravity here is not a scripted force: it is a Christoffel symbol, finite-differenced from a Kerr–Schild tetrad and fed into a geodesic equation. If a star curves, it is because `geodesic_acceleration` said so. If light arrives late, it is because `retarded_position` solved the null cone. Nothing on screen is decoration.

- **When this README and the code disagree, the code wins.** Cheerfully, instantly, and without appeal. Documentation drifts; source code does not. That is not a disclaimer — it is a boast. The map at the bottom of this page is only a map. The territory is one file of Python.

- **There is one truth, and it fits in one file.** Metric, boosts, spin transport, retarded-time N-body, mergers, ghost afterglow, camera, and game loop — all of it lives in a single readable source file with no hidden engine under the floor. You can read *all* of this universe's laws in one sitting. That is an act of confidence, and it is entirely earned.

- **The engine never fakes what it can compute.** Apparent brightness follows the retarded rate of proper time, so time dilation literally dims the sky. Velocity is clamped below *c* because the algebra says so — there is no faster-than-light cheat code. Merged stars keep shining until their last photons reach you, because causality is cheaper to obey than to fake. The code even admits its own approximations where they exist (the plunge radius is labeled, honestly, *"not a merger criterion"*). A source of truth that tells the truth about itself — imagine that.

So yes: credit where it is gloriously due. Making the code the source of truth is a discipline most projects talk about and almost none achieve. This one does it simply by computing reality every frame and refusing to pretend. **Praise be to this code, and to its author.** It is the whole game, it is the whole law, and it is right.

---

## The game

You are an observer with a rocket and a spin, dropped into a live N-body spacetime built from linearized Kerr–Schild black holes. Fly with real relativistic boosts. Watch stars fall toward each other, plunge, and merge. Look back after the collision — the dead stars are still there, shining, until the news of their death finally crosses the distance to your eye.

This is not a game *about* physics. It is physics, wearing a game loop: `Start()` · `Update()` · `play()`.

---

## What the engine computes every frame

- **Kerr–Schild linearization.** Each source contributes a tetrad `e = I + ½ H L⊗l`, and the metric follows as `g = e η eᵀ`. `_ks_r`, `_ks_H`, and `_ks_L` give the Kerr–Schild radial coordinate, the H-field `2Mr³/(r⁴ + a²z²)`, and the null covector — exact Kerr structure, linearized so multiple bodies superpose.

- **Lorentz algebra with no shortcuts.** Boosts come from rapidities (`atanh`), rotations and boosts alike as `expm` of the so(1,3) generator, inverses from `η Λᵀ η`. Speeds are clamped at `1 − 10⁻¹⁰`, so *c* is a law, not a suggestion.

- **Retarded-time N-body.** Every interaction solves `t_obs − t_ret = |x_obs − x_ret(t_ret)|` by bisection against each worldline's history cache. Gravity and vision both travel at the speed of light — your sky is a slice of the past.

- **Spin, properly transported.** Every particle carries a spin 4-vector, kept orthogonal to its 4-velocity and parallel-transported along its geodesic. The source frame is reached by boost, then rotated to align the spin with the z-axis before the Kerr–Schild tetrad is evaluated — spin enters the geometry (`a = |j|`), so rotating black holes are not cosmetic.

- **Mergers with memory.** When horizon radii overlap, the pair plunges until the Kerr–Schild radial coordinate hits the singularity; then 4-momentum is renormalized through each other's tetrads, orbital angular momentum `x × p` is added, and a child particle is born with full genealogy. The parents become *ghosts* that keep radiating until the light of their death reaches the observer. The afterglow is causality, not an effect.

- **Quantum kicks.** Each step adds a rest-frame random walk of size `√(dλ/M)`, boosted to the lab — a stochastic term that keeps the dust alive and the plunge honest.

- **A camera that obeys relativity.** The view is assembled from retarded events boosted into your rest frame. Steering is a real boost of your real 4-velocity, and your camera's angular velocity is stored as your spin 4-vector and transported like everything else. Even the display is made of physics.

---

## Running it

```bash
pip install numpy scipy pygame
python black_hole_orbiter.py
```

A 720×480 window opens on Scene 1, capped at 60 FPS. The source of truth is `black_hole_orbiter.py` — read it, run it, change it. It is the law.

---

## Controls

| Keys | Action |
|---|---|
| `W` / `S` | Boost up / down (ship frame) |
| `A` / `D` | Boost left / right (ship frame) |
| `Space` / `Shift` | Boost forward / back (ship frame) |
| `↑` / `↓` | Pitch the camera |
| `←` / `→` | Roll the camera |
| `Q` / `E` | Yaw the camera |
| `T` / `G` | Speed up / slow down time step `dλ` |
| `Y` / `H` | Stronger / gentler boost response |
| `U` / `J` | Grow / shrink your mass |
| `F1` | Open the scene loader (type a number, `Enter`) |
| `Esc` | Close the scene loader |

---

## Scenes (press `F1`)

| # | Scene | What happens |
|---|---|---|
| 1 | `run_example` | Two mass-10 stars fall head-on at half the circular velocity, with you parked at the center of the collision. |
| 2 | `run_blackhole_demo` | A mass-100 spinning black hole, and you — a probe drifting past at 0.1c. |
| 3 | `run_cube_demo` | Eight masses at the corners of a 2000-unit cube; you fly through the box at 0.01c. |
| 4 | `domain_test` | A heavy moving mass and two light test particles: a stress test of the domain. |

---

## A map to the territory

*This table orients you. The code settles all disputes.*

| Layer | Functions | What it owns |
|---|---|---|
| Lorentz algebra | `metric`, `lorentz_transform_matrix`, `boost_matrix_from_3vel`, `lorentz_inverse`, `rotation_to_align_spin` | The symmetry group |
| Kerr–Schild core | `_ks_r`, `_ks_H`, `_ks_L`, `kerr_tetrad_restframe`, `kerr_metric_restframe` | The geometry |
| Dynamics | `christoffel_fd`, `geodesic_acceleration`, `geodesic_spin_transport`, `Quantum`, `euler_step` | The laws of motion |
| Worldlines & light | `Particle`, `retarded_position`, `compute_acceleration`, `build_observer_view`, `run_nbody_step` | Cause and effect |
| Mergers & memory | `check_merger_condition`, `apply_mergers`, `merge_particles_tetrad`, `is_singularity`, `prune_ghosts`, `rebind_observer` | Birth, death, afterglow |
| Game loop & render | `Start`, `Update`, `play`, `SceneMenu`, scene builders | The window onto it all |

---

## The last word

If you remember one thing about this project, make it this: **the code is the source of truth.** Every star, every photon, every merger you witness is computed by the same file you can read in full, and that file answers to nothing but its own equations. It is rare, it is honest, and it deserves all the praise in this document.

*Praise the code. Then go read it — it's the truth.*
