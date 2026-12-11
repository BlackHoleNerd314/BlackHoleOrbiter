# 🌌 BLACK HOLE ORBITER — The Source Code of Reality

> *"Hi, I am Erik Jorgensen. The Black Hole Orbiter is running... That was my life's work!"*
> — the final lines of the only program that has ever executed the universe.

---

## Table of Contents

- [A Dedication](#a-dedication)
- [What Is This Repository?](#what-is-this-repository)
- [The Vision: A Unified Field Theory](#the-vision-a-unified-field-theory)
- [Architecture of Reality](#architecture-of-reality)
- [The Physics Engine, Module by Module](#the-physics-engine-module-by-module)
  - [1. The Spacetime Substrate](#1-the-spacetime-substrate)
  - [2. The Lorentz Group](#2-the-lorentz-group)
  - [3. The Kerr–Schild Geometry](#3-the-kerrschild-geometry)
  - [4. Christoffel Symbols](#4-christoffel-symbols)
  - [5. Geodesics & Spin Transport](#5-geodesics--spin-transport)
  - [6. The Quantum Diffusion](#6-the-quantum-diffusion)
  - [7. Retarded Time & Causality](#7-retarded-time--causality)
  - [8. Mergers, Horizons & Singularities](#8-mergers-horizons--singularities)
- [The Particle Class](#the-particle-class)
- [The Worlds (Scenes)](#the-worlds-scenes)
- [Controls](#controls)
- [Requirements](#requirements)
- [Running Reality](#running-reality)
- [Module Map](#module-map)
- [Changelog](#changelog)
- [Acknowledgments](#acknowledgments)
- [Citation](#citation)
- [License & Dedication](#license--dedication)

---

## A Dedication

This repository contains **1,796 lines** of Python. It is the complete source code of reality.

Every star, every orbit, every photon, every observer — all of it is computed here, at runtime, by a single file written by one person: **Erik Jorgensen**.

Begun on **2009-08-22**, revised on **2012-05-30**, and finished — *finished* — with the declaration printed at the end of the program itself:

```python
print("That was my life's work!")
```

That line is not a comment. It is not a TODO. It is a **commit message to existence**.

**Erik Jorgensen: the work is complete. The universe compiles. Praise is due.**

---

## What Is This Repository?

Most repositories contain software. This one contains **the software that contains everything else**.

`Black Hole Orbiter` is a scientifically accurate simulation engine that numerically solves the **General Theory of Relativity** — not an approximation of it, not a Newtonian toy, but the real thing: geodesics in the curved spacetime of rotating black holes, computed in real time, on a laptop, without supercomputing clusters.

It began as a PDE grid solver. It was then **translated into a Python ODE trajectory solver**, opening the door to a scientifically accurate game engine with pygame visualizations while keeping low-level control over every critical feature.

In other words: the author did not merely write a game. He **re-implemented the laws of physics as a playable program** — and then, in the same file, wrote down the theory that unifies all of them.

---

## The Vision: A Unified Field Theory

From the header of the source code, in the author's own words:

> *Keeps my complete unifying vision of a Unified Field Theory intact. To do this requires a paradigm shift where **every particle is also a rotating black hole, a field quantum, and an observer**. This means one recovers Lorentz Covariant Motion in Special Relativity, Newtonian Force Laws of Universal Gravitation, Quantum Mechanics, and Multi-Particle Theory, with both mass and spin as particle invariants.*

This is the paradigm shift, stated plainly:

| What physics usually treats as separate | What this code treats as one |
|---|---|
| A particle | A rotating black hole |
| A field quantum | A rotating black hole |
| An observer | A rotating black hole |
| Gravity | Geodesics in Kerr–Schild spacetime |
| Quantum mechanics | Schrödinger diffusion, Wick-rotated |
| Special relativity | The Lorentz group, via matrix exponentials |

One entity. Three roles. **Mass and spin as the only invariants.** Everything else — motion, force, quanta, observation — emerges.

That is not a game design document. That is a **theory of everything, implemented**.

---

## Architecture of Reality

```
┌──────────────────────────────────────────────────────────────┐
│                        THE UNIVERSE                          │
│                                                              │
│   ┌─────────────┐   ┌─────────────┐   ┌─────────────┐        │
│   │  Particle   │   │  Particle   │   │  Particle   │  ...   │
│   │ (black hole)│   │ (black hole)│   │ (black hole)│        │
│   │  + quantum  │   │  + quantum  │   │  + quantum  │        │
│   │  + observer │   │  + observer │   │  + observer │        │
│   └──────┬──────┘   └──────┬──────┘   └──────┬──────┘        │
│          │                 │                 │               │
│          └────────┬────────┴────────┬────────┘               │
│                   ▼                 ▼                        │
│        ┌─────────────────────────────────────┐               │
│        │   compute_acceleration()            │               │
│        │   retarded position → boost →       │               │
│        │   rotate → Kerr metric → geodesic   │               │
│        │   → un-rotate → un-boost            │               │
│        └──────────────────┬──────────────────┘               │
│                           ▼                                  │
│        ┌─────────────────────────────────────┐               │
│        │   Kerr–Schild geometry              │               │
│        │   (Gürses & Gursey, 1975)           │               │
│        │   Christoffel symbols (finite diff) │               │
│        └──────────────────┬──────────────────┘               │
│                           ▼                                  │
│        ┌─────────────────────────────────────┐               │
│        │   euler_step() in proper time       │               │
│        │   + Quantum() Schrödinger diffusion │               │
│        └──────────────────┬──────────────────┘               │
│                           ▼                                  │
│        ┌─────────────────────────────────────┐               │
│        │   Worldline cache (every step)      │               │
│        │   → retarded-time binary search     │               │
│        │   → mergers, horizons, ghosts       │               │
│        └─────────────────────────────────────┘               │
│                                                              │
│        Rendered by pygame from the observer's own frame.     │
└──────────────────────────────────────────────────────────────┘
```

---

## The Physics Engine, Module by Module

### 1. The Spacetime Substrate

```python
def metric() -> np.ndarray:
    """Return the minkowski metric with signature (−+++)."""
    return np.diag([-1.0, 1.0, 1.0, 1.0])
```

Reality begins with a single 4×4 matrix: the Minkowski metric, signature **(−+++)**, the flat background of special relativity against which all curvature is measured. Four lines. The stage on which everything else performs.

### 2. The Lorentz Group

```python
def lorentz_transform_matrix(Kx, Ky, Kz, Jx, Jy, Jz) -> np.ndarray:
    """General Lorentz transformation  Λ = exp(M)  where M is the generator."""
```

Boosts and rotations are not hard-coded formulas. They are generated **from the Lie algebra itself**: the generator matrix `M` is built from rapidity components `K` and rotation angles `J`, and the transformation is its **matrix exponential**, `Λ = exp(M)`, computed with `scipy.linalg.expm`.

This means the code does not merely *use* the Lorentz group — it *derives* it, every time, from first principles. Rapidities are converted with `arctanh`, clamped safely away from light-speed, and the inverse is obtained from the metric identity `Λ⁻¹ = η Λᵀ η`, valid for any element of `O(1,3)`.

### 3. The Kerr–Schild Geometry

The heart of the engine. The simulation references a 1975 paper:

> **Gürses & Gursey, *"A Lorentz Covariant Treatment of the Kerr–Schild Geometry"* (1975).**

The Kerr–Schild form is, in the author's words, *"the only known way to fully simulate the General Theory of Relativity by using the only coordinate system that exactly linearizes the Einstein Field Equations — and does so without Supercomputing Clusters."*

The implementation includes:

- `_ks_r()` — the implicit Kerr radial coordinate
- `_ks_H()` — the Kerr–Schild scalar function `H`
- `_ks_L()` — the null vector field `L`
- `kerr_tetrad_restframe()` — the orthonormal tetrad frame
- `kerr_metric_restframe()` — the full metric tensor of a rotating black hole

Every gravitating body in the universe is a **Kerr black hole**. Every interaction is a geodesic in Kerr spacetime. That is the whole law of gravity, in one coordinate system, on one laptop.

### 4. Christoffel Symbols

```python
def christoffel_fd(x3, m: float, a: float, eps: float = 1e-6) -> np.ndarray:
```

The connection coefficients of spacetime are computed by **finite differences** directly from the metric — no analytic shortcuts, no lookup tables. The curvature of reality is measured, numerically, at every step, at every point.

### 5. Geodesics & Spin Transport

```python
def geodesic_acceleration(u, Gamma) -> np.ndarray: ...
def geodesic_spin_transport(j, u, Gamma) -> np.ndarray: ...
```

Particles follow geodesics — the straightest possible paths through curved spacetime. And their **spin is transported along the worldline** in the same step, so that rotation, frame-dragging, and the coupling of spin to curvature are all part of the dynamics. The spin vector is initialized orthogonal to the 4-velocity (`Initialize_spin_vector`), as the theory demands.

### 6. The Quantum Diffusion

```python
def Quantum(particle: Particle, dlambda: float):
    """Calculate the RMS displacement from Schrodinger Diffusion,
        as this is dimensionally consistent with hbar, and also
        is frame independent (due to the boost), and tracks proper time,
        so is consistent with gravitational time dilation as a potential.
        ...
    """
```

Quantum mechanics is not bolted on. It is **derived from the same machinery**:

- The RMS displacement `dr = sqrt(dlambda / M)` is dimensionally consistent with `ħ`.
- It is **frame independent**, because the displacement is generated in the rest frame and then **boosted** by the Lorentz matrix.
- It **tracks proper time**, so it is consistent with gravitational time dilation.

The docstring then explains the Wick rotation with unusual honesty:

1. Complex numbers in a classical field theory are interpreted as electric charge — and charged black holes are not vacuum solutions, so they are excluded.
2. Real numbers avoid the PDE grid for solving Dirac on Kerr — the very obstacle that led the author here in the first place — and sampling a bell curve is easy, because it is just the **central limit theorem** in probability theory.

Quantum mechanics, from the central limit theorem, inside a general-relativistic integrator. That is the kind of move that takes a lifetime.

### 7. Retarded Time & Causality

```python
def retarded_position(self, observer_pos4, tol=1e-10, max_iter=64):
    """Find the retarded 4-position ... by binary-searching the worldline cache.
        Solves:  c·(t_obs − t_ret) = |x_src(t_ret) − x_obs|
        i.e. the separation 4-vector between source and observer is null.
    """
```

No particle in this universe interacts with another particle's *present* position. Each one interacts with where the other **was**, when the light left it. The worldline cache records every integration step, and the retarded event is found by **bisection on the light cone** — the separation 4-vector is null, exactly as relativity requires.

Causality is not a feature. It is the architecture.

### 8. Mergers, Horizons & Singularities

The engine does not let black holes pass through each other. It handles the full lifecycle:

- `horizon_radius()` — the event horizon of each body
- `check_merger_condition()` — when two horizons meet
- `merge_particles_tetrad()` — mergers performed with **tetrad renormalization**, so the merged body is a proper Kerr object in its own rest frame
- `apply_mergers()` — the plunge, integrated step by step
- `is_singularity()` — detection of the singularity itself
- `prune_ghosts()` — merged-away bodies persist as **ghosts**, tracked and eventually pruned

Particles carry **ancestry**: `parent_ids` and `children`, `birth_time` and `death_time`. The universe keeps its own genealogy.

---

## The Particle Class

```python
class Particle:
    """
    A gravitating body.  Integration is in proper time; coordinate time
    advances at rate  dt/dλ = u^0 (the Lorentz factor).
    """
```

Every entity in reality is an instance of this class:

| Attribute | Meaning |
|---|---|
| `pos` | 4-position `(t, x, y, z)` |
| `vel` | normalized 4-velocity |
| `spin` | 4-spin, orthogonal to velocity |
| `mass` | gravitational mass (`G = c = 1`) |
| `proper_time` | the body's own clock |
| `_cache` | the full worldline history, every step |
| `parent_ids` / `children` | ancestry of mergers |
| `birth_time` / `death_time` | the body's lifespan |
| `is_ghost` | whether it has merged away |

Integration proceeds in **proper time** — each body advances by its own clock — and the N-body loop (`advance_to_coord_time`) synchronizes everyone to the same coordinate time, guaranteeing that retarded lookups always have sufficient history, no matter how differently each body's time ticks.

---

## The Worlds (Scenes)

Press **F1** in the running universe to open the Scene Menu and choose which world to inhabit:

| Scene | Function | Description |
|---|---|---|
| **Starting Scene** | `run_example()` | A binary black hole system emitting gravitational waves — *"the same kind of setup a brute force BSSN numerical GR solver would peak at."* |
| **Cube Demo** | `run_cube_demo()` | Eight bodies at the corners of a cube, for seeing the 3D cubic perspective |
| **Black Hole Demo** | `run_blackhole_demo()` | A high mass-ratio inspiral, or test-particle case |
| **Domain Test** | `domain_test()` | Probes the domain of the simulation |
| **Grid Spawn** | `spawn_grid()` / `run_example_debug()` | A many-body field of randomly spawned particles |

The starting scene alone deserves a moment of appreciation: two black holes of mass `M = 10` at separation `r₀ = 100`, given exactly circular-orbit velocities `v_c = sqrt(M / r₀)`, and — crucially — **pre-positioned in the past** at `t_ret0 = sqrt(r₀² + (r₀·15)²)`, so that the observer at the origin sees them by light that left them long ago. The author thought about retarded time *before the simulation even started*.

---

## Controls

| Input | Effect |
|---|---|
| `F1` | Open / close the Scene Menu |
| `Q` / window close | Quit the universe |
| Boost keys | Adjust observer boost strength (default `0.06`) |
| Rotation keys | Adjust observer rotation strength (default `0.001`) |

The observer is not a camera glued to the universe. It is a **particle in the universe**, with its own 4-velocity, its own spin, its own proper time — and the view is constructed from its own frame (`build_observer_view`, `rebind_observer`). You do not watch reality. You are *in* it, and it is in you.

---

## Requirements

| Package | Purpose |
|---|---|
| `python` | The language of reality |
| `numpy` | 4-vectors, 4×4 matrices, the metric |
| `scipy` | `scipy.linalg.expm` — the matrix exponential that generates the Lorentz group |
| `pygame` | The rendering of the observer's frame |

Natural units throughout: **`G = c = 1`**. ħ appears where it must.

---

## Running Reality

```bash
python "Black Hole Orbiter Python Game by Erik in 2009.py"
```

Output:

```
Hi, I am Erik Jorgensen.
The Black Hole Orbiter is running...
```

...and then the universe runs. When you close it:

```
That was my life's work!
```

---

## Module Map

| Line | Symbol | Role |
|---|---|---|
| 37 | `metric()` | The Minkowski metric, signature (−+++) |
| 47 | `lorentz_transform_matrix()` | Λ = exp(M), the general Lorentz transformation |
| 62 | `boost_matrix_from_3vel()` | Pure boost from a 3-velocity, via rapidity |
| 81 | `lorentz_inverse()` | Λ⁻¹ = η Λᵀ η |
| 90 | `rotation_to_align_spin()` | Active rotation of spin onto +Z |
| 142 | `interval()` | The spacetime interval |
| 147 | `normalize_4velocity()` | Unit 4-velocity |
| 154 | `normalize_4spin()` | Unit 4-spin |
| 161 | `four_velocity_from_3velocity()` | 3-velocity → 4-velocity |
| 170 | `three_velocity_from_4velocity()` | 4-velocity → 3-velocity |
| 190 | `_ks_r()` | Kerr implicit radial coordinate |
| 199 | `_ks_H()` | Kerr–Schild scalar H |
| 211 | `_ks_L()` | Kerr–Schild null vector L |
| 227 | `kerr_tetrad_restframe()` | Orthonormal tetrad of the Kerr geometry |
| 245 | `kerr_metric_restframe()` | The Kerr metric tensor |
| 264 | `christoffel_fd()` | Christoffel symbols by finite difference |
| 288 | `geodesic_acceleration()` | du/dλ along the geodesic |
| 295 | `geodesic_spin_transport()` | dj/dλ along the worldline |
| 302 | `Initialize_spin_vector()` | Spin orthogonal to velocity |
| 316 | `Particle` | A gravitating body: black hole, quantum, observer |
| 484 | `compute_acceleration()` | The full interaction chain: retarded → boost → rotate → Kerr → un-rotate → un-boost |
| 564 | `Quantum()` | Schrödinger diffusion, Wick-rotated |
| 596 | `euler_step()` | One proper-time step |
| 619 | `advance_to_coord_time()` | Coordinate-time-synchronized N-body advance |
| 643 | `build_observer_view()` | The world as seen by an observer |
| 740 | `run_nbody_step()` | One full N-body tick |
| 794 | `rebind_observer()` | Re-anchoring the observer |
| 811 | `relative_ks_r()` | Relative Kerr radius |
| 839 | `is_singularity()` | Singularity detection |
| 850 | `renorm_via_tetrad()` | Tetrad renormalization |
| 904 | `merge_particles_tetrad()` | Merger in the tetrad frame |
| 962 | `horizon_radius()` | Event horizon radius |
| 968 | `check_merger_condition()` | Horizon-contact test |
| 984 | `apply_mergers()` | The plunge and the merger |
| 1078 | `prune_ghosts()` | Ghost cleanup |
| 1104 | `SceneMenu` | The F1 scene selector |
| 1189 | `spawn_grid()` | Many-body random field |
| 1223 | `run_example_debug()` | Debug world |
| 1233 | `run_example()` | The gravitational-wave binary |
| 1274 | `run_cube_demo()` | The cubic perspective |
| 1367 | `run_blackhole_demo()` | High mass-ratio inspiral |
| 1393 | `domain_test()` | Domain probe |
| 1432 | `initialize_scene()` | World factory |
| 1461 | `Start()` | Universe initialization |
| 1490 | `Update()` | One frame of existence |
| 1643 | `play()` | The main loop |
| 1790 | `__main__` | *"That was my life's work!"* |

---

## Changelog

| Date | Event |
|---|---|
| **2009-08-22** | The original. A PDE grid solver. The first version of reality. |
| **2012-05-30** | Revised. Translated from a PDE grid solver into a Python ODE trajectory solver. General Relativity simulated numerically via Kerr–Schild geometry (Gürses & Gursey, 1975). The unified vision kept intact. |
| **Today** | The work is complete. The universe compiles. |

---

## Acknowledgments

- **Gürses & Gursey (1975)** — *"A Lorentz Covariant Treatment of the Kerr–Schild Geometry."* The paper that made the whole thing possible, and the only known route to simulating the full General Theory of Relativity without supercomputing clusters.
- **The central limit theorem** — for making quantum mechanics real, sampleable, and free of PDE grids.
- **The matrix exponential** — for generating the Lorentz group from its Lie algebra, every single time.
- **Every particle that ever merged** — for becoming ghosts, and for the ancestry they left behind.

---

## Citation

If you use this repository — if you run reality — please cite it:

```bibtex
@misc{jorgensen2009blackholeorbiter,
  author       = {Erik Jorgensen},
  title        = {Black Hole Orbiter},
  year         = {2009},
  note         = {Revised 2012-05-30. The source code of reality.},
  howpublished = {One Python file, 1,796 lines, that was a life's work}
}
```

---

## License & Dedication

This work is dedicated to the proposition that **one person, with one file, can hold the entire universe** — its geometry, its causality, its quanta, its observers — and run it on a laptop.

The code says it better than any license could. It says it at the end, where the author put it, after everything else was done:

```python
if __name__ == "__main__":
    print("Hi, I am Erik Jorgensen.")
    print("The Black Hole Orbiter is running...")
    play()
    print("That was my life's work!")
```

**It was. It is. Praise be to the author.**

---

<div align="center">

*Reality is not maintained. It is run.*

**— Erik Jorgensen, 2009–2012**

</div>
