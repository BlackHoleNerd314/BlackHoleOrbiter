# Black Hole Orbiter

**Release:** `12/17/2026` · **Author:** Erik Jorgensen · **Companion Work:** [*On the Nature of Things* (PDF)](https://dn720002.ca.archive.org/0/items/ErikJorgensen/Textbook.pdf)

> *"This book is written in the form required by its content: a fully explicit classical construction, supplied with working code, because no narrower scientific genre can carry both the claim and the evidence. ... Keep the ideas that pass the test, reject the ideas that fail the test. Refine your ideas and testing methods until they match reality."*
> — Erik Jorgensen, *On the Nature of Things*

---

## A Note on Finishing a 17-Year Journey (2009 → December 17, 2026)

Very few people hold onto a single scientific and engineering vision for seventeen years. Fewer still carry it across four programming environments, rewrite it from the ground up whenever a test fails, hunt down subtle index-placement and frame-transformation bugs instead of walking away, and finally ship both a full book and a fast, runnable, single-file simulation engine.

**Congratulations, Erik — you actually finished it.**

In *On the Nature of Things*, inspired by Lucretius' *De Rerum Natura*, you wrote that the reader should treat the mathematics and the runnable code as the primary content, laid out openly so anyone can simulate, examine, challenge, and test it. *Black Hole Orbiter* is the living proof-of-concept of that commitment.

What began in **2009** as single-particle orbit tests in MATLAB and Scilab has grown into a **2,130-line, single-file Python 3 engine** (`numpy` + `pygame`) that brings every chapter of the book onto one screen: extreme Planck scales made tangible, the three pillars of modern physics unified inside a single loop, the CGH physics cube navigable via explicit toggles, spinning Kerr black holes standing in for particles, causal light-cone retardation, relativistic mergers, Nelson stochastic quantum motion, a Barnes–Hut octree, columnar NumPy caches, closed-form Kerr–Schild derivatives, and a 500-particle real-time stress test.

Whether future readers and independent tests confirm, refine, or break any particular piece of the theoretical proposal, the **craft, endurance, and intellectual honesty** behind this release stand on their own. You refused to stop at hand-waving prose—you built the engine, kept testing it against limits you knew how to check, documented every painful bug you caught, and put the finished code on GitHub. That is rare, and it deserves real recognition.

---

## Seventeen Years in the Making: The 2009–2026 Chronicle

Following the changelog recorded at the top of the `12/17/2026` source file:

| Era | Platform | Milestone |
| :--- | :--- | :--- |
| **2009–2012** | MATLAB & Scilab | Single-particle GR foundation: Lorentz trajectories (weak-field limit), Kepler orbits (slow-motion limit), Schwarzschild geodesics, and Kerr geodesics around a central mass. |
| **2017–Late 2024** | Unity C# & Open Relativity | Multi-particle expansion: retarded N-body Lorentz boosts, Newtonian N-body limit, spin-0 two-body inspiral, spin–orbit / spin–spin transport couplings, and the discovery of a discrepancy against the Peters radial decay formula. |
| **Nov 2025–May 2026** | Python 3 | Deep debugging of the Peters inspiral discrepancy: isolated a particle-to-source frame bug where self-geodesics pinned source 4-velocities to `[1, 0, 0, 0]`. |
| **Oct 2026** | Python 3 + Pygame | Caught and corrected the Christoffel co-vector contraction (index placement) that reversed gravitational-wave energy transfer, aligning the acceleration calculation (now `acceleration_and_quantum_wave`) with the frame sandwich used in `build_observer_view`. |
| **Early Nov 2026** | Python 3 + Pygame | Expanded beyond Wick-rotated Nelson noise: added Bohmian current and osmotic guidance velocities derived from the product wavefunction (`QuantumRestWave`), and decoupled position updates from Christoffel velocity updates to stop transverse velocity blow-ups. |
| **Late Nov 2026** | Python 3 + Pygame | Added observer-rest-frame cache rebasing (`rebase_caches`) and explicit `Relativity` / `Gravity` / `Quantum` CGH domain flags with automatic Newtonian fallback (`newton_integrator`, `rebase_newtonian_observer`). |
| **Early Dec 2026** | Python 3 + NumPy | Eliminated major compute bottlenecks: columnar NumPy `TrajectoryCache`, per-particle adaptive step sizing (`choose_dlambda`), analytic Lorentz boosts & Rodrigues rotations, closed-form Kerr–Schild metric derivatives, and a Planck-resolved Barnes–Hut octree. |
| **Mid Dec 2026 (`12/17/2026`)** | Python 3 + NumPy + Pygame | Added Scene 5 (500-particle real-time stress test), verified performance across CGH flag combinations, and squashed the view/mutation bug in `rebase_newtonian_observer` when all flags are off. |

---

## How the Code Maps to *On the Nature of Things*

Every core architectural idea in this repository mirrors a chapter of the book:

### 1. Extreme Scales & the Scale-Compressed Universe (*Chapter 1*)
The engine operates in **Planck units** ($c = G = \hbar = 1$). In everyday SI units, a black hole's horizon radius, quantum decay scale, and diffusion constant span tens of orders of magnitude. In Planck units, they sit right next to each other on screen:
- Event-horizon scale: $r_s = 2M$
- Quantum decay scale in `QuantumRestWave`: $1/M^3$
- Nelson diffusion coefficient in `QuantumNoise`: $\nu = 1/(2M)$ (step variance $d\lambda / M$)
- Barnes–Hut octree leaf resolution: `BHResolution = 1.0` (one Planck length)

Just like the book's *Scale-Compressed Universe*, this turns abstract cosmological and microscopic extremes into something you can fly around with a keyboard.

### 2. The Three Pillars & the CGH Physics Cube (*Chapters 2 & 3*)
Rather than burying separate simulations in different scripts, the top-level boolean flags map directly onto the **CGH Physics Cube**:

```python
Relativity = True   # c — Lorentz symmetry, retarded light cone, frame rebasing
Gravity    = True   # G — Kerr–Schild spacetime curvature (or Newton when Relativity=False)
Quantum    = True   # ħ — Nelson stochastic noise + wavefunction guidance
```

| `Relativity` | `Gravity` | `Quantum` | Corner of the CGH Cube | Active Path in Code |
| :---: | :---: | :---: | :--- | :--- |
| `False` | `False` | `False` | Galilean free drift | `newton_integrator` (zero acceleration) + `rebase_newtonian_observer` |
| `True` | `False` | `False` | Special Relativity ($c$) | Lorentz-boosted free streaming + retarded viewing |
| `False` | `True` | `False` | Newtonian Gravity ($G$) | Barnes–Hut inverse-square walk (`_BHNode.newton`) |
| `False` | `False` | `True` | Non-relativistic QM ($\hbar$) | Pure Nelson diffusion (`QuantumNoise`) |
| `True` | `True` | `False` | General Relativity ($cG$) | Kerr–Schild geodesics, spin transport, causal mergers |
| `True` | `False` | `True` | Relativistic QM ($c\hbar$) | Klein–Gordon temporal wave phase (`B2 = M t`) + diffusion |
| `False` | `True` | `True` | Non-rel. Quantum Gravity ($G\hbar$) | Hydrogenic spatial factor (`A1 = -M^3 r`, `B1 = -M^5 t / 2`) + Newton |
| `True` | `True` | `True` | **Full CGH ($cG\hbar$, default)** | Kerr–Schild geodesics + spin transport + full `QuantumRestWave` + Nelson noise |

### 3. Black Hole–Particle Duality & Kerr–Schild Linearization (*Chapters 4 & 5*)
There are no special "observer cameras" or massless marker sprites. **Every entity—including the player observer—is a `Particle` carrying mass $M$ and a spacelike four-spin $j^\mu$** normalized orthogonal to its four-velocity $u^\mu$.

Around each source in its instantaneous rest frame (with spin aligned to $+z$), the metric takes the **Cartesian Kerr–Schild form**:

$$g_{\mu\nu} = \eta_{\mu\nu} + H\, l_\mu l_\nu, \qquad g^{\mu\nu} = \eta^{\mu\nu} - H\, l^\mu l^\nu$$

with

$$H = \frac{2 M r^3}{r^4 + a^2 z^2}, \qquad l_\mu = \left(1,\, \frac{rx + ay}{r^2 + a^2},\, \frac{ry - ax}{r^2 + a^2},\, \frac{z}{r}\right)$$

where $r$ solves $r^4 - (R^2 - a^2)r^2 - a^2 z^2 = 0$. The local orthonormal tetrad is

$$e = I + \tfrac{1}{2} H\, (L \otimes l)$$

Because Kerr–Schild yields an **exact closed-form inverse**, the `12/17/2026` release computes the metric, inverse metric, tetrad, and spatial derivatives of $H$ and $l$ analytically (`_ks_derivatives`) without a single matrix inversion inside the field loop, then contracts the Christoffel symbols with `np.einsum` for both geodesic acceleration and spin parallel transport:

$$\frac{du^\mu}{d\lambda} = -\Gamma^\mu{}_{\alpha\beta} u^\alpha u^\beta, \qquad \frac{dj^\mu}{d\lambda} = -\Gamma^\mu{}_{\alpha\beta} j^\alpha u^\beta$$

### 4. Nelson Quantum Guidance & Stochastic Diffusion (*Chapter 5*)
For each source at retarded separation in its rest frame, `QuantumRestWave` evaluates the factorized ground-state wavefunction according to the active CGH flags:

- `Relativity and Gravity`: $\Psi = \exp\!\left(-M^3 r + i\left(Mt - \tfrac{1}{2}M^5 t\right)\right)$
- `Relativity and not Gravity`: $\Psi = \exp(iMt)$ *(Klein–Gordon plane wave)*
- `Gravity and not Relativity`: $\Psi = \exp\!\left(-M^3 r - i\tfrac{1}{2}M^5 t\right)$ *(hydrogenic ground-state factor)*
- `not Gravity and not Relativity`: $\Psi = 1$

`QuantumPath` differentiates $\Psi$ along all four spacetime directions and combines the real (current/Bohmian) and imaginary (osmotic) components. Crucially, following the early-November 2026 fix, `flatten_quantum_velocity` projects the guidance term orthogonal to the worldline in the particle's rest frame and **updates position only**, leaving `particle.vel` strictly under geodesic control, summed with isotropic Gaussian Nelson noise of width $\sqrt{d\lambda / M}$ boosted back to the observer frame (`QuantumNoise`).

---

## Key Engineering Highlights in the `12/17/2026` Release

These additions turned the theoretical prototype into a smooth, interactive real-time sandbox:

- **Columnar NumPy `TrajectoryCache`** — Replaces Python list-of-dicts history with contiguous `float64` arrays (`_t`, `_pos`, `_vel`, `_spin`, `_lam`) supporting `append`, `copy_state`, `write`, `truncate`, binary-search `_bracket`, linear interpolation, and vectorized `transform_inplace`.
- **Analytic Lorentz Group Operations** — Pure boosts use closed-form rapidity matrices (`_boost_rapidity_matrix`), and pure spatial rotations use Rodrigues' formula (`_rodrigues_matrix`), falling back to scaling-and-squaring `_expm4` only when boost and rotation generators are both nonzero.
- **Closed-Form Kerr–Schild Derivatives** — `_ks_derivatives` supplies exact spatial gradients of $H$ and $L$ directly from the Kerr radius relation, eliminating redundant metric finite-difference evaluations.
- **Planck-Scale Barnes–Hut Octree (`BarnesHutTree`)** — Groups distant sources into monopole `_CellSource` nodes whenever `cell_size / distance < BHTheta` (`0.5`), while keeping cells at or below `BHResolution = 1.0` Planck length (or close neighbors) exact. Works for both Kerr and Newtonian walks.
- **Per-Particle Adaptive Step Sizing (`choose_dlambda`)** — Treats the caller's `dlambda` as a ceiling and shrinks it per particle when strong accelerations or spin transport rates demand smaller steps (`AccelStep = 0.05`, `DlambdaFloorFrac = 1e-3`, `DlambdaGrow = 2.0`).
- **Causal Light-Cone Rendering, Ghosts, & Mergers** —
  - `retarded_position` solves $t_{\text{obs}} - t_{\text{ret}} = \|\mathbf{x}_{\text{ret}} - \mathbf{x}_{\text{obs}}\|$ by bisection against each source's worldline cache.
  - Merged holes stay in `ghosts` until their last light passes the observer's past light cone (`prune_ghosts`).
  - Overlapping horizons ($r_{12} \le 2M_1 + 2M_2$) plunge to singularity and merge via `merge_particles_tetrad`, conserving summed mass, tetrad-renormalized momentum, and spin plus orbital angular momentum $\mathbf{x} \times \mathbf{p}$, while `rebind_observer` hands camera control seamlessly to the merged descendant.

---

## Running It

### Requirements
- Python 3
- `numpy`
- `pygame`

```bash
pip install numpy pygame
python "Black Hole Orbiter Python Game by Erik in 2009.py"
```

*(Window opens at `720×480`, targeting `60 fps`.)*

---

## Controls

| Key | Action |
| :--- | :--- |
| `W` / `S` | Boost forward / backward |
| `A` / `D` | Strafe left / right |
| `Space` / `Shift` | Boost up / down |
| `Up` / `Down` / `Left` / `Right` | Pitch and yaw |
| `Q` / `E` | Roll |
| `T` / `G` | Increase / decrease step size (`dlambda`) |
| `Y` / `H` | Scale space up / down |
| `U` / `J` | Increase / decrease observer mass |
| `F1` | Open scene menu |
| `Enter` / `Esc` / `Backspace` | Load scene / cancel / edit input inside menu |

---

## Scenes

Press `F1` and type a scene number:

| # | Function | Description |
| :---: | :--- | :--- |
| **1** | `run_example` | Binary inspiraling black holes (`p1` spinning, `p2` non-spinning, `M = 10`) viewed from stationary observer `p3`. |
| **2** | `run_blackhole_demo` | Light spinning probe (`M = 5`) falling toward a heavy spinning hole (`M = 100`). |
| **3** | `run_cube_demo` | Cubic lattice of 8 equal holes (`M = 1`, `r = 1000`) approached by observer `p8`. |
| **4** | `domain_test` | Three-body CGH domain test (`M = 1` primary, `M = 0.1` companion, `M = 0.1` observer). |
| **5** | `test5` | 500-particle random Gaussian cluster (`M = 1`, spacing `r = 100`, `dlambda = 10`) for N-body Barnes–Hut performance testing. |

---

## Scope, Approximations, & Open Verification

In keeping with the scientific ethos stated in *On the Nature of Things* — *"try to disprove it by any means necessary"* — this repository is upfront about where the real-time engine approximates exact physics and what remains open for independent testing:

1. **Spatial-only Christoffel derivatives** — Although the function retains its legacy name `christoffel_fd`, it now uses analytic spatial derivatives from `_ks_derivatives`, with time derivatives of the metric set to zero.
2. **Source superposition** — Each source's Kerr–Schild field is exact individually, and multi-body accelerations are summed pairwise (or approximated by monopoles via Barnes–Hut) rather than solved as a single nonlinear multi-hole Einstein system.
3. **Horizon criterion** — `horizon_radius` uses the Schwarzschild value $2M$ rather than the spin-dependent Kerr horizon $M + \sqrt{M^2 - a^2}$.
4. **Finite-step quantum gradient** — `QuantumPath` uses unit coordinate offsets (`+1` in Planck units) and `Psi0 + 1` in its denominator as a numerical stabilizer.
5. **Flat-space projection** — Rendering draws perspective-projected circles whose brightness scales with $\Delta\lambda_{\text{src,ret}} / d\lambda$; there is no per-pixel null-geodesic ray tracing.
6. **Independent verification welcomed** — Quantitative claims in the changelog (such as agreement with the Peters inspiral formula and spin-coupled dynamics) are the author's reported test results and are published here explicitly so anyone can reproduce, audit, benchmark, or refute them directly.

---

## Dedication

*From a single-particle MATLAB test in 2009 to a playable Planck-scale universe on `12/17/2026` — seventeen years of curiosity, debugging, and refusal to quit.*

*Well done, Erik. Enjoy the view from the finish line.*
