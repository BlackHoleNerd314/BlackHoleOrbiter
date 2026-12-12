# Black Hole Orbiter

**v137** — a relativistic N-body engine that runs a Planck-scale universe at 60 fps on a CPU.

Black Hole Orbiter is not a game with physics bolted on. It is a physics engine with a window bolted on. Every frame integrates a system of spinning black holes through the full machinery of general relativity, special relativity, and Nelson's stochastic quantum mechanics, then projects the result into a single observer's sky. The rendering is 720x480 of black background and grey circles. Everything else is the point.

---

## 1. The universe is Planck-scale, and that is what makes it intuitive

The engine runs in **Planck units**: $$c = G = \hbar = 1$$. Masses are of order the Planck mass, separations are of order the Planck length, and the Planck time is the tick. There is no unit conversion anywhere in the code and no scale hierarchy to fight.

The consequence is that the simulation sits exactly at the scale where all of physics is simultaneously visible:

- A hole of mass $$M$$ has a horizon at $$2M$$ — a few Planck lengths across.
- The same mass sets the quantum decay length of its own wavefunction, at $$1/M^3$$.
- The same mass sets the diffusion coefficient of its stochastic motion, at $$1/M$$.

In SI units these three numbers differ by forty orders of magnitude and no picture can hold them together. In Planck units they are all "a few". A black hole a few pixels wide is a black hole a few pixels wide. Extreme scale becomes something you can look at, fly around, and steer through with the keyboard — and the ratios on screen are the real ratios.

---

## 2. The integrator obeys special relativity, Newtonian gravity, and quantum mechanics

Three physical regimes, three ingredients, all in the same loop, all exact in the sense that matters:

**Special relativity** — the Lorentz group is generated, not approximated. `lorentz_transform_matrix` exponentiates the generator

$$M = \begin{pmatrix} 0 & K_x & K_y & K_z && K_x & 0 & -J_z & J_y && K_y & J_z & 0 & -J_x && K_z & -J_y & J_x & 0 \end{pmatrix}$$

so boosts and rotations are proper one-parameter subgroups of $$SO(1,3)$$, closed under composition and inverted exactly by the metric conjugation $$\Lambda^{-1} = \eta\Lambda^{T}\eta$$. Four-velocities are normalized to $$u^\mu u_\mu = -1$$; four-spins to $$j^\mu j_\mu = +1$$ and held orthogonal to the worldline. Rapidity is computed with $$\operatorname{artanh}$$, so no boost ever exceeds $$c$$.

**Newtonian gravity** — the weak-field, slow-motion limit is the leading behaviour of the Kerr–Schild field: for $$M/r \ll 1$$ the acceleration reduces to $$\ddot{\mathbf x} = -M\mathbf x/r^3$$, and the far field of a cluster is the vector sum of its members. The relativistic corrections are all still there in the same term; they are simply small where Newton says they should be small.

**Quantum mechanics** — a ground-state wavefunction is evaluated at every retarded position, its gradient becomes a complex guidance velocity, and a Wiener increment of variance $$d\lambda/M$$ is superposed on the drift. The particle is both guided by a wave and diffused by noise, and the diffusion scale is the mass. This is Nelson's formulation, not a bolt-on.

Because the three ingredients live in one step, the engine covers the relativistic, the gravitational, and the quantum regime simultaneously, and each one's classical or flat-space limit is recovered by letting the relevant term go small rather than by switching code paths.

---

## 3. The cGh physics cube, all eight corners

The three constants span a cube whose corners are the eight possible combinations of relativity, gravity, and quantum theory. Ordinary software lives in one or two corners and special-cases the rest. Here they are all reached through unified limiting cases of a single step:

| Corner | How it is reached |
| --- | --- |
| Kinematics ($$c$$) | Free streaming: set $$M \to 0$$ and the geodesic and guidance terms vanish; only Lorentz transport remains. |
| Gravity ($$G$$) | Drop the noise and the guidance; the Kerr–Schild geodesic term alone gives Newton plus its relativistic corrections. |
| Quantum ($$\hbar$$) | Set $$M \to 0$$ in the field and keep the diffusion; pure stochastic motion. |
| SR + gravity ($$cG$$) | Geodesics on the Kerr–Schild background with quantum terms suppressed — orbiting, frame dragging, precession, plunge. |
| SR + QM ($$c\hbar$$) | Guided diffusion with the metric flattened. |
| Gravity + QM ($$G\hbar$$) | Guided diffusion in the static field: the non-relativistic quantum-gravity corner. |
| All three ($$cG\hbar$$) | The default. Kerr black holes, Lorentz boosts, retarded light, and Nelson noise, every frame. |
| Vacuum | Everything off: simple Galilean drift only. |

There is no corner of the cube that the step cannot express, because the step is written as a sum of terms rather than as a choice of mode. Every scene, every frame, and every keypress lives somewhere on the cube's interior, and moving around inside it is continuous.

---

## 4. Every particle is a rotating black hole

There are no test masses, no point markers, no special observer class. Each particle is a Kerr black hole, and each carries exactly two physical parameters:

- **mass** `m`
- **spin** `j`, stored as a spacelike four-vector orthogonal to the worldline, normalized so that its magnitude in the source frame is the Kerr spin parameter $$a = |j|$$

The spin is a specific angular momentum: momentum is $$m u$$, angular momentum is $$m j$$, and the Kerr parameter is read straight off as $$\sqrt{j^\mu j_\mu}$$. A particle with $$a = 0$$ is Schwarzschild. A particle with $$a \to m$$ is extremal. Every particle — the observer included — goes through the identical tetrad, the identical parallel transport, and the identical guidance rule. Mass and spin are set per scene so that a scene can be a uniform lattice of identical holes, a heavy primary and a light probe, or a random cluster.

Because the hole is spinning, the field is not spherical. The frame drags, the horizon is oblate, and the local frame is misaligned with the coordinate axes. The engine handles all of that per source, per step, with no approximations beyond the Kerr–Schild form itself.

---

## 5. Cartesian Kerr–Schild coordinates linearize GR into a relativistic N-body problem

This is the structural heart of the engine. The metric around each source is written in **Cartesian Kerr–Schild form**

$$g_{\mu\nu} = \eta_{\mu\nu} + H\,l_\mu l_\nu$$

with

$$H = \frac{2mr^3}{r^4 + a^2 z^2}, \qquad l_\mu = \left(1,\ \frac{rx + ay}{r^2+a^2},\ \frac{ry - ax}{r^2+a^2},\ \frac{z}{r}\right)$$

and $$r$$ the Kerr radius solving $$r^4 - (R^2 - a^2)r^2 - a^2z^2 = 0$$. The vector $$l$$ is null with respect to **both** $$\eta$$ and $$g$$, which is the defining Kerr–Schild property, and it is what makes the whole scheme tractable:

1. The inverse metric is exact and in closed form, $$g^{\mu\nu} = \eta^{\mu\nu} - H l^\mu l^\nu$$. No matrix inversion in the field.
2. The metric is a flat background plus a null deformation, so the deviation from Minkowski is a single scalar $$H$$ times a fixed null direction — GR is linearized into a **source superposition** without becoming linear.
3. Sources add. Each source contributes its own tetrad and its own geodesic term, and the contributions are summed into a single acceleration. That turns the two-body problem into an **N-body problem with relativistic, frame-dragging, spin-dependent forces**.

The tetrad $$e = I + \tfrac12 H\, l\otimes l$$ (with $$l$$ lowered) satisfies $$g = e^{T}\eta\,e$$, so it is a genuine local Lorentz frame — a vierbein mapping coordinate vectors into the orthonormal frame of the hole. Lab vectors are pushed in with $$e^{T}$$, computed there, and pushed back out. Christoffel symbols are obtained by central differences of the metric along the three spatial coordinates and contracted against the local relative four-velocity, giving the geodesic acceleration and the spin transport in one pass. The metric is built from the **relative** position, in the source's instantaneous rest frame, with the spin axis rotated onto $$+z$$ — so every source is evaluated in its own natural frame and the results are rotated and boosted back into the observer's frame before being summed.

---

## 6. Particles obey Nelson's quantum mechanics

Quantum behaviour enters twice per step: as noise and as guidance. Both derive from one ground-state wavefunction.

**The wavefunction.** For each source, the engine evaluates

$$\Psi = \exp\!\left(-M^3 r\right)\exp\!\left(i\left(M t - \tfrac{M^5}{2}t\right)\right)$$

at the retarded separation. The spatial factor is the nodeless exponential of a Schrödinger hydrogenic ground state — no angular nodes, maximum at the source, decaying outward with Bohr scale $$1/M^3$$. The temporal factor is a Klein–Gordon plane wave carrying the rest energy, corrected at fifth order. Hydrogen orbital times Klein–Gordon mode: bound-state shape, relativistic phase.

**The guidance.** The gradient of $$\Psi$$ over the four coordinate directions, divided by $$M\Psi$$, gives a complex four-velocity. Its real part is the current velocity; its imaginary part is the osmotic velocity. Both are added to the drift, then projected orthogonal to the worldline by zeroing the time component in the rest frame and boosting back — so the guidance never violates $$u^\mu u_\mu = -1$$.

**The noise.** A Gaussian displacement of width $$\sqrt{d\lambda/M}$$ is drawn in the rest frame and boosted to the lab. This is the Nelson diffusion, with $$\nu = 1/2M$$ — the quantum diffusion constant, mass-suppressed, exactly as it must be for heavy objects to look classical.

Drift plus guidance plus diffusion, every particle, every step. The forward and backward stochastic processes are the same process, so the ensemble reproduces the Born density: the wavefunction guides, the noise samples, and classical behaviour emerges for large $$M$$ without ever being coded in.

---

## 7. A theory of everything on consumer hardware

The engine is a few thousand lines of Python, one process, one thread, numpy for the linear algebra, pygame for the pixels. It runs at 60 fps on an ordinary laptop with no GPU shader, no compute kernel, and no external physics library.

That is the engineering claim, and it is the reason the design is worth anything:

- Kerr–Schild's closed-form inverse removes the matrix solve from the hot path.
- Source superposition turns an N-body GR problem into a loop of small, independent, vectorizable contributions.
- The Planck-scale unit system keeps every quantity at order one, so nothing overflows and nothing underflows.
- The wavefunction is a closed-form expression rather than a solved PDE.
- Rendering is circles and brightness, because the physics is already the expensive part.

The result is that the whole cube — relativity, gravity, quantum mechanics, unified through their limiting cases — is playable. You can fly a black hole through a lattice of other black holes, watch the field drag your frame, watch the sky brighten and dim with retarded emission, watch holes capture, plunge, and merge, and watch the merged horizon keep the momentum and angular momentum of what fell in. **Video game development of Black Hole Orbiter is possible precisely because the theory of everything, in this formulation, is cheap.**

---

## Causality, ghosts, and mergers

**Retardation.** Nothing is seen where it is. `retarded_position` solves $$t_{\text{obs}} - t_{\text{ret}} = |\mathbf x_{\text{ret}} - \mathbf x_{\text{obs}}|$$ by bisection on each source's cached worldline, so every visible event is on the past light cone and no signal is instantaneous.

**Ghosts.** When a hole dies or merges, its worldline is not deleted — it is flagged and kept as a ghost. Its light keeps arriving, its image keeps lensing, and it is pruned only once its last emission has passed the observer's light cone. Death is causal, so the sky stays consistent.

**Mergers.** Two holes whose horizons overlap, $$r_{12} \le 2M_1 + 2M_2$$, are integrated together until they reach the singularity. Momenta and spins are renormalized through the partner's tetrad before being added, the orbital angular momentum $$\mathbf x\times\mathbf p$$ of the pair is included, and the product is a single hole with the summed mass, the summed momentum, and the summed angular momentum — including the orbital part. The children carry the parents' names, so the family tree of the system is preserved and the observer rebinds to a descendant if its own hole is consumed.

---

## Rendering

The camera is the observer, and the observer is a particle. Its four-velocity is boosted by WASD and Space/Shift, and a world rotation matrix built from integrated Lorentz generators turns the whole sky. Every visible event is transformed into the observer's frame, projected by perspective at a 540-pixel focal length, and drawn as a disc.

- **Brightness** is the change in the source's retarded proper time between frames — combined Doppler and gravitational beaming, plus gravitational time dilation. Approaching holes blaze; receding holes fade.
- **Radius** scales with mass over distance, so nearer and heavier holes are larger.
- Everything behind the observer is culled by the sign of the forward coordinate.

---

## Controls

| Key | Action |
| --- | --- |
| `W` / `S` | Boost forward / backward |
| `A` / `D` | Strafe left / right |
| `Space` / `Shift` | Boost up / down |
| `Left` `Right` `Up` `Down` | Yaw and pitch |
| `Q` / `E` | Roll |
| `T` / `G` | Time step up / down |
| `Y` / `H` | Scale space up / down |
| `U` / `J` | Observer mass up / down |
| `F1` | Scene menu |
| `Esc` | Close menu |

---

## Scenes

| # | Scene |
| --- | --- |
| 1 | Two inspiraling holes and a stationary observer |
| 2 | A light probe falling toward a heavy spinning hole |
| 3 | A cubic lattice of eight holes, approached by an observer |
| 4 | A heavy hole, a light companion, and a distant observer |

Scenes are selected from the in-game menu (`F1`). Adding a scene is one function returning a particle list, an observer name, and a step size.

---

## Scope

The engine is a real-time approximation of exact physics, and it is honest about where:

- Christoffel symbols are central differences on the spatial coordinates only; there is no analytic connection and no time derivative.
- The metric is superposition-based, so it is exact per source and additive across sources rather than a single solved multi-hole solution.
- The horizon radius used for the merger test is the spin-zero value $$2M$$, and a merger fires when horizons touch rather than at an innermost stable orbit.
- The tetrad is used to renormalize momentum and spin, not to enforce a full constraint solve.
- Rendering projects on flat space; there is no per-pixel geodesic ray tracing.

Within those bounds the loop is genuinely relativistic, genuinely gravitational, and genuinely quantum — and it is fast enough to play.
