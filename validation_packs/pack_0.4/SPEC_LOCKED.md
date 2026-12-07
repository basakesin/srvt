# SRVT v3.0.1 — Frozen Theoretical Specification

Oct 17, 2026 · @Furkan Kirik

## 1. Scope and status

v3.0.1 freezes the equations, boundary conditions, constants, model ladder, observation model, SRVT-DS formula and decision rules in this document. It is v3.0 plus the pre-implementation corrections logged in Section 15. Phase 0B may remove free parameters or reject models; it may not add mechanisms. Any change is a dated amendment (Section 15).

**Frozen now**

- A dynamic permissive support front A(x,t) replaces the static FAZ mask and raphe penalty of v2.
- Vessel–field exchange formulation: the φ equation, Π as solver parameter, Bi as reporting and inference candidate.
- Dimensionless field response with g\_ref(Π, δ\_V) normalisation; value-based rules read the Π-invariant field w₀.
- Tip motion is the vector sum of a persistent random direction (von Mises) and a field term.
- Model ladder M0 → MY-fixed → MY\* → Mη / MΠ → MηΠ, with MηΠ+V optional.
- Observation model, summary statistics, inference method and numeric go/no-go rules.
- Clinical commitments and the SRVT-DS formula: ROP-free reference conditioned on PMA and GA; SRVT-DS is never fitted to ROP data.

**Decided by Phase 0B (in silico)**

- Whether η, Bi, ℓ\_D, v\_A and λ\_b are identifiable under RetCam-like observation.
- Whether Bi replaces Π as the inference parameter, after the spherical-grid refinement test.
- Whether frontier statistics carry mechanism information or only the position of the support front.
- Whether persistence κ\_θ, the vasculogenic core (+V), differential growth or remodelling are opened.

**Decided by Phase −1 (real images)**

- The frontier quantile (Q90, Q95 or Q98) and the observation-nuisance ranges.

**Amendment rule.** Constants and corrections go to v3.0.x; a new mechanism or a removed model goes to v3.1, and only when V1–V10 or Phase 0B show a specific failure of the current model. Every amendment states date, change and reason. Code records the specification version it implements.

## 2. Domain, coordinates, growth and time

The model runs in material coordinates on a growing spherical cap; growth anchors the central retina and stretches the periphery.

**Domain.** The reference retina is a spherical cap of radius R₀, with material geodesic coordinate r ∈ \[0, r\_ora,0\] measured from the fovea and r\_ora,0 = R₀ Θ\_ora,0. The disc centre lies on the horizontal meridian at geodesic distance d\_DF from the fovea. R(t), d\_DF, r\_c, the width of σ and S(t) are fixed in V0 from published biometry; the physical ora position and the angular cap radius are derived, not separate inputs.

**Growth map.** Physical position x = F\_t(X). In v3.0-lite F\_t is radial about the fovea and isotropic in angle:

```latex
\rho(r,t) = r + \big(S(t)-1\big)\int_0^{r}\sigma(r')\,dr' ,\qquad \lambda_r=\frac{\partial \rho}{\partial r}=1+\big(S(t)-1\big)\,\sigma(r),\qquad \lambda_\theta=\frac{R(t)\,\sin\!\big(\rho/R(t)\big)}{R_0\,\sin\!\big(r/R_0\big)}
```

On the current sphere, angular position and the ora follow from the map:

```latex
\vartheta(r,t)=\frac{\rho(r,t)}{R(t)},\qquad L_{ora}(t)=\rho\big(r_{ora,0},t\big),\qquad \Theta_{ora}(t)=\frac{L_{ora}(t)}{R(t)}
```

R(t) is the ocular radius of curvature from biometry and S(t) the peripheral material stretch. Θ\_ora(t) is derived from them and never fitted separately, so ocular growth is not counted twice.

σ rises smoothly from 0 inside an anchored radius r\_c to 1 in the periphery, so the disc–fovea distance stays near constant while the periphery expands. S(t) follows the eye's growth curve. r\_c, the width of σ and S(t) are fixed in V0 from published axial-length and disc–fovea data. Angle-dependent growth, F\_t depending on θ, is the MG+A extension (H0 versus H1); the mesh below handles it without new equations.

**Physics on the growing domain.** The radial and circumferential stretches λ\_r and λ\_θ differ in general, so no single scalar factor can correct the operator. The simulation therefore runs on the physical surface: a triangulated spherical cap whose vertices are material points moved by F\_t. The Laplace–Beltrami operator is assembled from the current vertex positions (P1 finite elements), so the metric enters exactly. Tips carry barycentric material coordinates and move in physical units; ℓ\_D, v\_0, α and v\_A stay physical (mm, mm/day).

**Coordinates for statistics.**

- Level 1: disc-centred and scale-free (ratios, angles, shapes normalised by the eye's own median front radius). Always available.
- Level 2: normalised by the disc–fovea distance, only when the fovea is identifiable.
- Level 3: geodesic millimetres, only with axial length.

Simulations provide all three levels; a real image provides the levels its landmarks allow.

**Time.** Model time starts at vascular onset, T0 = 15 weeks PMA: t (days) = 7 × (PMA − 15). The step is Δt = 0.21 h in every model, Yoshimura's step, which the κ\_θ = 0 nesting requires. Step number = 800 × (PMA − 15): PMA 31 weeks = step 12,800; 37 weeks = 17,600; 40 weeks = 20,000.

**How GA enters.** The dynamics contain no birth event in v3.0. GA enters the clinical reference through a GA-conditioned population distribution of mechanistic parameters, p(θ | GA) (Section 13). A postnatal rate change at birth (one parameter) is a later extension, outside v3.0-lite.

## 3. Permissive support front A(x,t)

A tip can start a step only where A = 1 at its current position; A spreads from the disc by an Eden process that a foveal inhibitor slows and finally stops.

**Dynamics.** A is a binary lattice field. An empty site with at least one occupied neighbour (4-neighbour lattice in planar MY-fixed, mesh neighbours elsewhere) becomes occupied in one step with probability

```latex
P(x)=1-\exp\!\Big(-\,r_A(x,t)\,\big[1-C(x)\big]_{+}\,\Delta t\Big),\qquad C(x)=\exp\!\left[\frac{1-d_F(x)^2/\rho_{FAZ}^2}{\left(d_{inh}/\rho_{FAZ}\right)^2-1}\right]
```

d\_F is the geodesic distance to the foveal centre. C ≥ 1 inside ρ\_FAZ, so the FAZ never receives support and the support front detours round the fovea. This is Yoshimura's inhibitor with k\_i = 1. The rate r\_A does not depend on Δt; the step probability P follows from it consistently through the exponential form and stays in \[0, 1\]. MY-fixed keeps his per-step rule, P = p\_eden \[1 − C\]₊.

**Speed calibration.** The Eden front advances about c · r\_A Δt sites per step, with c ≈ 2.05 measured for this lattice rule (Appendix). v\_A is the effective physical front speed far from the fovea:

```latex
r_A(x,t)=\frac{v_A}{c\;\ell_e(x,t)}
```

ℓ\_e(x,t) is the mean current physical length of the mesh edges at site x, so v\_A stays uniform in physical units while the tissue grows. c is re-measured on the production mesh (V4).

**Fixed in v3.0-lite.** ρ\_FAZ = 0.438 mm; d\_inh = 2.63 mm; initial support disc of radius 0.876 mm round the disc centre; support allowed up to the ora. v\_A is free in every model except MY-fixed.

**Excluded in v3.0.** No feedback from vessels to A. No separate nasal–temporal speed parameter: asymmetry can arise only from disc eccentricity and the inhibitor.

## 4. Guidance field and vessel–field exchange

Tissue produces a normalised angiogenic signal φ; vessels do not produce it and take it up at relative rate Π. Π → 0 gives Yoshimura's additive field; Π → ∞ gives the absorbing boundary of DBM (Lichtenberg) and of v2.

**Field equation** (normalised, consumption q = 1):

```latex
\ell_D^{2}\,\nabla^{2}\phi\;-\;\big(1+\Pi\,c_V\big)\,\phi\;+\;\big(1-c_V\big)\;=\;0
```

c\_V(x) ∈ \[0, 1\] is the vessel area fraction of a grid cell; every cell a tip has visited stays vessel (no regression in v3.0). φ = 1 − w, where w is the oxygen-like field scaled to 1 at full vascularisation.

**Boundary condition.** ∇φ·n = 0 and ∇w₀·n = 0 at the ora: no signal crosses the domain edge. Yoshimura's periodic boundary is used only in the planar MY-fixed check. V1 compares this with φ = 1 at the ora; front statistics must agree within |SMD| < 0.1.

**Limits.** Π → 0: φ = 1 − qG ∗ c\_V, Yoshimura's linear sum of vessel sources. Π → ∞: φ = 0 on vessels, the Dirichlet absorber. Both limits are reached in absolute value, not only in shape (Appendix).

**Vessel representation.** Centre lines are rasterised as area fractions with a field-interaction support width w\_V = 0.0438 mm (Yoshimura's cell), capped at 1. w\_V is a regularisation scale of the vessel–field coupling, not a vessel diameter; observed diameters come from Section 8. The physics then does not depend on the mesh size.

**Exchange number.** Π is the solver parameter. The reported parameter, and the inference parameter if V2 passes on the spherical grid, is

```latex
\mathrm{Bi}=\frac{\Pi\,\delta_V}{2},\qquad \delta_V=\frac{w_{\mathrm{eff}}}{\ell_D},\qquad w_{\mathrm{eff}}=\int c_V\,dn
```

The integral runs across one vessel; δ\_V changes with ℓ\_D because w\_V is fixed. The normalised front response collapses on Bi across a fourfold range of δ\_V. With the frozen probe (Section 5) the front switches from stabilising to fingering near Bi ≈ 2; the crossover value depends on where the gradient is read (Appendix).

**Perfusion field for value rules.** Branching and migration inhibition read a Π-invariant field:

```latex
\ell_D^{2}\,\nabla^{2}w_0-w_0+c_V=0,\qquad \tilde w_0=w_0+w_{OD},\qquad w_{OD}=0.0581\,e^{-r_{OD}^2/\rho_{init}^2}
```

w\_OD is Yoshimura's disc supply in normalised units. Guidance uses ∇(φ − w\_OD), so the disc repels tips in every model. Reading value rules from w₀ is a deliberate orthogonalisation for identifiability, not a biological claim; Methods will say so. The single-field variant, rules on φ with a Π-matched threshold, is kept as a sensitivity model.

**Solver.** One P1 finite-element operator on the physical surface mesh for every model in the framework, solved by AMG-preconditioned conjugate gradients with warm start. Production mesh: mean edge ≤ 50 µm at 40 weeks (about 250,000 vertices); validation mesh: edge halved. The stiffness matrix is reassembled when edges have grown by more than 1%; in between, only its diagonal (Π c\_V) changes. The field is re-solved every k steps, k chosen in V8. Planar MY-fixed (V6) uses Yoshimura's exact kernel convolution; V8 shows the finite-element version reproduces it.

## 5. Tip-cell dynamics

Each tip moves by the vector sum of a persistent random direction and a field term, and branches with a hazard set by local perfusion.

**Velocity.**

```latex
\mathbf v_j=A(X_j)\,\xi\big(\tilde w_0(X_j)\big)\Big[\alpha\,\mathbf e_j+v_0\,\tilde g_j^{\,\eta}\,\boldsymbol\tau_j\Big],\qquad \boldsymbol\tau_j=\Gamma_{P_j\to X_j}\,\frac{\nabla\hat\phi(P_j)}{|\nabla\hat\phi(P_j)|},\qquad \tilde g_j=\frac{\ell_D\,|\nabla\hat\phi(P_j)|}{g_{\mathrm{ref}}(\Pi,\delta_V)}
```

```latex
P_j=\operatorname{Exp}_{X_j}\!\big(\delta_p\,\mathbf u_j\big),\qquad X_j(t+\Delta t)=\operatorname{Exp}_{X_j(t)}\!\big(\Delta t\,\mathbf v_j\big),\qquad \hat\phi=\phi-w_{OD}
```

Guidance is read at a probe P\_j, a geodesic distance δ\_p = 0.2 ℓ\_D ahead of the tip along its last movement direction u\_j; Γ carries the probe direction back to X\_j by parallel transport. The tip-cell gradient, Yoshimura's convention, does not converge with mesh refinement near absorbing vessels (Appendix), so it is kept only in the planar MY-fixed check; V8 tests the equivalence.

**Geodesic steps.** Every displacement on the sphere — tip step, probe and daughter placement — is an exponential-map step on the current surface. On the mesh, a tangent step followed by projection onto the surface counts as Exp: its error, of order δ²/R, stays below 10⁻³ mm for steps up to δ\_p (checked in V5).

**Random direction.** e\_j = (cos θ\_j, sin θ\_j) in an orthonormal frame of the tangent plane at X\_j, with θ\_j(t + Δt) = θ\_j(t) + Δθ and Δθ \~ VM(0, κ\_θ). When κ\_θ > 0, the previous direction is parallel-transported to the new position before the increment. κ\_θ = 0 gives a fresh uniform direction every step, exactly Yoshimura's rule. Persistence is ρ\_θ = I₁(κ\_θ)/I₀(κ\_θ); a Δt-sensitivity run matches ρ\_θ = exp(−Δt/τ\_p), the first circular moment only. v3.0-lite fixes κ\_θ = 0.

**Normalisation.** g\_ref(Π, δ\_V) is the median probe gradient ℓ\_D|∇φ| at the tips of a canonical flat front (vessel spacing 0.5 ℓ\_D, support width w\_V), tabulated on a two-dimensional grid of Π and δ\_V in V3. It cannot be reduced to Bi alone: in the source-like regime it scales with δ\_V (Appendix). v\_0 is then the speed scale, Π or Bi the front stability and η the nonlinearity. This is an orthogonalising reparameterisation: the effect of exchange on field magnitude is absorbed into v\_0. The absolute form v\_0|∇φ|^η is a secondary model for longitudinal data.

**Migration inhibition.** ξ = 1 when w̃₀ < w\_m, otherwise exp\[−(w̃₀ − w\_m)/k\_ξ\], with w\_m = 0.0581 and k\_ξ = 0.00774. These are Yoshimura's 15 and 2.0 divided by his kernel sum, 258.3.

**Branching.** Hazard λ\_b · h(d), with demand d = 1 − w̃₀ and h(d) = 1/(1 + exp\[−k\_b(d − d\_c)\]); d\_c = 0.9419 and k\_b = 439 (10–90% transition over 0.01 of w̃₀). The per-step probability is 1 − exp\[−λ\_b h(d) Δt\]: the hazard does not depend on Δt, and the step probability transforms consistently with it. MY-fixed keeps the hard rule: probability 0.0025 per step when w̃₀ < 0.0581. Branching does not check A, as in Yoshimura's code.

**Branch geometry.** The parent tip is replaced by two daughters X± = Exp\_Xj(δ\_b e±), with δ\_b = 0.0438 mm and e± tangent directions at angles θ₀ ± θ\_br/2 + ψ; θ₀ is the last movement direction and θ\_br = 72°. ψ \~ U(−(π/2 + θ\_br/2), π/2 + θ\_br/2) as in the code; the paper's narrower range is a sensitivity variant (Section 6).

**Initial state and fate.** Ten tips start equally spaced at ρ\_init = 0.438 mm from the disc centre. Tips never die or fuse, as in Yoshimura; they stop through ξ or through A = 0. A and ξ are read at the tip's current position, as in Yoshimura, so a step can overshoot the support edge by at most one step length (under 0.1 cell); rejecting such steps is a sensitivity variant.

## 6. MY-fixed: the Yoshimura-equivalent model

MY-fixed is Yoshimura's published mechanism with every value taken from his supplementary code (main-figure notebook). It is validated first in his planar setup, then ported to the sphere.

| Quantity | Code value | v3.0 symbol, normalised value | Physical equivalent (derived) |
| --- | --- | --- | --- |
| Grid and step | 1024² cells, dx 0.1, dt 0.01 | h, Δt | 43.8 µm per cell; 0.21 h per step |
| Duration | 20,000 steps | t\_end | 175 days (4200 h): PMA 15 → 40 weeks |
| Field range | d0/Du = 1 | ℓ\_D | 0.438 mm (0.40 mm on the paper's 4 mm scale) |
| Vessel source | u0 = 1 inside r0 = dx | w\_V (support width); kernel sum 258.3 | 0.0438 mm |
| Random step | α = 0.65 | α; κ\_θ = 0 | 0.325 mm/day, diffusive (RMS ≈ 0.4 mm over 175 days) |
| Chemotaxis | β = 0.055 | v\_0 from V3; η = 1; Π = 0 | 7.11 mm/day per unit ℓ\_D\|∇w₀\| |
| Migration inhibition | u\_m = 15, k\_ξ = 2.0 | w\_m = 0.0581; k\_ξ = 0.00774 | — |
| Branching | p = 0.0025 per step if u < 15 | λ\_b; hard threshold 0.0581 | 0.286/day |
| Branch geometry | θ\_br 72°, move-away 1 cell | θ\_br; δ\_b | 0.0438 mm |
| Support front | p\_eden 0.031 | v\_A | 0.155 mm/day nominal; 0.32 mm/day effective |
| Foveal inhibitor | faz\_R 10, inhibitor\_diff\_r 60 cells | ρ\_FAZ; d\_inh | 0.438 mm; 2.63 mm |
| Initial state | 10 tips at 10 cells; support disc 20 cells | N\_init; ρ\_init | 0.438 mm; 0.876 mm |
| Disc supply | u\_OD = 15 exp(−r²/ρ\_init²) | w\_OD | 0.0581 exp(−r²/ρ\_init²) |
| Domain | support mask 500 cells round the fovea; periodic field | — | radius 21.9 mm |

Physical equivalents follow from his scaling (OD–FAZ = 100 cells = 4.38 mm in the code; 20,000 steps = 4200 h); the authors do not report them.

**Code–paper difference.** In all 11 copies of the base code, the daughter offset ψ spans ±(π/2 + θ\_br/2) = ±126°. The paper states ±(π − θ\_br)/2 = ±54°. MY-fixed follows the code, which produced the published figures; the paper's range runs as a sensitivity variant in V6.

**Two-step validation.**

1. Planar (V6): his domain, kernel and constants. Pass = all six published phenotypes reproduced, and global-orientation and peri-FAZ verticality scores within the spread of his ten realisations.
   - superior and inferior temporal arcades
   - FAZ with a radially inward vessel pattern
   - horizontal vessel orientation on the nasal side
   - earlier support arrival nasally than temporally
   - a transient linear avascular area joining the FAZ and the temporal avascular area
   - a notch-like structure during development
2. Spherical port (V7): the same constants on the spherical cap, growth switched off. No published reference exists. Pass = within 3 mm of the fovea, |SMD| < 0.2 against the planar version for at least 90% of statistics.

## 7. Model ladder, hypotheses and priors

Six core models answer five questions in a fixed order; a seventh, optional model asks one more. v3.0-lite frees at most five biological parameters.

Each row adds one freedom to the model in its Compared-with column; the last column states the question that comparison answers.

| Model | Guidance field | η | Free biological parameters | Compared with | Question |
| --- | --- | --- | --- | --- | --- |
| M0, guidance-field-free null | none; radial drift at v\_0 | — | v\_A, λ\_b | MY\* | Is a guidance field needed? |
| MY-fixed | source-like (Π = 0) | 1 | none | MY\* | Do adult-tuned values transfer? (H0T) |
| MY\* | source-like (Π = 0) | 1 | ℓ\_D, v\_A, λ\_b | — | Reference for every mechanistic test |
| Mη | source-like (Π = 0) | free | ℓ\_D, v\_A, λ\_b, η | MY\* | Is a linear response enough? (H1a) |
| MΠ | exchange free | 1 | ℓ\_D, v\_A, λ\_b, Bi | MY\* | Source-like or absorber-like? (H1b) |
| MηΠ | exchange free | free | ℓ\_D, v\_A, λ\_b, η, Bi | Mη, MΠ | Are both needed? (H1c) |
| MηΠ+V, optional | exchange free | free | as MηΠ, plus R\_core | MηΠ | Does a central scaffold leave a trace? |

M0 is the guidance-field-free null: the field term is removed and tips drift away from the disc at v\_0 along the geodesic from the disc centre. It keeps the support front, the random direction, and w₀-based migration inhibition and branching; ℓ\_D enters only through w₀ and is fixed at 0.438 mm. Mη and MΠ are not nested in each other; both are nested in MηΠ.

**Mechanistic hypotheses**

- H0T (transfer): MY-fixed versus MY\*. Do adult-OCTA-tuned values describe preterm frontier images?
- H1a (response): MY\* versus Mη. Is the linear field response (η = 1) enough?
- H1b (exchange): MY\* versus MΠ. Is a source-like field enough, or do vessels act as absorbers? This is the matured Lichtenberg hypothesis.
- H1c: Mη and MΠ versus MηΠ. Are both generalisations needed?
- H2 (in silico): frontier-stage snapshots (PMA 31–37 weeks) carry more information on η, Bi and ℓ\_D than the 40-week endpoint.
- HA (masking, reported): frontier statistics inform v\_A rather than η or Bi.

**Priors (v3.0-lite)**

| Parameter | Prior | MY-fixed value | Free in |
| --- | --- | --- | --- |
| Bi, exchange number | log₁₀ Bi \~ U(−2, 2) | → 0 (Π = 0) | MΠ, MηΠ |
| η, response exponent | ln η \~ U(ln ⅓, ln 3) | 1 | Mη, MηΠ |
| ℓ\_D, interaction length (mm) | ln ℓ\_D \~ U(ln 0.30, ln 2.0); lower bound set by mesh resolution, may rise in V8 | 0.438 | MY\* and above |
| v\_A, support-front speed (mm/day) | ln v\_A \~ U(ln 0.05, ln 0.6) | 0.32 | M0, MY\* and above |
| λ\_b, maximum branching hazard (/day) | ln λ\_b \~ U(ln 0.05, ln 1.5) | 0.286 | M0, MY\* and above |
| R\_core, vasculogenic core (mm) | U(0, 6) | — | MηΠ+V only |

All other constants are fixed as in Sections 3–6; observation priors are in Section 8. Opened only after Phase 0B: κ\_θ, angle-dependent growth (MG+A) and remodelling (MGR).

## 8. Observation model

Each simulated retina becomes a RetCam-like vessel mask and passes through the same frontier and network algorithms as a real segmentation mask.

1. **Diameters.** Murray assignment on the tip tree, γ = 3, terminal diameter 0.008 mm; both fixed.
2. **Projection.** A device map P\_device from the retinal surface to the camera plane. Until Phase −1 calibrates it geometrically on real images, an azimuthal-equidistant surrogate centred between disc and fovea, half-field Θ\_F, stands in; this is observation-model calibration, not a change of mechanism. Nasal, temporal, superior and inferior views are composited when Phase −1 shows they exist. Image size and Θ\_F follow the device (open item: RetCam model and resolution).
3. **Detection.** A vessel of diameter d is visible with probability Φ\[(d − d\_min(ε)) / (0.25 d\_min(ε))\], where d\_min(ε) = d\_min (1 + a\_ε ε²) and ε is the normalised distance from the image centre.
4. **Blur and binarisation.** Gaussian PSF of width σ\_psf, then the binarisation used for real masks.

| Nuisance | Prior (narrowed after Phase −1) |
| --- | --- |
| d\_min, detection threshold (mm) | U(0.020, 0.080) |
| a\_ε, eccentricity fall-off | U(0, 1) |
| σ\_psf, blur (pixels) | U(0.5, 2.0) |
| Θ\_F, half-field | device range (open item) |

Real images are segmented by a locally trained model; HVDROPDB serves only for pre-training and benchmarking (its RetCam vessel Dice is 0.52). Segmentation errors beyond detection and blur are not simulated; Phase −1 measures them.

## 9. Summary statistics

Statistics fall into three domains — frontier, interior network and posterior pole — so that every piece of information can be traced to its source.

**Frontier, T\_front**

- r\_f(θ): quantile Q of visible-vessel radii from the disc in 36 sectors of 10°. Q ∈ {0.90, 0.95, 0.98} until Phase −1 fixes one.
- Extent: median r\_f, at Level 1 (scale-free), Level 2 (disc–fovea units) or Level 3 (mm).
- Nasal/temporal ratio of r\_f: a phenotype descriptor, never a calibration target.
- Shape: Fourier amplitudes a\_k/a₀ of r\_f(θ) for k = 1–6; notch index = largest negative residual from the 3-sector smoothed front.
- Fine roughness: variance of r\_f in 2° sectors about the 10° front.
- Front width: Q95 minus Q50 radius per sector.
- Density–front relation: Spearman correlation, across sectors, between vessel density in a band 5–15% of the median front radius behind the front and the front residual. Its sign is predicted to differ between source-like and absorber-like exchange (Appendix).

**Interior network, T\_int** (v2 statistics that a combined vessel mask supports)

- Junction density, endpoint density, segment length (median and CV) and tortuosity, by annulus.
- Bifurcation-angle distribution and intervascular gap CV.
- Box-counting dimension, flagged as observation-sensitive: it tracked d\_min in v2 (r = 0.59).

**Posterior pole, T\_post**

- Arcade opening and vertical facing; temporal horizontal raphe gap; FAZ area when the fovea is visible.

**Rules.** Phase −1 picks Q by test–retest and inter-grader agreement, and it is then frozen. A statistic whose production-mesh and validation-mesh values differ by |SMD| ≥ 0.2 is dropped or computed on the validation mesh.

## 10. Inference, multi-fidelity design and go/no-go

ABC random forests estimate parameters and choose models; the simulation bank grows in three stages, each opened only by numeric criteria.

**Method.** ABC-RF regression per parameter (500 trees, minimum leaf 5, cross-validation grouped by parameter vector) and ABC-RF model choice across the ladder. PMA at observation is a known input. Outputs: posterior mean, 90% interval, posterior SD / prior SD, coverage, detection AUC (upper versus lower prior third), model-choice error and the posterior correlation of η and Bi. Information by domain = the same metrics computed from T\_front only, T\_int only and all statistics.

Each gate is judged on the stage before it. Pilot A runs M0 and MY-fixed with 100 seeds each and the four other models with 250 scrambled-Sobol points each, observed at PMA 31, 33, 35, 37 and 40 weeks; Pilot B adds a second seed to 15% of vectors.

**Gate A**, all of: V0–V10 passed; model-choice error < 0.35 for MY\* against Mη or MΠ; in MηΠ, posterior SD / prior SD ≤ 0.80 for η or Bi; median absolute posterior correlation of η and Bi < 0.8.

**Gate B**, for η or Bi, all of: posterior SD / prior SD ≤ 0.70; detection AUC ≥ 0.80; 90% coverage between 0.85 and 0.95.

**Resolution check** (full bank): 50 vectors rerun on the validation mesh; pass if |SMD| < 0.2 for at least 90% of statistics.

**If Gate B fails.** When neither η nor Bi passes, H1 is reported as not testable under RetCam-like observation. The mechanistic arm keeps only the identified parameters. The clinical arm continues with the generative reference and the GAMLSS comparator, because it needs predictive adequacy, not identifiability.

**Reported analyses, not gates.** SD ratio ≤ 0.50 is reported as strong identifiability. H2 compares SD ratios from frontier snapshots with the 40-week endpoint. HA compares the SD ratio of v\_A with those of η and Bi using T\_front only.

## 11. Verification tests before any bank

V0–V10 must pass before Pilot A; V11 is optional. Planar results so far are in the Appendix.

| ID | Test | Pass criterion | Status |
| --- | --- | --- | --- |
| V0 | Literature constants and growth geometry | R(t), d\_DF, r\_c, σ(r), S(t) and RetCam device values fixed with a citation each; L\_ora(t) and Θ\_ora(t) derived from the growth map and recorded in the amendment log; the derived disc–fovea distance agrees with published values | Not started |
| V1 | Field limits and identity | φ = 1 − w to < 10⁻¹⁰; additive (Π = 10⁻³) and Dirichlet (Π = 10⁴) limits within 1% in absolute value; Neumann versus φ = 1 at the ora within \|SMD\| < 0.1; planar limits passed, mesh solver pending | In progress |
| V2 | Exchange-number invariance | Bi\_c within ±15% across two mesh sizes and two vessel representations; normalised response collapses on Bi across δ\_V; planar checks passed | In progress |
| V3 | g\_ref(Π, δ\_V) and v\_0 | g\_ref tabulated on at least 20 Π × 8 δ\_V values covering the priors; v\_0 reproduces β exactly at Π = 0, η = 1 | Not started |
| V4 | Support-front calibration | c measured on the production mesh; v\_A uniform within 5% across eccentricity and during growth; with the inhibitor off, sector-to-sector CV of front speed < 5% (no mesh-induced direction); planar c = 2.05 | In progress |
| V5 | Random direction | Mean displacement of 10⁴ field-free tips within 3 SE of zero; κ\_θ = 0 indistinguishable from i.i.d. uniform directions; tangent step plus projection within 10⁻³ mm of the exponential map | Not started |
| V6 | MY-fixed, planar | Six phenotypes reproduced; orientation and verticality scores within his realisation spread; paper ψ range run as sensitivity | Not started |
| V7 | Spherical port | Growth off, within 3 mm of the fovea: \|SMD\| < 0.2 for at least 90% of statistics | Not started |
| V8 | Solver | Finite-element MY-fixed with probe guidance reproduces the kernel, tip-cell version (\|SMD\| < 0.2); update interval k = largest with < 0.1 SD change against k = 1; the ℓ\_D lower bound passes the production versus validation mesh check | Not started |
| V9 | Value-rule invariance | At fixed geometry, ξ and branching identical across Π | Not started |
| V10 | Reproducibility | Same seed gives the same statistics on Linux and Windows to 10⁻⁶ relative, or \|SMD\| < 0.05 | Not started |
| V11 | CPU/GPU benchmark (optional) | GPU path adopted only if at least 3× faster end to end | Not started |

## 12. Compute plan

The code is cluster-ready from the start: independent shards, one output file per simulation, restart without loss.

- **Command.** Every run is addressed by model, first parameter-vector index, number of vectors, seed, resolution and output folder (for example `--model MetaPi --start-law 0 --n-laws 50 --seed 2026 --res 512 --output bank/`).
- **Output.** One file per simulation: parameters, seed, model, code and specification version, statistics, compressed mask. A restart skips finished IDs; a merge step builds the bank table. A crash loses only the simulations running at that moment.
- **Workers.** One process per worker, one thread each; thread variables are set before numpy loads. The first night on the laptop measures 4, 6, 8 and 10 workers and keeps the fastest.
- **Windows 11.** Spawn-safe entry point; sleep off on mains power; best-performance mode; Windows Update restarts paused during runs. A pinned environment file and a single command.

**Hardware stages**

1. This workspace (2-core Xeon, no GPU): specification, code, V1–V10, MY-fixed, a 50-run Pilot A dry run.
2. Laptop (i7-12650H, 32 GB RAM, RTX 3050 4 GB, Windows 11): Pilot A (estimated one night) and Pilot B (several nights).
3. Institutional 32–64 vCPU server or rented cloud CPU: the full bank, only after Gate B.

Estimates come from benchmarks in this workspace: field update at 1024² took 16–24 ms per step; one exchange solve took 0.31 s at 512² and 1.45 s at 1024². They are re-measured on the real code before any bank. The GPU is used only if V11 shows a gain.

## 13. Clinical analysis commitments

The clinical arm tests whether SRVT-DS adds prognostic information beyond routine variables and beyond a simple empirical normative score.

- **Reference.** RetCam exams of preterm infants who never developed ROP, conditioned on PMA and GA, and on BW when available. GA enters through p(θ | GA). Calibration is cross-fitted; SRVT-DS is reported on a 0–100 scale with domain scores and a polar deviation map.
- **Never fitted to ROP data.** ROP eyes are scored, never used to train the reference.
- **Primary endpoint (H4).** Future type-1 ROP, landmark at the first-exam window. Base model: GA + BW + PMA + vascular extent; extended model adds SRVT-DS. Metrics: ΔAUC with confidence interval, calibration slope and intercept, Brier score, likelihood-ratio test, decision-curve net benefit. Both eyes enter with infant-level clustering. The minimum event count is fixed in the statistical analysis plan after the data inventory.
- **Secondary.** Time to type-1 ROP if events allow. Cross-sectional ROP severity, with a sensitivity analysis that masks the ridge and front band.
- **H3** (ROP eyes deviate more at diagnosis) is a positive control only. **H5** (eyes without ROP at the landmark) is a key secondary hypothesis, contingent on events.
- **Empirical comparator.** A GAMLSS feature-wise reference with identical features, conditioning, ROP-free training cohort and multivariate aggregation. If SRVT-DS adds nothing over it, that is reported.
- **Other comparators.** Clinical plus category, zone and stage, vascular extent, hand-crafted tortuosity and dilation. Algorithmic VSS only if it becomes available.
- **Phase −1 gate.** Before any clinical inference: two graders, 20–30 ROP-free exams, inter-grader and test–retest agreement on r\_f(θ) against pre-specified thresholds; Q chosen and frozen.
- **Benchmarks, not targets.** NERV/TERV (Nayak 2026) and RAL/AVR (Sutter 2026) come from stage-positive eyes; they validate ROP phenotypes and never calibrate the normal model.

**SRVT-DS definition (frozen).**

1. **Reference draws.** For eye i with covariates c\_i (PMA, GA, BW, and axial length when available), draw θ from the population distribution p(θ | GA, BW) fitted on ROP-free training eyes, and imaging nuisances from their fitted distribution. Simulate to PMA\_i and observe M = 2000 replicate feature vectors. The eye's own posterior is never used, so the reference cannot absorb its deviation.
2. **Marginal scores.**

```latex
p_{ij}=\frac{\#\{m:\,T^{\mathrm{rep}}_{mj}\le T^{\mathrm{obs}}_{ij}\}+0.5}{M+1},\qquad z_{ij}=\Phi^{-1}\!\left(p_{ij}\right)
```

3. **Distance on the observed features.** O\_i is the set of k\_i features measurable in that eye. Σ is the Ledoit–Wolf covariance of the training-fold ROP-free z-scores and Σ\_OO its sub-matrix. The χ² transform keeps eyes with different missing features on one scale.

```latex
D_i^{2}=z_{i,O}^{\top}\,\Sigma_{OO}^{-1}\,z_{i,O},\qquad u_i=F_{\chi^{2}_{k_i}}\!\left(D_i^{2}\right),\qquad \mathrm{SRVT\text{-}DS}_i=100\,F_0\!\left(u_i\right)
```

4. **Calibration.** F₀ is the empirical distribution of out-of-fold u in ROP-free eyes.
5. **Domain scores and map.** Steps 3–4 on the frontier, interior and posterior-pole features give SRVT\_front, SRVT\_int and SRVT\_post. The polar map is z\_f(θ), the step-2 score of r\_f(θ) in each sector.
6. **GAMLSS comparator.** GAMLSS conditional distributions replace steps 1–2; steps 3–5 are identical, so only the reference differs.

**Folds.** Cross-fitting uses K = 10 folds by infant (K = 5 if fewer than 100 infants). All images and both eyes of an infant stay in one fold.

**Population model.** ψ in p(θ | GA, BW; ψ) is fitted directly to the ROP-free training fold, so that the population predictive p(Y\_noROP | GA, BW; ψ) matches the observed features. Individual posteriors are not averaged: individual parameter identifiability is not required, population predictive identifiability is. The algorithm (hierarchical ABC, neural posterior estimation or minimum-distance fitting) is chosen after Phase 0B.

Before any clinical use the chosen fit passes two pre-specified checks:

1. Synthetic recovery: on a simulated ROP-free population with known ψ, held-out 90% predictive intervals cover 85–95% of eyes.
2. Real held-out folds: 90% predictive intervals cover 85–95% of ROP-free eyes for at least 80% of features.

## 14. Appendix: pre-check evidence

All numbers below were computed on planar test grids before freezing; scripts are in retina\_lichtenberg/v3\_checks and results in key\_numbers.txt.

**A1. Exchange field**

| Check | Result |
| --- | --- |
| φ = 1 − w identity | maximum error 2.2 × 10⁻¹³ at Π = 0.01, 30 and 3000 |
| Additive limit, Π = 10⁻³ | maximum \|w − additive field\| = 0.0001 |
| Dirichlet limit, Π = 10⁴ | maximum \|w − Dirichlet field\| = 0.009 |
| Unnormalised amplitude | vanishes at Π → 0 with u\_b fixed, and at Π → ∞ with J = κu\_b fixed (about 10⁻⁴) |
| Crossover Bi\_c | probe 0.1 ℓ\_D: 0.51 (h 0.05 ℓ\_D, 1-cell strip); 0.61–0.62 (h 0.025 ℓ\_D, strips); 0.62–0.67 (Gaussian centre lines) |

**A1b. Read-out point, support width and refinement** (v3.0.1 checks)

| Check | Result |
| --- | --- |
| g\_ref across δ\_V = 0.025–0.10 at matched Bi (probe 0.2 ℓ\_D) | CV 0.25–0.39 for Bi ≤ 0.03, where g\_ref scales with δ\_V; 0.01–0.05 for Bi ≥ 0.3 |
| Normalised response R at matched Bi across δ\_V | spread ≤ 0.011; R runs from 0.91 (source-like) to 1.11–1.14 (absorber) at spacing 0.5 ℓ\_D |
| Crossover Bi\_c by read-out point | tip cell 0.14–0.19; probe 0.1 ℓ\_D 0.51–0.67; probe 0.2 ℓ\_D (frozen) about 2 |
| Absorber limit under refinement, h = 0.05 / 0.025 / 0.0125 ℓ\_D | tip-cell g\_ref 1.05 / 1.27 / 1.55, no convergence; probe g\_ref 1.11 / 1.04 / 1.02 |

**A2. Front behaviour at vessel spacings 0.25 / 0.5 / 1.0 ℓ\_D (probe 0.1 ℓ\_D ahead)**

| Quantity | Source-like (Π → 0) | Absorber (Dirichlet) |
| --- | --- | --- |
| Stability ratio R, protruding tip / flat tips | 0.89 / 0.95 / 0.98 | 1.36 / 1.23 / 1.10 |
| Flat-front gradient ℓ\_D\|∇w\| | 0.095 / 0.051 / 0.032 | 0.97 / 1.12 / 1.38 |
| φ at the tip | 0.90 / 0.95 / 0.97 | 0.006 / 0.009 / 0.013 |

R < 1 flattens the front and R > 1 makes it finger. The gradient rises with density in the source-like limit and falls with it in the absorber limit; this opposite sign motivates the density–front statistic.

**A3. Yoshimura-derived and planning values**

| Quantity | Value |
| --- | --- |
| Eden lattice factor c | 2.05 (2.04 from area radius, 2.06 from sector maximum) |
| Support-front speed | 0.14–0.16 mm/day nominal; 0.29–0.32 mm/day effective |
| u\_branch relative to full vascularisation | 0.058 (kernel sum 258.3), about 1.3 mm/mm² path density |
| AR(1) on the absolute heading, ε \~ N(0, 1) | mean cos θ = 0.61 (ρ = 0) and 0.51 (ρ = 0.5): a spurious drift, hence von Mises increments |
| Phase −1 precision, two graders, ICC 0.80 | 95% CI 0.56–0.92 (n = 20), 0.62–0.90 (n = 30), 0.67–0.88 (n = 50) |

**Sources.** Yoshimura et al., Transl Vis Sci Technol 2026;15(3):1, and its supplementary code. Nayak et al. 2026. Sutter et al. 2026. Agrawal et al., Data in Brief 2024;52:109839 (HVDROPDB). Springer and Hendrickson, Vis Neurosci 2004. Hughes et al., Invest Ophthalmol Vis Sci 2000.

## 15. Amendment log

v3.0.1 is frozen; the numeric items below remain open and close by amendment v3.0.2 without changing any mechanism.

| Version | Date | Change | Reason |
| --- | --- | --- | --- |
| v3.0.1 | 2026-10-17 | Physical-surface mesh with exact metric; no-flux ora boundary; g\_ref(Π, δ\_V) and probe read-out; ℓ\_D lower bound 0.30 mm; text tables for ladder and gates; SRVT-DS formula; device projection as surrogate; M0 renamed; bounded support probability; support-width term; infant-level folds; geodesic steps; rate-to-probability rules; population-level reference fitting; mesh isotropy check; R(t), S(t) and Θ\_ora made non-redundant | Second and third review rounds; refinement checks (Appendix A1b); final geometry correction |
| v3.0 | 2026-10-17 | Specification frozen | Theory exploration closed after four review rounds and the planar pre-checks |

**Open numerical items for v3.0.2**

- [ ] R(t), d\_DF, r\_c, the width of σ and S(t) from published biometry, with citations; L\_ora(t) and Θ\_ora(t) derived and tabulated, not specified separately (V0).
- [ ] RetCam model, image size and half-field Θ\_F (V0); geometric calibration of P\_device in Phase −1.
- [ ] Two-dimensional g\_ref(Π, δ\_V) table and the value of v\_0 (V3).
- [ ] Eden factor c on the production mesh (V4).
- [ ] Final ℓ\_D lower bound from the mesh check (V8).
- [ ] Frontier quantile Q, after Phase −1.
