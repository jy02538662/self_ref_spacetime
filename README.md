# Self-Referential Spacetime — Numerical Closure Tests

[![Python](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](#)
[![numpy](https://img.shields.io/badge/numpy-%3E%3D1.24-green.svg)](requirements.txt)
[![scipy](https://img.shields.io/badge/scipy-%3E%3D1.10-green.svg)](requirements.txt)

A collection of falsifiable numerical experiments for the **self-referential spacetime**: how a Hermitian coupling matrix D (D_ij = D_ji*) reads out distance, signature, topology, spatial dimension, and the quantum skeleton.

> **Entry point**: the full map of the theory — all 93 Zenodo records and the six code repositories — is the [Quantum Tide Theory 3.0 Preprint Navigation Guide](https://doi.org/10.5281/zenodo.25871357) (DOI 10.5281/zenodo.25871357).

> **Status**: research prototype / **frozen** (until ~2026-11). The numerics are reproducible computational evidence, **not** completed physics proofs; no claim of proving 3+1.  
> **Contact**: Chao Wang  · 1186306891@qq.com  
> **Theory**: the Quantum Tide Theory 3.0 — see the Preprint Navigation Guide linked above.  
> **Formula convention (GitHub-safe)**: prose and tables use Unicode/ASCII; key formulas use standalone `$$` blocks only. **Inline `$...$` is banned** (GitHub/some previews garble entire lines).

**Data convention**: below, "archived data" is always taken from the in-repo `experiments/*_last_run.json` (re-running overwrites). Entries without json are marked "documentation record / needs re-run".

---

## Theory background (three minutes)

The narrow proposition: given a Hermitian D, can one gate out, with a single set of numerical gates, geometric distance, Lorentz signature, topological charge, and the quantization skeleton — without presupposing 3+1 coordinates?

Minimal action (ring-target distance L_ij; d_ij = shortest path with edge length 1/|D_ij|):

$$
S = \mathrm{Tr}(D^{2}) + \lambda \sum_{i \lt j} (d_{ij} - L_{ij})^{2}
$$

Later probes: flux, Tr(D⁴), Dirac, Hopf / Jones / entanglement entropy. The code answers falsifiable numerical questions, not "the spacetime formula has been derived".

## Five-minute start

**1) Smoke test**

```bash
cd self_ref_spacetime
pip install -r requirements.txt
python -m tests.test_distance
python -m experiments.exp1_ring_neighbor
```

Expected: in `exp1_last_run.json`, the `summary.pass`-related fields show ~3/8 seeds falling into the ring basin.

**2) The core negative result: signature ≠ imaginary phase**

```bash
python -m experiments.exp2_phase_from_D4
python -m experiments.exp3_directed_signature
```

Exp2 fails (Tr(D⁴) is phase-blind); Exp3 passes (the signature needs Dirac / directed structure).

**3) When comparing with papers, read first**

| Purpose | Entry |
|------|------|
| Overall verdicts + archived numbers | [Gate board](#gate-board) |
| Per-experiment detailed tables | [Experimental data](#experimental-data) |
| Paper formulas / long derivations | the companion derivation notes or the paper PDFs (this README is not a lecture) |

---

## Gate board

Verdicts follow the script logic; **numbers follow `*_last_run.json`**.

| Gate | Script | Verdict | Key archived numbers |
|------|------|------|----------------|
| Exp1 ring neighbor | `exp1_ring_neighbor` | **pass** | 3/8 ring basins; best S≈11.903, geo≈0.00313, hit=1.0 |
| Exp2 Tr(D⁴) | `exp2_phase_from_D4` | **fail** | all 5 patterns TrD4 = 36.0; free not better than real |
| Exp3 Dirac signature | `exp3_directed_signature` | **pass** | Euclidean n_neg=0; Lorentzian n_pos=n_neg=48, indefinite |
| Exp4 JR | `exp4_jackiw_rebbi` | **pass** | uniform: 0 zero modes; domain wall: 2 zero modes, E_min≈9e-18 |
| Exp5 Chern | `exp5_chern` | **pass** | Chern≈8 → 16 zero modes |
| Exp1 v2 flux | `exp1_v2_flux` | **pass (negative leaning)** | μ=0→10: flux 9.35→1e-7; still not a real matrix; π-frac≈0.3–0.44 |
| Exp1 v3 curvature | `exp1_v3_flux_compare` | **pass** | sin→Z₂; wilson→0; cos→quarter_frac=1 |
| Exp1 v4 MCMC | `exp1_v4_mcmc` | **negative** | β↑ flux↓; at β=10 π-frac≈0.51; accept≈0.001 (insufficient thermalization) |
| Trace anomaly | `exp_trace_anomaly` | **boundary/negative** | 0-dim matrices: g≠0 has a slope, but it is not the spacetime RG trace anomaly |
| Quantization self-ref | `exp_quantization_selfref` | **pass** | [X,P]≠0; min break=ε²=0.25; collapse 0.346→1.0 |
| Space·warm/clean | `exp_space_3d` (clean/warm) | **pass** | n=27: hit_top6=1.0, geo≈9.8e-4 |
| Space·cold random | `exp_space_3d` | local minima | mean hit≈0.73 |
| Space·anneal | `exp_space_3d_anneal` | improved, not clean | mean hit≈0.82, best≈0.90 |
| Space·cold-start pure TrD² | `exp_cold_start` | **negative** | TrD2→~0; spectral dimension collapses |
| Pure-trace selects dimension | `exp_pure_spectral` | **negative** | degree-constrained solutions collapse; modulus term prefers dimers over rings; Tr(D⁴) identity err=0 |
| Pure-trace·lock 4-reg+curvature | `exp_pure_spectral_4reg` | **positive** | cold start spontaneously gives the toroidal 3×3 + π flux |
| **Structure-selection gate · self-referential modulus locking** | `exp_structure_gate_proof` | **positive (global optimum proved)** | equal moduli (a corollary of no-external-observer) → the Tr(D⁴) modulus term Nd(2d-1)r⁴ degenerates to the constant 448 → only the 4-cycle holonomy selects π flux; flipping the 8 non-retractable loops too (24 loops all π) → Tr(D⁴)=**256**; **rigorous global optimum**: Tr(D⁴)≥Nd²=256 (Cauchy–Schwarz), attained by the fully frustrated 4×4 torus (all eigenvalues ±2, D²=4I) → no exhaustive search needed. Uniqueness of the attaining graph (classification of W(16,4)) open |
| Pure-trace·global optimum | `exp_pure_spectral_anneal` | **positive** | warm start 5/5 to toroidal; basinhopping hits; toroidal S=−71.1 global optimum |
| Pure-trace·spectral dim vs N | `exp_pure_spectral_dim16` | **corrected** | spectral dimension uses the Laplacian (not D²); approaches 2 as N grows |
| π-flux zero modes | `exp_pi_flux_dirac` | **positive** | 4 isolated Dirac points: zero modes 4/0 alternating (N≡0 mod 4→4, N≡2 mod 4→0); without flux the Fermi surface is 2N−2 |
| π-flux mass | `exp_pi_flux_mass` | **positive** | staggered mass m → gap = m exactly |
| π-flux topology | `exp_pi_flux_chern3/4` (+`edge`) | **negative** | Chern number identically 0 (dₓ=2cos²kₓ≥0); 0 edge states; t2 fractional Chern 0.36–0.70 (semimetal) |
| Entanglement·area law | `exp_toroidal_area_law` | **positive** | toroidal+π-flux obeys the area law S~l^1.15; random graphs the volume law |
| Linking 2D/3D | `exp_linking_2d_3d` | **positive** | Gauss linking number 2D=0, 3D (Hopf)=±1 (linking lives only in 3D) |
| Self-ref π flux | `exp_pure_spectral_selfref` | **positive** | the pure-trace Mexican hat (no curvature term) naturally produces π flux 0.5 — self-reference (the fracture) generates curvature, not by design |
| Tr(D⁶)/Tr(D⁸) | `exp_pure_spectral_selfref2` | **negative** | longer closed strings also do not select dimension (spectral dim 0.2–0.3) |
| SU(2) pure trace | `exp_pure_spectral_su2` | **negative** | each edge = 2×2 Hermitian matrix (the minimal breaking unit) prefers the complete graph, no dimension selection |
| Spectral k2 degeneracy (Exp7) | `exp7_k2_degeneracy` | **neg (random phase) / pos (π-flux even size)** | random phase→no k2 (GUE all singlets); π-flux N=16/36/64 self-dual (T²=−1, J-verification ~0), N=9/25/49 not; pure torus/random phase never self-dual |
| Spectral k2 staggered mass | `exp7_k2_staggered_mass` | **positive** | Semenoff mass preserves T²=−1 (self-dual throughout, Kramers intrinsic); N=36 with no zero modes still self-dual; E=±√(m²+E₀²) verified exactly; but the 4-fold degeneracy of ±2 cannot be lifted (needs C₄ breaking) |
| Spectral k2 break C₄ | `exp7_k2_break_c4` | **positive (pure k=2 needs both)** | anisotropy t_y=1+ε: ±2(4) splits into ±2t_x(2)+±2t_y(2), formula E=±√((2t_y cos kx)²+(2t_x cos ky)²) verified exactly; but the 0(4) Dirac point does not split → **pure k=2 = C₄ breaking + staggered mass, both** |
| Spectral k2 spontaneous vs hand-put | `exp7_k2_spontaneous` | **positive (hand-put = diagnostic)** | the Mexican hat has curvature >0 at the symmetric point (anisotropy +260, mass +92) → breaking C₄/adding mass are both **hand-put**; but the π-flux reward ∝t_x²t_y² locks isotropy → **T²=−1 spontaneous, the cleanup hand-put (diagnostic)** |
| Spectral k2 full SU(2) algebra | `exp7_k2_su2_algebra` | **positive (automatic theorem)** | Kramers ⟹ spin-1/2 SU(2) algebra (J_i=V⨁σ_i/2V†, four verifications ~1e-15, J²=3/4, J_z=±1/2); the formal/emergent (pseudospin, dense) is not physical/input; the gate narrows to uniqueness |
| Uniqueness (route 1) | `exp7_k2_uniqueness` | **positive (by a pushed theorem)** | the signature (γ⁰) and SU(2) (J₀) are two faces of the same object [[0,1],[-1,0]] — the unique minimal realization of "directed distinction" (J²=−I) (a=±1); narrowed to "directed ⟹ antisymmetric" |
| S²→Hopf→three dimensions | `exp7_k2_hopf` | **positive (standard topology attached)** | SU(2)≅S³ (quaternions) → fracture→S² (Hopf map) → Hopf charge (π₃(S²)=ℤ) → only in 3D; three dimensions built into SU(2)≅S³ |
| Clifford algebra / spin connection | `exp7_k2_clifford` | **positive (gap 1 located)** | directed distinction + SU(2)≅S³ → 4×4 Dirac, Clifford signature −+++ error 0; 2×2 cannot fit Cl(3,1) → the rope = "2×2→4×4" (the spin-geometry bridge) |
| Spin connection 2×2→4×4 spontaneous | `exp7_k2_chiral` | **positive (gap 1 opened)** | the π-flux D spontaneously carries chirality Γ (bipartite, spectrum ±E error ~1e-15) + Kramers T²=−1 → AZ combination = DIII class = 4×4 Dirac; zero-mode quadruple = 2 chiral × 2 Kramers; the Dirac-type J (ΓJ=−JΓ) constructed with error ~1e-15. Next gate = welding into a gauge-covariant ω_μ |
| Algebra A·first-order condition | `exp_algebra_A_firstorder` / `_bimodule` / `_edgespace` | **positive (three theorems + full scan)** | ① equal moduli = no-preferred-direction (S_N transitivity ⟹ constant); ② the first-order condition ⟹ diagonal commutative A on a connected graph is trivial ([[D,a],b]ᵢⱼ=Dᵢⱼ(aⱼ-aᵢ)(bⱼ-bᵢ)); ③ M_N ⟹ D=0. Full numerical spectrum: A=ℂ^16 34 violations, A=M_16 322 violations, A=ℂ trivial 0; the bimodule J=K degenerates to one-sided, J=T (Kramers) incompatible with the point algebra; path-algebra embedding kills the vertices → D=0; all four candidates for the edge space ∂+∂* die ⟹ **the standard first-order condition has no solution for the discrete relation; the unique way out = the Standard-Model finite part (A=ℂ⊕ℍ⊕M₃ + charge conjugation J)** |
| Spin connection·route 1 | `exp_spin_connection_lattice` / `_localJ` / `exp_pi_flux_3D` | **positive (gauge law verified + distinction + framework assault + S² order parameter + 3D)** | framework connection Uᵢⱼ=gᵢgⱼ⁻¹: lattice gauge law err 6.7e-16, continuum limit ω→gωg⁻¹+gdg⁻¹ err 4e-10. **Key distinction**: the D edge phase is a U(1) π flux (16 plaquette holonomy=−1, Chern=8), **not** an SU(2) spin connection. **Framework assault**: the minimal Kramers object = the plaquette (face); a local J_p exists but is gauge; the physics = uniform π flux (Z₂). **S² order parameter**: winding=0 (Z₂ = the SU(2) center → one point); a non-trivial S² is a 3D object (Hopf charge). **3D π flux** (4×4×4): Kramers + three pairs of anticommuting magnetic translations (3D up-down). **Overall: algebra A / route 1 / framework / S² — four lines hit the same wall = global-SU(2) localization = the third layer (2D→3D, Hopf)** |
| Paid Bridge 2·irreducible decomposition | `exp_pi_flux_3D_irreps` | **positive (rigorous proof SU(2) lives in momentum space)** | magnetic translations Tₓ,T_y,T_z generate Cl(3): three anticommuting pairs, Tᵢ² commuting (eigenvalues ±1), χ=TₓT_yT_z central. The irreducible decomposition = 32 two-dimensional Pauli blocks organized entirely by momentum labels (sₓ,s_y,s_z,χ); position diagnostics (PR=32, var(x)=1.25=uniform) prove they are **all plane waves (momentum space), not real-space localized**. → Paid Bridge 2 = momentum-space SU(2) → real-space S² field = Wannier localization (the topological obstruction = the Hopf-charge origin, unproven) |
| Paid Bridge 2·generator localization | `exp_pi_flux_3D_localize` | **positive (SU(2) generators = magnetic translations = non-local spins)** | the global SU(2) generators (32 Pauli blocks) transformed to the position basis = the magnetic translations Tₓ,T_y,T_z **themselves** (an identity; PR=1, diagonal fraction=0 = a fixed-point-free permutation). → the π-flux SU(2) = **momentum SU(2)** (translation generators), a non-local spin; Paid Bridge 2 = momentum SU(2) → spin SU(2) = the spin connection ω_μ |
| Paid Bridge 2·first wall | `exp_pi_flux_3D_first_wall` | **positive (SU(2) generators = link operators, not site)** | PₓTᵢPₓ=0 exactly (single-point projection = 0); Tᵢ diagonal weight = 0, nonzero on N edges → magnetic translations are **link operators** (edges), not site operators (points). Paid Bridge 2 = link SU(2) → site SU(2) = Wannier localization (topological obstruction = Hopf charge) |
| Paid Bridge 2·curvature/ω_μ | `exp_pi_flux_3D_curvature` | **positive (ω_μ already built into the magnetic translations)** | curvature F_μν=[T_μ,T_ν]=2T_μT_ν (anticommuting, traceless, SU(2)-like), F²=−4s_μs_νI. → T_μ = translation + U(1) flux + SU(2) spin, **unified**; ω_μ **already built in**; Paid Bridge 2 = **separation** (splitting SU(2) out of U(1) and localizing it), not "construction from nothing" |
| Paid Bridge 2·separation inseparable | `exp_pi_flux_3D_separation` | **positive (SU(2) is the emergence of U(1), inseparable)** | with flux {T_x,T_y}=0 (anticommuting→SU(2)); without flux {T_x,T_y}=16 (commuting→no SU(2)). → SU(2) is the emergence of the U(1) phase; removing the phase removes SU(2); **a pure-SU(2) ω_μ does not exist in the π flux**; a non-trivial ω_μ needs a different non-trivial topological system |
| Paid Bridge 2·quantization bypasses separation | `exp_pi_flux_3D_quantum_separation` | **positive (the separation wall is classical; quantization bypasses it)** | classical SU(2) (anticommuting magnetic translations) depends on the flux (removing the flux: {T_x,T_y} 0→16); quantum SU(2)_k (finite N→δ=2cos(π/(N+1)) Chebyshev truncation) is flux-independent (verified N=3..8). → the separation-inseparability is a **classical** wall; quantization walks around it |
| Paid Bridge 2·non-trivial Hopf-charge origin | `exp_pi_flux_3D_quantum_hopf` | **positive (origin = the full SU(2)_k, not Z₂)** | the classical Z₂ (±I) Hopf map → one point (trivial S²); the full SU(2) (non-center) → covers S² (north→south pole, non-trivial). → the origin of a non-trivial Hopf charge = the quantized **full** SU(2)_k |
| Paid Bridge 2·localization by quantization | `exp_pi_flux_3D_quantum_localize` | **positive (quantization turns global translations into local pairings)** | classical SU(2) (magnetic translations) = global translations (P_xT_xP_x=0); quantum SU(2)_k (Temperley–Lieb e_i) = nearest-point pairing (site-local). → localization is done by quantization |
| Paid Bridge 2·string↔lattice | `exp_tl_string_site` | **positive (classical string = spin-1/2 line holds + q-deformation forks)** | classical δ=2: $e_i$ = the nearest-spin singlet projection, the string = a spin-1/2 line, endpoints = the Bloch sphere S² (braiding holds, local $[e_1,M_{q3}]=0$). q-deformation: the recoupling coefficient 1/4 forces δ²=4 → **the spin-1/2 tensor product gives only δ=2**; the q-deformation (δ = quantum dimension ≠2) needs the diagram basis (loop model) |
| Paid Bridge 2·layer-2 loop model | `exp_loop_model` | **positive (the q-deformed TL holds on the diagram basis)** | diagram basis (non-crossing pairings) dimension = Catalan C₄=14 (≠ 2⁴=16 of spin-1/2); the three TL relations (e²=δe, eee=e, distant) hold for k=1..10; Markov trace tr(1)=1, tr(e₁)=1/δ; JW truncation D_{k+1}=0; loop weight = quantum dimension 2cos(π/(k+2)), the loop = the S¹ fiber. ⚠️ code bug: `exp_jones` etc. use A=q^{1/4} — should be q^{1/2} |
| Paid Bridge 2·lattice embedding | `exp_loop_lattice` | **positive (the 6-vertex loop weight = quantum dimension)** | 6-vertex weights a=sin(γ-u), b=sin(u), c=sinγ give loop weight n=(a²+b²-c²)/(ab)=−2cosγ=−(q+q⁻¹) (exact for k=1..10); the q-deformation lives not in the singlet vector (q-singlet recoupling still c=1/4→δ=2) but in the 6-vertex weights. The abstract string diagram = the lattice 6-vertex loop worldline |
| Paid Bridge 2·layer-3 criterion 1 | `exp_s2_probe` | **negative (establishes U(1), not S²)** | XXZ-chain symmetry: at the q-deformation point Δ=cos(π/(k+2))<1, [H,S²]≠0 (SO(3) broken, only U(1) left; exact for k=2..10); the S² field exists only at Δ=1 (isotropic, δ=2). → the q-deformed continuum limit gives U(1), not S²; the Paid Bridge 2 S² field needs an extra construction (WZW boundary / algebraic S²_q) |
| Paid Bridge 2·layer-3 route-2 recon | `exp_s2q_probe` | **positive (S²_q = the truncated quantum sphere)** | quantum dimension d_j=[2j+1]_q=sin((2j+1)γ)/sinγ, truncated at j=0..k/2 (d_{k/2}=1, d_{k/2+1/2}=0, exact for k=2..10); k→∞ restores 2j+1 (classical dimension); the coordinate block d_1=[3]_q→3 (the three S² coordinates). At the fusion-category level, no "boundary" concept needed |
| Paid Bridge 2·layer-3 q-6j | `exp_s2q_cg` | **finding (the standard inner-product orthogonality is broken by the q-deformation)** | V_{1/2}⊗V_{1/2}=V_0⊕V_1: the q-singlet correctly annihilates Δ(E),Δ(F); but ⟨s_q\|1,0⟩_std=(1−q⁻²)/2≠0 (exact for k=2..10), because Δ(F) is non-Hermitian. Fusion orthogonal decomposition needs the invariant inner product / JW idempotents, not the standard orthogonal projection; restored at q→1 |
| Paid Bridge 2·layer-3 q-limit | `exp_qclassical_limit` | **positive (line 1: SO_q(3)→SO(3) rigorous)** | the V_1 q-deformed representation satisfies the U_q(su2) relations exactly (~1e-16); q→1 converges to classical j=1 (E→J_+, F→J_-, K→2J_z; k=500 error 1e-5, monotone); so(3) [Jx,Jy]=iJz (2e-16). Line 2 (quantum Hopf charge → classical) open |
| Discrete→continuous·iℏ touchstone | `exp_wielandt_wintner` | **established (the real bridge = observer internalization)** | Tr[X,P]=0 for all finite N (Wielandt–Wintner); [X,P] off-diagonal ≈ i/2, diagonal = 0 → finite dimension cannot give iℏI. Coarse-graining / large-N expansion is a disguised "taking the limit"; the real bridge = observer algebras Type III→II (dictionary item 7) |
| Bridge A·time included | `exp_time_action` | **positive (time-inclusion closed)** | the signature (D²=−D_t²+D_x², J entering S[D] through γ⁰²=−1) and the evolution (H=γ⁰γ¹p Hermitian) are self-consistent from the same D; [J,K]=2γ⁰γ¹p≠0 is a **feature and is time-inclusion itself** (anticommutation ⟹ cross-term cancellation ⟹ clean signature; commutation ⟹ signature polluted by 2γ⁰γ¹D_tD_x). Remaining: curvature + fermion terms |
| Discrete crossed-product probe | `exp_crossed_product` | **negative (the discrete cannot give Type II)** | the discrete "observation = adding a clock" (J coupled to Z₄) gives the crossed product A⋊Z₄ = 16-dim Type I (finite); Type II needs a continuous clock ℝ = infinite dimension = the "discrete→continuous" wall. No discrete shortcut from Type III to II |
| Holographic-flip probe | `exp_holographic_probe` | **negative (the flip does not bypass the wall)** | the "finite dimension = boundary projection" flip does not bypass "discrete→continuous": holographic decoding (HaPPY) reconstructs a finite-dim Type I bulk (M_{2^k}, 4/16/64/256/65536); a continuous Type II bulk needs the k→∞ continuum limit. The flip's value = directionality (decoding has tools), not existence (the wall remains) |
| Resonance probe (Deng Yu's idea) | `exp_spectrum_resonance` | **partial (resonance → band clustering, but not to Type II)** | the π-flux spectrum under resonance (231 Kramers pairs + Dirac dispersion) clusters into bands / van Hove (std 0.170 vs uniform 0.010), not uniform-discrete; but bands are still a finite spectrum; Type II still needs N→∞ |
| Wall sharpened (band vs algebra) | `exp_band_vs_spectrum` | **sharpened (the continuum splits into two layers)** | the band E(k) is an analytic function of k (a continuous interval [−2√2,2√2], exists at finite N, recoverable); but the spectrum is 256 discrete eigenvalues (finite-dim, and a countable union even as N→∞). Resonance restores "band continuity", not "algebraic infinite dimension" (Type II) — the real wall = "band continuity → algebraic infinite dimension" |
| Self-reference probe | `exp_self_reference` | **negative (self-reference cannot give Type II)** | the discrete modular flow σ_n=ρ^n x ρ^{-n} spans ≤N²=16 dims (Type I); the infinite recursive inductive limit = an AF algebra; its weak closure = the hyperfinite II₁ factor = N→∞. The self-reference concept is right (infinite = recursion, not size), but the mathematics = an N→∞ inductive limit, not a bypass |
| All-things-rest probe | `exp_rest` | **negative (rest generating motion cannot give Type II)** | the modular flow σ_t=ρ^{it}xρ^{-it} of a finite-dim state is inner; the orbit = the unit circle (continuous) but the algebra (fixed points N-dim + generators ≤N²) is Type I. Continuous motion ≠ algebraic infinite dimension; Type II needs outer automorphisms (Type III modular flow) = infinite-dim states |
| Self-reflective-map probe | `exp_reflexive_map` | **negative (φ=J-conjugation is an involution, cannot give Type II)** | "observation = directed distinction" algebraized as φ(x)=JxJ⁻¹ (J²=−I) → the involution φ²=id; fixed points = the J-centralizer, N²/2 dims; generates M_N. Directed distinction = a finite-order involution, cannot give infinite recursion |
| Reflexivity mathematics·positive construction | `exp_self_referential_algebra` | **positive (reflexivity = the hyperfinite Type II₁ factor R)** | the inductive limit of observing infinite recursion D_n=M_{N^{2^n}} = the hyperfinite factor R: infinite-dimensional (N^{2^n}→∞) + finite trace τ(1)=1 (continuous trace) + no minimal projections. Reflexivity is not a blank — it is the hyperfinite factor R; the Type II₁ structure is explicit |
| Observation = conditional expectation (the static flip) | `exp_observer_projection` | **positive (direction flipped: observation = cutting)** | observation = the conditional expectation E:R→D (trace-preserving projection), E²=E, τ(E(x))=τ(x). Observation is an "infinite→finite" projection (doable), not "finite→infinite" (unreachable). R the ontology (static), D the phenomenon (dynamic); "all things rest" lands |
| Forcing 3D·Jones discriminator | `exp_force3d_jones_toy` | **positive (roundabout but usable)** | Jones distinguishes 2D trivial (σ⁰→d) vs 3D Hopf (σ²→−A⁴−A⁻⁴); TL₂ Markov-trace recursion, err ~1e-15 |
| Forcing 3D·action term | `exp_force3d_jones_action` | **positive (roundabout but usable)** | S_link=−ν\|V(σ^k)−V(σ⁰)\|: σ⁰ (2D) rewarded 0, σ² (3D) rewarded −1.85 |
| Forcing 3D·reading k | `exp_force3d_read_k` | **positive (roundabout but usable)** | ring structure→crossings→Gauss linking (2D=0/3D=−1)→k→S_link |
| **Forcing 3D·closure (up-down)** | `exp_force3d_updown` | **✅ final conclusion** | **up-down = π-flux anticommutation T_xT_y=−T_yT_x** (\|anti\|≈0, \|comm\|=2, holonomy=−1), inside D's own structure, not presupposed; anticommutation = non-Abelian = SU(2) = internal three dimensions (SU(2)≅S³) → **forcing 3D closes** |
| Scale·edge spacing | `exp_scale_chebyshev` | **positive** | Chebyshev-zero edge spacing = 3π²/N² ~ N⁻² (scale generation); interior 2π/N |
| Loop-gas partition | `exp_partition_unitroot` | **negative** | the loop-gas Z(A)=Σd(A)^c has no peak at roots of unity, prefers the classical limit (stage-2a closure evidence) |
| Phase interference | `exp_phase_interference` | **negative** | the plaquette-phase integral e^{iS} is separable → Φ uniform (stage-2a closure evidence) |
| Exp6a Hopf | `exp6a_hopf_charge` | **partial** | Q_H=(0, 0.99983, 3.604); Q=2 not converged → pass=false |
| Spectral flow | `exp_spectral_flow` | **not as expected** | flow=0 (expected 1); crossings=4; E0≈7e-16 |
| η framing | `exp_eta_framing` | documentation record | no json; see the detailed table |
| Spectral-dim comparison | `exp_spectral_dim_compare` | documentation record | no json; see the detailed table |
| Dimension comparison | `exp_space_dim_compare` | **negative** | no json; documented: warm all hit=1, cold prefers low dimension |
| String-net sanity | `exp_string_net_condensation` | **frozen** | TEE k=1..5 ≈ 0.693…2.923 |
| Born | `exp_born_deviation` | **pass** | SO(3) bias ≈6e-16; preferred-direction bias ≈0.50 |
| Entanglement area law | `exp_entanglement_area_law` | **pass** | S_loc~0.15 ln L; S_rand~0.38 L |
| Area law + dimension | `exp_entanglement_area_law_dim` | **pass** | slopes 1.25 / 2.25 |
| Area = locality | `exp_area_law_locality` | **pass** | chain area vs random volume |
| Bare reconnection | `exp_bare_reconnection` | **negative** | N=30, 1e5 steps, no self-organization |
| Phase connection | `exp_phase_connection` | **pass (negative leaning)** | S_top → −4; flat |
| Wilson Q | `exp_wilson_invariant` | **pass** | max_dev=0 |
| SU(2) Wilson | `exp_su2_wilson` | **pass** | skein holds |
| Group commutator L | `exp_group_commutator` | **pass+boundary** | SU(2) L_mean≈0.748; U(1) L=0 |
| YBE | `exp_yang_baxter` | **pass** | error ~1e-16 |
| Jones | `exp_jones` | **pass** | trivial ≠ Hopf |
| Pairing↔crossing | `exp_pairing_to_braid` | **pass** | skein consistent |
| Braid→Jones | `exp_braid_word_to_jones` | **pass** | 21 checks |
| Where A comes from | `exp_quantization_condition` | **pass (boundary)** | classical A free |
| Jones–Wenzl | `exp_jones_wenzl` | **pass** | truncation forces roots of unity |
| Relation→topology | `exp_relation_to_topology` | **pass (boundary)** | projections idempotent; truncation = Chebyshev zeros |
| Finite N | `exp_finite_quantization` | **pass** | the Chebyshev identity holds |
| Pure-spectral selection of 3+1 | — | out of scope | — |

---

## Closed

- **Closed**: quantization self-reference; Euclidean ring emergence (Exp1); signature (Exp3); zero modes (Exp4/5)
- **Pinned (archived)**: clean 3D nearest-neighbor hit=1.0 (n=27); Q_H(Q=1)≈0.99983; area law vs volume law; the braid→Jones forward chain
- **Negative-result nails**: the imaginary phase does not give the signature; classical curvature/heat cannot produce non-trivial topology; bare reconnection does not self-organize; pure Tr(D²) does not select dimension; reproduced geometry prefers low dimension (documented); the pure-trace Tr(D⁴) cannot press out rings (under degree constraints the modulus term prefers dimers); random phase does not spontaneously give k=2 (Exp7, GUE all singlets)
- **Pinned (archived)**: the π-flux even sizes (N=16/36/64) are self-dual (the T²=−1 Kramers structure, J-verification error ~0) — the "k=2 binary" hides in the π flux's emergent time reversal, not in random phases (Exp7)
- **Pinned (2026-09-11)**: the 3D π-flux SU(2) lives in **momentum space** (magnetic translations Tₓ,T_y,T_z generate Cl(3); the irreducible decomposition = 32 Pauli blocks organized entirely by momentum labels, position spread var(x) = uniform); and the global SU(2) generators = the magnetic translations Tᵢ **themselves** (an identity; fixed-point-free = a non-local spin) — Paid Bridge 2 = momentum SU(2) → spin SU(2) = the spin connection ω_μ
- **Pinned (2026-09-12)**: Paid Bridge 2 layer 2 — the q-deformed TL holds on the **diagram basis (loop model / non-crossing pairings)** (loop weight = quantum dimension 2cos(π/(k+2)), tr(e₁)=1/δ, JW truncation D_{k+1}=0, the loop = S¹ = the Hopf fiber); the spin-1/2 tensor product gives only δ=2 (recoupling forces δ²=4), so the diagram basis is the correct representation of q-deformed SU(2). Next = lattice embedding (honeycomb/6-vertex → the real-space S² field)
- **Pinned (2026-09-12)**: the "discrete → continuous" convergence — 8 probes establish "finite dimension cannot give infinite dimension" (the iℏ touchstone / crossed product / holography / resonance / self-reference / all-things-rest / the self-reflective map), and 2 positive constructions flip the direction (reflexivity = the hyperfinite Type II₁ factor R; observation = the conditional expectation E). The final result = the "dualism → monism" flip: ontology is continuous (R), observation (E) cuts out the discrete (D). Full derivation in the companion paper *Discrete to Continuous: the Monist Turn and the Mathematics of Self-Reference* (DOI [10.5281/zenodo.22732011](https://doi.org/10.5281/zenodo.22732011))
- **Archived, not passed**: Exp6a's Q=2; spectral flow net flow≠1 — when reproducing, do not trust the old README claim "all passed"; the json files are authoritative

---

## Experimental data

The numbers below come from the in-repo archived jsons (unless marked "no json"). When reproducing, compare the same field names.

### Exp1 — Ring neighbor (`exp1_last_run.json`)

Parameters: n=6, lam=30, seeds 0–7.

| Item | Value |
|----|-----|
| pass | true (criterion: ring-basin fraction ≥0.25 etc.) |
| n_ring_basins | **3 / 8** (fraction **0.375**) |
| best_S | **11.903131556922** |
| best_geo | **0.003130630923** |
| best_neighbor_hit_rate | **1.0** |
| best_strength_ratio | **6.23e-6** |

Ring-basin seeds (hit=1): 0, 2, 4 (S≈11.903–11.904). Failed seeds have S of order 10² and hit 0.5–0.83.

```bash
python -m experiments.exp1_ring_neighbor --n 6 --lam 30 --seeds 8
```

### Exp2 — Tr(D⁴) imaginary phase (`exp2_last_run.json`)

| Item | Value |
|----|-----|
| pass | **false** |
| Protocol A | all patterns TrD2=12, **TrD4=36.0**, S=48; imag not better than all_real |
| Protocol B | good seeds 0,2,4; frac_free_lower_TrD4=**0**; ΔTrD4(free−real)≈+4.5~+4.7 |

Reading: on an equal-modulus ring Tr(D⁴)=6n (n=6→36), independent of the edge phase.

### Exp3 — Dirac signature (`exp3_last_run.json`)

| Configuration | n_pos | n_neg | n_zero | indefinite |
|------|------:|------:|-------:|:----------:|
| Euclidean | 112 | 0 | 16 | false |
| Lorentzian | 48 | 48 | 32 | **true** (eig ≈ ±3.411) |

pass=**true**.

### Exp4 — Jackiw–Rebbi (`exp4_last_run.json`)

n_sites=400.

| Configuration | n_zero | eig_min_abs |
|------|-------:|-------------:|
| uniform mass | 0 | ≈1.000 |
| domain wall | **2** (sites 200,200) | ≈8.87e-18 |

fermion_doubling=2; pass=**true**.

### Exp5 — Chern number (`exp5_last_run.json`)

Nx=Ny=30, plaquettes=841.

| Magnetic field | chern_flux | n_zero |
|------|-----------:|-------:|
| Φ=0 | 0 | 0 |
| Φ≠0 | ≈8.000 | **16** |

pass=**true**.

### Exp1 v2 — Flux penalty (`exp1_v2_last_run.json`)

| μ | mean_flux | mean_pi_frac | mean abs(sin φ) |
|---|----------:|-------------:|-------------:|
| 0 | 9.354 | 0.300 | 0.590 |
| 0.1 | 0.00524 | 0.438 | 0.635 |
| 1 | 1.65e-5 | 0.438 | 0.635 |
| 10 | 1.11e-7 | 0.381 | 0.635 |

Conclusion: the flux is suppressed; **phases_flattened_to_real=false** (suppressed to the 0/π Z₂, not to all-real).

### Exp1 v3 — Curvature definition (`exp1_v3_last_run.json`)

| kind | mean_pi_frac | mean_quarter_frac | behavior |
|------|-------------:|------------------:|------|
| sin | 0.4375 | — | allows π flux (Z₂) |
| wilson | **0** | — | suppressed to zero flux |
| cos | 0 | **1.0** | all locked to ±π/2 |

### Exp1 v4 — MCMC (`exp1_v4_last_run.json`)

seeds 0–3.

| β | π_frac mean | mean_flux | accept |
|---|------------:|----------:|-------:|
| 0.01 | 0.313 | 9.537 | 0.995 |
| 0.1 | 0.332 | 9.278 | 0.945 |
| 1 | 0.389 | 6.817 | 0.466 |
| 10 | 0.513 | 0.499 | **0.0014** |

`degeneracy_intact=false` (the script criterion: whether π_frac~0.5 is preserved across β). Physical reading: at low temperature the 0/π is not reliably broken; the β=10 acceptance rate is too low, **insufficiently thermalized**.

### Trace anomaly (`exp_trace_anomaly_last_run.json`)

| g | resid_slope_vs_ln λ |
|---|--------------------:|
| 0 | −20.0 |
| 0.3 | −11.33 |
| 1.0 | −7.69 |

analytic g=0 Tr ln M₂ ≈ 4.15888. Position: a 0-dim toy, not a proof of the spacetime trace anomaly.

### Quantization self-reference (`exp_quantization_selfref_last_run.json`)

| Sub-experiment | Result |
|--------|------|
| A | commutator_nonzero; matches_2i_sigma2 |
| B | eps=0.5; break_energies=[0, 0.25, 1, 2.25, 4]; min_nonzero=**0.25=ε²** |
| C | overlap 0.346 → **1.0** (collapse) |

### Space emergence

**Clean / warm-start class (`exp_space_3d_clean_last_run.json`)** — n=27 (3³), lam=30:

| Item | Value |
|----|-----|
| mean_hit_top6 | **1.0** |
| mean_geo | **9.80e-4** |
| mean_degree | 3.0 |

**Cold random (`exp_space_3d_last_run.json`)** — n=8 grid seeds: mean_hit≈**0.729**, mean_fp≈0.25.

**Anneal (`exp_space_3d_anneal_last_run.json`)** — 5 seeds: mean_hit_top6≈**0.817**, best≈**0.904**, n_clean=1.

**Cold-start pure Tr(D²) (`exp_cold_start_last_run.json`)**: TrD2 → ~1e-14; the spectral dimension collapses (negative result).

### Pure-trace selection of dimension (`exp_pure_spectral_last_run.json`)

Action S=−α Tr(D²)+β Tr(D⁴)+γΣᵢ[(D²)ᵢᵢ−c]² (cold start, no preset distance).

- Identity verification (ring C6 / K6 / random Hermitian) err all = 0;
- Original parameters (N=6, α=2, β=0.5, γ=10, c=1): 4 seeds all stop at S≈−9.14, d_h≈1.048, structures jumping around, **not the nearest-neighbor ring**;
- Analytic comparison (dimer / ring / complete): N=6,c=1 → −9.0 / −7.5 / +0.6; N=6,c=2 → −12.0 / −6.0 / +26.4; **the dimer is always optimal**.

Conclusion: the pure-trace action fixes the pure-Tr(D²) collapse (d_h locked to c), but cannot select the ring — the real "dimension-selecting" lever is the curvature (4-cycle holonomy), not the Tr(D⁴) modulus penalty. See the companion derivation notes.

### Pure-trace · locked 4-regular + curvature (`exp_pure_spectral_4reg_last_run.json`)

Action S=−α Tr(D²)+γΣ(d_h−c)²+δΣ(Σⱼ r_hj⁴−c²/m)²+νΣ rₚrod(1+cosΦ) (the 4th-power degree constraint locks 4-regularity + the curvature term rewards π flux).

- Dimer-killing control (`exp_pure_spectral2d`): μΣ r⁴ pushes the structure toward the complete graph K9 (negative result);
- The 4th-power degree constraint cleanly locks 4-regular (dimer/ring/complete excluded);
- The curvature term: 8 cold-start seeds; seed=1 spontaneously grows the **toroidal 3×3 + 9 π-flux plaquettes** (all degrees 4, 89% π flux); 4 seeds 4-regular, 3 seeds local minima.

Conclusion: **"spontaneous 2D + π-flux selection from pure algebraic D" is achievable**, but the convergence is hard (local minima) + the curvature term does not uniquely lock toroidal + small-graph spectral-dimension artifacts (0.5–1.6, needs N=16 re-measurement).

### The π-flux branch (`exp_pi_flux_*.py`)

Topological-property probes of the π-flux torus (rigorous numerics in the companion derivation notes §9).

- **Zero-mode count** (`exp_pi_flux_dirac`): π flux N=4→4, 6→0, 8→4, 10→0, 12→4 (4/0 alternating); without flux 2N−2 linear in N → **4 isolated Dirac points** (vs a Fermi surface without flux).
- **Gap** (`exp_pi_flux_mass`, N=8): staggered mass m → **gap = m exactly** (0.2→0.2, 0.5→0.5, 1.0→1.0, 2.0→2.0).
- **Chern number** (`exp_pi_flux_chern3/4`, QWZ calibration m=−1→−1, 0→+1, 1→+1, 3→0): with staggered mass and σ_z/σ_y-type terms the Chern number = 0 (dₓ=2cos²kₓ∈[0,2] always ≥0, winding always 0); 0 edge states (`exp_pi_flux_edge`); adding a real next-nearest-neighbor t₂ → fractional Chern 0.36–0.70 (semimetal).

Conclusion: **the π-flux square lattice has Chern number identically 0 (topologically trivial); Chern topology needs honeycomb (Haldane) or spin (Kane–Mele)** — the "topological protection" link excludes the square lattice.

### Self-reference generates curvature + forcing 3D (`exp_pure_spectral_selfref*`, `exp_toroidal_area_law`, `exp_linking_2d_3d`)

> Second half of 2026-09-08. Rigorous numerics in the companion derivation notes §10–15.

- **Area law** (`exp_toroidal_area_law`): the toroidal + π-flux Fermi-sea entanglement entropy obeys the **area law** (S~l^1.15), random graphs the volume law → the grown torus is "real space".
- **Linking 2D/3D** (`exp_linking_2d_3d`): the Gauss linking number 2D=0, 3D (Hopf)=±1 → **linking (helix = double chain) lives only in 3D**.
- **Self-reference produces π flux** (`exp_pure_spectral_selfref`): the pure-trace Mexican hat S=−αTr(D²)+βTr(D⁴) (**no degree constraint, no curvature term**), cold-start π flux 0.48–0.67 → **self-reference (the fracture) naturally produces curvature/π flux, no designed curvature term needed**.
- **Tr(D⁶)/Tr(D⁸)** (`exp_pure_spectral_selfref2`): adding longer closed strings, the spectral dimension stays 0.2–0.3 → no dimension selection (Tr(Dⁿ) only counts single closed strings).
- **The SU(2) pure-trace version** (`exp_pure_spectral_su2`): each edge = a 2×2 Hermitian matrix (the minimal breaking unit = SU(2)); cold start prefers the complete graph → no dimension selection.

Conclusion: **pure trace cannot reach three dimensions (Hopf topology / the third layer needed).** The three-segment mechanism is complete — self-reference (fracture) produces curvature/π flux (U(1)), breaking gives SU(2) (minimal unit 2×2), linking lives only in 3D — but "the spontaneous generation of three dimensions" is open: pure trace does not select dimension, Hopf topology is needed; the "spontaneous dynamics of curvature/π flux" = self-reference (fracture) produces curvature, the motive = the observer-defect viewpoint (observer algebras Type III→II).

### Spectral k2 degeneracy (Exp7, `exp7_k2_degeneracy`)

> v4 §10 "forcing 3D / the third layer" item ① Exp7. The criterion = the objective degeneracy structure of the spectrum (no preset clustering metric), rigorized as "self-dual/quaternionic" (∃ antiunitary T, T²=−1, [T,D]=0 ⟺ all multiplicities even, the Kramers theorem) + constructive J verification.

- **Random phases** (toroidal moduli + per-edge random θ_ij, 300 instances, N=9..64): the exact k2 fraction is identically 0 (all singlets, ⟨r⟩≈0.60 = GUE); the ~2% near-degeneracies are consistent with the GUE null hypothesis → **no k=2 signal**.
- **π flux** (the structure grown by the pure-trace action): **even sizes self-dual** — N=16/36/64 all multiplicities even, J-verification (antisymmetric/unitary/commuting/T²=−1) error ~0; N=9/25/49 contain odd multiplicities → not self-dual. The rule: **self-dual ⟺ n even** (the Dirac points at (±π/2,±π/2) land on the momentum lattice ⟺ n≡0 mod 4 → zero modes; but self-duality only needs n even).
- **Staggered-mass separation** (`exp7_k2_staggered_mass`): the Semenoff mass m(−1)^{i+j} preserves T²=−1 → self-dual across the whole m scan (**T²=−1 intrinsic**); N=36 without zero modes still self-dual (**T²=−1 does not depend on the Dirac points**). Bands E₀=±2√(cos²kₓ+cos²k_y); with mass E=±√(m²+E₀²) (verified exactly: 0→±m, ±2→±√(m²+4), ±2√2→±√(m²+8)). But **the 4-fold lattice degeneracy of ±2 does not move** (the Semenoff mass cannot lift it; C₄ breaking / anisotropic hopping needed).
- **C₄ breaking / anisotropic hopping** (`exp7_k2_break_c4`): t_y→1+ε splits ±2(4) into ±2t_x(2)+±2t_y(2); the band E=±√((2t_ycos kₓ)²+(2tₓcos k_y)²) verified exactly (ε=0.3 measured 2.0/2.6/3.28 all hit). **But the 0(4) Dirac point does not split** (protected by the Dirac structure, not by C₄) → **"pure k=2" = C₄ breaking + staggered mass, both** (C₄ breaking lifts the ±2 lattice points, mass gaps the 0), giving 8 Kramers pairs.
- **Spontaneous vs hand-put** (`exp7_k2_spontaneous`): the Mexican hat S=−αTr(D²)+βTr(D⁴) has curvature >0 at the symmetric point (anisotropy +260, mass +92) → breaking C₄ / adding mass are both **hand-put**. But the π-flux reward ∝ tₓ²t_y² (AM–GM maximal at isotropy) → **the same mechanism both spontaneously produces T²=−1 and locks C₄**. Conclusion: **T²=−1 spontaneous; the cleanup (C₄ breaking + mass) hand-put (diagnostic, not generative)** — "pure k=2" exposes the already-spontaneous Kramers structure, it does not create SU(2).
- **The complete SU(2) algebra** (`exp7_k2_su2_algebra`): Kramers (all multiplicities even) ⟹ the spin-1/2 SU(2) algebra, an **automatic theorem** — Jᵢ=V(⊕σᵢ/2)V^†, four verifications (Hermitian/[Jᵢ,H]=0/[Jₓ,J_y]=iJ_z/Casimir J²=3/4) ~1e-15, J_z=±1/2. But it is "formal/emergent" (pseudospin, J dense and non-local), not "physical/input" (spinless, no physical spin). **The gate narrows to uniqueness (why SU(2)).**
- **π flux + phase perturbation**: eps=0.05 shatters k2 → the double degeneracy is protected by the discrete symmetry, not generic.
- **Pure torus (zero phase)**: never self-dual (lattice-translation degeneracies mix odd-multiplicity singlets, not SU(2)).
- **Controls**: the quaternionic positive control k2=1.000, ⟨r⟩=0.674 (GSE); GUE k1=1.000.

Conclusion: **"spontaneous k=2 emergence" does not come from random phases (GUE) but hides in the π flux's emergent time reversal T²=−1** — exactly the structure the pure-trace action has already selected; the staggered mass proves T²=−1 is **intrinsic** (independent of the Dirac points). **The pure-k=2 recipe is found = C₄ breaking + staggered mass**. Honest boundary: self-duality only proves "T²=−1 exists" (the Kramers feature), ≠ "SU(2) has emerged"; and C₄ breaking / staggered mass are both "possibly hand-put" terms → the real question is whether they are **spontaneous or hand-put** (corresponding to spontaneous lattice distortion / spontaneous mass generation, both measurable).

### Quantization and scale (`exp_scale_chebyshev`, `exp_partition_unitroot`, `exp_phase_interference`)

> Main line two (quantization + scale). Rigorous numerics in the companion derivation notes.

- **Scale generation** (`exp_scale_chebyshev`): the adjacent spacings of the Chebyshev zeros 2cos(π m/(N+1)) — edge spacing = 3π²/N² (coefficient exactly 3π²; N→∞ → 0, i.e. wall three), interior spacing = 2π/N. **Scale = the edge spacing of finite N.**
- **Quantization closure** (`exp_partition_unitroot` + `exp_phase_interference`, two negative results): ① the loop-gas partition function Z(A)=Σ d(A)^c has **no peak** at roots of unity (prefers the classical limit d=2); ② the plaquette-phase integral e^{iS} is separable → Φ uniform. Conclusion: "quantum fluctuations select roots of unity" is a **pseudo-question** — quantization = finiteness + truncation (not a selection); the postulate completes the loop without path integrals.

**Dimension comparison (`exp_space_dim_compare`)**: no json. Documented: 2D/3D/4D warm starts all hit=1.0; cold-start excess prefers low dimension → **reproduced geometry does not select three dimensions**.

### Exp6a — Hopf (`exp6a_last_run.json`)

| Field | archived Q_H | expected | pass? |
|----|--------:|------|:------:|
| trivial Q=0 | **0.0** | 0 | yes |
| Hopf Q=1 | **0.9998305787** | 1 | yes |
| Q=2 | **3.6043066465** | 4 | **no** |

summary.pass=**false** (stuck at Q=2; divB mass gap).  
Note: larger boxes (e.g. N=128, L=10) were once verbally reported as Q1≈0.99996, Q2≈4, **but the current repository does not archive that json**; for external citation use this table, or re-run and submit a new json.

```bash
python -m experiments.exp6a_hopf_charge
```

Hopf integral (documented formula, standalone block):

$$
Q_{H}=\frac{1}{16\pi^{2}}\int A\cdot B\,d^{3}x
$$

### Spectral flow (`exp_spectral_flow_last_run.json`)

| Item | Value |
|----|-----|
| flow | **0** (expected_flow=1) |
| crossings | 4 |
| n_levels | 400 |
| e0_at_lam0 | ≈7.09e-16 |

Did not reach the integer criterion "net spectral flow = winding number"; the domain-wall zero-mode energy is close to 0. Left for Exp6b.

### η framing (`exp_eta_framing`) — **no json**

Documentation record (needs re-run to archive): the 1D demonstration flow=1 with η→±1/2, composing 3/2. After reproduction, please write `exp_eta_framing_last_run.json`.

### Spectral dimension

**`exp_spectral_dim_last_run.json`** (graph-Laplacian toy):

| Graph | measured | expected |
|----|--------:|--------:|
| ring1d | 1.183 | 1 |
| grid2d | 2.396 | 2 |
| grid3d | 3.849 | 3 |

**`exp_spectral_dim_compare`** — no json. Documented (periodic hypercube heat-kernel fit): d_s≈2.009 / 3.014 / 4.018. Needs re-run to archive.

### String-net sanity (`exp_string_net_condensation_last_run.json`) — frozen

TEE = log D:

| k | TEE |
|--:|----:|
| 1 | 0.693 |
| 2 | 1.386 |
| 3 | 1.979 |
| 4 | 2.485 |
| 5 | 2.923 |

Loop gas: as T goes 8→0 the density goes 0.002→0.5, condensed=true. Weighted vacuum p₀: k=2→0.25; k=3→0.138; k=4→0.083.  
Did **not** make the self-referential D select SU(2); a known Levin–Wen tool reproduction.

### Born (`exp_born_deviation_last_run.json`)

| Part | Result |
|------|------|
| A SO(3) | max_dev ≈ **6.11e-16** |
| B preferred direction | max_dev ≈ **0.497** |
| C ε scan | deviation roughly linear in ε (0→0 … 1→1.656) |

criterion_passes=**true**.

### Entanglement

**Area vs volume (`exp_entanglement_area_law_last_run.json`)** N=400:

| L | S_local | S_random |
|--:|--------:|---------:|
| 10 | 0.8465 | 6.814 |
| 40 | 1.0864 | 25.773 |
| 200 | 1.2848 | 77.580 |

Slopes: local_vs_logL≈**0.1486**; random_vs_L≈**0.3797**.

**Dimension (`exp_entanglement_area_law_dim_last_run.json`)**: 2D slope≈**1.245**; 3D slope≈**2.254**.

**Locality (`exp_area_law_locality_last_run.json`)**: chain → area (logarithmic); random graph p=0.3 → volume.

### Bare reconnection (`exp_bare_reconnection_last_run.json`)

N=30, steps=1e5. Closed-string counts/lengths jump back and forth, no "few large strings dominate" trend. Negative result.

### Phase → Wilson → Jones → quantization

| Experiment | Archived highlights |
|------|----------|
| `exp_phase_connection` | 3×3, S_top 0.74→**−4**; flux_flat=true |
| `exp_wilson_invariant` | Q_wilson=Q_direct; max_deviation=**0**; invariant=true |
| `exp_su2_wilson` | the trace changes under reconnection; **skein_identity_holds=true** |
| `exp_group_commutator` | SU(2) L_mean≈**0.748** (100% nonzero); U(1) max_L=0 |
| `exp_yang_baxter` | qybe_holds & braid_holds; err~1e-16 (k=1..5) |
| `exp_jones` | trivial ≠ Hopf; k=1 Jones triv≈(−1.732,0), Hopf≈(0,1) |
| `exp_pairing_to_braid` | skein consistent; e²−de=0 |
| `exp_braid_word_to_jones` | **checks_passed=true**, n_checks=**21** (including R-II etc.) |
| `exp_quantization_condition` | classical_A_is_free=true; −d(k=1..5)≈1.732…1.950 |
| `exp_jones_wenzl` | the Hecke algebra does not force roots of unity; the JW-truncation zeros shift with k |
| `exp_relation_to_topology` | spectral projections idempotent; truncation = Chebyshev zeros |
| `exp_finite_quantization` | chebyshev_identity_holds=true; k=N−1 |
| `exp_loop_model` | diagram basis C₄=14; the three TL relations hold for k=1..10; tr(e₁)=1/δ; JW truncation D_{k+1}=0 |
| `exp_loop_lattice` | 6-vertex loop weight n=(a²+b²-c²)/(ab)=−2cosγ=−(q+q⁻¹); q-singlet recoupling still 1/4 |

---

## Physics notes (summary)

- **Signature**: Hermitian D ⟹ D² eigenvalues ≥0; an imaginary phase does not change |λ|². The signature needs directed/non-Hermitian antisymmetry or Dirac γ (Exp3).
- **Time = signature + rotation + Wick + H**: the directed-distinction J=[[0,1],[-1,0]]=γ⁰=J₀ generates SO(2) rotations exp(tJ), exp(2πJ)=I; Wick rotation = γ⁰→iγ⁰; the −+++ signature is encoded in the Dirac structure D²=−D_t²+D_x²; H=γ⁰(γ·p+m) with all three pieces derived (γ^μ derived / p=−i∇ from Dirac-point linear dispersion v=2 / m = staggered-mass gap). **π-flux spontaneous**: Tr(D⁴)=8r⁴(3+cosΦ) minimized at Φ=π. Honest conclusion: **flux spontaneous, dimension hand-picked** (the "S[D] spontaneously picks 4-regular + equal moduli" step remains open).
- **Tr(D⁴)**: exact decomposition Tr(D⁴)=2Σd_h²−Σr⁴+Σ_{four distinct}D_ijD_jkD_klD_li; on an equal-modulus ring = 6n, phase-blind (Exp2); graphs with 4-cycles are phase-sensitive — π flux lowers the square's Tr(D⁴)=8r⁴(3+cosΦ) from 32r⁴ to 16r⁴. **Global lower bound**: for an equal-modulus d-regular graph Tr(D²)=Nd and Tr(D⁴)=Σλ⁴≥(Nd)²/N=Nd² (Cauchy–Schwarz); the fully frustrated 4×4 torus attains it (all eigenvalues ±2, D²=4I) → global optimum.
- **Topological ladder**: 1D winding / 2D Chern → zero modes (index); 3D Hopf = odd CS, not an index (Exp6a).
- **Three dimensions**: warm/clean nearest-neighbor is stable ≠ cold start spontaneously selects 3D; dimensional pressure needs the topological layer.
- **Quantization switch**: classically the crossing amplitude A is free; only JW truncation / finite-N Chebyshev forces roots of unity.
- **Paid Bridge 2 layer 2 (loop model)**: the q-deformed TL (δ=2cos(π/(k+2))) holds on the diagram basis; the spin-1/2 tensor product gives only δ=2. Code convention: loop value uses A=q^{1/2} (giving −2cos(π/(k+2))); the old `exp_jones`/`exp_pairing_to_braid` used A=q^{1/4} — a bug (angle off by 2).
- **Lattice embedding (6-vertex)**: weights a=sin(γ−u), b=sin(u), c=sinγ give loop weight n=(a²+b²−c²)/(ab)=−2cosγ=−(q+q⁻¹) = the quantum dimension.
- **Paid Bridge 2 layer 3 (the S² field's origin and bridge)**: the q-deformed continuum limit gives **U(1), not S²**; S²_q = the truncated quantum sphere; the bridge: the V_1 three directions = the Cartan subalgebra (uniquely determined by directed distinction) → SO(3) vectors = physical 3D (classical); SO_q(3)→SO(3) is rigorous as q→1 (line 1). The quantum Hopf charge → classical (line 2) is **open**.
- **Discrete → continuous (8 probes + 2 constructions + the monist flip)**: Type I (finite-dim) → Type II (infinite-dim with trace) — the 8 probes establish "finite dimension cannot reach infinite dimension"; the 3 positive constructions flip the direction: **reflexivity = the hyperfinite Type II₁ factor R**, **observation = the conditional expectation E**. The final convergence = the **"dualism → monism" flip**: ontology continuous (R), observation (E) cuts out the discrete (D).

---

## Quick start

```bash
cd self_ref_spacetime
pip install -r requirements.txt

python -m tests.test_distance
python -m experiments.exp1_ring_neighbor
python -m experiments.exp2_phase_from_D4
python -m experiments.exp3_directed_signature
python -m experiments.exp4_jackiw_rebbi
python -m experiments.exp5_chern
python -m experiments.exp1_v2_flux
python -m experiments.exp1_v3_flux_compare
python -m experiments.exp1_v4_mcmc
python -m experiments.exp_trace_anomaly
python -m experiments.exp_quantization_selfref
python -m experiments.exp_space_3d
python -m experiments.exp_space_3d_anneal
python -m experiments.exp_cold_start
python -m experiments.exp_spectral_flow
python -m experiments.exp6a_hopf_charge
python -m experiments.exp_space_dim_compare
python -m experiments.exp_eta_framing
python -m experiments.exp_spectral_dim
python -m experiments.exp_spectral_dim_compare
python -m experiments.exp_string_net_condensation
python -m experiments.exp_born_deviation
python -m experiments.exp_entanglement_area_law
python -m experiments.exp_entanglement_area_law_dim
python -m experiments.exp_area_law_locality
python -m experiments.exp_bare_reconnection
python -m experiments.exp_phase_connection
python -m experiments.exp_wilson_invariant
python -m experiments.exp_su2_wilson
python -m experiments.exp_group_commutator
python -m experiments.exp_yang_baxter
python -m experiments.exp_jones
python -m experiments.exp_pairing_to_braid
python -m experiments.exp_braid_word_to_jones
python -m experiments.exp_quantization_condition
python -m experiments.exp_jones_wenzl
python -m experiments.exp_relation_to_topology
python -m experiments.exp_finite_quantization
python -m experiments.exp7_k2_chiral
python -m experiments.exp_force3d_jones_toy
python -m experiments.exp_force3d_jones_action
python -m experiments.exp_force3d_read_k
python -m experiments.exp_force3d_updown
python -m experiments.exp_structure_gate_proof
python -m experiments.exp_structure_gate_minflux
python -m experiments.exp_algebra_A_firstorder
python -m experiments.exp_algebra_A_bimodule
python -m experiments.exp_algebra_A_edgespace
python -m experiments.exp_spin_connection_lattice
python -m experiments.exp_spin_connection_localJ
python -m experiments.exp_pi_flux_3D
python -m experiments.exp_pi_flux_3D_irreps
python -m experiments.exp_pi_flux_3D_localize
python -m experiments.exp_pi_flux_3D_first_wall
python -m experiments.exp_pi_flux_3D_curvature
python -m experiments.exp_pi_flux_3D_separation
python -m experiments.exp_pi_flux_3D_quantum_separation
python -m experiments.exp_pi_flux_3D_quantum_hopf
python -m experiments.exp_pi_flux_3D_quantum_localize
python -m experiments.exp_tl_string_site
python -m experiments.exp_loop_model
python -m experiments.exp_loop_lattice
python -m experiments.exp_s2_probe
python -m experiments.exp_s2q_probe
python -m experiments.exp_s2q_cg
python -m experiments.exp_qclassical_limit
python -m experiments.exp_wielandt_wintner
python -m experiments.exp_time_action
python -m experiments.exp_crossed_product
python -m experiments.exp_holographic_probe
python -m experiments.exp_spectrum_resonance
python -m experiments.exp_band_vs_spectrum
python -m experiments.exp_self_reference
python -m experiments.exp_rest
python -m experiments.exp_reflexive_map
python -m experiments.exp_self_referential_algebra
python -m experiments.exp_observer_projection
```

Dependencies: `numpy>=1.24`, `scipy>=1.10`. Results are written to the corresponding `experiments/<name>_last_run.json`.

> **Windows note**: if the `python` command points to a Windows Store alias (no output), use `py -m` instead. Scripts with Chinese/Unicode output (e.g. `exp7_k2_chiral`, `exp_force3d_jones_*`) may raise `UnicodeEncodeError` under a GBK console — set `PYTHONIOENCODING=utf-8` in PowerShell before running.

**Paper-comparison advice**: paper table/formula → the corresponding gate-board row in this README → the same-named json fields. For scripts without a json (η, spectral-dim comparison, dimension comparison), please submit the archive file after reproduction.

---

## Repository layout

```
self_ref_spacetime/
  src/
    algebra.py      # Hermitian D: moduli + phases
    distance.py     # 1/|z| → shortest paths
    action.py       # Tr(D²) + λ·geo + λ₄ Tr(D⁴)
    metrics.py      # diagnostics
    optimize.py     # L-BFGS-B
    flux.py         # closed-loop fluxes
  experiments/      # gate scripts + *_last_run.json
  tests/
  requirements.txt
  README.md
```

---

## Scope boundary

| Claim | Stance |
|------|------|
| Ring neighbors can emerge | ✅ archived 3/8 |
| Imaginary phase ⟹ Lorentz signature | ❌ Exp2 + algebra |
| Dirac/directed ⟹ signature | ✅ Exp3 |
| Topological charge ⟹ zero modes | ✅ Exp4/5 |
| Hopf Q=1 readable | ✅ archived ≈0.99983 |
| Hopf Q=2→4 (this archive) | ❌ current json not passed |
| D spontaneously selects three dimensions | ❌ reproduced-geometry negative result |
| Classical action / heat / bare reconnection produce topology | ❌ |
| Pure-trace Tr(D⁴) presses out the nearest-neighbor ring | ❌ negative result (prefers dimers under degree constraints; see pure-trace dimension selection) |
| Pure-trace cold start spontaneously selects 2D + π flux | ✅ pinned: warm start 5/5 stable, basinhopping global optimum S=−71.1 |
| π-flux square-lattice Chern topology | ❌ negative result: Chern identically 0 (dₓ=2cos²kₓ≥0); needs honeycomb/spin |
| Self-reference produces curvature/π flux (fracture) | ✅ numeric: the pure-trace Mexican hat (no curvature term) π flux 0.5, not a designed curvature term |
| Area law (the torus is space) | ✅ numeric: area law S~l^1.15 (vs the random-graph volume law) |
| Pure trace spontaneously selects three dimensions | ❌ negative result: Tr(D⁶)/Tr(D⁸)/SU(2) versions all fail to select dimension; Hopf topology / the third layer needed |
| Self-referential D → SU(2)_k string nets | ⛔ frozen |
| Proving 3+1 | out of scope |

**Related** (published papers of this line): *Where Topological Charge Comes From* — DOI [10.5281/zenodo.22361608](https://doi.org/10.5281/zenodo.22361608); *The Structure-Selection Gate and Two-Dimensional Emergence* — DOI [10.5281/zenodo.22718558](https://doi.org/10.5281/zenodo.22718558); *Emergence of Internal SU(2)* — DOI [10.5281/zenodo.22718774](https://doi.org/10.5281/zenodo.22718774); *Time as Directed Distinction* — DOI [10.5281/zenodo.22724888](https://doi.org/10.5281/zenodo.22724888); *Closing Bridge 2* — DOI [10.5281/zenodo.22731945](https://doi.org/10.5281/zenodo.22731945); *Discrete to Continuous: the Monist Turn* — DOI [10.5281/zenodo.22732011](https://doi.org/10.5281/zenodo.22732011); *The Origin of Quantumness* — DOI [10.5281/zenodo.22732075](https://doi.org/10.5281/zenodo.22732075); *Quantization as Finite Truncation* — DOI [10.5281/zenodo.22959110](https://doi.org/10.5281/zenodo.22959110). Archived copy of this repository: [10.5281/zenodo.25833357](https://doi.org/10.5281/zenodo.25833357).
