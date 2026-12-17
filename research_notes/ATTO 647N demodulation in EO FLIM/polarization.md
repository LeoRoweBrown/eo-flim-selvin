# Polarization, rotational diffusion and photoselection in Pockels-cell (EO-FLIM) gating: could they make freely rotating ATTO 647N look demodulated?

Notation used throughout:
- Stokes vector of the emission arriving at the gate, in the frame of the analysing PBS: (S0, S1, S2, S3). S1 = I_x − I_y (x = PBS transmission axis), S2 = I_+45 − I_−45, S3 = circular.
- The Pockels cell (PC) has its induced axes at 45° to x and retardance Γ(t) = A·sin(Ω t) (Ω = 2π·20 MHz). Then cos Γ(t) holds only even harmonics of Ω (DC, 40, 80 MHz…) and sin Γ(t) holds only odd ones (20, 60 MHz…).
- An optional input polarizer or diattenuator sits before the PC, with transmission axis x and diattenuation D. D = 1 is an ideal polarizer, D = 0 means no polarizer, and D = (ER−1)/(ER+1) for extinction ratio ER.
- Rotating dye: I(t) = e^{−t/τ}, r(t) = r0·e^{−t/θ}, and τc ≡ (1/τ + 1/θ)^−1.
- Phasor numbers are at f = 40 MHz (ω = 0.2513 rad/ns). The ideal single exponential for τ = 3.5 ns is g = 0.564, s = 0.496, m = 0.751.
- Numbers marked (calc) are my own evaluation of the formulas below, done with a short awk script. They assume r0 = 0.4, MB τ = 0.37 ns, θ_MB = 0.15 ns, ATTO 647N τ = 3.5 ns, θ = 0.30/0.45/0.60 ns, and MB-referenced calibration (the MB phasor is assumed to sit at τ = 0.37 ns).

## Q1. What does a Pockels-cell gate (with or without an input polarizer, then a PBS) do to polarized, unpolarized and partially polarized light, and what do the Bowman EO-FLIM papers do?

### Takeaway
A PC is a pure, voltage-controlled retarder. It modulates only the S1 and S3 parts of the light reaching it. Unpolarized light and S2 light (polarized along the PC axes) leave the PBS split 50/50 at all times and add a pure DC term to r = G/(G+U). So the modulation depth for any sample equals D + S1/S0 (normalised). With a good input polarizer (D ≈ 1), every emitter, polarized or not, is fully modulated and only half the photons are lost. With no polarizer, modulation equals the emission's own degree of linear polarization along the PBS axis. That would make depolarized bulk dye almost DC, partially polarized MB weakly modulated, and fixed dipoles modulated with an orientation-dependent sign. Every published Bowman/Kasevich EO-FLIM system polarizes the fluorescence before the PC: one PBS splitting into two PCs (polarization-diverse), or one polarizer throwing away 50%.

### Cited Findings
- Mueller matrix of a general linear retarder (slow axis θ, retardance δ): the first row is (1, 0, 0, 0), so S0 and unpolarized light pass unchanged. For θ = 45°, the second row is (0, cos δ, 0, sin δ), which gives S1' = S1·cos δ + S3·sin δ. An ideal horizontal polarizer is ½[[1,1,0,0],[1,1,0,0],0,0] — [Wikipedia, Mueller calculus](https://en.wikipedia.org/wiki/Mueller_calculus)
- Bowman et al. 2019 (Nat Commun 10, 4561): "Light from an imaging system is polarized with a beam-splitter, and the image associated with each polarization is aligned to propagate through different locations in a wide-aperture PC". A second PBS after the PC gives four images. "In cases where the PC aperture is limited, two separate PC crystals may be used." Transmission in the parallel and perpendicular beamsplitter channels is T∥ = sin²(Γ/2) and T⊥ = cos²(Γ/2) for "linearly polarized input". For the single-molecule data, "only two of the output frames (one output from first PBS) were used… limiting photon efficiency to ≈50%". In the thin-crystal demo, "only one polarization channel is demonstrated here. Both channels may be incorporated by adding a second PC or Wollaston prism" — [Bowman et al. 2019, arXiv 1812.06563](https://export.arxiv.org/pdf/1812.06563); [Nat Commun DOI 10.1038/s41467-019-12535-5](https://doi.org/10.1038/s41467-019-12535-5)
- Bowman & Kasevich 2021 (ACS Nano 15, 16043), resonant EO-FLIM at 19.5 MHz drive and 39 MHz laser. "Fluorescence emission is split on a first polarizing beamsplitter (PBS) and each polarization component is then modulated by a separate PC. A second PBS splits gated (G) and ungated (U) image intensities". "PBS cubes (Thorlabs PBS251) split polarizations before and after each PC". The gating function is "g(t) = sin²[A sin(Ωt)/2]… periodic with twice the frequency of the RF drive". The PCs sit near a Fourier plane of a 4f relay. Modulation depth is 86% and extinction 16.2 dB on frosted-glass laser reflection. The paper notes "reduced modulation depth at longer wavelengths" (Γ ∝ 1/λ), which must be calibrated — [Bowman & Kasevich, arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)
- Bowman, Huang, Schnitzer & Kasevich 2023 (Science 380, 1270): the PC is "placed between crossed polarizers (P and PBS) and driven at 20 MHz by a high voltage resonant transformer". "Fluorescence from the sample was first polarized, then polarization modulated by the Pockels cell". "Here, we modulated one input polarization and discarded half of the available signal on a first polarizer. This can be avoided in the future through addition of a second beam path". PBS251 cubes again. The IRF is from a quenched fluorescein standard. No anisotropy or magic-angle discussion was found in the text — [arXiv 2211.11229 (ar5iv)](https://ar5iv.labs.arxiv.org/html/2211.11229); [Science DOI 10.1126/science.adf9725](https://doi.org/10.1126/science.adf9725)
- Light-sheet EO-FLIM (2025): "fluorescence from the sample is polarized with a linear polarizer (P1), modulated with the Pockels cell (PC)", then a Wollaston prism. About 50% modulation depth is reported. No anisotropy or magic-angle discussion — [Knight et al., arXiv 2501.15012](https://arxiv.org/html/2501.15012v1)

### Inferences
- **General gate formula (my derivation from the Mueller matrices above).** With a diattenuator (D) before the PC and S3 ≈ 0:
  - G(t) = ½[(S0 + D·S1) + (D·S0 + S1)·cos Γ(t)]
  - U(t) = ½[(S0 + D·S1) − (D·S0 + S1)·cos Γ(t)]
  - r = G/(G+U) = ½ + ½·(D·S0 + S1)/(S0 + D·S1)·⟨cos Γ⟩, where ⟨⟩ is the convolution with the decay. "Crossed" versus "parallel" labelling only flips the sign.
  - Cases:
    - (a) Light fully polarized along x: full modulation.
    - (a′) Polarized along y with no polarizer: full modulation, but inverted (180°).
    - (a″) Polarized at 45° (S2, along the PC eigen-axes): no modulation at all, r ≡ ½.
    - (b) Unpolarized: modulation depth D, i.e. pure DC if there is no polarizer.
    - (c) Partially polarized: modulation (D + S1/S0)/(1 + D·S1/S0).
  - With D = 1 this reduces to G = I_x·cos²(Γ/2): only the x-component is detected, and its decay shape is all that matters.
- **The unpolarized fraction is a DC term only when there is no (or a weak) polarizer.** In that case an unpolarized fraction (1 − P) contributes (1 − P)·S0/2 to both G and U, which is exactly an "unmodulated" fraction in r. With an ideal polarizer, unpolarized light is fully modulated.
- **Circular/elliptical components need care.** Any S3 created between the polarizer and the PC (fold mirrors, dichroics at 45° convert S2 into S3) is modulated through sin Γ. That signal sits at 20/60 MHz, not 40 MHz. A pure 40-MHz harmonic analysis rejects it, but single-phase G/U look-up tables do not.
- **Polarizer quality.** A PBS251-type cube is usually specified only for the transmitted port (Tp:Ts ≥ 1000:1). The reflected port is much poorer, perhaps ~20:1 to 100:1 (my recollection, not verified, see Gaps). If the "input polarizer" is the reflected port of a cube, D ≈ 0.9–0.98, which is a small effect (see Q2 table, D = 0.9/0.98 rows).
- **Excitation geometry.** The ACS Nano paper used s-polarized TIRF for polarization measurements. Whether the user's 640 nm excitation is linear, and at what angle to the PBS axis after the dichroic and fold mirrors, sets the sign and size of every anisotropy effect below. A laser delivered through a non-polarization-maintaining single-mode fibre has a polarization that drifts with fibre stress and temperature. That would make these effects vary from day to day (speculative).

### Gaps
- The user's instrument layout (whether a polarizer sits before the PC, polarizer type and port, PC axis orientation, laser polarization at the sample) is unknown. All conclusions are given conditionally below.
- I could not open the Nat Commun or Science SI directly (paywall or captcha). Statements come from the arXiv versions.
- Thorlabs PBS251 reflected-port extinction was not verified from a datasheet.

## Q2. Time-resolved anisotropy in frequency-domain/EO lifetime measurement: magic angle, Spencer & Weber, high-NA corrections, and magnitude for τ = 3.5 ns, θ = 0.3–0.6 ns at 40 MHz

### Takeaway
With a good input polarizer, the detected decay is I_β(t) ∝ e^{−t/τ}[1 + r0·e^{−t/θ}·(3cos²β − 1)], where β is the angle between the excitation polarization and the polarizer axis. This is a two-exponential, so the phasor moves along a chord and no DC is created.
- At 40 MHz, ATTO 647N's apparent phase lifetime moves from 3.5 ns to about 3.1–3.3 ns (parallel detection, phasor inside the circle, modulation slightly higher), or to about 3.6–3.8 ns (perpendicular detection, phasor outside the circle).
- High NA shrinks these shifts by ~25%. The magic angle (54.7°) removes them.
- MB's own anisotropy biases the calibration by ≤0.05 ns.
- So with a polarizer, anisotropy cannot produce 20–50% demodulation. It can produce only a ≤0.4 ns phase shortening, and only if the analyser is near-parallel to the excitation.
- Without a polarizer the same physics (rotational decay of S1) becomes a large effect. See the Q2 case-B table.

### Cited Findings
- Bowman & Kasevich (ACS Nano 2021) fit solution dyes with I⊥(t) = (I0/3)·e^{−t/τ}(1 − r0·e^{−t/θ}) and I∥(t) = (I0/3)·e^{−t/τ}(1 + 2r0·e^{−t/θ}), with I∥ + 2I⊥ as the total and r0 fixed at 0.35. They note "DC offsets caused by different focus settings in the solution samples". They measured rotational correlation times of rhodamine 6G in several solvents from (G∥ − G⊥)/I. For single-molecule DNA-PAINT bursts, "the lifetime estimates of the parallel and perpendicular EO-FLIM channels also differ with the parallel channel giving a shorter lifetime. This difference is a signature of time-resolved polarization anisotropy" — [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)
- Anisotropy r = (I∥ − I⊥)/(I∥ + 2I⊥). Perrin: r = r0/(1 + τ/θ). For a sphere r(t) = r0·e^{−t/θ}, θ = ηV/(kT), with r0 ≤ 0.4. An emission polarizer at the magic angle 54.7° removes polarization artefacts caused by polarized excitation. Homo-FRET ("energy migration FRET") lowers anisotropy — [Wikipedia, Fluorescence anisotropy](https://en.wikipedia.org/wiki/Fluorescence_anisotropy)
- Spencer & Weber (J. Chem. Phys. 52, 1654, 1970): depolarization by Brownian rotation or intermolecular energy transfer is described by first-order linear differential equations and tested by phase fluorometry, including dilute solutions where Brownian rotation is the only cause of depolarization. The full text was not accessible to me — [DOI 10.1063/1.1673201](https://doi.org/10.1063/1.1673201) (abstract via [Scilit listing](https://scilit.com/publications/4a9fc78686a26fbf8492b051a6e4cc35) as summarised by search)
- Lakowicz-group frequency-domain work uses an emission Glan–Thompson polarizer at ~54° to the vertical to suppress polarization effects. Phase-angle differences between the ∥ and ⊥ components carry the rotational information (differential polarized phase fluorometry) — [Lakowicz et al. (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6952741); [Theory and application of differential polarized phase fluorometry](https://rd.springer.com/chapter/10.1007/978-1-4757-1634-4_30) (as summarised by search; not read in full)
- Axelrod (Biophys J 26, 557, 1979) derived formulae for the effect of high-aperture observation on fluorescence polarization ratios (Ka, Kb, Kc mixing factors) — [PMC1328570](https://pmc.ncbi.nlm.nih.gov/articles/PMC1328570); [DOI 10.1016/S0006-3495(79)85271-6](https://doi.org/10.1016/S0006-3495(79)85271-6)
- Fourkas (Opt. Lett. 26, 211, 2001) gives the polarization-resolved collection efficiencies of a dipole through a high-NA objective — [DOI 10.1364/OL.26.000211](https://opg.optica.org/abstract.cfm?URI=ol-26-4-211)

### Inferences
**Phasor of a detected polarized component.** This is exact for a single rotational correlation time. The detected signal is a sum of two exponentials:
- A_τ = τ at lifetime τ
- A_c = r0·c·τc at lifetime τc
- c = 2 for parallel, −1 for perpendicular, 0 for magic angle (c = 3cos²β − 1)

The phasor is P = (A_τ·P(τ) + A_c·P(τc))/(A_τ + A_c), with P(x) = 1/(1 − iωx).

| Case A: ideal polarizer, low NA (calc, MB-calibrated) | θ = 0.30 | θ = 0.45 | θ = 0.60 |
|---|---|---|---|
| ∥ (β = 0): τφ / τm (ns) | 3.26 / 3.47 | 3.15 / 3.44 | 3.07 / 3.40 |
| ⊥ (β = 90°): τφ / τm | 3.63 / 3.51 | 3.71 / 3.52 | 3.77 / 3.54 |
| magic (54.7°) | 3.50 / 3.50 | 3.50 / 3.50 | 3.50 / 3.50 |

- ∥ detection puts the phasor inside the circle with τφ < τm, but modulation rises slightly (m 0.754–0.760 against 0.751). It is never demodulated.
- ⊥ detection puts the phasor slightly outside the circle, with phase longer.
- MB raw: ∥ gives τφ 0.32 ns, ⊥ gives 0.40 ns, against 0.37. The modulation change is under 0.1%. MB anisotropy is therefore a negligible calibration error with a polarizer present.

**High NA (NA 1.49, n = 1.518, α = 79°).** I used Fourkas-type collection coefficients from memory, not verified from full text: A = 1/6 − cosα/4 + cos³α/12, B = cosα/8 − cos³α/8, C = 7/48 − cosα/16 − cos²α/16 − cos³α/48.
- An in-plane dipole has a maximum polarization degree in the image plane of p = C/(A+B) = 0.92 (it → 1.00 as NA → 0).
- An isotropic ensemble photoselected by in-plane linear excitation has an initial p0 = 2C/(5A+4B) = 0.38 at NA 1.49, against 0.50 = 3r0/(2+r0) in the low-NA limit. The low-NA limit reproduces the textbook value, which is a self-consistency check on the formulas.
- So high-NA collection scales every anisotropy-driven term by ~0.76. In TIRF/HILO the z-component of the excitation field adds a further reduction (not quantified).

**Case B: no proper input polarizer (diattenuation D), excitation polarization along the PBS axis.** Here the modulated signal is D·S0(t) + S1(t), with S1(t) = p0·I(t)·e^{−t/θ}, and the DC is S0 + D·S1. The rotational term turns into a short-lifetime (τc ≈ 0.36 ns) modulated component, and the depolarized remainder turns into DC.

| D (calc, p0 = 0.38, MB-calibrated) | MB modulated amplitude vs a polarized source | ATTO τφ (ns), θ = 0.30–0.60 | ATTO τm (ns), θ = 0.30–0.60 |
|---|---|---|---|
| 0 | 0.11 | 0.54–0.78 | 7–14 |
| 0.05 | 0.16 | 2.07–1.74 | 9.1–5.9 |
| 0.10 | 0.21 | 2.57–2.20 | 7.2–5.35 |
| 0.30 | 0.40 | 3.13–2.88 | 5.0–4.3 |
| 0.90 | 0.92 | 3.37–3.26 | 3.60–3.53 |
| 0.98 | 0.98 | 3.38–3.27 | 3.51–3.47 |

- With D ≈ 0.05–0.3, case B reproduces the observed ATTO numbers (τφ 2.2–2.9 ns, τm 5–10 ns) almost quantitatively.
- The price is that MB's absolute modulation is only 15–40% of that of a polarized source such as laser reflection.
- If the excitation is perpendicular to the PBS axis (p0 = −0.38, D = 0.3), ATTO instead moves to τφ 3.9–4.6 ns, on or outside the circle. At D ≈ 0.1 the MB signal nearly cancels and calibration fails.
- If the excitation is at 45° to the PBS axis, S1 = 0 and the differential effect vanishes. Only the common factor D remains, which cancels in calibration.

### Gaps
- No measured rotational correlation time of free ATTO 647N in water was found. The 0.3–0.6 ns range is the user's assumption; the search returned only an Atto-647 protein-label study ([Springer](https://link.springer.com/doi/10.1007/s11082-023-05709-5)). r0 for ATTO 647N and MB at 640 nm excitation was not found. Values below 0.4 shrink every anisotropy term proportionally.
- The exact Spencer–Weber phase/modulation formulas (tan Δ, Λ) were not retrieved. The direct two-exponential sum above is equivalent for an isotropic rotor.
- The Fourkas coefficients are recalled, not quoted. The paywalled full text was not read.

## Q3. Can photoselection plus a polarization-analysing gate give reduced or inverted modulation for some fixed-dipole orientations? How do ensembles (beads) average?

### Takeaway
With a good input polarizer, no: a fixed dipole's polarization is time-invariant, so the polarizer only scales its brightness and the decay shape (phasor) is unchanged. Without one, yes, strongly. A fixed emitter's modulation is (D + p)/(1 + D·p), where p = S1/S0 depends on its in-plane angle (p ≈ 0.92·cos2φ for in-plane dipoles at NA 1.49).
- Dipoles near 45° to the PBS axis are null when p = −D.
- Dipoles nearer the y axis than that are inverted (180° phase).
- Strongly x-aligned dipoles appear outside the universal circle after MB calibration.
- A rigid, photoselected bead ensemble behaves like a single emitter with p = p0 ≈ 0.38 (less with homo-FRET), so it is also pushed outside the circle in case B.

### Cited Findings
- The ACS Nano EO-FLIM paper reports a "static polarization anisotropy" for DNA-tethered single molecules and different ∥/⊥ channel lifetimes, which shows that EO-FLIM channels are polarization-selective for single emitters. It also states that polarized excitation is needed for these measurements, with s-polarized light for TIRF — [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)
- High-NA polarization-resolved detection of a fixed single dipole gives intensities in orthogonal channels that depend on its 3D orientation, enough to determine the orientation — [Fourkas 2001](https://opg.optica.org/abstract.cfm?URI=ol-26-4-211); [Lieb, Zavislan & Novotny 2004, JOSA B](https://opg.optica.org/abstract.cfm?URI=josab-21-6-1210)

### Inferences
**Case A (polarizer present).** All fixed molecules share the same phasor apart from shot noise and their true lifetime spread. No inversion is possible. This matches the observation that no single molecules were inverted.

**Case B (calc, MB-calibrated, true τ = 3.5 ns).** The phase of a fixed emitter is unaffected by p. It reads about 3.6–3.75 ns rather than 3.5 because MB's modulated part is dominated by its fast-depolarizing term, which looks shorter than 0.37 ns. Calibrated modulation by p:
- D = 0.10:
  - p = +0.3 gives m = 1.40 (far outside)
  - p = +0.1 gives 0.72
  - p = −0.1 gives null
  - p = −0.3 gives inverted (|m| 0.75, 180°)
- D = 0.30:
  - p = +0.6 gives 1.44
  - p = +0.3 gives 1.04 (just outside)
  - p = +0.1 gives 0.73
  - p = −0.1 gives 0.39
  - p = −0.3 gives null
  - p = −0.6 gives inverted
- D = 0.9: m = 0.53–0.80 for p = −0.6 to +0.6, with no inversion.

**Photoselection biases the sample but does not remove inversions.** With in-plane linear excitation along the PBS axis, excitation goes as cos²φ, so negative-p (y-ish) molecules are dimmer. For D = 0.1 and in-plane dipoles, 47% of molecules have p < −D. They are on average ~3× dimmer and carry ~15% of the photons (my integration). An intensity threshold would remove some but not all of them. So "no inverted molecules" argues against case B with D ≲ 0.5, unless the excitation is very strongly polarized and the detection threshold is high.

**Beads (rigid dye, many orientations).** Under case A, beads are unaffected. Under case B with no homo-FRET, beads carry p ≈ p0·(r_bead/r0) ≈ 0.38 and would sit well outside the circle (m_cal ≈ 1.4–2 for D = 0.1–0.3). Strong homo-FRET makes them behave like rotating dye (Q4). The observed "on/slightly outside at 3.2 ns" is a modest excursion, which fits case B only with large D or a weak bead anisotropy.

### Gaps
- No literature measuring EO-FLIM (or other polarization-gated FLIM) phasors of fixed dipoles without an input polarizer was found.
- The 3D (out-of-plane) orientation distribution of immobilised ATTO 647N and the TIRF z-field were not modelled.

## Q4. Homo-FRET depolarization in concentrated, aggregated or bead-loaded dye, and its effect in polarization-gated detection

### Takeaway
Homo-FRET transfers excitation between identical dyes within about R0. It depolarizes emission on the transfer timescale without changing the population decay (if there is no quenching), so it acts exactly like an extra fast rotational channel: θ_eff^−1 = θ_rot^−1 + k_transfer.
- With a polarizer, it only shrinks the small Q2 anisotropy shifts.
- Without a polarizer, it converts emission into DC. Heavily loaded beads or clumps would then look demodulated, like bulk dye, rather than sitting outside the circle.
- At typical solution concentrations (nM–µM), homo-FRET is negligible.

### Cited Findings
- Homo-FRET ("energy migration FRET") lowers measured anisotropy because emission comes from molecules other than the one excited — [Wikipedia, Fluorescence anisotropy](https://en.wikipedia.org/wiki/Fluorescence_anisotropy)
- Homo-FRET-induced depolarization grows with the number of fluorophores in a cluster when the inter-fluorophore distance is below ~0.8·R0 — [PMC3976527](https://pmc.ncbi.nlm.nih.gov/articles/PMC3976527) (as summarised by search)
- In dye-loaded polymer nanospheres, "a high local density of fluorescent molecules enforces a depolarization of observed fluorescence". Photoselective bleaching can restore polarization by restricting homo-transfer. This is patent literature and not peer reviewed — [US 9376315](https://patents.justia.com/patent/9376315)
- EO-FLIM time-resolved anisotropy "may also be used to detect homo-FRET" — [Bowman & Kasevich, arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)

### Inferences
- **Bulk ATTO 647N at working concentrations.** Homo-FRET is irrelevant: the critical concentration for R0 ≈ 5–6 nm is in the mM range (standard Förster critical-concentration estimate; not sourced here).
- **ATTO 647N aggregates or surface clumps.** These may depolarize on sub-ns timescales (and be partly quenched as dimers). In case B they would add to DC; in case A they would do nothing beyond the Q2 shifts.
- **The 100 nm beads as a discriminator.** If the beads are heavily loaded and therefore near-depolarized (likely for commercial FluoSpheres/TetraSpeck-type beads, but not verified), case B predicts demodulated beads, which contradicts the observed on/outside-circle beads. If the beads keep substantial anisotropy, case B predicts beads well outside the circle. Either way, measuring the bead's static polarization (G+U totals in ∥ vs ⊥ excitation) is diagnostic.

### Gaps
- No quantitative anisotropy or homo-FRET data for commercial 100 nm dye-loaded beads in the far red was found.
- No ATTO 647N aggregation and anisotropy data in water was found.

## Q5. Literature on polarization artefacts in polarization-based optical gating (Kerr gates, Pockels gates, polarization-resolved EO-FLIM)

### Takeaway
Polarization-based gates are inherently polarization analysers. The Kerr-gate and EO-FLIM literature uses them to measure anisotropy (∥ and ⊥ channels give different apparent lifetimes) rather than treating it as an error. Explicit artefact analyses are sparse. No paper was found that discusses an unpolarized fraction producing DC in a Pockels gate without an input polarizer. That follows directly from Mueller algebra, which is presumably why every EO-FLIM paper polarizes first.

### Cited Findings
- Optical Kerr gate: a Kerr medium between crossed polarizers becomes transiently birefringent. The gate is open for about the pulse duration divided by √2 (50–100 fs pulses), with relative throughput about 0.02 — [Andor/Oxford Instruments application note](https://andor.oxinst.com/learning/view/article/femtosecond-fluorescence-spectroscopy-based-on-the-optical-kerr-effect)
- Incoherent fluorescence optical Kerr gating can measure fluorescence anisotropies and reorientation times, demonstrated on rhodamine 6G in ethanol with separate ∥ and ⊥ signals — [OLB-PM-16761841 record](https://ngdc.cncb.ac.cn/openlb/publication/OLB-PM-16761841) (as summarised by search; full paper not read)
- Even "magic angle" intensity approaches can give contaminated total intensities when anisotropy is high, and higher anisotropy means larger distortion — [US patent 6956646](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/6956646) (patent, as summarised by search)
- Polarization-resolved EO-FLIM: for PAINT bursts the perpendicular lifetime was longer than the parallel one, and solution rotational correlation times were extracted from (G∥ − G⊥) — [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)
- Tilted dichroic elements produce polarization-dependent transmission, and the G-factor includes dichroic, filter and polarizer contributions. Tilted dichroics give "systematic changes in brightness associated with changing the excitation polarization state". This means a microscope's dichroic and fold mirrors act as a partial diattenuator (D ≠ 0) even with no deliberate polarizer — [Automatic G-factor calibration patent](https://patents.justia.com/patent/20010033376); [TIRF anisotropy imaging methods, PMC5735343](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5735343/)
- Off-axis birefringence in thick longitudinal KD*P limits the angular acceptance to ~4–6 mrad. This limits the field of view (Fourier-plane PC) or the NA (image-plane PC), and the gating efficiency falls for off-axis rays — [Bowman et al. 2019](https://export.arxiv.org/pdf/1812.06563); [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)

### Inferences
- **Off-axis birefringence links gate efficiency to emission geometry (polarization-optics related, not anisotropy).** Emitters at the coverslip (single molecules, beads) emit supercritical-angle light into the outer pupil (NA > 1.33). Bulk dye in water does not.
  - PC in an image-like plane: angle maps to pupil position. Surface emitters would then be less modulated, which is the opposite of what was observed.
  - PC in a Fourier plane (as in ACS Nano): pupil maps to position on the crystal, and field position maps to angle. Defocused bulk HILO emission arriving at larger field angles could be less modulated.
  - This is worth checking with a flat-field polarized source, but it is not intrinsically about rotation.
- **Wavelength (retardance dispersion).** Γ ∝ 1/λ, so MB (emission ≈ 685 nm) and ATTO 647N (≈ 665 nm) see Γ differing by ~3%. That is a small, polarization-optics-based difference in gate shape. ACS Nano flags reduced modulation depth at longer wavelength.

### Gaps
- No paper was found that analyses DC or demodulation artefacts from unpolarized fluorescence in a Pockels gate lacking an input polarizer, or rotational artefacts in Kerr-gated lifetimes beyond anisotropy measurement.

## Q6. Mechanism-by-mechanism consistency with the observed facts

### Takeaway
- **Input polarizer present (as in all Bowman designs).** No polarization mechanism produces 20–50% DC for a rotating dye. Anisotropy gives at most about −0.4 ns of phase (∥) and slightly increased modulation, and MB anisotropy bias is ≤0.05 ns. Polarization is then not the explanation, and the cause lies elsewhere (counts/background calibration, photophysics, focus/HILO geometry).
- **No input polarizer, or only the weak diattenuation of a dichroic or mirrors (D ≈ 0.05–0.3).** One mechanism reproduces the ATTO numbers (τφ 2.2–2.9 ns, τm 5–10 ns). It also predicts low absolute MB modulation, strong dependence on excitation polarization angle, inverted or null fixed single molecules, and beads far outside the circle. The absence of inverted molecules and the only-slightly-outside beads argue against it.
- **The cheapest decisive test** is to check for an input polarizer and compare MB modulation depth with polarized laser reflection.

### Cited Findings
- All published EO-FLIM implementations polarize the fluorescence before the PC: Nat Commun 2019 (first PBS), ACS Nano 2021 (first PBS with two PCs), Science 2023 (polarizer P, 50% discarded), light-sheet 2025 (polarizer P1). Measured modulation depths were 86% on laser reflection (ACS Nano) and ~50% (light sheet) — [arXiv 1812.06563](https://export.arxiv.org/pdf/1812.06563); [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313); [arXiv 2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229); [arXiv 2501.15012](https://arxiv.org/html/2501.15012v1)
- The parallel EO-FLIM channel gives a shorter lifetime than the perpendicular one for rotating emitters (direction matches case A) — [arXiv 2104.11313](https://arxiv.org/pdf/2104.11313)

### Inferences
**Mechanism vs observation** (✔ consistent, ✘ contradicts, ~ partial):

**M1. Rotational anisotropy with a good polarizer (case A).**
- ATTO phase shortening: ~. At most 3.5 → 3.1 ns (∥ only); observed 2.2–2.9 ns.
- ATTO 20–50% demodulation: ✘. Modulation rises slightly.
- No inverted single molecules: ✔.
- Single molecules and beads on/outside the circle: ✔ only if the ⊥ geometry is used, otherwise neutral.
- MB as zero reference: bias ≤0.05 ns, negligible.

**M2. No or weak polarizer, rotational S1 decay (case B, excitation ∥ to PBS axis).**
- ATTO phase shortening: ✔ (D 0.05–0.3).
- ATTO demodulation: ✔ (D 0.05–0.3).
- No inverted single molecules: ✘ (inversion expected for p < −D, ~half of in-plane molecules at D = 0.1). Only partly rescued by photoselection dimming.
- Single molecules and beads outside the circle: ✔ qualitatively, but the predicted excursion (m up to 1.4–2) is larger than the observed "slightly outside".
- MB as zero reference: MB modulation only 15–40% of a laser reflection, which is easily checked.

**M3. Case B with excitation ⊥ or at 45° to the PBS axis.**
- ATTO phase shortening: ✘ (⊥: phase lengthens; 45°: no differential effect).
- ATTO demodulation: ✘ (⊥: modulation ≈ 1, outside the circle).
- No inverted single molecules: depends on D.
- MB as zero reference: at small D, MB signal nearly cancels in the ⊥ case.

**M4. S2→S3 conversion by mirrors between the polarizer and the PC.**
- ATTO phase shortening: none at 40 MHz.
- ATTO demodulation: adds 20 MHz content, which can bias single-phase LUT ratios.
- Not sample-specific unless polarization differs between samples.

**M5. Homo-FRET (beads, clumps).**
- ATTO phase shortening: no effect in bulk.
- ATTO demodulation: in case B, depolarized beads would be demodulated.
- Single molecules and beads outside the circle: with strong homo-FRET, beads on the circle is a ✘ for case B.

**M6. Off-axis PC birefringence × supercritical-angle fluorescence and defocus.**
- ATTO phase shortening: none.
- ATTO demodulation: possible DC for HILO bulk light at large field angles (Fourier-plane PC).
- No inverted single molecules: ✔.
- Single molecules and beads outside the circle: the image-plane PC case predicts the opposite sign.
- Calibrate with a flat-field polarized source.

**M7. Retardance dispersion (λ).**
- Effect is ~3% between MB and ATTO emission, too small.

**Predicted signatures of case B (no or weak polarizer), useful as tests.**
1. MB modulation depth would be only ≈ 15–40% of that of frosted-glass/laser-reflection (polarized) illumination, against ≈ 86% in Bowman's polarized system.
2. Rotating the excitation polarization (λ/2 plate) by 90° would flip ATTO from τφ ≈ 2–3 ns (inside) to ≈ 4–4.6 ns (on/outside). At 45° the effect would disappear.
3. Inserting a linear polarizer before the PC (along the PBS axis) should make ATTO return to about 3.1–3.4 ns with near-full modulation.
4. Fixed single molecules should show a broad, orientation-correlated modulation distribution, including null and inverted molecules among the dimmer, y-oriented ones.

If tests 1–3 fail (a polarizer exists, or rotating the excitation polarization does nothing), the bulk-ATTO demodulation is not polarization-driven. It should then be sought in the count-dependent and background calibration issues noted in the project's own findings, or in photophysics (triplet/cis-trans or exposure-dependent states), which are outside this note's scope.

### Gaps
- Without knowing whether the instrument has an input polarizer, the excitation polarization angle, or the absolute MB modulation depth relative to a polarized reference, cases A and B cannot be decided from the literature. This needs a 10-minute bench check.
- All case B magnitudes assume a single-exponential rotational decay, r0 = 0.4 for both dyes, θ_MB = 0.15 ns, and an MB-referenced calibration. Different r0 or θ values scale them proportionally. My numerical results come from my own derivation and are not literature values.
