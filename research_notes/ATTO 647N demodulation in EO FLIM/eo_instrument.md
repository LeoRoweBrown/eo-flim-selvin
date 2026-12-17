# Instrument / optical / electro-optic mechanisms that change apparent gate modulation in EO-FLIM

Scope: effects in a Pockels-cell (PC) gated wide-field FLIM microscope, of the Bowman/Kasevich type, that can make some light look demodulated (or over-modulated) relative to a methylene blue (MB) reference. The emphasis is on what depends on ray angle, wavelength, polarization, field position, focus, temperature, RF power and intensity.

Notation used below:
- Gate g(t) = sin²[Γ(t)/2], with Γ(t) = a·sin(ωt), a = Aπ, A = V/Vπ, and RF = 20 MHz, so the gate repeats at 40 MHz.
- By the Jacobi–Anger expansion, the 40 MHz (2ω) gate amplitude is J2(a) and the DC term is [1 − J0(a)]/2.
- Calculations marked "[my calc]" were done in this session with a small Jones-matrix and phasor script. They are inferences, not sourced facts.

---

## 1. What the Bowman/Kasevich EO-FLIM papers report (crystal, geometry, FOV, polarizers, calibration, artefacts)

### Takeaway
Every Bowman/Kasevich EO-FLIM system reports a field-dependent gate.
- The authors attribute it to off-axis (angle-dependent) static birefringence in the crystal.
- They handle it with local or block-wise IRF and lookup-table calibration, not a global one.
- They polarize the fluorescence before the PC, either with a PBS that splits it into two channels or by throwing half away.
- They note wavelength dependence below Vπ, RF-heating limits and RF phase drift.
- None of them analyse emission anisotropy as an error source for the lifetime, and none uses a zero-lifetime dye like MB (they use frosted glass, quenched fluorescein, or a 5 ns plastic standard).

### Cited Findings
**Nat. Commun. 2019, pulsed-drive PCs** ([Bowman, Klopfer, Juffmann, Kasevich 2019, doi:10.1038/s41467-019-12535-5](https://doi.org/10.1038/s41467-019-12535-5); full text read via [arXiv:1812.06563](https://ar5iv.arxiv.org/html/1812.06563))
- Standard PCs use "thick (30-50 mm) potassium dideuterium phosphate (KD*P) crystals with longitudinal field." The commercial PC was "a 10 mm aperture, 40 mm thick dual crystal longitudinal KD*P PC" in a 50 Ω line.
- A home-built PC was 3 mm thick with a 20 mm aperture, also longitudinal KD*P.
- Drive was pulsed HV, not RF: 1.3 kV, 2.8 ns FWHM, reaching 85% of Vπ, at a 5–15 kHz repetition rate.
- "Off-axis rays experience different birefringent phase shifts than those on-axis."
- Where the PC sits decides what is limited:
  - PC in an image plane: the image-plane NA is limited to about M·α.
  - PC in infinity space: the FOV ≈ 2·tan(α)·f_obj.
- Acceptance numbers:
  - Thick crystal: α ≈ 4 mrad, which gives a 10 µm FOV with a 1.4 NA objective (f_obj = 1.8 mm).
  - Gating efficiency (Iπ − I0) is high "within 6 mrad half-acceptance angle" for 30 mm KD*P, computed from a conoscopic (isogyre) pattern through crossed polarizers.
  - The 3 mm crystal reaches α ≈ 20 mrad, giving a 300 µm FOV.
- Compensation: a positive-uniaxial static plate (MgF2 or YVO4) cancels off-axis birefringence at V = 0. But "KD*P becomes biaxial with applied field, preventing full high voltage compensation."
- Polarization: input light is split by a PBS, and each polarization goes through a different part of the PC aperture. A second PBS after the PC gives four frames.
  - Transmission: T∥ = sin²(δ/2), T⊥ = cos²(δ/2).
  - The single-molecule data used only one polarization (about 50% photon efficiency).
- Calibration: "IRFs were acquired using a frosted glass sample"; a short-lifetime dye is also possible. "A constant IRF is assumed across a conservative FOV. This may cause position-dependent lifetime errors."
- Other limits stated:
  - Piezoelectric resonances limit conventional KD*P PCs to repetition rates in the tens of kHz.
  - "High intensity significantly reduced lifetime in this sample, possibly due to photochemistry" (at 3 mW).
  - Background plus camera dark current is the dominant error term.

**ACS Nano 2021, resonant drive** (Bowman & Kasevich, ACS Nano 15(10):16043; [arXiv:2104.11313](https://arxiv.org/abs/2104.11313), full text read via [ar5iv](https://ar5iv.labs.arxiv.org/html/2104.11313))
- Crystals: "10 mm aperture longitudinal field dual-crystal KD*P units with 40 mm length (Lasermetrics 1072)."
  - The faces are index-matched and immersed in fluorocarbon oil, with Fluorinert FC-40 cooling.
  - A 4f relay puts a Fourier plane near each PC, so the PCs sit in a pupil plane.
- Polarization-diverse design: PBS1 (Thorlabs PBS251) splits the fluorescence into two polarizations, each with its own PC (PC1, PC2). A second PBS separates G and U, giving four images on one Andor Neo 5.5 sCMOS.
- Drive:
  - 19.5 MHz RF, half of the 39 MHz laser rate, from a Novatech 409B DDS.
  - Series LC tank, with the PC acting as the capacitor; 25–40 W RF from ENI 325LA amplifiers.
  - Operated at A ≈ 0.7–0.85 Vπ at 532 nm, or about 0.65 Vπ for long acquisitions.
  - Gate g(t) = sin²[Aπ·sin(ωt)/2], which is about 13% steeper than a sinusoid.
- Field of view: about 150 µm (20×, 0.8 NA) or about 30 µm (60× TIRF, 1.49 NA). The paper says: "This happens due to off-axis birefringence effects in these crystals."
- Measured gate: "average modulation depth of 86%" and "extinction of 16.2 dB" over a 100×100 px ROI; per-pixel maps are in Supp. Fig. 2.
- Spatial variation was handled with local, block-wise gating calibration.
- Wavelength: the dependence is smallest near Vπ. Below Vπ, "reduced modulation depth at longer wavelengths" must be accounted for (Supp. Fig. 7). They corrected it with band-pass measurements or with a calibration sample of known lifetime.
- Calibration samples:
  - Gate: laser reflection from frosted glass.
  - Lifetime: Thorlabs FSK4 orange plastic slide, 5 ns.
- Limitations stated:
  - "Thermal effects limit our run time to 40 seconds"; RF is on only while imaging.
  - Thermal image distortion.
  - RF phase drift in long runs, pre-calibrated and corrected.
  - "Background subtraction errors ... can easily bias lifetime measurements."
- Anisotropy:
  - They used polarized excitation and extracted time-resolved anisotropy from the ∥ and ⊥ channels, assuming r0 = 0.35.
  - In DNA-PAINT bursts, "the perpendicular lifetime estimate is larger than the parallel," which they attribute to fluorophore rotation.
  - The FRET pair was Atto 532 / Atto 647N.

**Science 2023 in vivo voltage EO-FLIM** ([arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229))
- Crystal: lithium tantalate, not KD*P, because DKDP has "limited angular acceptance."
  - A pair of 9×9×10 mm crystals, field transverse to the optical axis.
  - The two crystals are rotated 90° with reversed fields, which "enables cancellation of off-axis birefringent phase shifts."
  - A liquid-crystal variable waveplate (Thorlabs LCC1421-A) zeroes the static birefringence.
- Placement and polarization:
  - The image plane is near the crystals.
  - "We modulated one input polarization and discarded half of the available signal on a first polarizer."
  - A third PBS cube recombines the paths "to equalize optical path lengths."
- Drive: about Vπ (≈1.2 kV) at 19.5 MHz with 9.3 W RF, through a resonant transformer (unloaded Q = 117).
- Heating and calibration:
  - Dielectric losses heat the crystals; they are cooled through AlN plates on a water loop.
  - IRF from saturated fluorescein quenched with KI.
  - IRF and lookup table are determined "locally from the same image region of interest."
- Background with a different lifetime caused "slow drifts ... at the 50-100 ps level."

**Light-sheet EO-FLIM 2025** ([Knight, …, Kasevich, Bowman, arXiv:2501.15012](https://arxiv.org/html/2501.15012v1))
- Crystal pair: 17 mm square aperture, 5 mm thick, driven resonantly at 80 MHz.
- A linear polarizer P1 before the PC; a Wollaston prism splits G and U.
- Modulation depth was only about 50%, "a result of the Pockels cell crystal dimensions."
- "The Pockels cell produces a spatially dependent IRF," so a spatially dependent lookup table is used.
- IRF came from quenched fluorescein.
- In roots, the more strongly illuminated side showed shorter lifetimes, described as intensity-dependent.

**Patent and thesis**
- [US 11592393 B2 (Stanford; Bowman/Kasevich)](https://patents.google.com/patent/US11592393B2/en):
  - Restates the NA and FOV limits above.
  - Compensated transverse dual-crystal designs (crystals rotated 90°, or with a half-wave plate between them, and reversed field) cancel both off-axis and thermal birefringence. This is "theoretically perfect" when the optical axis is perpendicular to propagation.
  - RbTiOPO4 and LiTaO3 dual-crystal cells with apertures above 10 mm exist.
  - Calculated gating with Vπ set at 532 nm is efficient over about a 100 nm band (Fig. 7A).
  - Suggests polarization conversion for unpolarized light, or per-pixel polarizer sensors.
  - Fluorescence anisotropy is not discussed.
- Bowman's Stanford PhD thesis, "Electro-optic techniques for nanosecond imaging and applications to fluorescence lifetime microscopy," is at [purl.stanford.edu/vm973kq1178](https://purl.stanford.edu/vm973kq1178). Only the abstract was available to me.

### Inferences
- In every implementation the gate varies across the field, and the authors' answer is local (block-wise or per-ROI) calibration. A residual spatial pattern in the dye-to-MB comparison is therefore expected unless MB is used as a per-pixel IRF. But a pattern caused purely by the crystal would appear in MB too, and would cancel when the dye is referenced pixel by pixel.
- Bowman's group always puts a polarizer (or a polarization-splitting PBS) before the PC. A description of "PC → PBS" with no input polarizer, if literally true, would be a major departure from their design (see section 4).

### Gaps
- I could not get Bowman's thesis full text or the ACS Nano Supplementary Figs. 2 and 7 (per-pixel modulation maps and wavelength dependence), so I have no published numbers for how much the modulation varies across the field in KD*P systems.
- I found no Selvin-lab or Illinois EO-FLIM publication or preprint in the searches.
- None of the papers reports MB or another zero-lifetime dye in the red as a reference, or compares a solution dye with immobilised single molecules of the same dye.

---

## 2. Pockels-cell physics: angular acceptance, static retardance, wavelength, piezo, thermal, photorefractive effects

### Takeaway
How a static (DC) retardance Γ0 in the light path affects the 40 MHz gate depends on its orientation:
- With its axes parallel to the Pockels-induced axes (45° to the polarizers), it scales the 40 MHz gate amplitude by about cos Γ0 and moves the lost power into a 20 MHz term. The 20 MHz term does not correlate with 40 MHz excitation, so the light looks demodulated.
- With its axes along the polarizer axes, it has no effect.

Sources of Γ0 and their likely size:
- Off-axis rays in a 40 mm KD*P crystal reach Γ0 ≈ 0.1 rad at 4 mrad (<1% demodulation) and about 0.7 rad at 10 mrad (about 23% demodulation), only along the isogyre diagonals.
- The wavelength difference between 669 and 686 nm changes the gate by only 0–3%, in the over-modulation direction for the dye.
- Thermal and RF-drive drift and piezo effects act on every sample in the same way, at the same time.

### Cited Findings
- Off-axis retardance is modelled by treating the PC as a homogeneous retarder whose retardance comes from transforming the crystal axes. It shows up as a conoscopic isogyre pattern between crossed polarizers ([US 11592393 B2](https://patents.google.com/patent/US11592393B2/en); [Bowman 2019](https://ar5iv.arxiv.org/html/1812.06563)).
- A two-crystal dual KD*P PC has about the same acceptance as one crystal of the same total thickness (α ≈ 4 mrad), because rotating a longitudinal z-cut crystal by 90° does not cancel the rotationally symmetric off-axis term ([US 11592393 B2](https://patents.google.com/patent/US11592393B2/en)).
- Compensators:
  - Static compensators cancel the term only at V = 0 ([Bowman 2019](https://ar5iv.arxiv.org/html/1812.06563)).
  - The Qioptiq/Excitelas wide-angle cell uses LiTaO3 plus sapphire compensators, with a compensator thickness condition d_K = −d·(n_K²Δn)/(n²Δn_K). The second crystal also balances temperature-induced index changes "provided both crystals are at the same temperature" ([US 12656636 B2](https://patents.google.com/patent/US12656636B2/en)).
- Wavelength:
  - Below Vπ, longer wavelengths get a lower modulation depth; near Vπ the dependence is minimal ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)).
  - Vπ in KD*P scales with λ: the transmission is sin²(δ/2) with δ = 2π·r63·V·no³/λ ([Bowman 2019](https://ar5iv.arxiv.org/html/1812.06563)).
- Piezoelectric ringing:
  - It comes from acoustic waves in the crystal launched by HV pulses. At high switching rates they do not decay before the next pulse, so contrast falls. A DKDP cell's intensity pulsation was cut up to five times with bipolar burst drive ([Symmetry 13, 677 (2021)](https://mdpi.com/2073-8994/13/4/677)).
  - KD*P cells can take tens of µs to settle (70–100 µs at Jefferson Lab), while RTP cells are nearly ringing-free but less uniform, so their extinction is worse ([arXiv:2106.09546](https://arxiv.org/abs/2106.09546)).
  - DKDP shows the strongest ringing of the common PC crystals ([EKSMA Pockels cell guide](https://www.eksmaoptics.com/cp/pockels-cells-guide); vendor source).
  - Continuous resonant (sinusoidal) drive avoids exciting piezo resonances, which is the argument for resonant EO-FLIM ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313); [US 11592393 B2](https://patents.google.com/patent/US11592393B2/en)).
- RF heating:
  - Dielectric heating requires coolant immersion or AlN plates, and run time was limited to 40 s ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313); [arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229)).
  - The resonant transformer had Q = 117, so its bandwidth is about 170 kHz at 19.5 MHz ([arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229)).

### Inferences
**Static-retardance law [my calc, Jones model]**
- Setup: polarizer along x, PC with axes at 45°, analyzer along y (the G view), A = 0.8, plus a static retarder Γ0 at angle ψ.
- With ψ = 45° (parallel to the induced axes), the 40 MHz amplitude relative to Γ0 = 0 is:

  | Γ0 (rad) | 40 MHz amplitude (relative) | ≈ cos Γ0 |
  |---|---|---|
  | 0.1 | 0.995 | 0.995 |
  | 0.2 | 0.981 | 0.980 |
  | 0.3 | 0.958 | 0.955 |
  | 0.5 | 0.883 | 0.878 |
  | 0.8 | 0.708 | 0.697 |
  | 1.0 | 0.554 | 0.540 |

  - The mean (DC) transmission barely changes (0.527 → 0.515), and a 20 MHz term appears with depth ≈ sin Γ0.
  - Analytically: g(t) = ½[1 − cos Γ0·(J0(a) + 2J2(a)cos 2ωt + …) + sin Γ0·(2J1(a)sin ωt + …)].
- With ψ = 0 (axes along the polarizers), there is no effect. With ψ = 22.5°, the effect is intermediate (0.94 at Γ0 = 0.5).
- So a spread of Γ0 within one pixel reduces the 40 MHz term by ⟨cos Γ0⟩. For the static part this acts as a pure DC (unmodulated) fraction with no phase shift. This is the same signature as the observed dye "unmodulated part", but it would apply equally to MB at the same pixel unless Γ0 depends on wavelength.

**Size of the off-axis retardance in KD*P [my calc]**
- Assumptions: KD*P n_o ≈ 1.502, n_e ≈ 1.462 near 670 nm (approximate values I assumed, not sourced).
- Formula: Γ0 ≈ (2πL/λ)·(n_o³/2)(1/n_e² − 1/n_o²)·(θ_ext/n_o)².
- For L = 40 mm and λ = 670 nm:
  - θ_ext = 2 mrad → Γ0 = 0.03 rad
  - θ_ext = 4 mrad → Γ0 = 0.11 rad
  - θ_ext = 6 mrad → Γ0 = 0.25 rad
  - θ_ext = 10 mrad → Γ0 = 0.69 rad
- For L = 30 mm at 6 mrad, Γ0 = 0.19 rad (about 2% demodulation), consistent with Bowman's "high efficiency within 6 mrad."
- The off-axis retardance axes run radial and tangential to the ray direction. So the demodulation is zero along the two polarizer axes and largest along the diagonals: a four-lobed, Maltese-cross map over the field when the PC is in a pupil plane.
- It is quadratic in field radius, so it looks like a smooth gradient that grows strongly toward the corners, not sharp stripes.

**Wavelength 669 vs 686 nm [my calc]**
- Taking the absolute 40 MHz gate amplitude J2(a), the ratio 686 nm / 669 nm is:

  | A | J2(686)/J2(669) |
  |---|---|
  | 0.65 | 0.969 |
  | 0.8 | 0.980 |
  | 0.9 | 0.990 |
  | 1.0 | 1.002 |
  | 1.1 | 1.019 |

- So below Vπ, ATTO 647N (669 nm) gets 1–3% *more* gate than MB (686 nm), which is the opposite sign to the observed demodulation.
- Normalized to the gate mean, the difference is 0.5–2% in the other direction.
- Averaging over a 650–720 nm band changes J2 by less than 0.1%.
- Conclusion: the crystal's own wavelength dependence cannot produce 20–50% demodulation. (The static retardance also scales as 1/λ, about 2.5% between the two lines, which is negligible.)

**Thermal and RF drift**
- Two plausible mechanisms:
  - KD*P's dielectric constant depends on temperature, so the tank detunes as the crystal warms.
  - At Q ≈ 100 the bandwidth is about 0.2 MHz, so small capacitance changes alter the drive amplitude A and the gate depth (d[2|c2|]/dA is of order 0.1–0.4 per unit A).
- Thermal gradients add a radial static Γ0.
- Both are consistent with the observed +8% gate change during warm-up. They are linear in light intensity and common to every sample measured at the same time, so they only matter through *calibration timing mismatch*: MB and dye measured at different warm-up or exposure states. That can produce errors of order 5–10%, not 20–50%.

**Photorefractive effects**
- Relevant only for LiNbO3/LiTaO3 at high optical intensity; negligible for fluorescence and KD*P. This is general knowledge, and I found no EO-FLIM-specific source.

### Gaps
- I found no source with KD*P's temperature coefficient of Vπ or r63, or with measured gate depth versus warm-up in EO-FLIM.
- I found no published per-pixel gate map for a resonant KD*P system; ACS Nano Supp. Fig. 2 was not accessible.
- I found no source for 20 MHz-driven acoustic (piezo) modes in 40 mm KD*P under continuous RF, or for standing-wave strain birefringence patterns. Such patterns could produce stripes, but they would affect MB equally.

---

## 3. Bulk 3D solution vs in-focus point emitters; broadband vs narrowband; 669 vs 686 nm

### Takeaway
The answer depends on where the PC sits.

If the PC is in a pupil (Fourier) plane, as in the resonant Bowman design:
- Every ray reaching a given camera pixel crosses the crystal at the same angle (θ = h/f).
- So out-of-focus bulk light and in-focus point light at the *same pixel* get the same gate. Defocus should not change the gate itself.

If the PC is near an image plane:
- Ray angles map to pupil (emission-angle) coordinates.
- Emitters with different back-focal-plane intensity distributions then see different average retardance. This applies to surface emitters with a supercritical-angle-fluorescence (SAF) ring versus bulk solution, and to fixed dipoles versus isotropic emitters.

In either geometry, the strong dependence of bead G/U on defocus is best explained by:
- different focus or aberrations between the G and U arms, combined with aperture photometry; or
- flare and crosstalk between views that affects flat-field samples but not background-subtracted points.

### Cited Findings
- An image-plane PC limits NA (NA ≈ M·α); a PC in infinity space limits FOV ([Bowman 2019](https://ar5iv.arxiv.org/html/1812.06563); [US 11592393 B2](https://patents.google.com/patent/US11592393B2/en)).
- The resonant system places a Fourier plane near each PC ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)). The 2023 system puts the image plane near the crystals ([arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229)).
- The 2023 system recombines the G/U paths with a third PBS "to equalize optical path lengths" between views ([arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229)). Unequal arms give a focus difference between views.
- Bulk solution vs surface emitters at high NA:
  - A bulk aqueous dye gives a near-uniform back-focal-plane (BFP) distribution that is mostly undercritical with a 1.46 NA objective.
  - A near-interface emitter emits strongly into supercritical angles, seen as a bright ring at the BFP edge. SAF can be up to about 50% of emission into the coverslip for emitters in contact with it, and drops sharply by h ≈ λ/2 ([arXiv:2505.13190](https://arxiv.org/abs/2505.13190); [arXiv:2001.05416](https://arxiv.org/abs/2001.05416)).
- Thin-film dichroics and beam combiners show s–p phase differences of "±20 degrees or more," and "as large as ±100 degrees or more ... near edge transitions" ([US 8305502 B2, Kodak phase-compensated beam combiner](https://patents.google.com/patent/US8305502)).
  - Dichroic cube beamsplitters' s and p transmission can differ by up to 70% ([Edmund Optics FAQ](https://www.edmundoptics.com/knowledge-center/frequently-asked-questions/optics/beamsplitters/does-the-polarization-of-light-change-when-it-passes-through-a-beamsplitter) per search snippet).
  - Semrock RazorEdge reflection at the laser line is >98% for s and >90% for p ([Semrock spec](https://ahf.de/media/3e/43/fb/1753364852/RazorEdge-Specifications_by-Semrock_840af.pdf)).
- Wavelength: the Bowman patent calculates efficient gating over about 100 nm around the design wavelength ([US 11592393 B2](https://patents.google.com/patent/US11592393B2/en)).

### Inferences
**Pupil-plane conjugacy argument**
- In an ideal 4f relay, the camera pixel is conjugate to one intermediate-image point. Every ray reaching that pixel, whatever depth it came from, passes through that point and therefore has angle h/f at the Fourier-plane PC.
- So, to first order, bulk out-of-focus fluorescence is *not* gated differently from in-focus point emitters at the same pixel.
- Departures come from:
  - (i) the PC lying well away from the pupil (it is a thick crystal, 40 mm, and in a slightly converging beam);
  - (ii) vignetting or field stops;
  - (iii) spatial (not angular) non-uniformity across the crystal aperture, such as strain, electrode-field or thermal gradients, weighted by each emitter's pupil intensity distribution.
- Effect (iii) is the only route by which emitter type changes the gate in a pupil-plane design. Surface SAF and fixed dipoles weight the pupil edge differently from bulk dye, but bulk ATTO and bulk MB have the same pupil distribution. So (iii) cannot separate the dye from MB, and it would make surface emitters *less* modulated, not more, if the aperture edge is the poorer region.

**Image-plane PC**
- Angles are about NA/M, and a high-NA objective gives large ones. Example: 1.49 NA at 60× gives roughly 25 mrad in image space, before any relay magnification.
- In a 40 mm KD*P crystal that gives Γ0 of several radians at the pupil edge [my calc], i.e. severe demodulation of high-angle rays.
- SAF-rich surface emitters (beads, singles on glass) would then be *less* modulated than bulk solutions. That is the wrong sign for the observation that singles and beads sit outside the universal circle.

**Bead G/U ratio versus defocus and field position**
- In a Fourier-plane design the gate itself should not depend on defocus. A strong dependence of the G/U split on ±0.5–1 µm defocus therefore points to the two views having:
  - different focus (unequal arm lengths, PBS cube in a non-collimated beam, slightly different polarization-dependent aberrations), or
  - different PSF shape, combined with finite-aperture photometry.
- This changes G/U for points but not for flat fields such as MB or bulk dye.
- A throughput mismatch k between the views for points, relative to the MB flat-field normalization, changes the apparent r and can bias the inferred modulation depending on how r is normalized.
- Prediction: apparent over-modulation of points should correlate with the focus-dependent G/U split. It should shrink with large photometry apertures, or by fitting the integrated PSF volume in each view.

**Wavelength-dependent retardance from coated optics**
- Dichroics, filters at an angle, and fold mirrors between the input polarizer and the analyzer can add a *wavelength-dependent* static retardance Γ0(λ). Near a coating edge it can be large (tens of degrees, ≈0.3–1.7 rad).
- If its axes are not aligned with the polarizer axes, it reduces the gate by about ⟨cos Γ0⟩ over the emission spectrum. Axes can be misaligned through rotated periscopes, image-rotating folds, or skew field rays at off-axis field positions in pupil space.
- ATTO 647N emission (peak about 669 nm, extending to the blue) sits closer to a 650–660 nm dichroic or long-pass edge than MB (about 686 nm). So the dye could see larger and more variable Γ0. The MB calibration would not capture this, and it would vary with angle of incidence, i.e. with field position.
- This is one of the few *linear* optical mechanisms that can make one dye demodulated relative to another, and it could produce field gradients that appear for the dye but not for MB.
- It contradicts the facts that the dye's unmodulated part scales superlinearly with power and grows within an exposure.
- Test: insert a 690/20 band-pass (or 660/10) for both samples, or rotate the dichroic slightly.

**Spectral breadth itself**
- The crystal's own spectral averaging is negligible: less than 0.1% from J2 curvature over 650–720 nm [my calc].

### Gaps
- I found no measured retardance spectra for the specific dichroics or filters in the user's path. The Kodak patent gives only typical ranges.
- I found no quantitative source on how thick-crystal placement (distance from the pupil) translates into a defocus-dependent gate.

---

## 4. Polarization: depolarized vs polarized vs partly polarized emission; with and without an input polarizer; time-resolved anisotropy

### Takeaway
**Without an ideal input polarizer**, a PC followed by a PBS modulates only the linearly polarized part of the light along the PBS axes (Stokes S1):
- the 40 MHz gate amplitude scales as S1/S0;
- unpolarized light gives G = U = ½ with no modulation;
- circular light (S3) gives only a 20 MHz term.

This predicts the observed ordering *rigid emitters (single molecules, dye-loaded beads) > short-lifetime MB > freely rotating long-lifetime ATTO 647N*, because emission polarization falls with τ/θ_rot.

**With an ideal input polarizer** (or Bowman's PBS-split design), the gate is independent of emission polarization. The only remaining effect is that each channel sees I∥(t) or I⊥(t) rather than the magic-angle total. That biases the phase lifetime by about ±0.3–0.5 ns and can push points slightly outside the universal circle (⊥ channel), but it changes modulation by only about 1–3%.

Every polarization mechanism is linear in intensity, so none can explain the superlinear power dependence.

### Cited Findings
- At the 54.7° "magic angle" between excitation polarization and the detection polarizer, the measured polarized fluorescence intensity "is independent of the degree of polarization" ([US 5166052](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5166052)).
  - The underlying frequency-domain theory is Spencer & Weber, "Influence of Brownian Rotations and Energy Transfer upon the Measurements of Fluorescence Lifetime," J. Chem. Phys. 52, 1654 (1970), cited in that patent. I did not read the original.
  - Frequency-domain phase/modulation fluorometry background: [Lakowicz, Maliwal, Gratton 1985](https://escholarship.org/content/qt3mf7n519/qt3mf7n519.pdf).
- Bowman's group uses polarized excitation and obtains time-resolved anisotropy from the ∥ and ⊥ EO channels (r0 = 0.35 assumed). They observe larger apparent lifetimes in the ⊥ channel than the ∥ channel for DNA-PAINT dyes and attribute it to rotation ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)).
- All Bowman/Kasevich systems polarize before the PC: two PBS channels ([2019](https://ar5iv.arxiv.org/html/1812.06563), [2021](https://ar5iv.labs.arxiv.org/html/2104.11313)); "discarded half ... on a first polarizer" ([2023](https://ar5iv.labs.arxiv.org/html/2211.11229)); polarizer P1 ([2025](https://arxiv.org/html/2501.15012v1)).
- ATTO 647N lifetime is 3.5 ns per the manufacturer ([ATTO 647N product sheet via Leica](https://downloads.leica-microsystems.com/ATTO%20647N/Product%20Configuration%20%26%20Tech%20Specs/ATTO_647N_product_information_sheet_en.pdf)).
- Methylene blue: a search snippet reports first-order decays of about 328–550 ps in water/organic mixtures, rising with organic fraction and viscosity. The snippet linked it to [this PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023645); I did not open it, so the attribution is unverified. MB also dimerizes in water, and the dimers are strongly quenched (same search).

### Inferences
**No-input-polarizer case [my calc / Stokes algebra]**
- With the PC axes at 45° to the PBS: G/S0 = ½[1 − (S1/S0)·cos Γ(t) − (S3/S0)·sin Γ(t)].
  - cos(a·sin ωt) contains only even harmonics, so only S1 contributes at 40 MHz.
  - sin(a·sin ωt) contains only odd harmonics, so S3 contributes only at 20 MHz.
- Freely rotating dye: steady-state anisotropy r ≈ r0/(1 + τ/θ_rot).
  - With τ = 3.5 ns and θ_rot ≈ 0.3–0.5 ns (typical for a dye this size in water; I found no source for ATTO 647N specifically), r ≈ 0.04–0.05 and the polarization is P ≈ 0.06–0.08.
  - MB (τ ≈ 0.33 ns, smaller molecule) keeps more polarization.
  - Fixed single molecules and rigidly embedded bead dyes keep orientation-dependent, often high, polarization.
- With a *perfect* absence of polarizer, the dye would be about 70–90% demodulated relative to MB. The observed 20–50% (and the high MB gate depth Bowman-type systems normally show) suggests there *is* partial polarization before the PC.
- Partial pre-polarization: with diattenuation D (dichroic at 45°, poor polarizer, PBS leakage), the effective modulated fraction is (P + D)/(1 + D·P).
  - Example: D = 0.7 gives dye ≈ 0.72, MB ≈ 0.78, and a strongly polarized single molecule (P = 0.6) ≈ 0.92, i.e. about 18% over-modulated relative to MB, with an orientation-dependent spread.
- This qualitatively matches the observed sign pattern: bulk dye demodulated, singles and beads on or outside the universal circle with a 2–30% spread.
- It contradicts:
  - the superlinear power dependence and the growth within exposures (polarization is intensity-independent unless photoselection or saturation changes the anisotropy);
  - the sharp spatial stripes seen only in the dye.
- Decisive tests:
  - rotate the excitation polarization by 90° or make it circular or depolarized;
  - add a high-extinction polarizer (e.g. a Glan–Taylor or wire-grid) before the PC;
  - measure G/U modulation for bulk ATTO in glycerol (slower rotation, more polarized) versus water.

**Ideal input polarizer: anisotropy-decay effect [my calc]**
- Model: τ = 3.6 ns, r0 = 0.38, θ_rot = 0.3–1.0 ns, 40 MHz.
- ∥ detection, I∥ ∝ e^(−t/τ)[1 + 2r(t)]:
  - phase lifetime 3.28 → 2.97 ns;
  - modulation lifetime 3.57 → 3.41 ns;
  - slightly *inside* the circle (by 0.02–0.03 in the (g−½)² + s² − ¼ metric).
- ⊥ detection, I⊥ ∝ e^(−t/τ)[1 − r(t)]:
  - phase lifetime 3.79 → 4.08 ns;
  - modulation lifetime about 3.61–3.68 ns;
  - slightly *outside* the circle, because the negative pre-exponential acts like a rise term.
- Modulation changes by only 0.3–2.5%. So time-resolved anisotropy cannot produce 20–50% DC demodulation, but it can shift phase lifetimes by ±10%.
- It does not apply to immobile single molecules (no rotation), except through wobbling within a cone.
- In a two-channel (polarization-diverse) design with unequal gates in the ∥ and ⊥ channels, a fixed dipole's orientation sets the channel weighting. Its apparent modulation would then lie anywhere between the two channel gates, giving an orientation-dependent spread around the MB value.

**MB reference phase**
- If MB has τ ≈ 0.33 ns but is treated as zero lifetime, the reference phase is off by atan(ωτ) ≈ 4.7° at 40 MHz (0.1/0.3/0.5 ns → 1.4°/4.3°/7.2°), while its modulation is off by less than 1%.
- This shortens every apparent phase lifetime: 3.6 ns would read about 2.9 ns, which matches the upper end of the observed 2.2–2.9 ns phase lifetimes.
- A pure unmodulated (DC) fraction f leaves the phase unchanged and raises the modulation lifetime. For a 3.6 ns emitter: f = 0.2/0.3/0.5 → τ_m = 5.4/6.6/10.0 ns [my calc], which matches the observed 5–10 ns.
- So the observations decompose into (MB reference phase offset of about 5–13°) plus (a DC fraction of 20–50%).

### Gaps
- I found no source for the rotational correlation time of ATTO 647N in water or for its steady-state anisotropy. The Atta & Gweily 2024 paper ([Opt. Quant. Electron.](https://link.springer.com/content/pdf/10.1007/s11082-023-05709-5.pdf)) studied Atto-647-labelled protein anisotropy, but I did not retrieve its values.
- I found no verified pure-water MB lifetime, and no MB anisotropy.
- High-NA corrections to the magic angle (Axelrod-type) were not retrieved.
- I do not know whether the user's instrument has a high-extinction input polarizer before the PC. This is the single most important fact for deciding whether the polarization mechanism is real.

---

## 5. Analogous issues in other wide-field modulated/gated FLIM (intensifiers, pco.flim, Pockels gating), stray light, ghosts, reference mismatch

### Takeaway
Every wide-field frequency-domain FLIM modality has a field-dependent and intensity-dependent instrument response:
- intensifier "irising" makes phase and modulation vary from centre to edge;
- modulated CMOS (pco.flim) needs intensity-dependent, settings-specific calibration.

The common cure is a reference that matches the sample in spatial structure, intensity and wavelength.

The most relevant transferable mechanism for "points over-modulated, flat fields demodulated" is spatially extended stray light or crosstalk between the G and U views:
- It adds anti-correlated or unmodulated light to flat fields (MB, bulk dye) and is removed by local background subtraction around points.
- So points referenced to a flat-field MB appear over-modulated by about 1/(1 − 2ε).

### Cited Findings
- Image intensifiers:
  - At high modulation frequency, the photocathode's resistance and capacitance delay the centre of the gate relative to the edge (irising) ([Lambert Instruments](https://lambertinstruments.com/knowledge-base/modulated-intensifiers-for-lifetime-imaging); [Waikato image-intensifier characterisation](https://researchcommons.waikato.ac.nz/server/api/core/bitstreams/7f5067e3-d0c9-4f74-8450-7520d82ad41d/content)).
  - The degree of modulation falls with frequency and a centre-to-edge phase shift appears. Electrical measurement of the photocathode voltage cannot capture the spatial variation, so optical characterisation is needed (Waikato source above).
  - Gain non-uniformity is "further aggravated by the delay of the gating signal between the edge and the centre of the photocathode" ([US 5408087](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5408087)).
- pco.flim (modulated CMOS): "modulation and the phase depend on the intensity level of the pixel," and calibration is "needed for every camera settings, e.g. modulation frequency and exposure time." This came from a search snippet of a pco.flim user study; the exact paper is not verified, but [PMC4770881](https://pmc.ncbi.nlm.nih.gov/articles/PMC4770881) appeared in the result list. Product data: [Excelitas pco.flim](https://www.excelitas.com/product/pcoflim) lists 500 kHz–40 MHz modulation.
- EO-FLIM spatial calibration:
  - "Spatially dependent IRF" and lookup table ([light-sheet EO-FLIM](https://arxiv.org/html/2501.15012v1)).
  - Local block calibration ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)).
- Background and reference mismatch:
  - "Background subtraction errors ... can easily bias lifetime measurements" ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)).
  - Non-specific background with a different lifetime gives 50–100 ps offsets and drifts ([arXiv:2211.11229](https://ar5iv.labs.arxiv.org/html/2211.11229)).
- Lifetime standards: a nine-lab consensus gives 20 standards from 89 ps to 31.2 ns. Standards should be single-exponential and independent of excitation and emission wavelength. Oxygen shortens lifetimes in non-degassed solutions ([Boens et al. 2007, Anal. Chem., via WUR](https://research.wur.nl/en/publications/fluorescence-lifetime-standards-for-time-and-frequency-domain-flu/)).
- Pulse reflections in a PC transmission line can corrupt the gate during the decay; long lines were used to prevent this ([Bowman 2019](https://ar5iv.arxiv.org/html/1812.06563)).

### Inferences
**View crosstalk and flare [my algebra]**
- If a fraction ε of each view's light reaches the other view's pixels as low-spatial-frequency stray light (PBS leakage, ghost from the camera window, flare at the shared field-stop edge), a flat field gives r' = (1 − 2ε)·r + ε. The 40 MHz amplitude falls by (1 − 2ε).
- Points with local background subtraction see no such loss, because the ghost is displaced and spread out.
- ε = 1–13% would give the observed 2–30% over-modulation of singles and beads relative to an MB flat-field IRF.
- This also applies to any unmodulated uniform pedestal in the MB image: camera offset error, coverslip autofluorescence, scattered excitation leakage. This links to the user's earlier finding that a --bg error (90 vs about 100 ADU) creates count-dependent modulation.
- It does not by itself make bulk ATTO more demodulated than bulk MB (both are flat), unless ε or the pedestal is wavelength- or sample-dependent.

**Ghosts through the crystal**
- A reflection that passes the PC three times sees retardance 3Γ, which has a different gate shape. Index-matched faces (as in Bowman's cell) suppress this.
- A ghost displaced by a few pixels is invisible on flat samples but blurs point measurements. Uncoated PC windows could give about 4% per surface (Fresnel, general knowledge, not sourced here).

**Laser and drive (not optical, but instrument)**
- The IRF phase rotating with laser power setpoint, and the gate drifting with RF warm-up and exposure (laser settling after unblanking), mean MB and dye must be measured at the *same* power, exposure and warm-up state.
- Otherwise phase and modulation offsets of about 5–10% enter directly. These are linear in light intensity, so they cannot explain an unmodulated fraction that grows superlinearly with power or within an exposure. That signature points to sample photophysics, for example long-lived (>> 25 ns) delayed emission or excited-state photoproducts, which is outside this instrument survey.
- The anomalous intensity-dependent shortening of lifetime reported in EO-FLIM samples (Bowman 2019; light-sheet 2025) shows such sample effects are seen on these instruments.

### Gaps
- I found no paper reporting EO-FLIM crosstalk, flare or ghost levels between the G and U views, or PBS251 extinction at 650–700 nm in a converging or diverging beam.
- I found no quantitative report of wavelength-dependent demodulation for pco.flim in the red (silicon absorption depth effects).
- I found no study comparing bulk-solution and immobilised single-molecule phasors of the same dye on a wide-field modulated system.

---

## 6. Mechanism scorecard against the observed facts

### Takeaway
No single linear optical or electro-optic mechanism explains everything.

The best instrument candidates:
- **(a) Partial or missing input polarization combined with emission anisotropy.** This explains the sign ordering singles/beads > MB > bulk ATTO.
- **(b) Flat-field crosstalk, flare or pedestal in the MB reference.** This explains points sitting outside the universal circle.
- **(c) MB's finite lifetime treated as zero, plus power-setpoint phase mismatch.** This explains phase lifetimes of 2.2–2.9 ns instead of 3.6 ns.
- **(d) Wavelength-dependent retardance from coated optics (dichroic edge) not aligned with the polarizer axes.** This could give a dye-specific, field-dependent DC fraction.

The superlinear power scaling and the growth of the unmodulated part within an exposure contradict all purely optical mechanisms. They require a photophysical (sample) cause, such as delayed or long-lived emission or photoproducts, or a nonlinearity in the detection chain.

### Cited Findings
- The sourced facts behind each row are in sections 1–5 above.
- Key anchors:
  - off-axis birefringence limits FOV in KD*P PCs ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313));
  - the PC produces a spatially dependent IRF ([arXiv:2501.15012](https://arxiv.org/html/2501.15012v1));
  - near-edge coating retardance can reach ±100° ([US 8305502](https://patents.google.com/patent/US8305502));
  - magic-angle independence of polarization ([US 5166052](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5166052));
  - background subtraction biases EO lifetimes ([Bowman & Kasevich 2021](https://ar5iv.labs.arxiv.org/html/2104.11313)).

### Inferences
Observed facts in the columns:
- F1: bulk ATTO 20–50% demodulated, phase lifetime 2.2–2.9 ns
- F2: singles and beads on or outside the circle by 2–30%
- F3: sharp field patterns for the dye only
- F4: bead G/U changes with defocus and field position
- F5: gate drifts with warm-up and exposure
- F6: IRF phase changes with power
- F7: superlinear unmodulated part, growing within exposures
- F8: TCSPC gives 3.6 ns on the circle

| Mechanism | Explains | Contradicts / cannot explain | Expected size |
|---|---|---|---|
| Off-axis KD*P static retardance, cos Γ0 law | Smooth field gradients, four-lobed pattern | Same for MB at the same pixel, so it cancels per pixel. Not F1, F2, F3 (dye-only), F7 | <1% at 4 mrad; ~3% at 6 mrad; ~23% at 10 mrad (40 mm, diagonals only) |
| Crystal Vπ(λ), 669 vs 686 nm | — | Wrong sign (dye gets 1–3% more gate below Vπ); far too small | 0.5–3% |
| Coating retardance Γ0(λ, AOI), dichroic edge, misaligned axes | F1 (dye-specific DC part), F3 (AOI-dependent field patterns), F8 | F7 (linear); F2 only indirectly | Up to tens of %, if axes are misaligned and the dye spectrum overlaps the edge |
| Missing or partial input polarizer plus emission anisotropy | Sign ordering of F1 and F2; orientation spread of singles | F7; F3 stripes; F4 | Up to 70–90% with no polarizer; ~5–20% relative with partial D |
| Anisotropy decay with an ideal polarizer (no magic angle) | Small phase shifts; ⊥ channel slightly outside the circle | F1 size; F7 | Phase lifetime ±0.3–0.5 ns; modulation <3% |
| G↔U crosstalk, flare or pedestal on flat fields (MB reference) | F2 (points over-modulated by 1/(1 − 2ε)); count dependence (cf. --bg) | F1 dye vs MB (both flat) unless wavelength-dependent; F7 | ε = 1–13% gives 2–30% |
| G/U focus or PSF mismatch with aperture photometry | F4; part of the scatter in F2 | Flat-field results; F7 | Depends on aperture size and defocus |
| MB lifetime ≈ 0.33 ns taken as zero | F1 phase-lifetime shortfall (3.6 → ~2.9 ns); part of F6-type phase errors | Modulation (<1%) | 4–7° phase |
| RF warm-up / tank detuning, thermal Γ0 | F5 | F1/F2 magnitudes, unless MB and dye are measured in different thermal states | ~5–10% |
| Laser bias / modulation waveform vs power setpoint | F6; F5 exposure settling | F7 is superlinear in the *dye only*, while the laser affects MB equally | Phase of a few degrees; modulation a few % |
| Piezo/acoustic strain under continuous RF | Possible stripe-like strain patterns | Would affect MB equally; little evidence with resonant continuous drive | Unknown |
| Photorefractive | — | KD*P is not photorefractive at these intensities | Negligible |

**Discriminating experiments suggested by this survey**
1. Insert a high-extinction polarizer before the PC; then rotate the excitation polarization 0°/90° or use circular excitation. Tests the polarization mechanism.
2. Measure ATTO and MB through the same narrow band-pass (e.g. 680/10). Tests coating Γ0(λ) and the Vπ(λ) cross-check.
3. Image a sparse point sample in a flat MB background, and measure flat MB with a blocked half-field. Measures ε, the G↔U crosstalk and flare.
4. Use larger photometry apertures or integrate the PSF through focus in each view. Tests the G/U focus mismatch.
5. Measure a known ~0.3–1 ns standard against MB, or measure the MB lifetime by TCSPC. Sets the reference phase offset.
6. Measure MB and dye interleaved, at identical power, exposure and RF warm-up state.

### Gaps
- The magnitudes in this table are my estimates from simple models. Only the off-axis acceptance numbers (4–6 mrad) and the coating retardance ranges are sourced.
- The real values depend on unknowns in the user's setup: PC crystal and length, pupil versus image placement, whether an input polarizer exists, and the dichroic and filter models and their orientation.
