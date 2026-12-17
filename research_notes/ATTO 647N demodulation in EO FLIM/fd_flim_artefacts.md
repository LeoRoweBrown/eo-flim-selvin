# FD-FLIM / phasor-FLIM artefacts that pull the phasor toward the origin, and reference/calibration pitfalls

Scope: general causes of apparent demodulation in frequency-domain (FD) and wide-field FD-FLIM, each with its phasor signature, the published remedies and tests, and how each applies to the Pockels-cell EO-FLIM setup (40 MHz, 6 phase steps, r = G/(G+U), MB used as the tau = 0 reference).

Notation for the worked numbers: omega = 2*pi*40 MHz = 0.2513 rad/ns. A mono-exponential on the universal circle has m = 1/sqrt(1+(omega*tau)^2) and phi = atan(omega*tau). For tau = 3.5 ns, phi = 41.3 deg and m = 0.751; for tau = 3.6 ns, phi = 42.1 deg and m = 0.741. All the "worked numbers" below are my own arithmetic from these standard FD relations (Lakowicz, *Principles of Fluorescence Spectroscopy*, 3rd ed., ch. 5, https://doi.org/10.1007/978-0-387-46312-4). None of them is a published measurement.

Signature key used throughout:
- **RADIAL-IN**: toward (0,0), phase kept. Comes from unmodulated light.
- **TO-(1,0)**: toward zero lifetime. Comes from scatter, a fast component or a mis-set reference phase.
- **ALONG**: moves along or near the circle, changing the lifetime.
- **OUT**: beyond the circle. Comes from a negative-amplitude component, over-corrected background or a reference error.

---

## Q1. Additive backgrounds (unmodulated light, offset errors, scattered excitation, autofluorescence, out-of-focus light): signatures and how phasor background subtraction is done

### Takeaway
Only light that is unmodulated at the measurement frequency produces a pure RADIAL-IN shift with the phase kept. That light can be a DC offset, stray or room light, a camera offset error, a DC (non-extinguished) excitation component, or emission much longer-lived than 1/omega (about 4 ns at 40 MHz), such as delayed emission or µs luminescence. Phasors add linearly, weighted by intensity fraction. A measured point therefore lies on the line from the true phasor to (0,0), at fraction (1-f) of the way. f is the fraction of detected signal that is unmodulated. Scattered or reflected excitation (and Raman) instead pulls TO-(1,0). Autofluorescence pulls toward its own phasor.

For the observed ATTO 647N numbers (phase lifetime 2.2-2.9 ns, modulation lifetime 5-10 ns), an unmodulated fraction f of about 25-55% is needed. That matches the stated "20-50% unmodulated". An offset error of fixed ADU affects dim data far more than bright data, so a count-independent f points to a source that scales with signal.

### Cited findings
- **Unmodulated light goes to (0,0).** The Ranjit et al. phasor protocol states that small amounts of background "appear near the (0, 0) position of the phasor, as it is unmodulated and has zero modulation depth". Its Fig. 11a states that "addition of brighter/stronger unmodulated light moves the phasor distribution toward the (0,0) point" — [Ranjit, Malacrida, Jameson & Gratton, Nat Protoc 13:1979 (2018), doi:10.1038/s41596-018-0026-5](https://doi.org/10.1038/s41596-018-0026-5) ([PDF](https://thejamesonlab.com/wp-content/uploads/2021/02/ranjit-2018-nat-prot.pdf))
- **Unmodulated light as a third component.** The same protocol treats unmodulated light as a third phasor component. The measured point lies inside the triangle (free NADH, bound NADH, origin). A species' shift toward the origin scales inversely with its brightness: bound NADH, about 8.5x brighter, shifts much less. Known amounts of unmodulated light are added deliberately to calibrate absolute concentration — [Ranjit et al. 2018](https://doi.org/10.1038/s41596-018-0026-5)
- **Background handling in SimFCS.** SimFCS removes unmodulated background by selecting phasor-histogram or intensity thresholds. It also computes "the modified trajectory of phasor point based on addition of unmodulated light" — [Ranjit et al. 2018, Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41596-018-0026-5/MediaObjects/41596_2018_26_MOESM1_ESM.pdf)
- **Published background correction.** An analytical lifetime background correction for multifrequency phasor FLIM exists. It subtracts a background measured separately (an unlabelled-cell autofluorescence phasor) as an intensity-weighted vector — [Szmacinski, Toshchakov & Lakowicz, J Biomed Opt 2014 (PMC4000004)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4000004). The full text was blocked during this research; the description is from the abstract and snippet.
- **Background in the original EO-FLIM paper.** Single-molecule intensities in that paper were summed "after background subtraction". Background, together with high camera dark current, was named the dominant error term. No other offset or bias correction is described — [Bowman, Klopfer, Juffmann & Kasevich, Nat Commun 10:4561 (2019), doi:10.1038/s41467-019-12535-5](https://doi.org/10.1038/s41467-019-12535-5)
- **Scatter cannot serve as the IRF in filtered FLIM.** In FLIM systems, scattering "is blocked from reaching the detector because it has the same wavelength as the excitation light". Any scatter that leaks through is a zero-lifetime component. On a calibrated plot it sits at g = 1, s = 0 — [Ranjit et al. 2018](https://doi.org/10.1038/s41596-018-0026-5)
- **Standard artefact list.** The usual time-resolved fluorescence artefact list covers inner filter, autofluorescence, polarization effects, colour effect, photobleaching, deoxygenation, pile-up and TAC linearity. It applies to both single-photon timing and multifrequency phase-modulation — [Boens & Ameloot, "Practical Time-Resolved Fluorescence Spectroscopy: Avoiding Artifacts and Using Lifetime Standards", Springer Ser Fluoresc 2008](https://link.springer.com/chapter/10.1007/4243_2008_044)
- **Simple subtraction needs bright data.** In SPAD phasor FLIM, simple computational background subtraction is enough at high intensity. Low-intensity data need more careful treatment — [SwissSPAD2 phasor paper (eScholarship)](https://escholarship.org/content/qt7x11j91n/qt7x11j91n.pdf?t=rwkuo7). This comes from a search snippet; the full text was not read.

### Inferences
**Ratiometric algebra for an offset error.**
- If an offset error delta (ADU) is added to both G and U, then r' = (G+delta)/(G+U+2*delta).
- The oscillating part of r is scaled by S/(S+2*delta), where S = G+U. This is a pure RADIAL-IN shift with the phase kept.
- Example: S = 400 ADU and delta = 10 ADU gives about 5% demodulation; S = 4000 ADU gives 0.5%.
- An offset error therefore produces count-dependent demodulation, as already found in the 13 Nov calibration. On its own it cannot give a 20-50% unmodulated fraction in bright bulk ATTO 647N.
- An offset set too high (over-subtraction) pushes the phasor OUT, beyond the circle.

**Unmodulated sources that scale with signal.** These keep f constant across count levels and are prime suspects for bulk ATTO 647N:
- (a) A DC (non-extinguished) part of the "square-wave" excitation, if its extinction ratio differs between the reference and sample settings.
- (b) Long-lived emission (delayed fluorescence, photoproducts, glass or oil luminescence lasting µs).
- (c) Light reaching the camera without passing the Pockels-cell polarization gate: depolarized leakage through the polarizing beam splitters, ghost paths, or crosstalk between the two views on one sensor. Gate-bypassing light behaves as unmodulated in r.
- (d) Fluorescence collected at ray angles where the crystal retardance differs (see Q2). This gives partial rather than full demodulation.

**The single-molecule background as a diagnostic.** The diffuse background in single-molecule fields has phase 0.1-1 ns and modulation lifetime 10-15 ns. On a phasor plot that is near the g axis, well inside the circle: the signature of a mixture of a zero-lifetime component (scatter, reflection or Raman leakage, at (1,0)) and an unmodulated component (offset, stray light, long-lived luminescence, at (0,0)). This is a direct measurement of the "nuisance phasor" for the setup.
- Single molecules with local annulus background subtraction remove this vector.
- Bulk solution has no local background region, so the same nuisance light stays in the measurement.
- This alone could explain why single molecules sit on the circle while bulk does not, provided the nuisance light scales with excitation power or with fluorophore concentration.
- Test: image a dye-free buffer under identical power, angle and exposure, then do vector (phasor) subtraction weighted by intensity.

**Water Raman.** Under 640 nm excitation the water O-H stretch (about 3400 cm^-1) Raman band falls near 818 nm, probably outside a typical Cy5/ATTO 647N emission filter. The weak bending band (about 1640 cm^-1) falls near 715 nm and may leak. Either is zero-lifetime (TO-(1,0)), not demodulating. This is my own arithmetic from known Raman shifts.

**Room light and flicker.** Room light is pure DC (RADIAL-IN). If it flickers at 100/120 Hz, it also adds phase-step-dependent noise. A dark-room test or a shutter-closed frame with the room lights on is a cheap check.

**Out-of-focus light (HILO/widefield).** Out-of-focus fluorescence from the same dye carries the same lifetime, so on its own it does not demodulate. It matters through:
- extra counts that make offset or nonlinearity errors relatively smaller or larger;
- geometric effects at the Pockels cell (angle-dependent retardance, see Q2);
- the inclusion of glass and oil luminescence from the coverslip.

**Bulk versus single molecules for additive backgrounds.** Bulk is affected by every additive term that is not subtracted. Single molecules are affected only by the part that varies between the spot and the annulus, such as the local blur from the molecule itself.

### Gaps
- I found no published quantitative phasor or lifetime values for immersion-oil or coverslip autofluorescence under 640 nm excitation. Their lifetimes and µs luminescence components remain unquantified here.
- The full text of Szmacinski et al. 2014 (the correction formula and the % background versus error numbers) was blocked (PMC returned a bot check).
- I found no paper quantifying the leakage of unmodulated light through polarizing-beam-splitter or Pockels-cell gates in EO-FLIM. Bowman 2019 does not discuss it.

---

## Q2. Reference-standard and calibration issues (non-zero-lifetime "zero" references, spectral/power/time/geometry mismatch, spatially varying IRF) and best practice

### Takeaway
A reference with a finite lifetime used as tau = 0 makes a phase error, not a demodulation. With MB (about 0.33-0.38 ns) treated as 0 at 40 MHz, every sample phase is under-read by about 4.7-5.4 deg. That alone shortens a true 3.5-3.6 ns phase lifetime to about 2.9-3.0 ns, while barely changing modulation (about 0.4%, in the direction of *more* modulation). It plausibly explains part of the low phase lifetime (2.2-2.9 ns versus 3.6 ns on ISS), but not the excess modulation lifetime.

Demodulation of the sample relative to the reference comes instead from any change in effective instrument modulation (M_instr) between the reference and sample acquisitions:
- gate drift (RF warm-up, exposure);
- laser setpoint or extinction ratio;
- TIRF or HILO angle and collection geometry, given the Pockels-cell angular acceptance;
- count level and camera nonlinearity;
- wavelength, given that V_pi scales with lambda.

Best practice is a reference measured in the same acquisition conditions, interleaved in time, ideally close in lifetime to the sample, with its true lifetime entered in the calibration.

### Cited findings
**Lifetime standards and what the protocols use**
- **Boens et al. 2007 standards.** Nine laboratories measured mono-exponential standards at 20 C by single-photon timing and by multifrequency phase-modulation. Lifetimes span 89 ps to 31.2 ns. The paper reports "an excellent correlation" between time-domain and frequency-domain lifetimes. Erythrosin B is among the short-lifetime standards — [Boens et al., Anal Chem 79:2137-2149 (2007), doi:10.1021/ac062160k](https://doi.org/10.1021/ac062160k) ([record](https://vivo.colorado.edu/display/pubid_106548); [WUR record](https://research.wur.nl/en/publications/fluorescence-lifetime-standards-for-time-and-frequency-domain-flu/)). My recollection, not re-verified this session, is that the 89 ps value is erythrosin B in water. Erythrosin B absorbs near 530 nm, so it is not usable with 640 nm excitation.
- **Rose bengal is not a settled standard.** The search results include a FLIM study noting that literature values for rose bengal range from 0.095 to 2.4 ns (solvent-dependent), so it is not a safe "zero" — [found via search; see e.g. PMC6816264](https://pmc.ncbi.nlm.nih.gov/articles/PMC6816264). Attribution to that exact paper is not verified because PMC blocked the fetch.
- **Calibration practice in the phasor protocol.** The protocol calibrates by rotating the phase and scaling the modulation of a mono-exponential standard to its known position: "rhodamine 110 in water (tau = 4.0 ns) or Coumarin 6 in ethanol (tau = 2.5 ns)". "Phase is additive and modulation is multiplicative". Each detector channel "must be calibrated independently, as the calibration is different for each detector" — [Ranjit et al. 2018](https://doi.org/10.1038/s41596-018-0026-5)

**Methylene blue as the reference**
- **MB lifetime.** Time-resolved MB fluorescence in water/organic mixtures decays mono-exponentially with lifetimes between 328 and 550 ps. The lifetime rises with the organic fraction, so water is at the low end (about 0.33 ns) — [Santin et al., J Fluoresc (2015), doi:10.1007/s10895-014-1368-1](https://link.springer.com/doi/10.1007/s10895-014-1368-1). Only the abstract was read.
- **MB emission band.** MB fluorescence spans 650-750 nm with a maximum near 680 nm — [Becker & Hickl application note](https://becker-hickl.com/?p=17384)

**Calibration in the original EO-FLIM papers**
- **Bowman 2019.** IRFs were measured on frosted glass (scatter), with a beamsplitter swapped into the filter slider. "A constant IRF is assumed across a conservative FOV", which "may cause position-dependent lifetime errors". Reference beads were nile red (about 3.1 ns), orange (4.9 ns), infrared (2.3 ns) and propidium iodide (14 ns) — [Bowman et al. 2019](https://doi.org/10.1038/s41467-019-12535-5)
- **Light-sheet EO-FLIM (Knight et al. 2025).**
  - The IRF was measured with "quenched fluorescein dye solution".
  - Modulation depth was "~50% across the wide-field image", limited by a 17 mm x 5 mm crystal that cannot reach V_pi at 80 MHz.
  - "This Pockels cell also generates a spatially-dependent IRF", so a spatially dependent lookup table was used.
  - An intensity-dependent lifetime was observed: more intensely illuminated regions showed shorter lifetimes.
  - Source: [Knight, Bode, Dowlatshahi, Kim, Mudgett, Wakatsuki, Bowman & Kasevich, arXiv:2501.15012 (2025)](https://arxiv.org/html/2501.15012v1)

**Pockels-cell angle dependence (Bowman 2019)**
- "Off-axis rays experience different birefringent phase shifts than those on-axis". Half-acceptance angles are about 4 mrad for a 40 mm crystal and about 20 mrad for a 3 mm crystal.
- The single-molecule field of view was limited to 10 µm by the Pockels-cell acceptance angle.
- Transmission is T_par = sin^2(delta/2) and T_perp = cos^2(delta/2), with retardance delta proportional to V/V_pi.
- Source: [Bowman et al. 2019](https://doi.org/10.1038/s41467-019-12535-5)

**Spatially varying, intensity-dependent response in other wide-field FD cameras**
- For the modulated CMOS camera (pco.flim), the system response "is not uniform in the phase and modulation" across the sensor. Pixel-level calibration "is crucial and needed for every camera setting, e.g. modulation frequency and exposure time".
- "A dependency of the modulation value on the intensity at a pixel was also observed and hence a calibration is required." The same applies to higher harmonics.
- Source: [Chen, Holst & Gratton, "Modulated CMOS camera for fluorescence lifetime microscopy", Microsc Res Tech 78:1075 (2015), doi:10.1002/jemt.22587](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/jemt.22587) (also [PMC4770881](https://pmc.ncbi.nlm.nih.gov/articles/PMC4770881)). This is quoted from search snippets; the full text was blocked.
- The pco.flim datasheet states that FD measurement "requires a reference measurement to cancel out the influence of the optical path" — [pco.flim datasheet](https://www.microscopeworld.com/content/brochures/pcoFLIM_DataSheet.pdf)

**Harmonic aliasing in intensifier wide-field FD-FLIM**
- With the conventional three-recording method, aliasing of higher harmonics produced phase errors of up to ±29 deg, modulation-depth errors of up to 30%, and lifetime errors of up to 100% (YFP in HeLa cells). The third harmonic was the highest significant one in that system — [van Munster & Gadella, "phiFLIM: a new method to avoid aliasing in FD-FLIM", J Microsc 213:29 (2004)](https://scilit.com/publications/b3bedd99caba3e1a06e1eb75f7d00348)
- Square-wave gating plus phase modulation of the intensifier "eliminate aliasing by the effective suppression of higher harmonics" — [Elder, Kaminski & Frank, phi2FLIM](https://laser.ceb.cam.ac.uk/system/files/documents/ph2flim-a-technique-for-alias-free-frequency-domain-fluorescence-lifetime-imaging.pdf). The general framework for arbitrary gain and excitation waveforms, any number of phase steps, and higher-harmonic lifetimes is in [Elder et al., theoretical photon-efficiency paper](https://laser.ceb.cam.ac.uk/system/files/documents/pdf-theoretical-investigation-of-the-photon-efficiency-in-frequency-domain-fluorescence-lifetime-imaging-microscopy.pdf)

### Inferences
**Worked MB-as-zero error at 40 MHz.**
- MB with tau = 0.33 ns has phi = 4.7 deg and m = 0.9966.
- Treating it as 0 rotates every sample by -4.7 deg and scales m by 1/0.9966.
- A true 3.5 ns sample then reads phase lifetime 2.96 ns and modulation lifetime about 3.45 ns. A true 3.6 ns sample reads phase lifetime 3.04 ns.
- With tau_MB = 0.38 ns: phi = 5.5 deg, and the phase lifetime reads about 2.9 ns for a true 3.5 ns.
- Fix: enter tau_ref = 0.33-0.38 ns in the calibration, i.e. rotate the measured reference to atan(omega*tau_ref) and scale it to 1/sqrt(1+(omega*tau_ref)^2).
- The fix lengthens the phase lifetime by about 0.5-0.6 ns. It leaves the large phase-versus-modulation gap unexplained.

**Reference-versus-sample conditions that change M_instr (RADIAL-IN or OUT, mostly phase-preserving):**
1. **Gate drift over time.** A few % with RF warm-up and exposure. References taken tens of minutes apart propagate this 1:1 into the sample modulation, so expect ±a few % radial error, not 20-50%.
2. **Laser setpoint.** The IRF phase rotates with setpoint, so the excitation waveform (rise time, extinction, DC level) changes with setpoint. If MB and the sample used different setpoints, both phase and modulation are off. The memory notes say MB is taken via an OD2 filter at the same setpoint, which is the correct practice. Verify that the "1 mW" MB and the "100 mW" sample really share the same setpoint.
3. **TIRF/HILO angle and depth of the emitting layer.**
   - Bulk solution in HILO collects emission from a thick volume. A TIRF reference collects near-interface emission, including supercritical-angle fluorescence at large pupil radii.
   - Because the crystal retardance depends on ray angle (a few to about 20 mrad acceptance), sources with different pupil or field-angle distributions can see different gate modulation.
   - This can demodulate bulk relative to a surface reference without changing phase much.
   - Test: acquire MB in exactly the bulk geometry (same angle and focus depth) and ATTO 647N in exactly the reference geometry.
4. **Wavelength.**
   - V_pi is proportional to lambda, so retardance per volt scales as 1/lambda.
   - The ATTO 647N emission (peak about 665-670 nm) and MB (about 680-690 nm) differ by about 2-3% in lambda. That gives about a 2-3% retardance difference, and a gate-modulation difference of the same order.
   - At drive below V_pi, shorter-wavelength ATTO light should be slightly *more* modulated. Spectral mismatch is therefore unlikely to cause 20-50% demodulation.
   - There is no PMT-like "colour effect" (wavelength-dependent transit time) with Pockels gating.
5. **Count level.** Camera nonlinearity, the HDR toe and offset error make M_instr count-dependent. Reference and sample should be matched in ADU per pixel, or corrected with a measured F(S). This parallels the per-pixel, per-intensity calibration required for pco.flim (Chen et al. 2015).
6. **Spatial IRF.** Both Bowman 2019 and Knight 2025 report a spatially varying IRF for Pockels-cell gating. Use a per-pixel or per-region reference rather than a field-averaged one, and compare samples at the same field positions.

**Harmonic aliasing with 6 phase steps.**
- With N = 6, DFT bin 1 collects harmonics k = 1, 5, 7, 11, 13 and so on. The 5th aliases as a complex conjugate. A 50% duty square wave has only odd harmonics, with ideal amplitude 1/k.
- The 3rd harmonic lands in bin 3 (Nyquist), not in bin 1.
- Aliased 5th and 7th harmonic content is fully present for a zero-lifetime reference. For a 3.5 ns sample it is demodulated by 1/sqrt(1+(5*omega*tau)^2), about 0.22.
- The calibration therefore does not cancel it. The resulting error is lifetime-dependent, and its sign depends on the gate's 5th and 7th harmonic phases.
- Size is about (1/5) x (the gate's 5th-harmonic coefficient). This is probably at the few-% level unless the gate (the sin^2 transfer of a sinusoidal drive near V_pi) is strongly non-sinusoidal.
- The size can be estimated directly from a finely stepped (more than 14 steps) IRF measurement.

**Best practice for references (synthesis):**
- Use a reference with a known lifetime and enter that lifetime.
- Prefer a reference whose lifetime is near the sample's, so phase and modulation errors in the scaling are small. Use a short-lifetime reference only as an IRF check.
- Match excitation setpoint, polarization, optical path (filters, angle, depth), exposure and count level.
- Measure the reference interleaved with the sample (before and after) and check its drift.
- Check reference linearity by measuring it at two or three concentrations or powers.
- Validate with a second standard of independently known lifetime in the sample's spectral window.

### Gaps
- I could not find a published lifetime for MB in pure water at 20 C from a standards paper. Boens et al. 2007 does not appear to include MB. The value (about 0.33-0.38 ns) rests on Santin et al. 2015 (abstract only) and on user context.
- I found no published red-region (640 nm excitation) lifetime standard list with values in this session. Candidates commonly used include cresyl violet, oxazine, Nile blue, Alexa 647/Cy5 (about 1 ns) and ATTO 655, but their numbers are not verified here.
- I could not access Squire, Verveer & Bastiaens 2000 (J Microsc 197:136) for the phase-step and harmonic analysis.
- I found no source quantifying how emission angular distribution (supercritical-angle fluorescence versus bulk) changes Pockels-cell gate modulation. This is an untested inference.

---

## Q3. Sample-related causes (inner filter, reabsorption, bleaching or drift during stepping, long-lived components, aggregation, anisotropy without magic angle, detector nonlinearity or saturation)

### Takeaway
Few sample effects give a pure RADIAL-IN signature:
- A genuinely long-lived (> about 30 ns) or delayed emission component does.
- Signal-proportional unmodulated light (gate bypass, DC excitation) does.
- Sensor saturation or nonlinearity, which flattens the r waveform, does (approximately).

Other sample effects behave differently:
- Reabsorption and inner filter move the phasor ALONG the circle to *longer* lifetime.
- Quenching or aggregation (static) changes only intensity; dynamic quenching moves TO-(1,0).
- Polarized detection of freely rotating dye adds a small fast (parallel) or negative (perpendicular) component. At 40 MHz with a sub-ns rotational time, it changes the phase lifetime by only about 0.1-0.6 ns. Bulk is affected, immobilised molecules are not.
- Bleaching across phase steps is largely cancelled by the ratiometric r.

### Cited findings
- **Reabsorption.** Both quantum yield and lifetime are affected by reabsorption of emitted light, which depends on spectral overlap and concentration. The effect is "prominent, especially for systems with small Stokes shift". An intensity loss from excitation-side inner filter alone leaves the lifetime unchanged — [Current Science 114(11):2353 (2018)](https://www.currentscience.ac.in/Volumes/114/11/2353.pdf)
- **Mitigation by geometry.** A thin cuvette and absorbance of about 0.01 were used to suppress inner filter and reabsorption in frequency-domain anisotropy imaging (rFLIM) — [MPG rFLIM paper](https://pure.mpg.de/rest/items/item_599516/component/file_599515/content)
- **Polarization in microscopy.** Polarization effects are "typically neglected in conventional confocal and widefield microscopy" on the assumption that fluorophores reorient quickly relative to their lifetime — [bioRxiv 2023.11.10.566047](https://www.biorxiv.org/content/10.1101/2023.11.10.566047v1.full.pdf)
- **Polarized decay laws.** The textbook result is I_par(t) proportional to I(t)[1+2r(t)] and I_perp(t) proportional to I(t)[1-r(t)]. Detection at the magic angle (54.7 deg), or summing par + 2*perp, recovers I(t) — [Lakowicz, Principles of Fluorescence Spectroscopy, 3rd ed., chs. 2, 10-11](https://doi.org/10.1007/978-0-387-46312-4). This is a standard textbook result, not re-fetched.
- **The EO-FLIM optics pass only one input polarization.**
  - Bowman 2019: only one PBS output or polarization channel was used in the single-molecule implementation. The paper "does not discuss fluorescence anisotropy" — [Bowman et al. 2019](https://doi.org/10.1038/s41467-019-12535-5)
  - Knight 2025: fluorescence passes a linear polarizer (P1) before the Pockels cell and a Wollaston prism. No anisotropy correction is described — [Knight et al. 2025](https://arxiv.org/html/2501.15012v1)
- **Excitation-intensity-dependent lifetimes in EO-FLIM.**
  - Bowman 2019: Convallaria at 3 mW showed "significantly reduced lifetime", possibly from photochemistry — [Bowman et al. 2019](https://doi.org/10.1038/s41467-019-12535-5)
  - Knight 2025: regions illuminated more intensely by the light sheet showed shorter lifetimes, consistently across samples — [Knight et al. 2025](https://arxiv.org/html/2501.15012v1)
- **Photobleaching is a standard artefact** in both time- and frequency-domain methods — [Boens & Ameloot 2008](https://link.springer.com/chapter/10.1007/4243_2008_044)
- **Intensity-dependent modulation in an FD camera** needs per-pixel, per-intensity correction (pco.flim) — [Chen, Holst & Gratton 2015](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/jemt.22587)

### Inferences

**Inner filter and reabsorption (ATTO 647N Stokes shift is small, about 20-25 nm).**
- The reabsorbed-and-re-emitted photon phasor is the product z^2 (phase doubled, modulation squared). For 3.5 ns that is m = 0.564 at 82.7 deg.
- A 10% re-emitted fraction moves the phasor to a phase lifetime of about 3.9 ns and a modulation lifetime of about 3.85 ns: nearly ALONG the circle toward longer lifetime. It does not demodulate radially.
- Bulk: matters at µM concentration with mm path lengths. Single molecules: no effect.

**Long-lived or delayed component.**
- At 40 MHz, any component with tau > about 30 ns is effectively at the origin. Examples: µs delayed fluorescence, phosphorescent impurity, glass luminescence, or a photoproduct with very long lifetime.
- A component of, say, 15 ns sits at m = 0.26 and 75 deg. It pulls the phasor inward *and* up-rotates the phase, so the phase lifetime would increase, not drop.
- The observed combination (phase lifetime *below* the ISS value, modulation lifetime well above) is easiest to reproduce with origin-like (unmodulated) light plus a phase-offset error (for example MB-as-zero). A plain long-lifetime mixture does not reproduce it.

**Anisotropy without magic angle.** Worked numbers for parallel detection (r0 = 0.4, tau = 3.5 ns):
- With theta = 0.3 ns, the extra component (tau_c = 0.28 ns, amplitude 2r0) is about 6% of the intensity. Phase lifetime goes to 3.17 ns and modulation lifetime to 3.47 ns: slightly inside the circle, with phase lifetime below modulation lifetime.
- With theta = 1 ns, phase lifetime goes to about 2.87 ns and modulation lifetime to about 3.3 ns.
- Perpendicular detection gives a negative-amplitude fast term, so the phasor goes OUT (phase lifetime above modulation lifetime).
- So polarized detection makes the effect bulk-specific, in the right direction and possibly sizeable in phase. It cannot produce 20-50% demodulation.
- High-NA collection and TIRF or HILO excitation reduce the effective r0.
- Immobilised molecules (r(t) constant) show no lifetime artefact, only an orientation-dependent intensity. Molecules that wobble on a ns timescale could sit slightly OUT or IN depending on the detection polarization.
- Test: rotate the input polarizer or excitation polarization by 90 deg, or insert a half-wave plate before P1 to sample magic-angle-equivalent detection, and compare the bulk phasor. Alternatively, increase viscosity (glycerol) to see whether the artefact grows.

**Photobleaching or intensity drift across the 6 steps.**
- With a single-channel intensity, a monotonic decay across steps has first-harmonic content. It biases both phase and modulation, in a direction that depends on the step order, not purely radially.
- The ratiometric r = G/(G+U) of the same exposure cancels intensity changes to first order. Residual errors come only from changes *within* an exposure that differ between G and U, which they do not for pure intensity scaling.
- Bulk solution additionally replenishes by diffusion. Bleaching is therefore a weak suspect for the bulk demodulation.
- Changes in the gate or IRF across steps (RF drift) are *not* cancelled by the ratio.

**Excitation saturation and photophysics at up to 100 mW widefield.**
- Order of magnitude for ATTO 647N: sigma is about 5.7e-16 cm^2 (from epsilon about 1.5e5 M^-1 cm^-1) and tau is 3.5 ns. That gives I_sat = h*nu/(sigma*tau), about 150 kW/cm^2.
- 100 mW over a field about 50 µm across gives about 5 kW/cm^2, roughly 3% of saturation. Saturation-induced waveform distortion should therefore be minor, but triplet or radical dark-state build-up is significant at these powers.
- Dark states remove intensity on µs-ms timescales (they do not demodulate at 40 MHz). Delayed emission from them would be unmodulated.
- The intensity-dependent shortening seen in Bowman 2019 and Knight 2025 shows power-dependent lifetimes are a real EO-FLIM phenomenon.
- Test: a power series of the bulk ATTO 647N phasor at constant laser setpoint (vary the OD filter only), extrapolated to zero power.

**Aggregation or adsorption.**
- Non-fluorescent H-dimers only lower brightness. Weakly fluorescent quenched species with short lifetime pull TO-(1,0) (shorter phase lifetime, higher modulation).
- ATTO 647N's hydrophobicity favours sticking to glass. A TIRF measurement of a "bulk" solution may be dominated by adsorbed dye, whose lifetime can be modified near the interface.
- Test: a concentration series and adding surfactant (e.g. Tween-20) or BSA passivation.

**Camera saturation and nonlinearity (the widefield analogue of pile-up).**
- Clipping or roll-off at high ADU compresses the swing of G and U, so r loses amplitude: RADIAL-IN, plus harmonic distortion.
- The HDR low-count toe adds unmodulated-like counts at low signal (RADIAL-IN at low counts).
- These are count-dependent, so a plot of f against mean ADU separates them from signal-proportional causes.

### Gaps
- I found no measured rotational correlation time for free ATTO 647N in water in this session, so the anisotropy numbers above use assumed theta values of 0.3 and 1 ns.
- I found no source quantifying delayed emission or long-lived photoproducts of ATTO 647N at 40 MHz. This is left to the ATTO-specific research.
- I found no paper directly testing polarization or anisotropy artefacts in Pockels-cell EO-FLIM.

---

## Q4. Documented TCSPC versus FD (or TCSPC versus widefield-gated) discrepancies for the same dye

### Takeaway
For well-behaved mono-exponential standards in cuvettes, TCSPC and multifrequency phase-modulation agree closely (Boens et al. 2007, nine labs). The large documented discrepancies in widefield FD-FLIM come from:
- harmonic aliasing (up to ±29 deg phase and 30% modulation errors, up to 100% lifetime error with 3-phase intensifier FLIM);
- spatially non-uniform and intensity-dependent detector response (pco.flim, Pockels cells);
- excitation-power-dependent lifetimes.

I found no published report of a dye that is mono-exponential on TCSPC appearing 20-50% "unmodulated" in a correctly calibrated FD system. Such a result is therefore more likely instrumental or calibration-related than a property of the dye.

### Cited findings
- **TCSPC and FD agree for standards.** Boens et al. found "an excellent correlation between the lifetimes estimated by the time-domain and frequency-domain fluorometries" for single-exponential standards measured across nine labs — [Boens et al. 2007](https://doi.org/10.1021/ac062160k)
- **Aliasing errors in intensifier FD-FLIM.** With 3-phase acquisition: phase errors up to ±29 deg, modulation-depth errors up to 30%, lifetime errors up to 100% — [van Munster & Gadella 2004](https://scilit.com/publications/b3bedd99caba3e1a06e1eb75f7d00348)
- **Per-pixel, per-intensity calibration in pco.flim.** The modulation-CMOS FD camera needs per-pixel and per-intensity calibration, redone for every frequency and exposure setting — [Chen, Holst & Gratton 2015](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/jemt.22587)
- **Bowman 2019 benchmarks.** EO-FLIM was benchmarked against beads of separately measured lifetime (3.1, 4.9, 2.3, 14 ns). Single-molecule Alexa 532 lifetimes were "consistent with both the ensemble lifetime of 2.5 ns and the large molecular variation". No phase-versus-modulation analysis was reported — [Bowman et al. 2019](https://doi.org/10.1038/s41467-019-12535-5)
- **Knight 2025.** No direct TCSPC comparison. Beads were specified at 2.7 and 5.5 ns, but the measured lifetimes were not tabulated. Lifetime fell with local excitation intensity — [Knight et al. 2025](https://arxiv.org/html/2501.15012v1)

### Inferences
- **Comparing TCSPC (or the ISS FastFLIM) with EO-FLIM properly:**
  - Compute the phasor of the TCSPC decay at exactly the EO-FLIM frequency (and its harmonics), using g = ∫I(t)cos(omega t)dt / ∫I(t)dt and s likewise.
  - Compare phasors, not fitted lifetimes. Lifetimes alone hide whether the difference is radial (unmodulated light) or angular (phase reference).
  - Match the excitation wavelength, emission filter, polarization (magic angle on TCSPC, the EO-FLIM's polarized path otherwise), concentration, buffer and temperature.
  - TCSPC typically runs at µW confocal or low-power cuvette conditions. The EO-FLIM bulk runs at up to 100 mW widefield. A power-matched comparison or a power series is needed before attributing differences to the instrument.
- **What the ISS result implies.** ISS FastFLIM on the circle at about 3.6 ns implies that the dye itself (in that preparation) has no large unmodulated or long-lived fraction at that FastFLIM power. The discrepancy is therefore most likely instrumental (Q1/Q2) or power- or geometry-dependent (Q3).

### Gaps
- I found no specific published TCSPC-versus-FD or TCSPC-versus-widefield-gated comparison for ATTO 647N or for other red carbopyronine/oxazine dyes in this session.
- Squire et al. 2000 and the Esposito/Gadella intensifier calibration papers could not be fetched for numbers on position-dependent intensifier response.

---

## Q5. Phasor diagnostics that distinguish these causes (harmonics, frequencies, intensity linearity, background trajectories, power series, spectral filtering)

### Takeaway
The key discriminator is whether the deficit in modulation is the same fraction at every harmonic and frequency, and whether it scales with counts.
- **Pure unmodulated light:** multiplies all harmonics by the same (1-f). Phase is unchanged at every harmonic, so the phase lifetime is consistent across harmonics.
- **A real long-lived component:** gives a harmonic-dependent deficit and phase shifts.
- **Offset or nonlinearity errors:** depend on counts.
- **Gate-modulation or reference mismatch:** scales with the reference conditions, not the sample.

Phasor linearity (points on a line toward (0,0) as the background fraction varies) confirms an additive unmodulated component and gives its phasor by extrapolation.

### Cited findings
- **Linear combination and calibration of the origin component.** Phasors combine linearly. A measured point inside a triangle is a three-component mixture. Unmodulated light forms the origin vertex, and its contribution was calibrated by deliberately adding known unmodulated light (the NADH example) — [Ranjit et al. 2018](https://doi.org/10.1038/s41596-018-0026-5)
- **Background-corrected phasors.** Multifrequency phasor analysis with explicit background correction has been demonstrated — [Szmacinski et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4000004)
- **Harmonic lifetimes and arbitrary waveforms.** The general FD-FLIM framework allows arbitrary gain and excitation waveforms, any number of phase steps, and lifetimes evaluated from higher-harmonic components — [Elder et al., photon-efficiency theory](https://laser.ceb.cam.ac.uk/system/files/documents/pdf-theoretical-investigation-of-the-photon-efficiency-in-frequency-domain-fluorescence-lifetime-imaging-microscopy.pdf)
- **Multiharmonic widefield FLIM** resolves heterogeneous decays — [mhFLIM, Cambridge Laser Analytics Group](https://laser.ceb.cam.ac.uk/system/files/documents/mhflim-resolution-of-heterogeneous-fluorescence-decays-in-widefield-lifetime-microscopy.pdf)
- **Per-intensity calibration** in an FD camera (Chen et al. 2015) shows that "modulation versus intensity" is a recognised diagnostic and correction axis — [Chen, Holst & Gratton 2015](https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/10.1002/jemt.22587)

### Inferences
Concrete tests, mapped to causes:

1. **Harmonic-consistency test.** Use harmonics 1 and 3 with 50% duty, or harmonics 1 and 2 with 25% duty; the 25% duty usable 80 MHz harmonic is already established in the notes.
   - Compute tau_phi,n = tan(phi_n)/(n*omega) and the ratio R_n = m_n,measured / cos(phi_n).
   - Pure unmodulated light: tau_phi,1 = tau_phi,2 and R_1 = R_2 = 1-f.
   - Long-lived component: tau_phi changes with harmonic and R_n differs.
   - Phase-reference error (MB-as-zero): tau_phi,n inconsistent in a known way, because the reference rotation atan(n*omega*tau_ref) grows with n.
2. **Count-linearity test.**
   - Plot f (or |phasor|/cos(phi)) against mean ADU for bulk ATTO 647N at several concentrations or exposures at fixed power.
   - f falling as 1/S points to an additive constant (offset, stray light, dark). Constant f points to a signal-proportional cause (gate bypass, DC excitation, polarization, long-lived emission).
3. **Background-trajectory fit.**
   - Across pixels (or ROIs or dilutions), fit the line through the phasor cloud. Its intercept with the circle gives the true lifetime; its other end gives the nuisance phasor.
   - Compare that end with the measured diffuse-background phasor (phase about 0.1-1 ns, modulation lifetime 10-15 ns) and with a dye-free-buffer phasor.
4. **Power series at fixed laser setpoint (OD filters only) versus setpoint series at fixed sample power.** This separates photophysical (sample) from laser-waveform (instrument) effects. A recommended pair: ATTO 647N at 1 mW with OD2 (the MB conditions), and MB at 100 mW with diluted MB (the ATTO conditions).
5. **Geometry swap.** Measure MB and ATTO 647N at the same TIRF angle and focus depth, and swap angles. A demodulation that follows geometry implicates angle-dependent Pockels gating or surface effects.
6. **Polarization test.** Rotate the excitation polarization or the detection analyser by 90 deg, or add a half-wave plate before P1. A bulk phasor shift that changes sign or size while single molecules stay put implicates anisotropy.
7. **Spectral test.** Use narrower emission filters, short- and long-pass halves. If the unmodulated fraction is concentrated at one spectral edge (Raman near 715 nm, glass or oil luminescence), it is a background; if uniform, it is dye or instrument.
8. **Temporal interleaving.** Run reference, sample, reference, about 2 min apart, to bound gate drift. Alternatively, keep a permanent internal reference in the field, such as a reflective or scattering fiducial or a reference-dye region.
9. **Second-lifetime validation.** Measure a second dye of independently known lifetime near 3-4 ns in the same window. If it is also radially demodulated by a similar f, the cause is instrumental. If only ATTO 647N is demodulated, the cause is the dye or sample.
10. **Dye-free control.** Image buffer only with the same coverslip and oil at 100 mW, to quantify the nuisance (glass, oil, Raman, stray) signal in ADU and its phasor. Subtract it as an intensity-weighted vector.

### Gaps
- I found no published protocol specific to EO-FLIM or Pockels-cell gating for separating these causes. The tests above are adapted from the general phasor-FLIM literature (Ranjit 2018; Szmacinski 2014; Chen 2015) and from FD theory.
- Multifrequency FD-FLIM with an EO gate at 80 MHz would need a separate validation of the gate waveform at that frequency. No source was found on Pockels-cell harmonic content.
