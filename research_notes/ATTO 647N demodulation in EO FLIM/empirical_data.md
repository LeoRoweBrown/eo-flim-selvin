# Empirical facts from the user's own EO-FLIM data (Oct-Dec 2026)

Source: analyses of the user's datasets (22/26/30 Oct, 4-6/9/13 Nov, 11 Dec 2026). f = modulated fraction = |h|/cos(arg h), assuming the rest is unmodulated (DC); h = first-harmonic phasor of r = G/(G+U) divided by the methylene blue (MB) IRF phasor. 40 MHz gate, 6 phase steps.

## Signature of the demodulation
- Bulk ATTO 647N phasors lie on a RADIAL line from the origin: phase constant, modulation varying (22 Oct, 4 Nov, 11 Dec). On 11 Dec, 32x32 px tiles of bulk atto (100 mW) all fall on one radial line, phase 2.17-2.20 ns (sd 0.07 ns across tiles), f 0.57-0.62 (sd 0.04-0.06 across tiles).
- Typical f for bulk ATTO 647N: 0.28-0.42 (120 nM, 26 Oct), 0.57-0.84 (4 Nov), 0.6 (Cy5 ~0.7, 30 Oct), 0.6 (12 uM, 6 Nov), 0.57-0.62 (11 Dec, 100 mW).
- Phase lifetime of bulk ATTO 647N in EO-FLIM: 2.2-2.9 ns; ISS TCSPC (20 MHz phasor) on 12 uM ATTO 647N: g 0.82, s 0.37 -> tau_phase 3.6, tau_mod 3.8 ns, on the circle. User reports ISS FastFLIM on 120 nM ATTO shows little demodulation. User also stated (9 Nov) that the ISS TCSPC measurement used "the same HILO illumination" — excitation power/intensity and pulsed vs CW not recorded.
- 25%-duty excitation fits (harmonics 1+2) gave dye tau 3.1-3.8 ns + zero-lifetime fraction 5-10% + DC 7-29%: the missing modulation is mostly DC (very long-lived / unmodulated), not a zero-lifetime (scatter) component.

## What is fully modulated
- Immobilised single ATTO 647N molecules (11 Dec, 100 mW, 150-500 ms, n = 1300-2500 per stack): f 0.97-1.09 (on or slightly outside the circle), tau_phase 2.65-2.73 ns. Setau-647 single molecules: f 1.04-1.07, tau_phase 1.2 ns.
- 100 nm beads: f 0.93-1.18, tau_phase 3.1-3.3 ns. Beads' G/U split varies strongly with defocus (+-0.5-1 um) and field position; even single-view (U-only, G-only) bead phasors are outside the circle.
- Bright clumps/aggregates in the 360 nM ATTO sample (11 Dec): the few brightest tiles sit on/near the circle, whereas the surrounding bulk is demodulated.

## Same pixels, same IRF: molecule vs its local diffuse background (11 Dec, test A)
- For each fitted molecule, the per-frame local background (from the Gaussian fit; offset-subtracted; 16-300 ADU/px/view/frame) was phasor-analysed with the same local IRF as the molecule. ATTO low-conc stacks: molecules f 0.97-1.09, tau_phase 2.7 ns; their local background f 0.24-0.28, tau_phase 1.2-1.3 ns (tau_mod 14-17 ns). Setau stacks: molecules f 1.04-1.07; background f 0.18-0.19, tau_phase 0.4-0.5 ns. Background f is nearly independent of background level (f 0.23 -> 0.31 from the dimmest to the brightest third); background phase rises with level (0.9 -> 1.5 ns). => Not a pixel-calibration / field-position effect: diffuse light at the same pixels is ~75% DC while point emitters are fully modulated.

## Excitation dependence
- 4 Nov (clean OD switch, same FOV, OD filter in excitation path, same laser setpoint): modulated part scales with exponent 0.96-1.05; unmodulated part with exponent 1.39-1.48 (superlinear). Unmodulated part per ms grows with exposure (20 -> 50 ms: x1.64-1.71 per ms; total +28-32%). Locally superlinear (log-log slope 1.1-1.3), so f is lowest in the brightest patches.
- 11 Dec: same 360 nM sample at angle 2194: 100 mW setpoint, no OD -> f 0.57-0.62, |h| ~0.54, tau_phase 2.2 ns; 5 mW setpoint + OD0.5 -> f 0.82-0.86, |h| ~0.66, tau_phase 3.1 ns (caveat: IRF taken at 100 mW setpoint; IRF phase is known to rotate by ~1 ns between 1 and 30-50 mW setpoints, so phase and f at 5 mW are uncertain; |h| itself is 0.66 vs 0.54).
- 11 Dec, within-field (tiles) at 100 mW, 100-150 ms: f anti-correlated with local brightness (r -0.52 to -0.56) and with local illumination (MB IRF brightness, r -0.55 to -0.60), not with dye brightness/illumination ratio (r -0.03 to -0.09). Brightest 10% of tiles f 0.54-0.57 vs dimmest 0.63-0.68. At 5 mW the correlation is positive (+0.18 to +0.73: dim tiles less modulated, consistent with a small additive camera/offset DC at 20-90 ADU).
- 30 Oct Cy5 power series (power-matched IRFs, 10 -> 100 mW): f 0.735 -> 0.704 (only -4%); within each field f anti-correlated with local illumination (r -0.7 to -0.8).
- 6 Nov: at 25% duty (6.7x less average excitation) f is flat/rising with exposure, at 50% it falls with exposure.

## Time dependence
- f rises with illumination time within a series (0.73 -> 0.84 in 6 min as intensity fell 46%), resets lower after dark gaps (bleachable, dark-recovering unmodulated component). Unmodulated part decays 13-14 %/min vs modulated 5-6 %/min, at both OD0 and OD0.5 (3.2x different excitation) -> depends on time since mounting, not light dose. After a fresh mount f 0.41 -> 0.70 in 4 min.
- 12 uM free ATTO 647N de-quenches after preparation: tau_phase 0.8 -> 2.6 ns over 35 min (aggregation/solubilisation dynamics).

## Ruled out or minor (by earlier tests)
- Blank buffer sandwich with laser: zero signal (<0.1 ADU/ms vs atto unmodulated 6-73 ADU/ms) -> not oil/glass/epoxy autofluorescence. Unmodulated part co-localises with dye structure (corr 0.86-0.92) and blurs identically with defocus -> from the dye sample plane.
- Room light: little effect; laser blanked between frames.
- Oxygen scavenger + Trolox (atto-streptavidin): unmodulated part still present and still growing with exposure.
- Camera offset/HDR toe: a few ADU of DC; relevant only at < ~100 ADU; count-dependent F(S) +-4%. Not enough for 40% DC at 500-2500 ADU.
- Gate (MB vs MB) drifts: +-3-8% with RF warm-up / exposure; uniform over the field; phase stable to 0.06 ns.
- Harmonic 2 of the 50% duty gate is too weak to separate components; 25% duty runs suggest zero-lifetime share <= 10%.
- MB reference itself may contain a few % DC (single molecules and beads read 2-30% "over-modulated" relative to MB).

## Coordinator's order-of-magnitude checks
- Singlet saturation intensity of ATTO 647N, I_sat ~ h nu / (sigma tau) ~ 3e-19 J / (1.15e-16 cm^2 x 3.5e-9 s) ~ 7e5 W/cm^2 >> the ~1-10 kW/cm^2 used -> singlet saturation cannot distort the 40 MHz modulation.
- Excitation rate at ~2 kW/cm^2: k_ex ~ 8e5 s^-1. For triplet-triplet annihilation delayed fluorescence to equal ~0.7x the prompt emission at 360 nM dye would require k_TT [T]^2 ~ k_ex [S0], i.e. [T] ~ 5e-7 M (> total dye) with k_TT ~ 1e9 M^-1 s^-1 -> TTA cannot give tens of % DC in dilute solution (possible only at very high local concentration). Note though that the 4 Nov decay rates (unmodulated 13-14 %/min vs modulated 5-6 %/min, ratio ~2.4) are what a process quadratic in free-dye concentration would show.
- Any dark-state (triplet/radical) saturation acts on us-ms timescales and changes average brightness only; it cannot by itself demodulate a 25 ns-period signal. A DC term needs emission delayed by >> 25 ns after the last absorbed photon (delayed fluorescence, phosphorescence, chemiluminescence, recombination) or light that the gate does not modulate (optical/polarization/angle mechanisms).

## Acquisition simultaneity (relevant to photobleaching/non-stationarity explanations)
- G and U are the two outputs of one polarizing beam splitter imaged side by side in the SAME camera exposure, so any intensity change during an exposure, or between the 6 phase frames, is common to G and U and cancels in r = G/(G+U). U+G per frame is flat to ~1% (11 Dec) or falls 0.5-0.9 %/frame (laser settling, 22 Oct); the r-phasor is insensitive to this. A sequential-acquisition bleaching artefact (van Munster & Gadella 2004) therefore cannot produce the demodulation unless the gating itself (the G/U split ratio) changes with time within the exposure.
