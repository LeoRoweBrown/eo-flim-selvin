# Photophysics/photochemistry of ATTO 647N (and red rhodamine/carbopyronine/cyanine dyes) as a source of an apparently unmodulated (DC) emission component in widefield 40 MHz FD-FLIM

Scope note: I ran about 18 tool calls. Several primary full texts (Ringemann 2008, the 2024 Nat Methods photoblueing paper, PMC copies) were paywalled or blocked by bot checks, so some numbers come from abstracts or search-engine summaries, and are marked that way. All back-of-envelope numbers are in the "Inferences" subsections and are labelled as my calculations.

---

## Q1. Known photophysical parameters of ATTO 647N and close relatives (lifetime, QY, triplet, radicals, blinking, aggregation, sticking, photoproducts)

### Takeaway
ATTO 647N is a bright, rigid carbopyronine: tau about 3.5 ns, QY 0.65, epsilon 150,000 M^-1 cm^-1, and very low triplet formation. In air its triplet lifetime is in the microsecond range. Without O2 it forms triplet or radical dark states lasting about 10-30 ms, which redox additives (ROXS, Trolox) remove. It is markedly hydrophobic and cationic, so it sticks to glass and lipids. It photoblues (forms blue-shifted photoproducts) under intense illumination. I found no report of any emissive state of ATTO 647N with a lifetime much longer than 4 ns.

### Cited Findings
- **Basic constants.** Absorption max 646 nm (645 nm on some pages). epsilon = 150,000 M^-1 cm^-1. Fluorescence decay time 3.5 ns. QY 65%. The supplied dye is a mixture of two isomers "with practically identical properties". The dye is described as having "excellent ozone resistance". — [ATTO 647N product information sheet (ATTO-TEC via Leica)](https://downloads.leica-microsystems.com/ATTO%20647N/Product%20Configuration%20%26%20Tech%20Specs/ATTO_647N_product_information_sheet_en.pdf); [ATTO dye properties table (U. Arizona compilation)](https://www.spectra.arizona.edu/supplemental/ATTO_Dye_Properties_01.pdf); [AAT Bioquest ATTO 647N acid](https://www.aatbio.com/products/atto-647n-acid)
- **Triplet formation.** The vendor describes "very little triplet formation" and QY 65%, but gives no numerical triplet yield. — [Sigma-Aldrich ATTO 647N](https://sigmaaldrich.com/SI/en/product/sigma/04507)
- **Triplet and radical numbers from related dyes, measured by FCS plus antibunching with CW excitation in air-saturated PBS** (Sakhapov, Gregor, Karedla, Enderlein, arXiv 2203.13480 / J. Phys. Chem. Lett. 2022, DOI 10.1021/acs.jpclett.2c00896):
  - Rhodamine 110: tau = 4.0 ns, k_isc = 0.47 +/- 0.01 us^-1, triplet-to-ground rate k_T = 0.40 +/- 0.02 us^-1.
  - ATTO 655 (640 nm CW, up to 1 mW in a confocal spot): k_isc = 0.56 +/- 0.05 us^-1, k_T = 0.28 +/- 0.01 us^-1.
  - For ATTO 655 the highest intensity point deviated from the 3-state model, which the authors attribute to "additional photophysical channels (e.g. triplet-to-singlet state back pumping) that are activated at higher excitation intensities".
  - Source: [arXiv 2203.13480](https://arxiv.org/abs/2203.13480)
- **ATTO 647N dark states without O2 (single molecules).** "In the absence of oxygen, ATTO647N showed photobleaching times on the minute timescale, which was accompanied by frequent on/off blinking on the millisecond timescale... assigned to a triplet-related dark state (off-state lifetime of 29 +/- 5 ms)." About 30 ms is also quoted elsewhere for the ATTO 647N triplet state. — [Vogelsang et al., ROXS (Angew. Chem. 2008, DOI 10.1002/anie.200801518)](https://www.researchgate.net/publication/5250540_A_Reducing_and_Oxidizing_System_Minimizes_Photobleaching_and_Blinking_of_Fluorescent_Dyes); [Ha & Tinnefeld review, PMC3736144](https://pmc.ncbi.nlm.nih.gov/articles/PMC3736144/)
- **Radical ions of ATTO 647N** (from search-result summaries of single-molecule ROXS studies):
  - With an oxidant only, blinking comes from radical cations. The off-time is about 8 ms with methyl viologen and about 30 ms with nitrobenzoic acid. The source itself says the radical-cation assignment is an assumption.
  - With a reductant only, the radical-anion off-time is about 27 ms.
  - An ESR experiment supported the radical assignment of the dark state.
  - Sources: [ResearchGate figure, ATTO 647N transients in ROXS buffer](https://www.researchgate.net/figure/Fluorescence-transients-of-single-ATTO-647N-molecules-in-a-ROXS-buffer-1-mM-AA-MV_fig9_49827313); [PMC3736144](https://pmc.ncbi.nlm.nih.gov/articles/PMC3736144/)
- **Laser-induced quenching.** Extra green (557 nm) pulses quench ATTO 647N and Alexa 647 fluorescence without bleaching. The authors attribute this to a "long-lived dark state" and/or photorefractive effects, and note it distorts concentration and brightness measurements. — [Baibakov & Wenger, arXiv 1806.11364 / Chem. Phys. Lett. 2018, DOI 10.1016/j.cplett.2018.06.057](https://arxiv.org/abs/1806.11364)
- **Hydrophobicity and sticking.**
  - ATTO 647N and ATTO 550 are more prone to surface sticking than Alexa 647 and Alexa 546, and dye hydrophobicity is "a crucial parameter to promote surface adhesion". Sticking distorted FCS. — [Zero-mode waveguide passivation benchmark, arXiv 2001.04718](https://arxiv.org/pdf/2001.04718)
  - On glass, ATTO 647N gave the lowest spot mobility of the dyes tested, and hydrophobic dyes showed "much greater levels of binding". — [Zanetti-Domingues et al., PLoS One 2013, DOI 10.1371/journal.pone.0074200](https://dx.doi.org/10.1371/journal.pone.0074200)
  - ATTO 647N is positively charged and hydrophobic, and high non-specific binding of its conjugates has been reported. — [search summary of PMC3774629](https://rcastoragev2.blob.core.windows.net/e57f0278f70ab3dd186d2f5557165f3f/PMC3774629.pdf)
- **Aggregation (general).** ATTO-TEC guidance says organic dyes aggregate in water or at high ionic strength through van der Waals forces, forming plane-to-plane "sandwich" H-aggregates. ATTO 647N is not specifically named; the hydrophobic rhodamines ATTO Rho6G, Rho11 and Rho12 are. — [dye aggregation technical article](https://aladdinsci.com/faq/technical-articles/dye-aggregation-en)
- **Environment sensitivity.**
  - Protein binding causes bathochromic shifts and changes the decay of ATTO 647N-type labels. — [PMC4939467 / PMC5862035 search summaries](https://pmc.ncbi.nlm.nih.gov/articles/PMC5862035)
  - ATTO 655 lifetime depends strongly on solvent. — same search.
  - I found no numerical "bound vs free" ATTO 647N lifetime.
- **Photoblueing.**
  - Cy5, Alexa 647 and the carborhodamines photoconvert to blue-shifted emitters. Helmerich et al. traced the cyanine mechanism to oxidative chain shortening and prevented it with additives such as vitamin C. — [Helmerich et al., Nat. Methods 18, 253 (2021), DOI 10.1038/s41592-021-01061-2](https://link.springer.com/article/10.1038/s41592-021-01061-2); [Würzburg press release](https://www.uni-wuerzburg.de/en/rvz/rvz-news/single/news/wie-photoblueing-die-mikroskopie-stoert-2/)
  - A 2024 Nat. Methods paper reports photoblueing of up to 20% of ATTO 647N and Abberior STAR RED molecules after only 10 frames under confocal or STED conditions, and none for ATTO 655. I could not access the full text or verify the author list. — [Nat. Methods 2024, DOI 10.1038/s41592-024-02297-4](https://link.springer.com/article/10.1038/s41592-024-02297-4)
  - In rhodamines, photobluing goes through one-electron photo-oxidation to the radical cation followed by alpha-deprotonation (oxidative N-dealkylation). — [search summary, ACS rhodamine photodealkylation](https://www.sigmaaldrich.com/PR/en/tech-docs/paper/445689)
- **Rhodamine radical ions and photoionisation.** Rhodamine 123 forms a radical cation and a radical anion by flash photolysis. Photoionisation was "neither solely mono- nor biphotonic", with monophotonic yield <= 0.005. The radical cation deprotonates in water with pKa 5.7. — [Ferguson et al., PCCP 1999, A807013J](https://pubs.rsc.org/en/Content/ArticleLanding/1999/CP/A807013J)
- **Cy5 / Alexa 647 (cyanines).** Under steady-state excitation, a photostationary trans/cis equilibrium forms in which about 50% of Cy5 molecules are in the weakly fluorescent cis state. Isomerisation and back-isomerisation are microsecond processes that depend on excitation intensity, viscosity and temperature. — [Widengren & Schwille, J. Phys. Chem. A 104, 6416 (2000), DOI 10.1021/jp000059s](https://pubs.rsc.org/en/content/articlelanding/2000/cp/b003268i); [IJMS 2023 TRAST paper (PMC9916991)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9916991)

### Inferences
- **Triplet yields.** From the Sakhapov rates (my calculation, Phi_T = k_isc x tau), Phi_T is about 1.9e-3 for Rh110 and about 1.0e-3 for ATTO 655 (tau about 1.8 ns). Their triplet lifetimes in air-saturated PBS are 2.5 us and 3.6 us. ATTO 647N is advertised as having lower triplet formation than typical dyes, so Phi_T of order 1e-3 or less is a reasonable working value. It is not measured for ATTO 647N.
- **No isomerisation for ATTO 647N.** ATTO 647N (carbopyronine) has no flexible polymethine chain, so cis/trans photoisomerisation, the dominant intensity-dependent process in Cy5 and Alexa 647, should not apply (inferred from structure). That also matters for the planned dye comparison: Cy5 or Alexa 647 controls carry their own isomerisation artefacts.
- **Aggregation and adsorption fit the sample-history facts.** The 12 uM sample showed "slow de-quenching 0.8 -> 2.6 ns over 35 min". The sample also decays at 13%/min independent of light dose, with dark recovery. All of this fits chemistry or adsorption of a hydrophobic cationic dye (aggregate dissolution, partitioning to glass, PDMS or sealant) much better than photochemistry.
- **H-dimers do not emit DC.** H-aggregates are generally non-emissive or very short-lived, so they lower brightness and shorten tau. They cannot create a long-lived component (general photophysics; no ATTO 647N-specific source found).

### Gaps
- No measured ATTO 647N Phi_T, k_isc, or air-saturated triplet lifetime was found. The 29 ms value is for deoxygenated single molecules.
- No free-dye ATTO 647N lifetime from multi-exponential analysis in PBS was found, and no free vs surface-bound lifetime numbers.
- No ATTO 647N H-dimer absorption spectrum or dimerisation constant was found.
- I could not verify details of the 2024 photoblueing paper: product spectra, product lifetimes, and intensity dependence.

---

## Q2. Delayed fluorescence and other genuinely long-lived (DC at 40 MHz) emission mechanisms

### Takeaway
None of the known delayed-emission mechanisms for rhodamines, carbopyronines or cyanines in aqueous solution can plausibly supply 20-50% of emitted photons. In steady state the delayed/prompt photon ratio is bounded by the yield of forming the long-lived precursor state (Phi_T about 1e-3, photoionisation <= 5e-3), whatever the intensity. Reverse intersystem crossing from upper triplets (Ringemann/Eggeling/Hell) is driven by absorption of a laser photon. Its emission therefore follows the 40 MHz excitation and is modulated, not DC. Singlet-oxygen feedback delayed fluorescence and TTA give the right superlinear sign, but they are orders of magnitude too weak, and SOFDF needs O2 (the effect persisted with scavenger).

### Cited Findings
- **Reverse intersystem crossing (RISC) from upper triplets.** A second, red-shifted laser can drive T1 -> Tn -> RISC back to the singlet manifold. This raised the fluorescence of common dyes by up to a factor of 14. The size of the effect depends on dye, irradiance, wavelength and environment. Tn states can themselves photobleach. — [Ringemann, Schönle, Giske, von Middendorff, Hell, Eggeling, ChemPhysChem 2008, DOI 10.1002/cphc.200700596](https://publications.goettingen-research-online.de/ID-838) (abstract-level only)
- **Back-pumping in ATTO 655.** Triplet-to-singlet back pumping is invoked for ATTO 655 at high 640 nm CW confocal intensity. — [Sakhapov et al., arXiv 2203.13480](https://arxiv.org/abs/2203.13480)
- **Singlet-oxygen feedback delayed fluorescence (SOFDF).**
  - Mechanism: T1 + O2 -> 1O2, then 1O2 + T1 -> S1. It is second order in triplet concentration. For protoporphyrin IX the DF/PF ratio rises with excitation intensity, and >90% of DF disappears with sodium azide. — [Vinklárek et al., Photochem. Photobiol. Sci. 2017, c6pp00298f](https://pubs.rsc.org/en/content/articlelanding/2017/pp/c6pp00298f)
  - Classification: there are three RISC routes in sensitisers: thermal (E-type), TTA (P-type), and singlet-oxygen feedback. — [same source / EPFL record](https://infoscience.epfl.ch/handle/20.500.14299/180095)
- **TTA order.** TTA-driven DF should scale with slope 2 on log-log axes at low conversion; a measured slope of 1.69 was reported in one system. TTA dominates triplet decay only at high triplet density. — [search summary of PMC11686516 / PRB 78, 195112](https://iris.polito.it/bitstream/11583/2987013/1/PhysRevB.78.195112.pdf)
- **Rhodamine 6G and ATTO 532 delayed fluorescence.** A 2014 PCCP study (supplement c4cp01675k) measured Rh6G delayed fluorescence against concentration in air-saturated and degassed ethanol, with ATTO 532 for comparison. I could not access the content (the supplement URL returned 404). — [RSC suppdata link](https://www.rsc.org/suppdata/cp/c4/c4cp01675k/c4cp01675k1.pdf)
- **E-type delayed fluorescence in rhodamines.** I found no reported singlet-triplet gap or room-temperature E-type DF yield for rhodamine dyes. One study warns that a QY increase on O2 purging is not by itself evidence of delayed fluorescence. — [Goodson group, par.nsf.gov 10097462](https://par.nsf.gov/servlets/purl/10097462)
- **Two-step (higher-state) photochemistry.** Rhodamine photobleaching probability is about 1e-6 to 1e-7 per excitation below about 1e3 W/cm^2 and rises sharply above that. This is explained only by photolysis from higher excited states (two-step), using a five-level model. — [Eggeling et al., Anal. Chem. 1998, DOI 10.1021/ac980027p](https://pubs.acs.org/doi/10.1021/ac980027p)
- **Photolysis in R6G.** "Fluorescence excitation is in all cases limited by photolysis from higher-excited electronic states." — [Eggeling, Volkmer, Seidel, ChemPhysChem (search summary)](https://ora.ox.ac.uk/objects/uuid:0d62e565-8fbb-4606-909b-62c7474a9718)

### Inferences
**1. General bound on delayed emission (my derivation).**
- Let each excitation form a long-lived state X with yield Phi_X.
- In steady state, the flux out of X equals the flux into it. Even if every return passes through S1, delayed photons per prompt photon are at most Phi_X.
- Bimolecular channels (TTA, SOFDF) cannot raise this. They only re-route how X decays, and each produces at most one S1 per two triplets.
- So DF/PF <= Phi_T + Phi_ion, which is about 1e-3 to 1e-2 for this dye class. That is at least 20-500x too small for a 20-50% DC fraction.
- The bound is independent of intensity, concentration and duty cycle. Mechanisms that consume the dye (chemiluminescence from 1O2 attack, photoproduct emission) are bounded by the bleaching yield (about 1e-6 per excitation). They are negligible.

**2. Laser-driven recovery is modulated.**
- RISC from upper triplets, photo-induced radical recovery, and Tn/Sn excitation all need a 640 nm photon as their last step. The resulting S1 emission is gated by the 40 MHz excitation and shows the normal ns lifetime.
- These processes can change brightness and change how the signal scales with intensity. They cannot add an unmodulated component.
- Only spontaneous processes give true DC: thermal E-type DF, diffusional TTA or SOFDF, radical-ion recombination, and phosphorescence (negligible for rhodamines at room temperature).

**3. Mechanism vs empirical facts.**

| Mechanism | Explains | Contradicts |
|---|---|---|
| TTA (P-type) | Superlinear (expected slope about 2 falling toward 1 at high conversion; 1.4 is plausible). Bulk-only, so absent for isolated immobilised single molecules. | Magnitude (bound above). Should grow with dye concentration and be strongest at 12 uM, weakest at 120 nM. Should get stronger with O2 scavenger (longer T1) and weaker with Trolox (triplet quenching). Gives no reason for the dark-time decay of 13%/min. |
| SOFDF | Superlinear. Bulk-only. | Needs O2, but persisted with scavenger. Magnitude. |
| E-type DF | Linear in intensity, and Phi_T is tiny. | Superlinearity. Magnitude. |
| Radical-ion recombination (biphotonic ionisation) | Superlinear (biphotonic). Could build up over ms (exposure dependence). Dark recovery. | Magnitude (ionisation <= 5e-3 for Rh123). Recombination luminescence in water is diffusional over us-ms, with low singlet yield. |
| RISC (Ringemann) | Superlinear brightness. | Gives modulated emission, so it cannot be the DC part. |

**4. What is left.** Pure dye photophysics essentially cannot produce 20-50% genuinely long-lived photons. Two possibilities remain:
- (a) The "unmodulated" fraction is not long-lived emission. It could be an apparent demodulation produced by time-dependent intensity, or by nonlinearity interacting with the acquisition or analysis (see Q4).
- (b) An emitter other than monomeric ATTO 647N is present: impurities, adsorbed or aggregated species with unusual kinetics, or ATTO 647N photoproducts. I found no literature supporting any such species with lifetimes >> 25 ns.

### Gaps
- I could not access the full Ringemann 2008 paper: dyes, RISC yields, T1-Tn cross-sections at about 640 nm, and whether a carbopyronine was included.
- There are no numbers for any delayed-fluorescence yield of ATTO 647N, Cy5 or Alexa 647 in water.
- The Rh6G/ATTO 532 delayed-fluorescence study (PCCP 2014) was not accessible. It would give the closest analogue numbers for rhodamine DF vs concentration and O2.
- I found no TTA rate constant measured specifically for rhodamine or carbopyronine triplets in water.

---

## Q3. Excitation-regime dependence: CW-like widefield kW/cm^2 for tens to hundreds of ms vs low-power pulsed TCSPC

### Takeaway
At 1-10 kW/cm^2 and 640 nm, each ATTO 647N molecule is excited about 2e6-2e7 times per second. S1 is only weakly saturated, but microsecond triplets (air) and millisecond radical or triplet states (no O2) accumulate to substantial steady-state fractions. Two-step higher-state photochemistry also turns on (the threshold for rhodamines is about 1 kW/cm^2). The ISS TCSPC measurement runs orders of magnitude lower in average power, so it samples an essentially unperturbed ground-state population. Dark-state build-up changes brightness and its scaling with intensity. It does not by itself move the phasor of the emitting population.

### Cited Findings
- **Constants used.** epsilon(646 nm) = 150,000 M^-1 cm^-1, tau = 3.5 ns. — [ATTO-TEC/Leica listing](https://downloads.leica-microsystems.com/ATTO%20647N/Product%20Configuration%20%26%20Tech%20Specs/ATTO_647N_product_information_sheet_en.pdf)
- **Rhodamine photobleaching threshold.** Photobleaching probability is about 1e-6 to 1e-7 below about 1e3 W/cm^2 and rises steeply above that because of two-step photolysis. — [Eggeling et al., Anal. Chem. 1998](https://pubs.acs.org/doi/10.1021/ac980027p)
- **Cyanine isomerisation.** Photo-isomerised cyanine states easily reach population probabilities of about 50% under single-molecule and super-resolution conditions. — [IJMS 2023, PMC9916991](https://pmc.ncbi.nlm.nih.gov/articles/PMC9916991); [Widengren & Schwille 2000](https://pubs.rsc.org/en/content/articlelanding/2000/cp/b003268i)
- **TRAST.** TRAST (transient-state monitoring) infers triplet, isomerised and photo-ionised dark-state kinetics from the time-averaged fluorescence under different excitation pulse trains. It has been implemented with TIRF (Spielmann et al. 2010) and confocal/FLIM. This is the established framework for quantifying exactly the dark-state build-up over exposure that this instrument sees. — [TRAST review, PMC10558575](https://pmc.ncbi.nlm.nih.gov/articles/PMC10558575); [PMC6803634](https://pmc.ncbi.nlm.nih.gov/articles/PMC6803634)
- **Laser-induced quenching and photoblueing.** The long-lived dark state quenching ATTO 647N under additional illumination, and photoblueing within 10 frames under confocal/STED illumination, both show that ATTO 647N's photophysics is strongly regime-dependent. — [Baibakov & Wenger 2018](https://arxiv.org/abs/1806.11364); [Nat. Methods 2024](https://link.springer.com/article/10.1038/s41592-024-02297-4)

### Inferences (my calculations)
- **Excitation rate.**
  - sigma = 3.82e-21 x epsilon = 5.7e-16 cm^2.
  - At 640 nm, one photon carries 3.1e-19 J.
  - At 1 kW/cm^2: k_exc = 1.8e6 s^-1. At 10 kW/cm^2: k_exc = 1.8e7 s^-1 (peak; the time average is half at 50% duty).
- **S1 saturation.** I_sat = h nu / (sigma tau) is about 155 kW/cm^2, so S1 saturation is only about 1-6%.
  - Within each 12.5 ns on-half-cycle, the S1 rise time is 1/(k_exc + 1/tau). Excitation saturation therefore shortens the rise and slightly distorts the 40 MHz waveform.
  - The size of this is about k_exc tau, which is 0.6-6%. It is small, and it would also affect immobilised single molecules and beads at the same intensity. It is not a 20-50% effect.
- **Triplet fraction in air.**
  - Assume Phi_T about 1e-3 and tau_T about 2.5-3.6 us (Rh110/ATTO 655 values).
  - Steady-state T fraction is about k_exc Phi_T tau_T, which gives about 0.5% at 1 kW/cm^2 and about 5% at 10 kW/cm^2.
- **Triplet or radical fraction without O2.**
  - With O2 scavenger and no effective redox partner, the dark state lasts about 30 ms (Vogelsang).
  - The steady-state dark fraction is then about 1.8e3-1.8e4 s^-1 x 0.03 s, which is >> 1. The population becomes mostly dark, and it equilibrates within about 1-30 ms.
  - This timescale matches the 20-500 ms exposures. It could produce exposure-time-dependent and superlinear behaviour in any quantity that mixes an intensity-dependent dark fraction with another signal.
- **Bulk vs immobilised.**
  - Bulk molecules in a about 100 um HILO field barely exchange during one exposure. With an assumed D of about 3e-10 m^2/s (not sourced), crossing 50 um takes about 2 s.
  - So exchange does not distinguish bulk from immobilised molecules within a frame.
  - What does differ:
    - only bulk contains many molecules close enough for bimolecular processes;
    - out-of-focus HILO cone excitation sits at other intensities;
    - bulk solution contains free O2, 1O2 and radical chemistry that diffuses between molecules;
    - bulk dye adsorbs to surfaces over minutes.
- **Why TCSPC differs.** Average power is much lower (low-power pulsed ISS FastFLIM), so dark-state fractions and two-step photochemistry are negligible. The agreement on 3.5-3.65 ns says the ground-state, prompt-emitting population is normal.

### Gaps
- There are no direct measurements of ATTO 647N dark-state fractions vs irradiance at 1-10 kW/cm^2 in air-saturated PBS, for example by TRAST.
- There is no literature value for the ATTO 647N T1-Tn absorption at 640 nm, which would set the RISC and two-step rate under self-excitation.

---

## Q4. Reports of anomalous demodulation, unmodulated background, or phase/modulation lifetime disagreement for these dyes in FD-FLIM

### Takeaway
I found no report of an intrinsic unmodulated or DC emission component for ATTO 647N, Cy5, Alexa 647 or rhodamines in frequency-domain FLIM. The documented FD-FLIM artefact of this type comes from intensity changing during acquisition (photobleaching, and by extension dark-state build-up). It corrupts both phase and modulation in sequential phase-stepped recordings and can be suppressed by permuting the recording order.

### Cited Findings
- **Intensity change during acquisition.** Photobleaching during sequential phase-step recording produces errors in phase and modulation depth. A permuted recording order reduced these errors by a factor of 512 (phase) and 393 (modulation) at 12 recordings. The optimal order is independent of modulation depth, phase and bleaching extent. It was validated on EYFP in HeLa cells. — [van Munster & Gadella, Cytometry A 2004, DOI 10.1002/cyto.a.20013](https://pubmed.ncbi.nlm.nih.gov/15057972/)
- **Mixed decays in widefield FD.** Widefield FD-FLIM papers on heterogeneous decays and alias-free acquisition exist; I did not review them for dye-specific anomalies. — [mhFLIM (Cambridge)](https://laser.ceb.cam.ac.uk/system/files/documents/mhflim-resolution-of-heterogeneous-fluorescence-decays-in-widefield-lifetime-microscopy.pdf); [ph2FLIM](https://laser.ceb.cam.ac.uk/system/files/documents/ph2flim-a-technique-for-alias-free-frequency-domain-fluorescence-lifetime-imaging.pdf)

### Inferences
- **Any non-stationary intensity can look like demodulation.** A phasor pulled radially toward the origin (tau_phi < tau_M) has the signature of an added zero-harmonic component. Any process that makes the fluorescence non-stationary over the frame or phase-step sequence can mimic this, depending on how the gated/ungated or phase images are combined. Examples are dark-state build-up over ms (from the dye's photophysics) and recovery between laser-blanked frames.
- **Fit to the empirical facts.**
  - The dark-state population equilibrates on a 1-30 ms timescale without O2, or faster in air. That is the same order as the 20-50 ms exposures where "unmodulated per ms" grew by x1.65.
  - It recovers in the dark.
  - It scales nonlinearly with intensity.
  - This combination of photophysics and acquisition timing is more consistent with the facts than any true delayed emission. Checking it requires knowing whether the EO-FLIM's gated and reference channels are truly simultaneous.
- **Not photophysics.** The earlier 13 Nov finding (background offset 90 vs about 100 ADU generating count-dependent demodulation) is a non-photophysical route to the same signature. Any residual offset or nonlinearity error would scale with signal, not with dye photophysics. It is listed here only because it competes with the mechanisms above.

### Gaps
- I found no FD-FLIM or EO-FLIM paper measuring ATTO 647N, Cy5 or Alexa 647 in bulk at kW/cm^2.
- I found no literature on "intensity-dependent phasor shift toward origin" specifically attributed to dye dark states.

---

## Q5. Effects of oxygen scavengers, Trolox/ROXS and buffer

### Takeaway
Removing O2 lengthens ATTO 647N's triplet or radical dark state from microseconds to about 30 ms and causes ms blinking. Adding a reductant/oxidant pair (ROXS, or Trolox with its quinone) depopulates triplets and radicals by electron transfer and restores steady emission. Ascorbate-type additives also suppress photoblueing. An effect that persists under scavenger plus Trolox therefore argues against O2-dependent mechanisms (SOFDF, 1O2 chemiluminescence, 1O2-driven photoblueing) and against slow triplets. It is more compatible with something not set by the triplet/radical lifetime.

### Cited Findings
- **Without O2.** ATTO 647N shows ms blinking (off-time 29 +/- 5 ms) and minute-scale bleaching. With both reductant and oxidant, "potentially long-lived intermediate states such as triplet and radical ion states are rapidly depopulated via electron transfer reactions". ESR confirmed a radical dark state. — [Vogelsang et al. 2008 ROXS](https://www.researchgate.net/publication/5250540_A_Reducing_and_Oxidizing_System_Minimizes_Photobleaching_and_Blinking_of_Fluorescent_Dyes); [PMC3736144](https://pmc.ncbi.nlm.nih.gov/articles/PMC3736144/)
- **Radical off-times with single additives.** Oxidant alone (MV about 8 ms, NBA about 30 ms) and reductant alone (about 27 ms) each give radical-ion blinking. — [ResearchGate ATTO 647N ROXS figure](https://www.researchgate.net/figure/Fluorescence-transients-of-single-ATTO-647N-molecules-in-a-ROXS-buffer-1-mM-AA-MV_fig9_49827313)
- **COT.** Cyclooctatetraene quenches ATTO 647N triplets. — [search summary, Ha & Tinnefeld review PMC3736144](https://pmc.ncbi.nlm.nih.gov/articles/PMC3736144/)
- **Photoblueing additives.** Cyanine photoblueing is prevented by simple additives such as vitamin C. — [Helmerich et al. 2021](https://link.springer.com/article/10.1038/s41592-021-01061-2); [Würzburg press release](https://www.uni-wuerzburg.de/en/rvz/rvz-news/single/news/wie-photoblueing-die-mikroskopie-stoert-2/)
- **SOFDF is O2-specific.** >90% of SOFDF was removed by azide, a 1O2 quencher. — [Vinklárek et al. 2017](https://pubs.rsc.org/en/content/articlelanding/2017/pp/c6pp00298f)

### Inferences
- **What the scavenger result rules out.** With scavenger plus Trolox, the triplet lifetime is shortened by Trolox/quinone redox cycling rather than by O2. Persistence of the unmodulated part:
  - disfavours SOFDF and 1O2 chemiluminescence, which need O2;
  - disfavours TTA, which should change strongly as the triplet lifetime is altered;
  - is neutral toward mechanisms that do not involve T1, such as aggregation, adsorption and acquisition artefacts.
- **Cheap discriminating tests suggested by the literature.**
  - (i) Dye-concentration series at fixed intensity. TTA, SOFDF and recombination all scale with [dye] (bimolecular), while a per-molecule artefact does not.
  - (ii) Add sodium azide, a 1O2 quencher (SOFDF test).
  - (iii) COT or high Trolox (triplet test).
  - (iv) Vary the dark interval between frames, and acquire with permuted phase or exposure order (van Munster & Gadella), to test the non-stationary-intensity explanation.
  - (v) Compare ATTO 655 with ATTO 647N. ATTO 655 does not photoblue and is dominated by PET quenching.

### Gaps
- I did not find studies of ATTO 647N in PBS under the specific GLOX/PCA-PCD + Trolox combination at widefield kW/cm^2 intensities.
- I found no data on how sealed glass sandwiches (O2 depletion over minutes by photo-consumption) change ATTO 647N kinetics.
