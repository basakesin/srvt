# V0 literature / biometry lock draft — pack 0.4

**Status:** PARTIAL. This document does not amend `SPEC_LOCKED.md` and does not mark V0 as PASS. It records what can already be fixed from published data and what still needs a numerical implementation choice or local device confirmation.

## 1. Clinical geometry that can be fixed now

### Disc–fovea distance

**Canonical working value:** `d_DF = 4.40 mm`.

Rationale:

- De Silva et al. (IOVS 2006, DOI 10.1167/iovs.06-0152) measured 51 preterm/full-term infants at PMA 32–50 weeks and reported mean optic-disc-to-fovea distance `4.4 ± 0.4 mm`.
- Kwak et al. (Scientific Reports 2025, DOI 10.1038/s41598-025-23462-5) serially measured preterm infants from PMA 34–40 weeks. DF values were 4.28–4.62 mm overall; the study-wide mean was approximately 4.48 mm. The no-ROP group was 4.62 ± 0.22 mm at PMA 34 and 4.29 ± 0.18 mm at PMA 40.

**Interpretation:** use 4.40 mm as the frozen central-location constant for the production geometry, with `±0.40 mm` as a geometry sensitivity range rather than a fitted mechanistic parameter.

### Axial-length growth cross-check

Two ROP-free/preterm references agree on rapid approximately linear axial elongation across the ROP-screening window:

- O'Brien & Clark, *Eye* 1994: 15.38 mm at 33 weeks to 16.88 mm at 41 weeks, approximately 0.18 mm/week, in 100 preterm infants without ROP.
- Kaushik et al., *Br J Ophthalmol* 2026, DOI 10.1136/bjo-2026-329568: preterm no-ROP growth template `AL = 9.92 + 0.16 × PMA(weeks)`; PMA and birth weight independently associated with AL.

`results/v0/V0_axial_length_reference.csv` tabulates both curves from PMA 31–41. They are treated as **external geometry references**, not as patient-specific AL estimates.

## 2. Peripheral retinal growth evidence

Hendrickson et al. / Hoshino et al., *American Journal of Ophthalmology* 2016, DOI 10.1016/j.ajo.2015.09.023, measured the horizontal retinal meridian in human prenatal eyes. The central optic-nerve-to-fovea segment changed little late in gestation while the peripheral retina continued to lengthen.

Age-group averages used here:

- 15 weeks: nasal ON→edge 5.97 mm, ON→fovea 3.55 mm, temporal fovea→edge 7.17 mm.
- 25.5 weeks: 11.97, 3.65, 12.64 mm.
- 36 weeks: 12.95, 3.16, 14.41 mm.
- 40.5 weeks: 14.04, 3.02, 15.83 mm.

The source is histology, so absolute distances may be affected by tissue processing. **V0 therefore uses the relative peripheral-growth trajectory from this source, not its central disc–fovea distance as an absolute in-vivo calibration.** The extracted values and the derived mean fovea-to-edge radius are in `results/v0/V0_retinal_growth_reference.csv`.

This source provides direct human support for the frozen model's structure: a relatively anchored central retina plus continuing peripheral material growth.

## 3. Globe curvature / R(t): not yet locked

Direct posterior-retinal radius-of-curvature data for ROP-screened preterm infants were not located. Two related datasets constrain plausibility:

1. Volumetric fetal MRI (Velasco-Annis et al., *Prenatal Diagnosis* 2015, DOI 10.1002/pd.4558) gives median ocular diameters of about 15.90, 16.28, 16.63, 16.94, 17.23, 17.48, 17.71 and 17.90 mm at GA 31–38 weeks; ocular diameter follows a quadratic fetal growth curve.
2. Postnatal preterm ultrasound studies give axial lengths approximately 15–17 mm over PMA 31–41 weeks.

These are not the same anatomical quantity as posterior retinal radius. Therefore **V0 does not yet set `R(t) = AL/2` or `OD/2` as a fact.** Pack 0.4 will treat either mapping only as an implementation candidate/sensitivity until the geometry choice is explicitly documented in v3.0.2.

## 4. r_c, sigma width and S(t): derivation rule proposed, numbers not yet frozen

No human study directly reports the frozen model parameters `r_c` or the transition width of `sigma(r)`. They must therefore be **derived implementation constants**, not misrepresented as measured anatomical quantities.

Proposed derivation for the next step:

1. Keep the disc inside the anchored region using the in-vivo `d_DF = 4.40 mm` reference.
2. Choose `r_c` and the transition width once, before Phase 0B, by requiring central displacement across PMA 31–40 to remain within the observed disc–fovea stability range.
3. For each PMA, solve `S(t)` so that the model's mean fovea-to-ora material length follows the *relative* human prenatal retinal-length curve in `V0_retinal_growth_reference.csv`.
4. Run a pre-specified sensitivity grid around the fixed `r_c` and transition width. These remain geometry sensitivities, never per-eye latent parameters in v3.0-lite.

This closes the conceptual role of `S(t)` without inventing a directly measured human `S` parameter.

## 5. Device evidence — PanoCam Pro

The user-supplied photograph is consistent with a Visunex PanoCam Pro. Published/device literature reports:

- nominal wide-field lens: **130°**;
- MaxMag high-magnification lens: **70°**;
- sensor/image system: **13 MP**;
- DICOM compatibility;
- a published ROP study using the 130° PanoCam PRO reports images of **4160 × 3120 pixels**.

These values are recorded in `results/v0/V0_device_panocam_pro.csv`.

**Not yet frozen:** local export dimensions, whether all examinations used the 130° lens, exact compression/format, and the empirical device projection `P_device`. The nominal 130° specification must not be interpreted as an exact retinal geodesic half-angle. Phase −1 will calibrate `P_device` from the actual image set.

## 6. V0 decision after this review

Already supportable:

- `d_DF = 4.40 mm` as canonical central geometry value, sensitivity ±0.40 mm.
- human relative peripheral-growth trajectory from prenatal retinal histology.
- PanoCam Pro provisional device family; nominal 130° / 13 MP; published 4160×3120 wide-field image dimensions.

Still open before formal V0 PASS:

- exact `R(t)` mapping;
- numerical `r_c` and `sigma` transition width;
- resulting tabulated `S(t)`, `L_ora(t)` and `Theta_ora(t)`;
- local PanoCam export/lens confirmation.

## References

1. O'Brien C, Clark D. Ocular biometry in pre-term infants without retinopathy of prematurity. *Eye*. 1994;8:662–665. PMID 7867823.
2. Kaushik S, et al. Normative axial length growth references in preterm and term infants for clinical use in early onset glaucoma. *Br J Ophthalmol*. 2026. DOI: 10.1136/bjo-2026-329568.
3. De Silva DJ, et al. Optic disk size and optic disk-to-fovea distance in preterm and full-term infants. *IOVS*. 2006. DOI: 10.1167/iovs.06-0152.
4. Kwak J, Son N-H, Bang SP, Jang JH. Biometric analysis of disc-fovea distance and optic disc diameter in premature infants using wide-field fundus imaging. *Sci Rep*. 2025;15:39834. DOI: 10.1038/s41598-025-23462-5.
5. Hendrickson/Hoshino et al. Development of Retinal Layers in Prenatal Human Retina. *Am J Ophthalmol*. 2016;161:29–35.e1. DOI: 10.1016/j.ajo.2015.09.023.
6. Velasco-Annis C, et al. Normative biometrics for fetal ocular growth using volumetric MRI reconstruction. *Prenat Diagn*. 2015;35:400–408. DOI: 10.1002/pd.4558.
7. Wang SK, et al. Modeling absolute zone size in retinopathy of prematurity in relation to axial length. *Sci Rep*. 2022;12:4717. DOI: 10.1038/s41598-022-08680-5.
8. Published PanoCam PRO ROP imaging study: 130° attachment, 4160×3120 pixel WFPs (Quantitative evaluation of wide-field fundus photographs in severe stage 3 and stage 4A ROP).
