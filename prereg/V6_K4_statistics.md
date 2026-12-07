# V6 — statistics for the K4 equivalence gate (pre-registered before any V6 run)

Status: proposal by the implementer, committed to the repository before the 20-run pilot was
launched. It becomes binding when the author approves it; any change after the pilot is recorded
with its date and reason, and the formal runs use only the version in force when they start.
Implements SRVT v3.0.2, Section 6 (K1–K4).

## Design

* Fig. 5 set-up of Yoshimura et al.: 512² cells, dx 0.1, support mask 250 cells, 20,000 steps.
* Arms: YA-original (reference only, never gated), YA-patched (reference model, K3 correction),
  MY-fixed (clean room). Gate: MY-fixed against YA-patched, independent arms.
* Astrocyte modes: (+) support grows with the vessels; (−) negative control, support finished first.
  The gate is applied separately in each mode; the formal run count per arm is the larger of the two.
* Seeds: YA arms use the notebook's own seeding (705 + seq; pilot seq 0–19 = Fig. 5 seeds 705–724,
  formal runs seq ≥ 20). MY-fixed: PCG64(SeedSequence(3,000,000 + 1000·[mode −] + index)).
* Statistics come from raw vessel masks and tip trajectories (K2); their OCTA images are not supplied.

## Templates for orientation scores

Their scores compare each realisation with OCTA reference angles. Without OCTA, the reference
angle of every region is the mean over the YA-patched pilot runs of the same mode (axial mean for
the 24 crops, their half-angle mean for the 8 strips). In the pilot, YA-patched runs are scored
leave-one-out. The template is frozen with the pilot and used unchanged in the formal runs, whose
seeds are new.

## Critical statistics (every one must pass in each mode)

| ID | Statistic | Source |
|---|---|---|
| C1 | Global orientation score G = mean over the 24 non-central crops of sin²(θ_k − θ_k^ref) | Fig. 5a analogue; 5 × 5 crops, half-side OD_point × 1.0 |
| C2 | Peri-FAZ verticality score V = mean over the 8 strip bins of sin²(φ_z − φ_z^ref) | Fig. 5b analogue |
| C3 | Mean radial alignment round the FAZ, mean of the four cos² values | FigS10a/b analogue |
| C4 | Vessel area at 20,000 steps (occupied cells) | growth |
| C5 | Branch count at 20,000 steps | growth |
| C6 | Vessel arrival step at 150 cells temporal of the fovea (horizontal band ± 2 cells) | developmental timing |

If C6 is not reached by 20,000 steps in more than 10% of reference runs of a mode, C6 is replaced
in that mode by the temporal vessel extent at 20,000 steps (V_T_20k), decided on the pilot before
any formal run.

## Remaining statistics (at least 90% must pass)

24 crop axial deviations from the template; 8 strip deviations; 4 radial cos² values; vessel area
at 10,000 steps; nasal and temporal vessel extent at 10,000 and 20,000 steps; nasal and temporal
support extent at 10,000 steps; support area at 10,000 steps; support arrival steps at 150 cells
temporal and nasal; vessel arrival step at 150 cells nasal; low-oxygen tip-steps; number of
trajectory records. A statistic whose reference SD is zero (for example support statistics in
mode (−)) is reported and dropped from the gate.

## Margin and decisions

±0.20 SD_ref, SD_ref = SD of the YA-patched pilot runs of that mode. Pass: 90% CI of the mean
difference inside the margin. Inconclusive and non-equivalent are reported separately. Normalised
RMSE and bias are reported beside each mean difference.

## Fidelity check (not equivalence)

Region means of YA-patched and MY-fixed inside the range of the 20 YA-original Fig. 5 runs
(the published seeds).

## Change log

* 2026-11-29, after 6 of the 120 pilot runs had finished, before any analysis: the arrival
  statistics (C6 and the support/vessel arrivals) were defined by occupancy of one pixel column
  inside a ±2-cell band. Thin vessels cross such a column without occupying it, so the statistic was
  missing in runs whose temporal extent had reached the mask edge. New definition: the first saved
  frame (every 500 steps) at which the connected extent within ±10 cells of the horizontal axis
  reaches 150 cells; the nasal and temporal extents use the same ±10-cell band. Only frame-based
  statistics change; they are recomputed for all pilot runs from the saved frames
  (scripts/v6_restat.py). No other statistic, the critical set or the margin changed.
* 2026-11-29 (b), after 20 of the 120 pilot runs: an interim descriptive look at arm means (no
  equivalence test, no power calculation) showed that the arrival steps had zero spread at the
  500-step frame resolution (for example vessel arrival 150 cells temporal: 5500 ± 0 in every arm of
  mode (+)), so C6 would have been dropped for zero reference SD. Frames are now recorded every 100
  steps for the frame statistics (every 500 steps are still saved), and the arrival step is linearly
  interpolated between the two frames that bracket 150 cells. The 20 runs at 500-step resolution
  are kept in results/v6_pilot_discarded_500step and not used; the pilot restarts from index 0 with
  the same seeds. Statistic list, critical set and margin unchanged.
* 2026-11-30 (c), after two external reviews of the pilot and before any new run. Changes to the
  gate's measurement and calibration; statistic definitions, critical set and margin unchanged.
  1. Template: frozen from the 20 YA-patched pilot runs (seeds 705–724) of each mode
     (results/v6_template.json). Leave-one-out scoring is no longer used. Every later run of every
     arm is scored against this fixed template, so both arms are measured the same way.
  2. Variance pilot: 20 new independent runs per arm and mode (YA-patched indices 20–39, seeds
     725–744; MY-fixed indices 20–39). SD_ref, margins and the power calculation come from these
     runs only. The first pilot (indices 0–19) supplies only the template and the YA-original
     fidelity range. Formal runs use indices from 40 on.
  3. Power: V6 passes only if both astrocyte modes pass. Runs per arm and mode are set for 90%
     power of the joint (+ and −) criterion, with and without a true difference of 0.05 SD.
  4. A critical statistic is never dropped. If it cannot be computed (reference SD zero, or
     censored or missing in more than 5% of runs of either arm), the gate result is "not evaluable",
     not a pass, and the run count is not fixed until the statistic is repaired by amendment.
  5. C6 censoring: a run whose vessels do not reach 150 cells temporal by step 20,000 is given the
     value 20,000 (administrative censoring) and counted. C6 is an interpolated estimate between
     100-step frames.
  6. n_records equals branch_count + 10 and is removed from the gate (reported only).
  7. The arrival targets are 150 cells from the fovea: 50 cells beyond the disc nasally and 250
     cells from the disc temporally. They serve V6 reproduction only and are not a nasal–temporal
     asymmetry measure (K5/D2 uses disc-centred, anatomically normalised extents).
  8. Exploratory, never gated: retrograde piece fraction, retrograde path-length fraction, longest
     continuous retrograde path, share of >90° turns between consecutive pieces, share of U-shaped
     segments (>150° between first and last 5 cells of path).
  9. Replay: MY-fixed driven by the authors' random numbers (seeds 725–744, both modes) must equal
     YA-patched in the final mask, all 100-step mask and support frames and the trajectory piece
     table (SHA-256 of each).
  10. Seeds: MY-fixed indices ≥ 20 use SeedSequence([3,000,000, mode_id, index]); the recorded
      pilot seeds of indices 0–19 are kept. YA seeds follow the authors' rule, identical in both
      modes, as in their Fig. 5.
* 2026-11-30 (d), after the third external review, before any formal run.
  1. C6 censoring is counted before censored runs receive 20,000 (the formal summary counted them
     as complete). Censoring above 5% in either arm makes C6 not evaluable.
  2. Code identity: every run records the SHA-256 manifest of srvt/ and third_party/, taken when
     the task starts (git is absent in zip copies). Restart accepts a run only with the current
     manifest; the formal gate requires one manifest equal to the copy that analyses it.
     One variance-pilot run (MY-fixed + index 20) carries a different, dirty commit because it
     finished while analysis files (power.py, tests) were being edited. Between that commit and the
     next only analysis, test and Windows files changed. Re-run with the committed code, it gave
     identical hashes and statistics.
  3. Formal YA and MY-replay runs in mode (−) use seq = index + 1,000,000, so no seed is shared
     between modes (formal indices start at 40; pilot seeds unchanged). The two modes are then
     independent by construction and the joint power is the product.
  4. Power: bootstrap draws are rescaled by sqrt(n/(n−1)) so that each is centred on the pilot's
     unbiased variance. Corrected joint power (variance pilot): true difference 0 → 1,200 runs per
     arm and mode give 0.93; true difference 0.05 SD → 1,600 give 0.89, 1,800 give 0.93.
  5. V10 comparison counts NaN or missing statistics on one side as failures and requires the same
     source manifest and C_EDEN; the Linux reference is regenerated with the final code.
  6. Exploratory: longest retrograde run, its net approach to the disc and the net-to-path ratio of
     retrograde runs of at least 10 cells, from the archived piece tables.
* 2026-11-30 (e), approval of v3.0.3 by the author, before any formal run.
  1. Formal V6: 1,800 runs per arm and astrocyte mode (indices 40–1,839), YA-patched and MY-fixed,
     both modes must pass. Frozen with the gate script, this file, the template, the variance
     calibration and the statistics and power code in results/v6_formal_freeze.json (SHA-256 each).
     The gate refuses to decide if any of them, the specification or the simulation source manifest
     differs, or if any run is missing.
  2. Specification v3.0.3 (c = 2.98; V6–V8 and the resolution check stated in K4 terms).
  3. Fig. 4 developmental series: one seed per arm and mode (authors' seed 6 for YA arms), 1024²,
     mask 500, frames every 200 steps. Rating images show the authors' 12 panels (steps 600–7,800)
     and the final frame, grayscale, under random codes. The seven pre-specified phenotypes are rated
     0–2 by two blinded ophthalmologists; one exploratory item is added (implausible retrograde
     courses towards the disc), reported separately and never part of the phenotype criterion.
  4. ψ sensitivity (paper range ±54°) reported as a sensitivity variant, outside the gate.
