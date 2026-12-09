# Preparation checks

Performed in the preparation Linux environment:

- GCC C++20/OpenMP compilation, original 12 engine checks passed (physiological death ordering, viable capacity, replacement, nonviable removal, extinction, snapshots, Tumoral expansion, exemption from turnover, Poisson inheritance and mean). Observed G=4 mean 4.07031 over 256 test draws.
- Replay 40 exact historical confirmation tissues from setting 786: all original integer CSV fields identical; continuous threshold and Z fields agree at 1e−12 tolerance. Full extended CSV identical for 1 and 4 OpenMP threads. Added lineage fields checked against endpoint counts.
- 10,000 random prior draws satisfy muB>=muT and nonnegative delta0.
- Actual-engine smoke ABC: 8 particles, 8 tissues/proposal, 2 populations, 20 stability bootstrap draws, 4 threads. G0 8 simulations; G1 15 simulated proposals + 46 prior-only rejections; both completed. Independent test rerun with interruption after 3 simulated proposals produced byte-identical generation CSVs, proposal logs, diagnostics after resume. This is a technical test, not a scientific calibration.
- Smoke predictive: 8 particles x 12 new tissues completed, resume with 2 threads reused records and regenerated summary.

Not tested: full 400/500 production calibration, cloud scaling, Windows native compilation, cross-platform bitwise reproducibility beyond the 40-tissue check, and convergence/identifiability of the revised model. No claim that the unspecified historical two amendments were located separately. The stopping rules are those of the supplied December 2 package and its primary launcher.
