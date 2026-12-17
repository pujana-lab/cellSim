# Verification record

- Extracted the revised turnover engine source and original ABC-SMC code. Confirmed turnover.cpp is byte-identical to the wide Mac package. No biological code was edited.
- Compiled C++ on Linux (GCC, OpenMP); built-in checks passed including event ordering, viable cell capacity, physiological turnover, persistent Tumoral exemption, Poisson expansion and inheritance.
- Reproduced 40 historical tissues from setting 786, including lineage diagnostics, and one-vs-four-thread identical raw CSV.
- Checked 10,000 independent-prior draws, including both signs of muB-muT and feasible delta0.
- Compared the global Gaussian mixture density with SciPy on 10 test points and 200 weighted centers (relative tolerance 1e-12).
- Ran an actual miniature two-generation ABC-SMC with 8 particles and 4 tissues per evaluation, interrupted after 5 simulations, resumed to completion, and ran fresh predictive simulation and sensitivity. This is a software test only.
- Full final run, low-tolerance acceptance, final posterior properties, and direct macOS execution have not been tested. The Mac regression/smoke launcher is supplied for this reason.

- Repeated the miniature test after the final script changes: interrupted/resumed and uninterrupted outputs were byte-identical for both generation CSVs, both proposal logs and stability table. Fresh PPC and sensitivity completed.

## Symmetric-prior revision
- Changed only the genetic prior transforms (both iid log-uniform [.001,.009]), prior metadata, sensitivity density ratios/support masks, documentation and namespace IDs; C++ source unchanged.
- Re-ran historical 40-tissue replay and one/four-thread comparison; passed. Verified 10,000 draws, exact exchangeability under coordinate swap, and all 1024 corners: minimum delta0=0.006589317889704627. Simulated 20 tissues at each of the four genetic-rate corners, at minimum d and midpoint other coordinates, with finite wSSE, monotone penetrance, valid IDs and no capacity violation.
- Actual Linux smoke run (ID 265, N=8, M=4, two populations, 8 fresh predictive tissues per particle) and all nine sensitivity scenarios completed. These are software checks, not scientific posterior estimates. The revised 20-particle Mac test and full production have not been run here. The earlier interruption/density tests above refer to the unchanged algorithm in the predecessor package.
