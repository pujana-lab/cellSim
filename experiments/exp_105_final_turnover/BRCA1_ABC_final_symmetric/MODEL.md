# Model specification for Luis — revised BRCA1-ONSET

## State and event ordering

The model is the non-spatial stochastic CellSim architecture from the final turnover LHS. Each tissue begins with 1,000 viable BRCA1+/−;TP53+/+ cells; capacity of viable non-Tumoral cells is 1,000. Annual cycles t=1,...,80. Somatic loss is irreversible. Baseline, T1 (BRCA1+/−;TP53+/−), T2 (BRCA1+/−;TP53−/−) and T3 (BRCA1−/−;TP53−/−). BRCA1 biallelic loss with residual TP53 checkpoint activity is nonviable in the reference architecture. Both BRCA1 heterozygous and biallelic loss routes to Tumoral remain possible. D1 and D2 initialize at 1. Physiological loss precedes the ordinary cycle, independent of genotype among viable non-Tumoral cells; Tumoral cells are exempt. Eligible genetic transitions use min(1, mu_g D1) with pre-update D1. D1 accumulates TP53-dependent increments 0, delta_low or delta_high plus age-dependent drift (alpha=1e−5); D2 adds the BRCA1-dependent increment delta_low or kappa*delta_high. Primed is resolved within the cycle: TP53-null cells crossing thetaD1 become Tumoral if D2 exceeds the tissue threshold, otherwise are eliminated. Exact cycle ordering and threshold comparisons are defined in the bundled C++ source, not a new reimplementation. Nonviable cells are excluded from the viable denominator and physically removed according to the existing cycle. Non-Tumoral births are admitted up to capacity. Daughter cells inherit genotype, latent states and lineage; age resets.

## Neutrality and recambio

The ideal Baseline neutrality condition (D1=1, below capacity) is

    (1−delta0)(1−muB)(1−muT)(1+d)=1.
    delta0 = 1−1/[(1−muB)(1−muT)(1+d)].
    xi = muB/muT.

This is not exact neutrality of the entire tissue. Neither xi nor delta0 is independently inferred. All rates are effective per-cycle probabilities, not measured molecular mutation rates.

## Growth and tissue restraint

Tumoral expansion uses G=2^(1/tauT). After the annual cell cycle and before endpoint assessment, each Tumoral parent contributes a Poisson(G−1) number of daughters; the parent persists. First appearance is recorded before expansion. Tissue j receives one fixed Z_j ~ N(0,1) and threshold thetaD2_j = thetaD2*exp(sigma*Z_j−sigma²/2). thetaD2 is the mean in expectation, not the median. No truncation. No within-year repeated mutations. Endpoint is first year with >=5% viable cells Tumoral; absolute 50-cell criterion is tracked as a diagnostic. Lag=endpoint year−first Tumoral year. Stop after both endpoints or existing saturation condition, otherwise year 80. Record censoring, genotype counts and healthy population. No literal interpretation of virtual counts or clinical detection threshold. The added lineage columns count unique founder IDs and numbers of lineages comprising >=10% of Tumoral cells at endpoint, and largest lineage size. They do not consume random draws.

## Priors

Independent latent coordinates u_d,u_muB,u_muT,u_delta_low,u_delta_high,u_thetaD1,u_thetaD2,u_kappa,u_tauT,u_sigmaThetaD2 ~ U(0,1). Mapping (final expanded ranges; rates independently parameterized):

| Physical parameter | Prior |
|---|---|
| d | log-uniform [0.025,0.10] |
| muT | log-uniform [0.001,0.009] |
| muB | log-uniform [0.001,0.009] |
| delta_low | uniform [0.003,0.025] |
| delta_high | uniform [0.08,0.35] |
| thetaD1 | uniform [3.5,7] |
| thetaD2 | uniform [7,14] |
| kappa | uniform [1,8] |
| tauT (years) | uniform [0.25,0.70] |
| sigma | uniform [0.25,1.00] |

Log-uniform transform: x=L*(H/L)^u; linear transform: x=L+(H−L)*u. These bounds ensure delta0>=0, without ordering muB and muT; alpha fixed to 1e−5. No prior on epsilon, xi, G or delta0. No centering on setting 786. Priors informed by exploratory fit to the same clinical data; no claim of independent confirmation from those data. Ten parameters may not be individually identifiable from six correlated cumulative risks.

## Clinical discrepancy

Ages = 30,40,50,60,70,80; risk (%) = 4,26,46,58,65,70; lower 95% limits = 2,22,41,52,56,60; upper = 7,30,52,65,73,80. For each age a, F_a=100*number of simulated tissues detected by a / all T tissues. wSSE=sum_a[(F_a−observed_a)/((upper_a−lower_a)/3.92)]². This is an approximate discrepancy, not an independent Gaussian likelihood. ABC acceptance if wSSE <= epsilon_g; epsilon is adaptive as described in README. BRCA1 composition is recorded for the predictive analysis; it informed the structural exploration so it is not strictly independent validation.

## Reference

The original confirmed design and its setting 786 raw records are bundled for regression only. Exact inputs, not rounded values from discussion, are used. See reference/BRCA1_ONSET_CONTINUIDAD_2026-12-04.md for the history prior to the final LHS and confirmation.
