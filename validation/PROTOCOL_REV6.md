# V32 Rev6 protocol

## Scope and design
The controlled experiments are engineered simulations. They are not
measurements of entanglement, biological systems or physical retrocausality.
Graphs and hyperedges must be generated from stated mechanisms before evaluating
targets. A relation is not automatically an entangled subsystem or a causal link.

## Controlled spatial case
Seven hard-core modes, two excitations, complete pairwise exchange J=0.15,
and eight enabled conditional three-mode hopping terms of strength K=0.45.
For each triple (i,j,k), W=n_i T_jk+n_j T_ik+n_k T_ij.
The pair and triple terms are Hermitian and conserve excitation number.
Units set hbar=1. The 2-complex contains all pair edges and exactly the
enabled triple faces. Its real first Betti number and harmonic projection
are derived from the oriented boundary matrices. The finite combinatorial
sampling uses 100,000 seeded proposals, retaining strata with equal vertex
and edge incidence histograms but ranks 7 and 8 for the triangle boundary.
Two structures per rank per stratum are sampled. Split by stratum 60/20/20
before computing targets, so no isomorphic structures cross splits.
Quantum targets are average basis-state return probability and average
single-mode entropy at times 0.5, 1.5, 3. Hodge targets are normalized
heat trace at s=0.25, 1, 4, 16. K=0 is an exact mechanism-off control:
the Hamiltonian is independent of the face support. The Hodge operator
is a separate mathematical dynamics, not a quantum Hamiltonian.

## Controlled temporal case
The vertices represent seven lag roles and oriented edges their channels.
Triple memory channels are enabled by an exogenous regime F_t.
L1(F)=B1^T B1+B2 B2^T, z_(t+1)=exp(-4 L1(F_t)) z_t+0.15 xi_t.
The regime is sampled before forecasting, noise is iid standard Gaussian,
and the target is ||z_(t+1)||^2/21. Each stratum is an independent
32-step episode. The time coordinate is discrete and causal. The relaxation
parameter s is a solver parameter, not physical time. Compare rank,
harmonic projection, equal-rank random projection and exact conditional
mean. The harmonic projection uses the full operator and an eigendecomposition.
No equal-compute advantage is claimed.

## Real data
Use UCI Beijing air quality and Zenodo PeMS04/08. PeMS regions share a
provider. Geographic 3-nearest-neighbor and supplied traffic distance
links define candidate neighborhoods only; edges are not causal findings.
Select up to eight cyclic 8-node patches by evenly spaced eligible center
indices, without target values. Use PM2.5 or traffic channel 0, target
three source steps ahead, lags 0,3,6,9,12. Origins are six hourly steps
or twelve five-minute traffic steps apart. No image data are used.

Use the first 40% of source time to fit scaling, predictive linear/quadratic
spatial models and a multilinear cubic temporal model. Gate their absolute
contribution scores at the 75th training percentile. Spatial candidate edges
are the geographic/road edges; candidate faces are connected triples of
the neighborhood. Temporal candidate pairs/triples are all lag subsets.
Include the path on lag vertices and the boundaries of active faces.
A 2-complex has only enabled faces, not all cliques. This is a learned
predictive construction, not observed physical entanglement. Predictor
training is on 40-70%, validation 70-80% (unused for tuning), test 80-100%.
Purge labels crossing boundaries. Missing windows are omitted for all methods.
Ridge and histogram boosting use fixed settings. Compare raw summaries,
spatial and temporal ablations, joint Betti features, random face
attachments preserving the same 1-skeleton and face count, and detailed raw
gate indicators with and without Betti features. Record unchanged controls.
No test-driven selection. Report paired 1/3/7-day origin-block bootstrap
intervals (2,000 draws), conditional on fitted models and unadjusted for
multiple comparisons. They do not establish a causal effect or universal gain.

## Protocol amendment after an exploratory past-only run
The initial real-data run omitted basic daily and weekly calendar harmonics.
The main comparison now includes both harmonics in every method, since a
forecasting baseline should account for periodicity. The initial exploratory
scores are retained under real_pastonly_rev6; the code can reproduce them
with --past-only. The model hyperparameters and graph gates are unchanged.
Main scores weight forecast origins equally, matching the paired bootstrap.
The original exploratory scores weight rows equally, so their displayed
scores need not exactly equal the origin-weighted paired contrasts.

## Stronger controlled comparators
A spectral summary adds normalized traces of powers 2, 3, 4 and 6 of both
the Hodge and quantum operators, as well as the tetrahedron-boundary count.
It is compared with and without the Betti number. Exact full-operator
evaluation is a reference with zero error against the numerical target,
not a matched-cost competitor. The harmonic projection also uses a full
eigendecomposition. The dimer check varies detuning and exchange,
compares with the exact transfer formula and includes zero coupling.
All seven-mode onsite levels are equal. The eight enabled triple terms
are external control settings conditioned on the stated structural
matching, not a claim that naturally occurring molecules have those terms.
Real test scores weight origins equally; complete-case filtering uses future
availability only to define the common evaluation sample, not predictors.

## State-conditioned and ordered-channel controls
The spatial negativity study uses two uniformly sampled product-state
preparations per controlled structure, observation times 0.5, 1.5 and 3,
and horizon 0.5. A target-site indicator and the initial-state indicator
are included in all predictors. Pair negativity is computed from the
partial transpose of the two-mode reduced state. Faces require three
active pair edges and an enabled triple term. Threshold 0.02 is primary,
with 0.005 and 0.05 as sensitivity checks. The earlier exploratory
implementation omitted the target-site and preparation indicators.
The final comparison includes them and preserves the same settings.

The ordered-channel test uses 500 exogenous schedules of six depolarizing
channels. It checks the Choi-negativity formula at thresholds 0, 0.02 and
0.10. A transmission edge summarizes the composite channel and does not
imply a direct skip. A flag complex is used only for the stated
topological summary. A proved interval-graph property supplies a null test.
