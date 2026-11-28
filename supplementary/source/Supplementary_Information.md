# Supplementary Information

Original text and figures: CC BY 4.0. Original data: CC0 1.0. Third-party content retains its source terms. See the data licensing manifest and third-party notices. The multisubstitution workbook omits three source-record datasets from S12–S14. The S16 provenance sheet omits source target sequence values. The data licensing manifest identifies the omitted content and source access.

Functional sparsity in protein sequence space across scales of molecular organisation

Haziq Moinudeen¹˒*, Alp Duygu², Abdurrahman Naeemi³

¹ UCL Elizabeth Garrett Anderson Institute for Women's Health, 84–86 Chenies Mews, London WC1E 6HU, United Kingdom.

² UCL Department of Chemistry, Christopher Ingold Building, 20 Gordon Street, London WC1H 0AJ, United Kingdom.

³ Independent researcher.

Correspondence: haziq.moinudeen.25@ucl.ac.uk

# Supplementary Methods

## Estimation of functional sequence rarity

### Deep mutational scanning data acquisition and assay selection

Deep mutational scanning (DMS) datasets were obtained from the ProteinGym substitution benchmark [1], together with the corresponding assay metadata and reference protein sequences. The processed substitution archive matched release v1.1, whereas the metadata matched release v1.3, as established by comparison of archived file hashes. The substitution inventory comprised 217 assays containing 2,465,767 variant records, representing 186 UniProt identifiers and 187 distinct reference sequences. Variant counts were calculated across raw assay records, including variants measured in multiple experimental datasets.

Each assay was evaluated for experimental coverage and the availability of functional substitution measurements. Reference sequence length ($L$) was obtained from the ProteinGym metadata, and the experimentally assayed region was defined using the supplied inclusive sequence coordinates. Missing or invalid coordinates defaulted to the full reference sequence, and region boundaries were extended where necessary to encompass positions in accepted mutation records. Position coverage was calculated as the proportion of residues within the resulting region represented by accepted single- or multiple-substitution records, while substitution coverage was defined as the number of unique observed single-amino-acid substitutions divided by the 19 possible nonreference substitutions per residue within the assayed region. Multiple-substitution measurements did not contribute to the single-substitution coverage denominator or tolerance estimates.

Assays were assigned to four eligibility tiers according to sequence coverage, substitution coverage, variant counts and representation of functional classes, using the first applicable tier. Tier A required at least 80% positional coverage, 70% substitution coverage, 100 accepted multiple-mutant records, three distinct mutation-token depths, 100 unique single substitutions and ten single substitutions in each functional class. Tier B required at least 70% positional coverage, 50% substitution coverage, 50 unique single substitutions and ten substitutions in each functional class. Tier C required at least 30% positional coverage, 100 raw variant records, 20 unique single substitutions and three distinct single-substitution positions. Assays not meeting these criteria were assigned to Tier D and excluded from the extrapolated atlas. The respective numbers of assays in Tiers A–D were 2, 176, 29 and 10.

The resulting eligible dataset comprised 207 assays containing 2,301,718 raw variant records, representing 179 distinct UniProt identifiers.

### Protein-level representation and phenotype classification

To prevent repeated measurements of the same protein from contributing multiple observations to atlas-level analyses, a single representative assay was selected for each UniProt identifier. Eligible assays were ranked sequentially by eligibility tier, descending regional positional coverage, descending regional substitution coverage, descending raw variant count and ascending assay identifier. The highest-ranked assay supplied the reference sequence, functional classification and rarity estimates for that protein. Assays sharing a UniProt identifier were grouped even when their reference sequences differed. Independent assays remained available for assay-level comparisons.

Proteins were assigned to five experimental phenotype categories using the ProteinGym coarse selection classifications: biochemical activity, binding, stability, expression and organismal fitness. These comprised 33, 10, 66, 11 and 59 proteins, respectively.

### Functional classification of amino-acid substitutions

For each assay, single-amino-acid substitutions were extracted from the processed ProteinGym data. Mutation annotations were validated against the reference sequence, and records with noncanonical mutation residue identities, inconsistent reference positions, repeated positions within an annotation, nonfinite functional scores or invalid binary classifications were excluded from the corresponding accepted measurements. Reference-state tokens did not contribute to unique single-substitution measurements; the original inventory counted mutation tokens when determining multiple-record depth. Where multiple observations represented the same nonreference substitution, the first valid record was retained. Retained single-substitution scores were stored at single-precision floating-point resolution.

Primary functional classifications were taken directly from the supplied binary `DMS_score_bin` annotations, with functional and nonfunctional variants represented by 1 and 0, respectively.

To examine the dependence of rarity estimates on the operational definition of function, four additional classifications were constructed using the 10th, 25th, 50th and 75th percentiles of the retained, deduplicated single-substitution score distribution within each assay. Quantiles were calculated using NumPy's linear interpolation convention. For a substitution with experimental score $S$, functionality under percentile threshold $q$ was defined as

$$Y_q(S)=\mathbf{1}\{S>Q_q\},$$

where $Q_q$ denotes the corresponding score quantile. Substitutions with scores equal to the threshold were classified as nonfunctional. These definitions were denoted q10, q25, q50 and q75, with increasing percentiles representing progressively more restrictive functional criteria. Assay eligibility and representative selection remained fixed according to the primary classification.

### Estimation of position-specific functional tolerance

For each observed residue position $i$, we determined the number of experimentally characterised nonreference amino acids, $n_i$, and the number classified as functional, $s_i$. Because the 20-letter amino-acid alphabet permits 19 nonreference substitutions at each position, $1\leq n_i\leq 19$.

At positions where all 19 substitutions had been measured, functional tolerance was estimated directly as the observed functional fraction. At incompletely characterised positions, an empirical-Bayes beta-binomial estimator was used:

$$q_i=\begin{cases}
 s_i/19, & n_i=19,\\[3pt]
 (s_i+\alpha)/(n_i+\alpha+\beta), & 1\leq n_i<19.
\end{cases}$$

Here, $\alpha$ and $\beta$ are the shape parameters of a beta prior fitted independently for each assay and functional definition. Where incomplete positions were present, the parameters were estimated across all measured positions, including completely characterised positions, by maximising the marginal beta-binomial log-likelihood

$$\ell(\alpha,\beta)=\sum_i\left[\log\binom{n_i}{s_i}+\log B(s_i+\alpha,n_i-s_i+\beta)-\log B(\alpha,\beta)\right],$$

where $B$ denotes the beta function. The binomial coefficient is independent of the fitted parameters and was omitted during optimisation. L-BFGS-B optimisation was performed in log-parameter space with bounds of $[-7,7]$ for both parameters, a maximum of 250 iterations and a function tolerance of $10^{-10}$. Eight starting parameter pairs were evaluated, including one derived from the pooled functional fraction and seven fixed pairs. Specifically, with the pooled fraction $p_0$ clipped to $[0.0001,0.9999]$, the first pair was $(\max(2p_0,0.05),\max(2(1-p_0),0.05))$; the others were $(1,1),(0.5,0.5),(2,2),(0.2,2),(2,0.2),(5,1)$ and $(1,5)$. The lowest finite objective among valid parameter estimates was retained, irrespective of the optimiser's success flag. A uniform beta prior was used when no valid optimum was recovered or all measured positions were complete.

The fitted distribution provided estimates of functional tolerance at positions with incomplete substitution coverage, while fully characterised positions retained their directly observed functional fractions.

### Calculation of functional sequence rarity

We estimated the fraction of amino-acid sequence space retaining a specified functional phenotype using a position-specific product model.

At each residue position, the reference amino acid was included as a functional state alongside the estimated fraction of functional nonreference amino acids. Assuming a uniform 20-letter amino-acid alphabet, the estimated probability that a randomly selected residue state is functional at position $i$ was

$$p_i=\frac{1+19q_i}{20}.$$

The corresponding positional rarity contribution was defined as

$$r_i=-\log_{10}(p_i).$$

Under the position-factorised model, the estimated functional sequence fraction for a protein of length $L$ is

$$\widehat P_{\mathrm{functional}}=\prod_{i=1}^{L}p_i.$$

We express functional rarity as the negative base-10 logarithm of this fraction:

$$R=-\log_{10}(\widehat P_{\mathrm{functional}})=\sum_{i=1}^{L}r_i.$$

Thus, $R=77$ corresponds to an estimated functional fraction of $10^{-77}$, or approximately one functional sequence among $10^{77}$ possible sequences under the model. This estimator represents the accumulation of measured positional constraints relative to a specified assay reference and phenotype; no additional interaction penalty was imposed.

For proteins with incomplete positional coverage, unmeasured positions were represented using the observed distribution of positional rarity contributions. The deterministic full-length extrapolation was calculated as

$$R_{\mathrm{plug\text{-}in}}=\sum_{i\in O}r_i+(L-|O|)\bar r_O,$$

where $O$ denotes the set of experimentally characterised single-substitution positions and $\bar r_O$ is their mean positional contribution. Regional rarity was calculated analogously using the length and measured positions of the experimentally assayed region. If no measured single-substitution position fell within that region, the measured positions of the full reference were used as the imputation pool.

The primary reported rarity estimate was obtained from the median of the stochastic replicate totals described below, rather than the deterministic plug-in estimate.

### Uncertainty estimation for individual assays

Uncertainty in assay-level rarity estimates was quantified using 200 stochastic replicates per assay and functional definition.

At completely characterised positions, replicate functional counts were sampled from a binomial distribution parameterised by the observed functional fraction:

$$s_i^*\sim\operatorname{Binomial}(19,s_i/19),\qquad q_i^*=s_i^*/19.$$

At incompletely characterised positions, functional tolerances were sampled from the fitted beta posterior:

$$q_i^*\sim\operatorname{Beta}(s_i+\alpha,n_i-s_i+\beta).$$

For each replicate, site tolerances were drawn independently conditional on the fixed fitted prior and transformed into positional rarity contributions. Unmeasured positions were assigned contributions by sampling measured positions with replacement from the relevant regional or full-reference pool, using their already sampled contributions within the same replicate. Regional and full-reference estimates therefore shared draws for measured positions.

The reported rarity estimate was defined as the median of the 200 replicate totals, with assay-level 95% uncertainty intervals obtained from their 2.5th and 97.5th percentiles. The NumPy random-number generator was reinitialised with seed 20261111 for each assay and functional definition. These intervals propagate the specified conditional sampling and positional imputation model, rather than uncertainty in the prior fit, functional definition, unmodelled interactions or systematic extrapolation error.

### Functional threshold sensitivity analysis

Rarity estimates were calculated independently under the primary classification and four percentile-based functional definitions. Comparisons between definitions were performed within proteins, retaining matched observations.

For each protein, the change in rarity between the most restrictive and least restrictive percentile definitions was calculated as

$$\Delta R=R_{\mathrm{q75}}-R_{\mathrm{q10}}.$$

Median changes and bootstrap confidence intervals were calculated across the atlas and within phenotype categories. Paired differences were evaluated using two-sided Wilcoxon signed-rank tests, with Holm correction applied to families of pairwise comparisons. Threshold sensitivity was additionally expressed per residue by dividing the paired rarity difference by the reference length.

### β-lactamase comparison and sequence-length normalisation

Five eligible β-lactamase datasets were identified from the ProteinGym assay metadata by screening molecule names for lactamase, comprising four TEM-1 assays and one VIM-2 assay. The four TEM-1 datasets represented the same UniProt identifier and were analysed individually for the independent-assay comparison.

To compare full-length rarity estimates with the historical β-lactamase reference [2], rarity was additionally projected to a common sequence length of 150 residues:

$$R_{150}=\frac{150R}{L}.$$

Assay-level uncertainty interval endpoints were transformed using the same scaling factor.

The empirical percentile rank of each β-lactamase estimate within the atlas was calculated as

$$\operatorname{Percentile}(R)=\frac{100}{N}\sum_{j=1}^{N}\mathbf{1}\{R_j\leq R\},$$

where $N=179$. Length-normalised percentiles were calculated after projecting both the β-lactamase estimates and the complete atlas to 150 residues.

### Protein length and positional constraint analysis

Associations between reference protein length and full-length rarity were assessed using Spearman's rank correlation. To quantify average rarity per residue, full-length rarity was normalised by reference sequence length:

$$R_{\mathrm{residue}}=\frac{R}{L}.$$

The distribution of positional rarity contributions was further examined in TEM-1 β-lactamase, green fluorescent protein and ubiquitin using the experimentally observed single-substitution positions within the assayed regions of their representative assays.

For each protein, positional contributions were ranked in descending order, and the cumulative fraction of observed rarity attributable to the highest-contributing positions was calculated. Contribution shares were evaluated at 10%, 20% and 50% of observed positions using linear interpolation of the cumulative contribution curve, beginning at zero. Unmeasured positions were not imputed for these analyses.

Inequality in positional contributions was quantified using the Gini coefficient:

$$G=\frac{2\sum_{i=1}^{n}i r_{(i)}}{n\sum_{i=1}^{n}r_{(i)}}-\frac{n+1}{n},$$

where $r_{(i)}$ denotes positional contributions sorted in ascending order and $n$ is the number of measured positions.

## Multisubstitution functional retention and length scaling

### Multisubstitution dataset and position-factorised predictions

To assess departures from the position-factorised model, eligible ProteinGym assays containing at least 100 accepted multiple-mutant records in the original inventory were reprocessed. Multiple-substitution annotations were parsed into ordered tuples of position and alternative amino acid, rejecting repeated positions, reference-state substitutions and invalid annotations. The resulting dataset comprised 1,612,330 scored multiple-substitution records across 67 assays representing 66 UniProt identifiers. The analysis retained assay records independently; distinct mutation tuples were counted within each assay and depth rather than deduplicated across assays. Primary functional outcomes were taken from the supplied binary annotations. Finite continuous scores were required for continuous-score diagnostics, not for the binary re-scan.

For a record carrying $k$ substitutions at positions $M_v$, the position-factorised prediction was calculated from the primary single-substitution tolerance estimates as

$$\widehat P_v=\prod_{i\in M_v}\frac{1+19q_i}{20}.$$

At unmeasured positions, $q_i$ was replaced by the mean measured tolerance within the corresponding assay, or 0.5 where no such estimate was available. Products were computed in log space with numerical guards against underflow and boundary probabilities. Because this predictor uses position-specific residue tolerance rather than the measured effect of the exact alternative amino acid, predictions and their departures are not equivalent to substitution-specific additive epistasis estimates.

Observed and predicted functional retention within assay $a$ and mutational depth $k$ were calculated as

$$P_{\mathrm{obs},a}(k)=\frac{1}{n_{ak}}\sum_{v\in V_{ak}}Y_v,\qquad
P_{\mathrm{pred},a}(k)=\frac{1}{n_{ak}}\sum_{v\in V_{ak}}\widehat P_v,$$

where $V_{ak}$ is the set of sampled variant records in that cell, $n_{ak}=|V_{ak}|$, and $Y_v$ is the observed binary outcome. Predictions and observations were compared using three aggregation schemes: equal weighting of records, equal weighting of assays and equal weighting of protein identifiers after first averaging assays belonging to the same identifier. The signed retention gap was defined as $100(P_{\mathrm{pred}}-P_{\mathrm{obs}})$ in percentage points. Matched adjacent-depth comparisons calculated the later-minus-earlier gap for assays with at least 100 records at both depths. Uncertainty in equal-protein means was estimated by 5,000 protein-level bootstrap resamples (seed 6913). For the avGFP depth profile [3], depths containing at least 25 records were displayed; site-deletion envelopes removed records containing each individual site in turn, retaining perturbations with at least half the original cell size. These envelopes describe sensitivity to site composition, not independent replicate confidence intervals.

### Depth-dependent restrictive and compensatory departures

To express departures from the factorised prediction on the rarity scale, we defined the additional estimated rarity at depth $k$ as

$$g_a(k)=\log_{10}\frac{P_{\mathrm{pred},a}(k)}{P_{\mathrm{obs},a}(k)}.$$

Positive values indicate that observed retention is lower than predicted (restrictive departures), whereas negative values indicate that observed retention exceeds the prediction (compensatory departures). The cumulative departure at depth $k$ was defined by $g_a(k)$ itself. The marginal departure between consecutive depths was defined as

$$m_a(k)=g_a(k)-g_a(k-1).$$

Thus, marginal departures quantify the change in the prediction-to-observation ratio as substitution depth increases, rather than the change in the absolute retention gap. Different depths represent different sampled variant populations within an assay, not repeated observations of a single mutational trajectory.

Cumulative and marginal departures were classified using the same neutral band of $\pm0.01$ log$_{10}$ units (approximately a 2.3% multiplicative difference):

$$d(x)=\begin{cases}+1,&x>0.01,\\0,&-0.01\leq x\leq0.01,\\-1,&x<-0.01.\end{cases}$$

At each depth the signed directional bias was calculated as

$$B(k)=\frac{N_+(k)-N_-(k)}{N_{\mathrm{eligible}}(k)},$$

where $N_+$ and $N_-$ are the numbers of restrictive and compensatory classifications, respectively. Ties remained in the denominator. The bias ranges from −1 (entirely compensatory) to +1 (entirely restrictive) and measures directional predominance rather than the magnitude of the underlying departures.

A depth cell was eligible when it contained at least 100 variant records. A marginal comparison required both adjacent integer depths to satisfy this condition in the same assay, without bridging unsupported depths. A fixed nine-landscape candidate universe comprised AAV2 capsid, avGFP, cgreGFP, ppluGFP2, amacGFP, ParD3 antitoxin, yeast Gcn4, yeast His3 and CreiLOV. Gcn4 was restricted to its comparable low-depth series (depths 2–6), excluding the later libraries containing motif relocations, composition-preserving shuffles and orthologue-derived records. The unfiltered series was retained as a sensitivity analysis.

To distinguish changes in directional bias from changes in assay composition, analyses were repeated in fixed cohorts satisfying the coverage criterion at every integer depth in windows of 3–4, 3–6, 3–8 and 3–10. The principal figure displays the eight-assay 3–6 cohort (all nine landscapes except ParD3) and four-assay 3–10 cohort (AAV2 capsid, avGFP, His3 and CreiLOV), together with the varying-membership cohort. The five-assay 3–8 cohort additionally includes cgreGFP. For the varying cohort cumulative estimates begin at depth two and marginal estimates at depth three; for fixed windows starting at depth three, marginal comparisons begin at depth four so that both endpoints belong to the same fixed window. Coverage thresholds of 25 and 250 records and neutral bands of zero and ±0.025 log units were evaluated as sensitivities.

When no functional variants were observed in a depth cell, observed rarity was unbounded. Rather than introducing pseudocounts, a one-sided 95% binomial working upper bound on retention, $1-0.05^{1/n}$, was used to derive a lower bound on $g_a(k)$. Marginal bounds were calculated by interval subtraction. A direction was assigned only when the entire interval lay within one classification category; unresolved observations were retained in the eligible denominator and the corresponding range of possible bias values was reported. No zero-pass cells contributed to the displayed depth 2–10 trajectories.

Within fixed windows, endpoint changes and equal-depth linear trend coefficients were calculated separately for each protein using both direction codes and restrictive indicators. Adjacent-depth changes were compared using proteins observed at both relevant depths. Uncertainty was assessed with 10,000 bootstrap resamples of complete protein trajectories (seed 7216); exact two-sided tests enumerated all sign flips of resolved paired protein contrasts under a symmetric null. Leave-one-protein-out analyses retained the original fixed-window membership apart from the omitted protein. These analyses assess directional predominance and changes in bias separately from the magnitude of additional rarity.

### Supplementary multisubstitution and interaction analyses

Additional analyses assessed finite $g_a(k)$ trajectories by equal-depth ordinary least squares with a fitted intercept, requiring at least three depths with the specified minimum coverage. Alternative fits used a working binomial likelihood with a linear offset in log predicted retention, retaining zero-pass cells and constraining fitted probabilities to their valid range. Theil–Sen slopes, rank correlations, record weighting, common-depth comparisons, exact-single coverage, site/depth deletion and study-level clustering were evaluated as sensitivity analyses. Aggregate slope uncertainty used 20,000 protein-level bootstrap draws (seed 6913), with exact two-sided sign tests and a numerical zero tolerance of $10^{-10}$.

For double mutants with measurements of both exact constituent single substitutions, observed binary outcomes were cross-classified by the number of constituent singles retaining function (zero, one or two). Conditional loss and retention fractions were computed using their respective constituent-class denominators. To distinguish functional threshold crossing from departures against quantitative null models, continuous-score analyses were restricted to assays with defined score scales and reference anchors. Expected double-mutant scores were computed as $S_A+S_B-S_{\mathrm{WT}}$ for log fluorescence, log enrichment and appropriate stability-change scales. For GFP, a background-adjusted multiplicative fluorescence model used the 2.5th percentile of single-mutant scores as the log background floor. Censoring, score margins and threshold proximity were evaluated using assay-specific definitions. Quantitative residuals and binary discordance were kept distinct.

Complementary depth-scaling analyses fitted exponential and stretched-exponential retention trajectories and offset models of the form $P_{\mathrm{pred}}(k)10^{-\delta(k)}$, where $\delta(k)$ included linear, pairwise, combined and power-law terms. Generalised trajectory comparisons required six or more depths with at least 100 records each; simpler fits were retained for shorter series. To reduce the dominance of large cells, working binomial counts were $n/[1+(n-1)\rho]$, with $\rho=0.01$ and sensitivity values of 0 and 0.05. Predictive comparisons used leave-one-depth-out log loss relative to saturated held-out estimates, weighting held-out depths equally. Shape exponents were bounded to 0.15–4. These supplementary models did not modify the primary rarity estimator.

### Scaling of estimated functional rarity with experimentally assayed length

To investigate the dependence of rarity on length without extrapolating from an assayed region to unassayed portions of a canonical reference, a natural-reference subset was selected from the existing protein representatives. Reference sequences were classified using frozen sequence records and documentary evidence as canonical natural references, natural regions or isolated constructs, engineered references, designed sequences or unresolved references. Only the first two categories were retained; excluded representatives were not replaced by lower-ranked assays. The resulting cohort comprised 125 observations, including 54 canonical references and 71 regional or isolated natural references. The unit of observation remained the representative UniProt identifier.

For this analysis, $L$ denotes experimentally assayed region length and $R$ denotes the corresponding estimated regional rarity. The regional estimator retains the position-specific incomplete-substitution estimator and within-region positional imputation described above. One zero-rarity observation was retained descriptively and in zero-inclusive sensitivity analyses; 124 positive-rarity observations were used for the primary log-scale fit.

We modelled the dependence of estimated rarity on sequence length as

$$R(L)=aL^\beta,\qquad \ln R=\ln a+\beta\ln L.$$

The model was fitted by weighted least squares in natural-log space, with weights equal to the inverse number of observations per protein identifier. Fits required at least five positive observations, three distinct lengths and four protein clusters. Models were fitted to the pooled dataset and independently within each of the five phenotype categories. Confidence intervals for the exponent and pointwise fitted curves were obtained from 2,500 protein-cluster bootstrap resamples using multinomial cluster counts (seed 261125). Each curve was evaluated using paired intercept and slope estimates across the empirical length range. Undefined bootstrap fits were omitted from quantile calculations. Departure from proportional accumulation ($\beta=1$) was evaluated using a two-sided t test with protein-cluster-robust standard errors and degrees of freedom equal to the number of clusters minus one.

Under this model the estimated functional sequence density is

$$D(L)=10^{-aL^\beta},$$

and the mean rarity contribution per residue is $R(L)/L=aL^{\beta-1}$. Constant estimated density corresponds to $\beta=0$, whereas $\beta=1$ implies proportional accumulation of log rarity and exponential decline in estimated density with sequence length. Values between zero and one indicate subproportional accumulation, and values above one indicate superproportional accumulation. The geometric effective alphabet size is $20\times10^{-R(L)/L}$.

To quantify the magnitude of density changes within each phenotype, fitted rarity was evaluated at the first and third quartiles of its observed length distribution. For lengths $L_0$ and $L_1$, the change in estimated log density was $-[R(L_1)-R(L_0)]$. Paired bootstrap parameter draws were used for both lengths, retaining the covariance between predictions. Complementary analyses compared constant, proportional, affine, power-law, logarithmic and saturating models using log-scale prediction errors, corrected Akaike information criteria and leave-one-study-group-out validation. Sensitivity analyses included zero-inclusive fitting, alternative thresholds, high-coverage observations, fully scanned positions, sequence-relatedness clustering and protein/study deletion.

## Molecular reuse and giant protein sequence complexity

### Comparative acquisition and selection of giant proteins

Giant protein sequences were obtained from assembly-specific RefSeq protein FASTA files (release 238) [4]. Eight operational sampling strata were defined from the RefSeq assembly distributions: bacteria, archaea, plants, fungi, protozoa, mammalian vertebrates, other vertebrates and invertebrates. Sampling caps were 565, 155, 45, 65, 35, 30, 55 and 50 assemblies, respectively. Eligible assemblies were designated latest and full, had a valid species identifier and genus token, lacked a RefSeq exclusion designation and had an accessible assembly path. Reference and representative assemblies were prioritised, followed by assembly completeness and a deterministic hash of the assembly accession. One assembly per species and genus was selected within each stratum. Versioned accessions, retrieval records and sequence file hashes were retained.

All FASTA records from successfully screened assemblies contributed to the record denominator. Giant proteins were defined as sequences of at least 2,000 amino acids containing only the canonical 20 amino acids, with headers not designating them as partial or fragmentary records. Predicted and isoform records remained eligible. Exact sequence duplicates were collapsed by SHA-256 sequence hash after screening. Giant-record prevalence was calculated as the number of eligible giant records divided by all screened records; species prevalence was calculated as the fraction of successfully screened species yielding at least one eligible giant record. The final screen included 1,000 species. These operational strata and prevalence measures describe the sampled catalogue rather than a phylogenetically representative census.

The detailed cohort of 115 proteins was selected purposively from the human benchmark, prespecified comparative anchors and diverse ranked pools within each stratum. Focused annotation-based exclusions and isoform-series consolidation preceded ranking. The ranking criteria included canonical length, constructive operation count, length-adjusted constructive cost, reduction relative to composition-matched controls and constructive cost relative to sequence length. Three distinct species were selected per criterion and stratum where available, and selections were combined. Ten versioned proteins were retained as representative synthesis examples, including human Titin, Nebulin and AHNAK and seven comparative anchors. These examples were not treated as a random sample for population inference.

### Lossless sequence assembly and constructive complexity

To quantify exact sequence reuse independently of annotated domain architecture, each protein sequence was represented by a binary straight-line grammar constructed using a Re-Pair procedure [5]. Individual amino acids were treated as available terminal symbols. At each step, adjacent ordered symbol pairs were counted in the current sequence of symbols. The most frequent pair was prioritised, with ties resolved by lexicographic ordering of its child identifiers. Occurrences were processed from left to right, and a pair was replaced only when at least two nonoverlapping occurrences were available. Each distinct ordered pair was assigned a single reusable grammar symbol. Pair counts were updated after replacement and the process continued until no further eligible pair remained.

The residual symbol sequence was joined by successive balanced binary concatenations. Constructive cost was defined as the number of distinct binary rules reachable from the final root, including the final concatenation rules. Exact recursive reconstruction of the input sequence was verified. Because this grammar constitutes one feasible construction, its operation count is an upper bound on the minimum number of binary concatenations under the specified model [6]. The sequential literal construction of a protein of length $L$ requires $L-1$ joins and was used as a reference.

An independent lower bound was calculated using distinct contiguous subsequences. Let $D_k$ be the number of distinct length-$k$ substrings of the protein. Any newly created length-$k$ substring in a binary concatenation must cross the boundary between its two child sequences, and at most $k-1$ such substrings can be introduced per operation. Since single-residue terminals contain no substrings of length $k\geq2$, a construction with $m$ rules satisfies $D_k\leq m(k-1)$. The lower bound was therefore

$$m_{\mathrm{min}}\geq \max_{k\in\{2,3,4,5,8,16\}}\left\lceil\frac{D_k}{k-1}\right\rceil.$$

Constructive cost quantifies sequence assembly under this formal representation; it is not a count of evolutionary events, mutations or elapsed evolutionary time.

### Composition-preserving randomisation of constructive complexity

To account for compression arising from amino-acid composition rather than sequence organisation, the same grammar algorithm was applied to natural sequences and randomised controls. For the broad screen, three global composition-preserving permutations and one uniform 20-letter random sequence were generated at the original protein length. Global permutations retained the exact amino-acid counts while randomising residue order. For principal cases, 50 global permutations and ten controls of each additional type were generated: local 128-residue block permutations, uniform sequences and directed-dipeptide-preserving sequences. The latter were generated by shuffling outgoing edges of the sequence-derived directed graph and traversing an Eulerian walk from the original first residue. Random seeds were derived deterministically from sequence hashes and the control series identifier.

The relative reduction in constructive cost was defined as $1-C_{\mathrm{nat}}/\widetilde C_{\mathrm{null}}$, where $C_{\mathrm{nat}}$ is the natural sequence cost and $\widetilde C_{\mathrm{null}}$ is the median cost across composition-matched shuffles. Empirical tail probabilities used the plus-one correction. Length-dependent constructive cost was modelled by log-linear power-law fits, fixed unit-slope fits and smoothing splines fitted to binned log-scale means. Models were compared using held-out log root mean squared error on a common approximately 80:20 training/test split (seed 27023).

These whole-protein assembly controls were separate from the sequence-similarity null models used to identify approximate molecular reuse below.

### Detection of exact and approximate sequence reuse

To estimate the sequence length remaining after detectable molecular reuse, a separate nonoverlapping residue catalogue was constructed for each protein. Reuse credits in the principal analysis were determined from sequence evidence alone, without requiring common domain-family annotations or structural classifications. The original Re-Pair-node and fixed-window search was retained as a benchmark; the final analysis used expanded discovery and nonoverlapping assignment described below.

Exact repeats were identified independently of the Re-Pair grammar using a suffix array [7] and adjacent longest-common-prefix array [8]. For each suffix pair, the minimum intervening longest-common-prefix value determines its maximal rightward match. Matches with an identical preceding residue were suppressed because their maximal extension begins at an earlier coordinate. All pairwise maximal matches of at least six residues were enumerated, including overlapping matches. The search was validated against brute-force enumeration of binary strings through length eight. Minimum exact lengths of 6, 8, 10, 12, 16 and 20 residues were evaluated; the combined principal policies used a ten-residue minimum. For overlapping matches the two candidate spans were clipped to their start separation to produce a disjoint prefix pair. This does not enumerate every possible nonoverlapping subinterval or periodic decomposition.

Approximate reuse was investigated by multiscale local alignment. Amino acids were reduced to eight groups (AG, C, DENQ, FWY, HKR, ILMV, P and ST). Contiguous five-residue seeds and spaced five-residue seeds with offsets 0, 1, 3, 5 and 7 were used; monomorphic reduced words and words occurring more than 48 times were excluded. Ordered seed occurrences separated by at least nine residues voted in joint coordinate tiles and a five-bin diagonal-offset neighbourhood. Anchor starts were estimated from vote-weighted coordinate means. Anchors with at least three seed-pair votes were ranked by descending vote count and coordinate index, retaining at most 240 per scale. Local alignment regions of 48, 128, 320 and 768 residues were centred on the anchors. Regions intersecting the diagonal were restricted to opposite sides of their mean boundary. No entropy mask was applied in the principal search.

Candidate regions were aligned using SIMD-accelerated affine Smith–Waterman alignment [9, 10], with BLOSUM62 [11], gap-opening penalty 11 and gap-extension penalty 1 in Parasail. Saturated calculations were repeated at 32-bit precision. The traced spans had to be disjoint and contain at least ten paired residue columns. If $n$ is the number of residue–residue columns, $I$ the number of identities and $L_A,L_B$ the traced span lengths, identity was $I/n$ and bilateral coverage was $\min(n/L_A,n/L_B)$; minimum coverage was 0.65. No explicit minimum identity was imposed. Exact coordinate duplicates were collapsed to the higher composition-standardised score, whereas near-duplicate endpoints remained available for assignment. This bounded search permits variable alignment lengths and indels but does not guarantee recovery of all internal homologues.

### Composition-aware null model for approximate reuse

To recognise statistically unusual sequence similarity without imposing a fixed absolute identity threshold, alignment identity was evaluated relative to amino-acid composition and to the strongest similarities recovered by the same bounded search on randomised proteins. For amino-acid frequencies $f_j$ and $g_j$ over the two complete traced spans, the expected identity probability under independent residue sampling from their respective compositions was

$$p_0=\sum_{j=1}^{20} f_jg_j.$$

The alignment was assigned the composition-standardised identity score

$$Z=\frac{I-np_0}{\sqrt{\max\{0.25,np_0(1-p_0)\}}}.$$

This quantity was used as a ranking statistic; significance was determined empirically rather than from a normal approximation.

Four whole-protein randomisation procedures were initially evaluated: global permutation preserving exact amino-acid composition, independent permutations in nonoverlapping 64- and 256-residue blocks (including terminal remainders), and directed-dipeptide-preserving randomisation using an Eulerian walk from the original first residue after shuffling outgoing edges. A fifth, motif-preserving procedure retained every coordinate touched by an exact six-residue word occurring at least four times in the parent sequence, permuting remaining residues independently within nonoverlapping 128-residue blocks. This additional control preserves the locations of recurring short motifs, against which extended candidate similarity is evaluated. It may also preserve genuine homology and is not a universal evolutionary null.

For every null replicate the full contiguous/spaced-seed, four-scale discovery and alignment search was repeated at identical settings. The maximum score over all admissible approximate alignments was retained (zero if none). The ten representative proteins used 99 replicates per null; the remaining 105 detailed cases and synthetic calibration comparisons used 19 per null. The first four nulls were seeded from the first 16 hexadecimal digits of SHA-256 of the string `expanded-shuffle-v1` followed by the sequence hash; the fifth used the sequence-derived stream identified by `comprehensive-independent-motif-null`. For candidate score $Z$, null $j$ and $B$ replicates, the empirical tail probability was

$$p_j=\frac{1+\sum_{b=1}^{B}\mathbf{1}\{Z^{\max}_{jb}\geq Z-10^{-12}\}}{B+1},\qquad p=\max_{j=1,\ldots,5}p_j.$$

The maximum across nulls requires support against all specified randomisation schemes and incorporates the candidate search under each scheme rather than assessing selected alignments in isolation. Empirical resolution was 0.01 for the ten representatives and 0.05 for the other detailed cases. The five reuse policies were canonical length, exact reuse only, and strong ($p\leq0.05$), permissive ($p\leq0.10$) and composition-aware or near-null ($p\leq0.20$) approximate reuse on the same exact backbone. Exact matches of at least ten residues were admitted deterministically; chance exact matching was evaluated separately using maximum disjoint exact widths. The near-null policy is exploratory, not a conventional declaration of homology; the empirical tails do not estimate evolutionary homology probabilities, and no catalogue-wide multiplicity correction was applied.

The fifth null was selected using an independent paired benchmark of 220 synthetic sequences (20 per condition across six negative and five positive conditions), with 19 draws per null. The decision rule, specified before completion of this benchmark, required at least 50% reduction in mean credit in motif-negative controls, no overall decrease in positive assigned-pair success greater than five percentage points and no individual positive condition decrease greater than 15 points. The other negative backgrounds were evaluated separately. A further comparison added an unmasked block-128 null instead, isolating the effect of preserving motif locations. Paired differences were summarised using 10,000 sequence bootstrap resamples (seed 202611280). The selected five-null procedure was applied to all 115 detailed proteins and all principal policy trajectories without reference to the resulting Titin length.

### Construction of the effective sequence catalogue

Candidate intervals were assembled into nonoverlapping groups using a direct representative-to-copy rule. Each credited interval had to have a directly supported edge to a retained representative; copies did not have to possess qualifying edges to each other. For interval $i$, let $r_i\in\{0,1\}$ indicate a retained representative and $x_{ij}\in\{0,1\}$ indicate that an accepted directed edge from $i$ credits interval $j$. With interval width $w_j$, the optimisation objective was

$$\max\sum_{(i,j)} w_j x_{ij},\qquad x_{ij}\leq r_i.$$

At every interval-overlap clique point, the sum of representative indicators and incoming credit indicators for intervals covering that point was constrained to at most one. This prevents overlapping credits, circular dependencies and crediting a representative. Exact and approximate edges could compete for coordinates. The ten representative proteins used SciPy/HiGHS mixed-integer linear programming on graphs of at most 1,800 undirected candidate edges with a two-second solver limit, where feasible. The best feasible solution was retained among solver incumbents, deterministic score-first and length/adjacency star heuristics, and the original-compatible complete-link solution; the latter groups only mutually supported or identical members and retains an identity-sum medoid. For the remaining cohort, the heuristic and complete-link solutions were compared. Only a certified solver optimum establishes optimality within the supplied graph and representation. Independent assignments under each policy can be nonmonotonic because of bounded search and heuristic selection.

Entire credited intervals were discounted, including mismatches and unpaired residues. Representatives and unassigned literal segments were retained; ordered references and edit instructions preserved substitutions, insertions and deletions, and exact reconstruction was verified. For a canonical length $L_{\mathrm{can}}$, let $U$ denote representative residues, $T$ retained literal residues and $C$ credited copy residues. Then

$$L_{\mathrm{can}}=U+T+C,\qquad L_{\mathrm{eff}}=U+T=L_{\mathrm{can}}-C,$$

$$F_{\mathrm{retained}}=\frac{L_{\mathrm{eff}}}{L_{\mathrm{can}}}.$$

The catalogue discounts detected sequence reuse under a deliberately generous full-interval representation; it excludes the additional instructions needed for exact reconstruction. Effective length is distinct from lossless grammar cost, structural domain number and independent evolutionary origins. Original versus expanded discovery and original versus optimised assignment were compared separately. An additional large-graph sensitivity compared deterministic stratified forced-edge refill (without planted truth) and full-graph HiGHS with a 12-second limit and 6,000-edge ceiling. The best refill incumbent was retained when no better feasible solution was returned. The alternative was not adopted in the principal analysis because increased total credit did not improve planted-pair recovery in the repeat-rich natural backgrounds.

### Synthetic and biological validation of the sequence-reuse procedure

The original benchmark was reproduced to identify losses at discovery, acceptance and coordinate assignment. The expanded evaluation used independent development and held-out seed namespaces, with 35 conditions and 30 held-out sequences per condition (1,050 in total). Repeat lengths ranged from 10 to 640 residues, nominal identities from 20% to 100%, indel burdens from zero to 20% and parent lengths from 400 to 40,000 residues. The fractional design varied length, divergence and indels in separate sweeps, and included tandem, dispersed, nested, multicopy, multidomain-like, partial-sharing and compositionally biased repeat configurations. Alternative residues were sampled either uniformly from the other 19 amino acids or with probabilities proportional to $2^{\mathrm{BLOSUM62}/2}$ excluding the reference. Insertions and deletions were recorded with explicit homologous origin coordinates. Negative controls comprised uniform, protein-like, locally heterogeneous, locally correlated, short-motif and compositionally biased sequences; natural Titin backgrounds were also used to assess competing recurrence.

A recovered candidate was required to overlap at least half of each planted span; successful assignment additionally required a direct representative-to-copy link. Discovery, acceptance and assignment were scored separately. Residue-level credit precision and recall were measured against planted coordinates, permitting equivalent representative choices; inserted and unshared positions did not count as true credits. Sequence-level event probabilities used Wilson 95% intervals and residue metrics used 2,000 independent-sequence bootstrap draws within condition (seed 195184). The original and expanded four-null methods were compared on the shared sequence-size subset, using 19 draws per null; the 40,000-residue arm was evaluated separately because the archived full comparison was not rerun at that length. Periodic overlap, clustered indels, higher anchor caps and fresh null calibration were examined as separate sensitivities. A further independent ten-sequence giant stress test (five natural and five heterogeneous backgrounds) used cap 1,920 and compared the frozen and alternative assignment procedures. Natural-background non-target credits may include genuine pre-existing reuse and are not necessarily false homology calls. The independent fifth-null calibration study described above was separate from the initial held-out comparison.

Orthogonal biological checks used frozen reviewed Titin, Nebulin and AHNAK annotations. Local candidate overlap with known same-family modules and phase positions, tiled BLASTP [12] and profile searches were analysed separately from the principal sequence-only union. Annotation-guided profiles were constructed after holding out every third distinct module in coordinate order, aligning up to 36 other unique sequences with MAFFT [13] and fitting HMMER profiles [14]. Profile searches used coverage of at least 0.65, independent E-values at most 0.01 and maximum empirical tail probability at most 0.10 against 19 each of global, block-64 and dipeptide controls with fixed profiles. Parent-only iteratively fitted profiles were also assessed separately. These profile nulls are conditional on the training sets rather than replaying profile selection.

An explicitly architecture-aware sensitivity used full reviewed domain spans and all within-family global BLOSUM62 comparisons (gap open −10, extension −0.5). Links required either shared CATH topology with identity at least 0.18 and bilateral coverage at least 0.65, or identity at least 0.30 and coverage at least 0.70. Full intervals were credited to the largest directly supported family star, with ties resolved by module identifier, iterating until no edges remained. This scenario grants reuse to divergent, independently supported homologous domains, separately from the annotation-independent search. The retained catalogue still requires edits and ordering for exact reconstruction; it is not a direct measure of independent evolutionary origin.

### Titin domain architecture and super-repeat comparisons

To distinguish recurrent domain architecture from recurrent amino-acid sequence, annotated modules were mapped independently of the sequence-only reuse procedure. Human protein annotations were obtained from frozen reviewed UniProt records, and comparative annotations were taken from version-specific RefSeq GenPept records matched to the analysed protein by accession, length and complete sequence hash. The human Titin reference was UniProt Q8WZ42-1 (sequence version 4, entry version 223). Domain, repeat and zinc-finger features were sorted by feature type and coordinates, with overlapping candidates rejected from the nonoverlapping human module partition. Domain-family labels were standardised from the feature descriptions. Unannotated spans were retained separately. The comparative annotation tracks retained source Region and Repeat intervals without imposing a mutually exclusive partition.

The ordered human Titin domain-family sequence was screened for repeated contiguous family patterns with widths of 2–35 modules. Candidate motifs required at least two different domain families and two successive exact copies of the family pattern; motifs consisting of repeated shorter divisor-width patterns and left-shiftable duplicate starts were excluded. Runs were extended across successive matching blocks and ranked by the number of covered modules and starting coordinate. The seven- and eleven-domain motifs were analysed as recurring family patterns, allowing intervening protein linkers but no deviations from the corresponding family order.

For the eleven-domain run, modules were assigned copy and phase identifiers. All unordered same-family domain pairs belonging to different copies were globally aligned using Biopython with BLOSUM62, gap-opening penalty −10 and gap-extension penalty −0.5; the first optimal alignment was retained. Coverage-weighted identity was defined as

$$W_{AB}=\frac{I}{n}\min\left(\frac{n}{L_A},\frac{n}{L_B}\right).$$

The mean coverage-weighted identity of phase-matched domain pairs was compared with that of alternative same-family phase positions. The test statistic was the difference in group means. To account for the reuse of individual domains across pairwise comparisons, module identities were permuted within family, jointly permuting both axes of the alignment matrices while retaining the copy and phase structure of the comparison. A sensitivity analysis restricted permutations to copy-by-family blocks. For each scheme, 2,000 random permutations were generated (Titin seed 190028), and the one-sided probability was calculated as $(1+N_{\mathrm{perm}\geq\mathrm{obs}})/2001$, using a numerical tolerance of $10^{-12}$. Robustness was additionally evaluated by excluding one complete super-repeat copy at a time. Domain-family identity and super-repeat phase were not used to assign sequence-only reuse credits.

### Modelled residual structural rarity after detectable sequence reuse

To investigate how the accumulation of structural stability constraints depends on effective sequence length, the structural-stability subset of the regional rarity analysis was used as the calibration dataset. This comprised 66 natural references or regions with experimentally assayed lengths of 37–174 residues, evaluated using the primary ProteinGym classifications and regional rarity estimator. Most were drawn from the large-scale folding-stability study of [15].

Two models were considered: the fitted power-law relationship $f(L)=aL^\beta$, and a proportional relationship $f(L)=cL$. The latter was fitted in log space with unit slope. For the power-law model, $a=0.2900148852$ and $\beta=1.002160236$; the central proportional coefficient was $c=0.2925595242$. The two models were evaluated at canonical and effective catalogue lengths for each of the ten representative proteins under all five reuse policies:

$$R_{\mathrm{can}}=f(L_{\mathrm{can}}),\qquad R_{\mathrm{eff}}=f(L_{\mathrm{eff}}).$$

The absolute reduction in estimated rarity and the retained rarity fraction were calculated as

$$\Delta R=R_{\mathrm{can}}-R_{\mathrm{eff}},\qquad
F_R=\frac{R_{\mathrm{eff}}}{R_{\mathrm{can}}}.$$

The fractional reduction was defined as $1-F_R$. For both model forms, the same 2,500 protein-resample draws used for calibration were evaluated at both canonical and effective lengths before differences and ratios were calculated. For the proportional model, bootstrap coefficients were obtained from the weighted geometric mean of $R/L$ within each resample. Percentile intervals were derived from these paired calculations. In the power-law model, the retained fraction simplifies to $(L_{\mathrm{eff}}/L_{\mathrm{can}})^\beta$; in the proportional model, it is the retained length fraction.

These calculations evaluate the residual rarity implied by transferring the small-reference structural stability relationship to a larger sequence catalogue after granting detectable reuse. The evaluated lengths substantially exceed the calibration range, and the catalogue is not assumed to have been experimentally demonstrated to constitute a single folding unit. Confidence intervals reflect uncertainty in the fitted calibration parameters conditional on model form and the fixed sequence partition. They do not quantify systematic extrapolation error, uncertainty in repeat discovery, or the validity of transferring the calibration to giant multidomain proteins. The comparison between proportional and power-law estimates provides model-form sensitivity rather than direct experimental validation of giant-protein functional fractions.

## Statistical analysis and reproducibility

Protein-level analyses used one representative observation per UniProt identifier unless explicitly specified otherwise. Descriptive statistics included medians, interquartile ranges, arithmetic means and standard deviations.

Confidence intervals for median rarity estimates were calculated using 10,000 nonparametric bootstrap resamples (seed 20261111). Proportions of proteins reaching or exceeding the historical rarity threshold $R\geq77$ were accompanied by two-sided 95% Wilson confidence intervals.

Differences in rarity among the five phenotype categories were evaluated using the Kruskal–Wallis test, with effect size expressed as epsilon-squared, $(H-4)/(N-5)$. Pairwise comparisons used two-sided Mann–Whitney U tests, with Cliff's delta calculated as $2U/(n_An_B)-1$. Exact Mann–Whitney probabilities were used for unique pooled values and asymptotic probabilities otherwise.

Differences in the proportions of proteins reaching or exceeding $R=77$ were evaluated using a Pearson contingency-table statistic. Where an expected count was below five, an exact fixed-margin probability was obtained by enumerating integer allocations of the fixed number of threshold-reaching proteins across the phenotype groups, summing multivariate hypergeometric probabilities for tables at least as extreme as observed. Association strength was expressed as Cramér's V. Pairwise comparisons used two-sided Fisher's exact tests, with conditional odds ratios and 95% conditional confidence intervals. Holm correction was applied separately to the families of pairwise comparisons.

Paired threshold comparisons used two-sided Wilcoxon signed-rank tests after removal of exact zero differences, with exact probabilities when the number of nonzero differences was at most 50 and absolute ranks were unique, and normal approximation otherwise. All-zero comparisons were assigned a probability of one. Holm correction was applied across the ten threshold comparisons within each analysis group. Spearman correlations were evaluated using two-sided tests, with 95% confidence intervals obtained from 10,000 bootstrap resamples of paired observations; undefined correlations were excluded from interval calculation. Statistical procedures specific to the multisubstitution, scaling and sequence-reuse analyses are described in their corresponding sections.

The primary atlas and subsequent analyses were implemented in Python using NumPy, pandas, SciPy, Statsmodels, Biopython, divsufsort, Parasail and SciPy/HiGHS; complementary searches used BLAST+, MAFFT and PyHMMER. Constructive complexity screening used a compiled implementation where available, and the principal grammar reconstructions were verified using the Python implementation. Manuscript figures were generated using Matplotlib and exported in raster and vector formats.

### Code and data availability

The analysis was implemented in separate computational stages for assay inventory, substitution parsing, functional tolerance estimation, rarity calculation, multisubstitution comparisons, regional scaling, comparative protein acquisition, sequence assembly, reuse detection, statistical analysis and figure generation. The processed protein-level atlas, assay-level estimates, positional contributions, threshold analyses, comparative sequence catalogues and supplementary statistical results are organised in the accompanying supplementary tables. Versioned sequence accessions, input hashes, cohort memberships, fitted model outputs and reuse-coordinate partitions document the provenance of the analyses. The processed data accompanying this document are identified in the supplementary data guide.

### Supplementary evidence and data

Supplementary Tables S1–S11 document the primary atlas, assay-level estimates, threshold sensitivity and positional contributions. Tables S12–S15 and S20 document original and extended multisubstitution analyses, quantitative score comparisons and directional departures. Table S16 reports experimentally assayed length scaling and the primary stability cohort. Tables S17–S19 report the giant-protein survey, selected catalogue estimates, paired calibration and coordinate accounting. Table S21 separates held-out four-null evidence, independent fifth-null validation and large-graph assignment sensitivities.


# Supplementary figure captions

## Supplementary Figure S1 | Double-substitution outcomes

SI p. 19. Supports Figure 5. Locked reconciled.

Observed double-substitution outcomes stratified by the functional classifications of the two constituent singles. The pooled outcomes are 66,675/550,066 fails among doubles whose singles both pass and 22,532/266,864 passes among doubles with at least one failing single. The corresponding avGFP counts are 222/11,057 and 3/897. The pooled sample and avGFP are shown separately. See Supplementary Methods for the assay-specific passing rule.

## Supplementary Figure S2 | Continuous residual directions and weighting

SI p. 20. Supports Figure 5. Locked reconciled.

Assay-level fractions below and above the quantitative null and observed-minus-predicted functional retention under record, assay and protein weighting. The exclusion of GB1 and His3 tests sensitivity to influential landscapes.

## Supplementary Figure S3 | Quantitative fluorescence null sensitivity

SI p. 21. Supports Figure 5. Locked reconciled.

avGFP quantitative residuals under the background-adjusted and log-additive nulls. Directional comparisons include the stated 1.5-fold margin around the null.

## Supplementary Figure S4 | Examples of discordant fluorescence classifications

SI p. 22. Supports Figure 5. Locked reconciled.

Archived fluorescence scores for two pairs of constituent single substitutions and their double. The horizontal line denotes the assay-specific threshold. The examples illustrate classification discordance.

## Supplementary Figure S5 | Fluorescence retention by substitution depth

SI p. 23. Supports Figure 5. Locked reconciled.

Measured and position-factorised functional retention for avGFP and CreiLOV. The logarithmic axis resolves low positive fractions. Depth counts amino-acid substitutions in the same measured sequence.

## Supplementary Figure S6 | Quantitative interaction checks across phenotypes

SI p. 24. Supports Figure 5. Locked reconciled.

Score residuals relative to the indicated quantitative nulls in fluorescence, binding and stability assays, with binary losses despite passing constituent singles. Residual units follow the displayed score transforms. The stability domains belong to the primary assay set.

## Supplementary Figure S7 | Across-assay depth trajectories

SI p. 25–30. Supports Figure 5. Locked reconciled.

Observed and position-factorised retention by substitution depth for the separately labelled assay landscapes. Each comparison uses measured records at the indicated depth. Increasing depth can change the set of eligible assays.

## Supplementary Figure S8 | Nine landscape depth fits

SI p. 31. Supports Figure 5. Locked reconciled.

Selected landscapes with observed and position-factorised retention fits. Labels give the assay phenotype, the record count and the fitted shape parameters. Depth is substitution count within a measured variant.

## Supplementary Figure S9 | Held-out depth and paired-fit checks

SI p. 32–33. Supports Figure 5. Locked reconciled.

First page. Leave-one-depth-out predictive comparisons across selected landscapes. Second page. Paired shape and half-depth contrasts, with weakly identified or unsupported half-depths distinguished in the plot.

## Supplementary Figure S10 | Maximum finite departure and shared depths

SI p. 34. Supports Figure 5. Locked reconciled.

Finite additional rarity maxima and comparisons at shared supported substitution depths. Additional rarity is log₁₀ predicted retention divided by observed retention. Zero-pass cells do not yield finite point estimates.

## Supplementary Figure S11 | Directional departure across fixed assay sets

SI p. 35. Supports Figure 5. Locked reconciled.

Cumulative and marginal signed bias across substitution depths. Positive values indicate a restrictive departure. Fixed cohort labels specify depth windows and numbers of assays and distinguish changes within a cohort from changes in cohort composition.

## Supplementary Figure S12 | Additional rarity trajectories and zero-pass bounds

SI p. 36. Supports Figure 5. Locked reconciled.

Additional log₁₀ rarity for selected landscapes, with measured positive cells, lower bounds for zero-pass cells and alternative fits identified by the legend. Gcn4 library blocks are distinguished.

## Supplementary Figure S13 | Accumulation of additional rarity by landscape

SI p. 37. Supports Figure 5. Locked reconciled.

Estimated depth slopes for nine selected landscapes and their displayed fit intervals. Signs distinguish restrictive and compensatory accumulation. Depth counts substitutions.

## Supplementary Figure S14 | Regional scaling diagnostics and sensitivity

SI p. 38–40. Supports Figure 6. Locked reconciled.

Three pages. Coverage and reference provenance sensitivities, model and threshold diagnostics, and raw length, coverage and tolerance. The natural primary analysis has 125 regions, of which 124 have positive rarity for log-scale fitting. Length is experimentally assayed amino acids.

## Supplementary Figure S15 | Effective alphabet and structural stability in the primary atlas

SI p. 41–42. Supports Figure 6. Locked reconciled.

First page. Effective alphabet corresponding to site tolerance, compared with the increase needed to maintain constant sequence density. Second page. Primary ProteinGym stability rarity and tolerance, the constant-density comparison, phenotype-specific scaling exponents and modelled changes in sequence space. The 66 stability observations span 37–174 residues.

## Supplementary Figure S16 | Assembly composition controls and sequence-qualified domains

SI p. 43. Supports Figure 7. Locked exact assembly and historical domain sensitivity.

(a) Empirical cumulative fraction for natural minus median globally composition-shuffled Re-Pair cost, normalised by the shuffle median, in the exact-unique giant screen. (b) Historical annotation-based domain sensitivity using complete-link clustering, medoid representatives and 80% coverage. The identity axis is a minimum identity threshold. This comparison has a distinct representation from the selected sequence-only catalogue.

## Supplementary Figure S17 | Whole-sequence constructive cost controls

SI p. 44. Supports Figure 7. Locked reconciled.

Control-to-natural constructive cost ratios for the ten labelled cases, using global composition, local 128-residue blocks, directed dipeptide and uniform controls. Each cost counts distinct binary concatenation rules in a reconstructing Re-Pair grammar. The reference at 1 indicates equal cost. See Supplementary Methods for control counts and empirical tail definitions.

## Supplementary Figure S18 | Exact assembly graphs in eight human proteins

SI p. 45–52. Supports Figure 7. Locked reconciled.

One continuation per protein. Collapsed dependency graphs and expanded trees for the largest reused fragment of each protein’s exact Re-Pair grammar. Nodes represent residue strings and each merge joins two ordered operands. The full verified constructions provide upper bounds on minimum concatenation cost.

## Supplementary Figure S19 | Exact reused fragments in four representatives

SI p. 53. Supports Figure 7. Locked reconciled.

Examples of residue-level Re-Pair dependencies in human Titin and Nebulin, butterfly fibroin and turtle Titin. Fragment length is in amino acids. Copy counts are exact occurrences as shown.

## Supplementary Figure S20 | Held-out comparison of repeat search and assignment

SI p. 54. Supports Figure 7. Expanded held-out four-null.

(a–c) Sequence-level planted-pair assignment across identity, span length and nominal indel burden. (d) Residue credit precision and recall. (e) Attrition through discovery, acceptance and assignment. (f) Negative-control credit events. Sequence-level intervals are Wilson 95% intervals. The held-out design has 1,050 sequences across 35 conditions. Shared-size archived versus expanded comparisons use four nulls with 19 draws per null. See Supplementary Methods for the separate 40,000-residue arm.

## Supplementary Figure S21 | Discovery, assignment and null sensitivities

SI p. 55. Supports Figure 7. Four-null factorial and motif sensitivity.

(a) Retained fractions for ten representatives under the archived or expanded discovery and original or optimised assignment comparison. These are earlier four-null factorial results. (b) Paired four- and five-null negative background sensitivities. The independent fifth-null selection benchmark is reported separately.

## Supplementary Figure S22 | Independent fifth-null and giant assignment validation

SI p. 56. Supports Figure 7. Independent paired null and assignment validation.

(a,b) Paired fractions credited or assigned under four versus five nulls on 220 independent synthetic sequences, 20 per condition. (c,d) Extra credited residues and correct target assignment for ten 40,000-residue stress cases, five per background. Rust indicates natural Titin backgrounds and blue indicates heterogeneous backgrounds. The mixed-integer solver route can use a feasible fallback. Increased credit did not improve target recovery in the natural cases.

## Supplementary Figure S23 | Comparative annotation coordinates

SI p. 57. Supports Figure 8. Locked reconciled.

Absolute and fractional canonical coordinates of reviewed annotations for eight human proteins. Colours indicate annotated families or region types. Positions are amino-acid residues. These tracks describe architecture.

## Supplementary Figure S24 | Within-family similarity in human giant proteins

SI p. 58–65. Supports Figure 8. Locked reconciled.

One continuation per protein and module family. Linear and radial dendrograms summarise sequence dissimilarity from global alignments within the labelled annotated family. Tip colours indicate N- to C-terminal position and the title reports the number of modules. These comparisons describe domain divergence separately from sequence-only credits.

## Supplementary Figure S25 | Titin domain order and family-symbol grammar

SI p. 66–69. Supports Figure 8. Locked reconciled.

Four pages. Seven- and eleven-domain family runs, within-family similarity, strict and overlap-resolved coordinate spans, and shared binary rules over family tokens. F denotes fibronectin type III and I denotes immunoglobulin-like. Family tokens describe annotation order and have a different unit from amino-acid-level grammar rules.

## Supplementary Figure S26 | Repeat phase and independent structural annotation

SI p. 70–71. Supports Figure 8. Locked reconciled.

Two pages. Nebulin repeat-index separation and phase, adjacent AHNAK repeat windows and topology coverage of complete folded modules, followed by phase similarities in Titin and Nebulin. Similarity is aligned identity multiplied by minimum bilateral coverage. Phase comparisons and permutation procedures are specified in Supplementary Methods and the architecture data.

## Supplementary Figure S27 | Titin residue conservation and structural context

SI p. 72–73. Supports Figure 8. Locked reconciled.

Two pages. Effective alphabet and sequence-weighted entropy by alignment column, and entropy versus relative solvent accessibility for representative mapped structures. Ig-like and fibronectin type III families are shown separately. The experimental structure identifiers are displayed.

## Supplementary Figure S28 | Annotation-based clustering and edit encoding sensitivities

SI p. 74–75. Supports Figure 8. Historical domain representation.

Two pages. Historical domain-based retained fractions by minimum identity, coverage and clustering rule, followed by raw reuse encoding, compressed reuse encoding and direct DEFLATE size at 50% or 30% minimum identity. Encoded size is in thousand bits. These scenarios compare sequence-qualified annotated modules separately from the selected five-null sequence-only assignment.

## Supplementary Figure S29 | Titin self-alignment, search effort and alternative representations

SI p. 76. Supports Figure 8. Selected sequence-only and separate sensitivities.

(a) Accepted self-alignments at the indicated empirical cutoff, with aligned identity shown by colour. (b) Raw reviewed-module recovery by anchor cap, prior to significance and coordinate assignment. (c) Credited coordinates under the selected sequence-only and distinct architecture-aware and profile-only representations. The selected catalogue retains 26,569 of 34,350 residues. The architecture-aware sensitivity retains 7,615 residues.

## Supplementary Figure S30 | Sequence-only structural rarity across reuse policies

SI p. 77. Supports Figure 8. Final five-null.

(a) Human Titin and (b) ten representatives under the canonical, exact, strong, permissive and composition-aware policies. The approximate policies require maximum empirical tail probability across five nulls of ≤0.05, ≤0.10 and ≤0.20, respectively. R is estimated log₁₀ rarity. Lines show central estimates. The paired calibration intervals in Supplementary Table S18 propagate fitted calibration parameters conditional on catalogue lengths. Repeat discovery and extrapolation contribute additional uncertainty.

## Supplementary data guide

## Supplementary Table S1 | Protein-level rarity atlas

SI p. 78. Supports Figure 1. Frozen sources with file-specific status in citation map.

Protein-level rarity atlas

Supplementary_Data_01_Atlas_and_Positions.xlsx [S1_Protein_atlas]

## Supplementary Table S2 | Eligible assay estimates

SI p. 79. Supports Figures 1–4. Frozen sources with file-specific status in citation map.

Eligible assay estimates

Supplementary_Data_01_Atlas_and_Positions.xlsx [S2_Eligible_assays]

## Supplementary Table S3 | Phenotype and threshold summaries

SI p. 80. Supports Figures 1 and 2. Frozen sources with file-specific status in citation map.

Phenotype and threshold summaries

Supplementary_Data_01_Atlas_and_Positions.xlsx [S3_Category_summary] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S3_Threshold_breakdown]

## Supplementary Table S4 | Phenotype and threshold comparisons

SI p. 81. Supports Figure 1. Frozen sources with file-specific status in citation map.

Phenotype and threshold comparisons

Supplementary_Data_01_Atlas_and_Positions.xlsx [S4_Category_omnibus] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S4_Category_pairwise] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S4_Threshold_tests]

## Supplementary Table S5 | Paired functional threshold sensitivity

SI p. 82. Supports Figure 2. Frozen sources with file-specific status in citation map.

Paired functional threshold sensitivity

Supplementary_Data_01_Atlas_and_Positions.xlsx [S5_Delta_summary] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S5_Paired_comparisons] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S5_Sensitivity]

## Supplementary Table S6 | β-lactamase assays and common-length estimates

SI p. 83. Supports Figure 3. Frozen sources with file-specific status in citation map.

β-lactamase assays and common-length estimates

Supplementary_Data_01_Atlas_and_Positions.xlsx [S6_Beta_lactamase] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S6_TEM_summary]

## Supplementary Table S7 | Position-specific rarity and concentration

SI p. 84. Supports Figure 4. Frozen sources with file-specific status in citation map.

Position rows are indexed by assay_id and canonical position. Table S11 carries the focal mapping.

Supplementary_Data_01_Atlas_and_Positions.xlsx [S7_Concentration] | Supplementary_Data_02_Position_Data.csv

## Supplementary Table S8 | Length correlations

SI p. 85. Supports Figure 4. Frozen sources with file-specific status in citation map.

Length correlations

Supplementary_Data_01_Atlas_and_Positions.xlsx [S8_Length_correlations]

## Supplementary Table S9 | Regional rarity, binding and stability

SI p. 86. Supports Figures 1 and 6. Frozen sources with file-specific status in citation map.

Regional rarity, binding and stability

Supplementary_Data_01_Atlas_and_Positions.xlsx [S9_Regional_rarity_assays] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S9_Regional_rarity_summary]

## Supplementary Table S10 | Paired phenotype assays

SI p. 87. Supports Figure 1. Frozen sources with file-specific status in citation map.

Paired phenotype assays

Supplementary_Data_01_Atlas_and_Positions.xlsx [S10_Paired_phenotypes_compariso]

## Supplementary Table S11 | Focal positional analyses and link to the primary position table

SI p. 88. Supports Figure 4. Frozen sources with file-specific status in citation map.

Join the focal row index to Table S7 using assay_id and position. Scan positions count from the first assayed coordinate.

Supplementary_Data_01_Atlas_and_Positions.xlsx [S11_Positional_rarity_GB1_posit] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S11_Positional_rarity_S7_row_in] | Supplementary_Data_01_Atlas_and_Positions.xlsx [S11_Positional_rarity_concentra]

## Supplementary Table S12 | Original multisubstitution validation

SI p. 89. Supports Figure 5. Frozen sources with file-specific status in citation map.

Original baseline validation. The updated 67-assay analysis is in Table S13.

Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_GFP_] | Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_G_2] | Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_aggr] | Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_assa] | Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_dept] | Supplementary_Data_03_Multisubstitution.xlsx [S12_Multimutant_validation_pool]

## Supplementary Table S13 | Extended multisubstitution retention and depth

SI p. 90. Supports Figure 5. Frozen sources with file-specific status in citation map.

Extended multisubstitution retention and depth

Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_assays] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_coverage] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_depth] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_double_su] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_doubles] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_examples] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_margins] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_match_sum] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_matches] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_overall] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_pooled_de] | Supplementary_Data_03_Multisubstitution.xlsx [S13_Multisubstitution_trends]

## Supplementary Table S14 | Quantitative score and interaction diagnostics

SI p. 91. Supports Figure 5. Frozen sources with file-specific status in citation map.

Quantitative score and interaction diagnostics

Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_bina] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_b_2] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_b_3] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_dept] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_exam] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_fixe] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_resi] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_scor] | Supplementary_Data_03_Multisubstitution.xlsx [S14_Quantitative_epistasis_thre]

## Supplementary Table S15 | Mutational depth scaling

SI p. 92. Supports Figure 5. Frozen sources with file-specific status in citation map.

Mutational depth scaling

Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_coverage] | Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_curves] | Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_eligibility] | Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_fits] | Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_generality] | Supplementary_Data_03_Multisubstitution.xlsx [S15_Depth_scaling_shape_compari]

## Supplementary Table S16 | Natural-reference regional scaling and sensitivity

SI p. 93–94. Supports Figure 6. Frozen sources with file-specific status in citation map.

125 natural-reference regions are described. The log-scale primary fit uses 124 positive estimates. Coverage and other sensitivities retain their stated cohorts.

Supplementary_Data_04_Regional_Scaling.xlsx [S16_Cohort_Summary] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_ProteinGym_Assay_Provenance] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Analysis_Rows] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_Activity] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_All] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_Binding] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_Expression] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_Fitness] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Bootstrap_Stability] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Density_Compensation_Contra] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Direct_Length_Associations] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Direct_Tolerance] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_Activity] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_All] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_Binding] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_Expression] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_Fitness] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Influence_Stability] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Model_Comparison] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Model_Residuals] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Phenotype_Adjustment] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Predicted_Curves] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Primary_Scaling] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Sensitivity_Scaling] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Sequence_Group_Deletion] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Sequence_Group_Scaling] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Sequence_Groups] | Supplementary_Data_05_Site_Tolerance.csv | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Stability_Restricted_Contra] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Threshold_Assay_Estimates] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Threshold_Delta_Check] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Threshold_Scaling] | Supplementary_Data_06_Within_Assay_Rarity_Draws.csv | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Zero_Inclusive_Power] | Supplementary_Data_04_Regional_Scaling.xlsx [S16_Zero_Rarity_Rows]

## Supplementary Table S17 | RefSeq survey, exact construction and selected catalogues

SI p. 95. Supports Figure 7. Frozen sources with file-specific status in citation map.

The survey sampled 1,000 species and screened 11,283,178 records. There were 245,649 giant records, including 216,262 exact-unique giant sequences. The selected deep analysis covers 115 cases.

Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_screen_prevalence] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_screened_assemblies] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_sampling_plan] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_giant_length_strata] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_taxonomic_summary] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_assembly_length_models] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_principal_exact_nulls] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_principal_null_summary] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_principal_grammar_metrics] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_prespecified_ranking_pools] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_record_verification] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_screening_maxima_record_ver] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_flagged_giants] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_five_null_catalogue] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_render_detailed] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S17_render_representatives]

## Supplementary Table S18 | Conditional residual rarity and paired calibration

SI p. 96. Supports Figure 8. Frozen sources with file-specific status in citation map.

Ten representatives × five policies. Power-law and proportional estimates use 2,500 paired protein-bootstrap draws at the canonical and effective lengths. Limits are the 2.5th and 97.5th percentiles of conditional calibration distributions.

Supplementary_Data_07_Comparative_and_Calibration.xlsx [S18_structural_calibration] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S18_Stability_paired_calibratio] | Supplementary_Data_07_Comparative_and_Calibration.xlsx [S18_render_reuse_and_rarity]

## Supplementary Table S19 | Coordinate partitions, independently annotated architecture and phase

SI p. 97–99. Supports Figures 7 and 8. Frozen sources with file-specific status in citation map.

Selected representative_coordinates use zero-based half-open spans. The renderer partition uses one-based inclusive spans. Annotation tracks and historical domain-based sensitivities describe different representations.

Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_five_null_representative_co] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_render_residue_partition] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_AHNAK_candidate_repeat_wind] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_Nebulin_sequence_phase] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_Titin_architecture_anchors] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_Titin_midpoint_superrepeats] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_Titin_overlap_boundaries] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_architecture_grammar] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_architecture_order_bits] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_architecture_summary] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_control_validation] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_direct_ProteinGym_matches] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_exact_assembly] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_AHNAK_holdout_alignm] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_AHNAK_repeat_holdout] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_NEB_phase_heatmap] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_PDB_conservation_rsa] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_PDB_conservation_sum] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_PDB_mapping_audit] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_PLEC_structural_over] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_RYR1_structural_over] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_TTN_phase_heatmap] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_amino_acid_frequenci] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_annotation_audit_int] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_annotation_audit_sum] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_conservation] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_motif_DAG_edges] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_motif_DAG_nodes] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_motif_copy_coordinat] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_phase_conservation] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_phase_permutations] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_phase_statistics] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_final8_targeted_annotation_] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_hierarchical_annotations] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_intermodule_linker_candidat] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_isoform_exact_sensitivity] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_modules] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_null_architecture_order] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_null_comparisons] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_pairwise_similarity] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_representative_annotation_t] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_annotation_partition] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_sequence_provenance] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_structural_mapping] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_superrepeats] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_unclassified_periodicity] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_historical_policy_accountin] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_historical_codec_accounting] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_historical_homology_50_edit] | Supplementary_Data_08_Coordinates_and_Phase.xlsx [S19_historical_folded_coordinat]

## Supplementary Table S20 | Directional departures, matched effects and sensitivities

SI p. 100–101. Supports Figure 5. Frozen sources with file-specific status in citation map.

Signed bias is positive for restrictive departures. Depth counts amino-acid substitutions. Matched and fixed cohort counts define the relevant denominators.

Supplementary_Data_09_Directional_Departures.xlsx [S20_Adjacent_depth_changes] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Aggregate_slopes] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Common_depth_3_to_4] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Depth_rarity_all] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_composition_compa] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_depth_summary] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_fixed_cohorts] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_leave_one_protein] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_matched_contrasts] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_observations] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_primary_counts] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Direction_zero_sensitivity] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Eligibility_by_scenario] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Leave_one_depth_out] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Nine_landscape_depths] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Nine_landscape_metadata] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Primary_slopes] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Additional_Rarity] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Assay_Eligibility] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Common_Depths] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Heldout_Improvemen] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Maximum_Additional] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Paired_Depth_Delet] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Paired_Depth_Summa] | Supplementary_Data_09_Directional_Departures.xlsx [S20_Redesign_Threshold_Depths]

## Supplementary Table S21 | Repeat-discovery benchmarks, null selection and assignment stress tests

SI p. 102–103. Supports Figures 7 and 8. Frozen sources with file-specific status in citation map.

The four-null held-out benchmark, independent 220-sequence fifth-null benchmark and ten 40,000-residue assignment tests have distinct samples and settings.

Supplementary_Data_10_Repeat_Validation.xlsx [S21_old_benchmark_failures] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_holdout_results] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_holdout_summary_with_ci] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_holdout_paired_discovery_di] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_holdout_stratified_pair_and] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_giant_heldout_discovery_onl] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_titin_effort_annotation_rec] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_four_null_assignment_factor] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_motif_null_benchmark_sensit] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_architecture_scenario] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_sequence_profile_scenario] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_sequence_profile_combined_s] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_real_protein_recovery_summa] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_high_cap_recalibrated_sensi] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_periodic_overlap_sensitivit] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_natural_periodic_exact_sens] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_clustered_indel_extension] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_real_profile_distinct_famil] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_titin_module_recovery] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_titin_tiled_blast_effort] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_titin_phase_linkers] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_titin_superrepeat_block_ali] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_annotation_profile_validati] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_annotation_profile_hits] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_annotation_profile_nulls] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_high_cap_assignment_failure] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_giant_search_effort_audit] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_architecture_scenario_inter] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_sequence_profile_intervals] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_sequence_profile_combined_i] | Supplementary_Data_11_Unified_Sequence_Candidates.csv | Supplementary_Data_10_Repeat_Validation.xlsx [S21_motif_independent_results] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_motif_paired_summary] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_motif_block_ablation] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_giant_independent_results] | Supplementary_Data_10_Repeat_Validation.xlsx [S21_giant_assignment_summary]

# References

1. Notin, P. et al. ProteinGym: Large-scale benchmarks for protein fitness prediction and design. Adv. Neural Inf. Process. Syst. **36** (2023). https://arxiv.org/abs/2311.15691

2. Axe, D. D. Estimating the prevalence of protein sequences adopting functional enzyme folds. J. Mol. Biol. **341**, 1295–1315 (2004). https://doi.org/10.1016/j.jmb.2004.06.058

3. Sarkisyan, K. S. et al. Local fitness landscape of the green fluorescent protein. Nature **533**, 397–401 (2016). https://doi.org/10.1038/nature17995

4. O’Leary, N. A. et al. Reference sequence database at NCBI. Nucleic Acids Res. **44**, D733–D745 (2016). https://doi.org/10.1093/nar/gkv1189

5. Larsson, N. J. & Moffat, A. Off-line dictionary-based compression. Proc. IEEE **88**, 1722–1732 (2000). https://doi.org/10.1109/5.892708

6. Charikar, M. et al. The smallest grammar problem. IEEE Trans. Inf. Theory **51**, 2554–2576 (2005). https://doi.org/10.1109/TIT.2005.850116

7. Manber, U. & Myers, G. Suffix arrays: A new method for on-line string searches. SIAM J. Comput. **22**, 935–948 (1993). https://doi.org/10.1137/0222058

8. Kasai, T. et al. Linear-time longest-common-prefix computation in suffix arrays and its applications. In *Combinatorial Pattern Matching* (2001). https://doi.org/10.1007/3-540-48194-X_17

9. Smith, T. F. & Waterman, M. S. Identification of common molecular subsequences. J. Mol. Biol. **147**, 195–197 (1981). https://doi.org/10.1016/0022-2836(81)90087-5

10. Daily, J. Parasail: SIMD C library for global, semi-global, and local pairwise sequence alignments. BMC Bioinformatics **17**, 81 (2016). https://doi.org/10.1186/s12859-016-0930-z

11. Henikoff, S. & Henikoff, J. G. Amino acid substitution matrices from protein blocks. Proc. Natl Acad. Sci. USA **89**, 10915–10919 (1992). https://doi.org/10.1073/pnas.89.22.10915

12. Camacho, C. et al. BLAST+: architecture and applications. BMC Bioinformatics **10**, 421 (2009). https://doi.org/10.1186/1471-2105-10-421

13. Katoh, K. & Standley, D. M. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Mol. Biol. Evol. **30**, 772–780 (2013). https://doi.org/10.1093/molbev/mst010

14. Eddy, S. R. Accelerated profile HMM searches. PLoS Comput. Biol. **7**, e1002195 (2011). https://doi.org/10.1371/journal.pcbi.1002195

15. Tsuboyama, K. et al. Mega-scale experimental analysis of protein folding stability in biology and design. Nature **620**, 434–444 (2023). https://doi.org/10.1038/s41586-023-06328-6
