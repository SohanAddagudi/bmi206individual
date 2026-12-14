# The four centrality measures of a reaction-centric metabolic network capture distinct, and unequally conserved, properties

Sohan Addagudi · BMI 206 individual project

Extension of Kim, Ashlock & Yoon (2019), *Identification of critical connectors in the directed reaction-centric graphs of microbial metabolic networks*, BMC Bioinformatics 20:328.

**Code:** <https://github.com/SohanAddagudi/bmi206individual> (`./run_all.sh` regenerates every number and figure below).

## Problem statement and hypothesis

Kim et al. rank the reactions of five microbial metabolic networks by degree, betweenness, bridging centrality and a new measure, the cascade number, and interpret each as a different kind of importance, but never test that premise. If the rankings largely agree, or disagree only as much as any network with the same degrees would, the new measures add little to degree.

**Hypothesis.** The four measures capture distinct aspects of network organization, and their relationship to reaction function varies between organisms while keeping a common structure. I asked whether the measures agree reaction by reaction (A), whether a reaction keeps its rank from one organism to another (B), and whether the measures carry information about reaction function (C).

## Results

**The measures are more distinct than degree alone predicts (Fig. A).** Degree and betweenness were only moderately correlated (Spearman ρ = 0.31 to 0.55 across the five organisms), far below the 0.80 to 0.88 expected in rewired networks with identical in- and out-degrees. Degree was negatively correlated with both bridging centrality (ρ = −0.11 to −0.21) and cascade number (ρ = −0.09 to −0.20), where the null predicts positive correlations (about 0.10 to 0.24 and 0.42 to 0.48). Betweenness and cascade number were also less correlated than expected (0.21 to 0.30 against 0.47 to 0.57). All 30 observed correlations were non-zero (BH-adjusted p ≤ 0.01), and 27 of 30 lay outside the null distribution (empirical p ≤ 0.02). The exception was betweenness against bridging centrality, the most similar pair (ρ = 0.57 to 0.76): bridging centrality is betweenness multiplied by the bridging coefficient, and in *G. metallireducens* and *K. pneumoniae* the correlation was no different from the null. The sign of each of the six correlations was the same in all five organisms.

**Local measures are conserved across organisms; global ones less so (Fig. B).** For reactions shared by two networks (243 to 978 per organism pair), degree rank was nearly preserved (mean ρ = 0.91, range 0.87 to 0.96). Betweenness (mean 0.73, range 0.62 to 0.88), cascade number (0.68, 0.57 to 0.82) and bridging centrality (0.68, 0.51 to 0.87) were conserved less and varied more between pairs. The least conserved pair differed by measure: *E. coli*/*S. cerevisiae* for degree, *B. subtilis*/*S. cerevisiae* for betweenness and bridging centrality, and *E. coli*/*B. subtilis* for cascade number. *E. coli* and *K. pneumoniae* agreed best on every measure.

**Combining the measures predicts enzyme class better than any one of them (Fig. C).** A random forest given all four measures predicted a reaction's top-level EC class with macro-F1 of 0.26 to 0.34, against 0.15 to 0.17 for stratified random guessing (p < 0.01 in every organism). The best single measure was betweenness in all five organisms (0.22 to 0.27); the combination beat it in four of five (p ≤ 0.02; *B. subtilis* p = 0.29). Cascade number alone was uninformative (0.09 to 0.11) since it is zero for 74 to 78% of reactions. Adding the four components (in-degree, out-degree, bridging coefficient, clustering) raised macro-F1 to 0.33 to 0.43, above a reference model that predicts the commonest class among a reaction's network neighbours (0.24 to 0.34) in four of five organisms (p < 0.05; *S. cerevisiae* p = 0.29).

The relationship did not transfer between organisms. A classifier trained on one organism and tested on another scored 0.25 on average, but only 0.19 (range 0.14 to 0.25) on reactions absent from the training organism, against 0.16 for chance. The apparent transfer comes mostly from shared reactions that keep similar ranks.

## Methods

Networks were the five directed reaction-centric adjacency matrices of the paper's Additional file 2 (748 to 1,251 reactions). The measures were implemented from the paper's definitions in Python (NetworkX) and checked against its toy example (Table 2). **A:** Spearman correlations for the six pairs of measures per organism, with 95% percentile bootstrap intervals (2,000 resamples) and Benjamini-Hochberg correction; the null was 200 networks per organism rewired with in- and out-degree of every reaction preserved (igraph, 10 swaps per arc), giving a two-sided empirical p. **B:** each measure was converted to a within-organism percentile rank and, for each of the 10 organism pairs, Spearman correlation was computed over reactions with the same BiGG identifier. **C:** the label was the first digit of the EC number in the BiGG model annotation; reactions with EC numbers in more than one class, and classes with fewer than 15 reactions, were excluded (583 to 915 reactions, six classes). Random forests (300 trees, balanced class weights, scikit-learn) were scored by macro-F1 in 5-fold stratified cross-validation repeated 5 times; models were compared with the corrected resampled t-test (Nadeau and Bengio). Transfer used within-organism percentile ranks as features.

## Discussion and conclusions

The premise of the paper holds, with qualifications. The four measures are not interchangeable: real networks separate them more than their degree sequences require, most strikingly for cascade number and bridging centrality against degree. Bridging centrality is the least independent, tracking betweenness closely. The pattern is shared by all five organisms, but the ranks of individual reactions are stable only for degree; the other measures depend on the wider network and shift with it.

Centrality carries modest but real information about function, more in combination than singly, and that information is organism-specific. Limitations: conservation is measured only on shared reactions, EC class is a coarse proxy for function, and absolute predictive performance is low. Next steps are other centrality measures, more organisms and stronger models.

## Figure

![Figure](../figures/figure_composite.png)

**Figure. The four centrality measures are distinct, unequally conserved, and jointly informative about reaction function.** **(A)** Spearman correlation between each pair of measures in each organism (point; line = 95% bootstrap interval), against the 95% range of the same correlation in 200 degree-preserving rewired networks (grey bar). **(B)** Conservation across organisms: Spearman correlation of a shared reaction's within-organism percentile rank between two organisms. One dot per organism pair (10 pairs); black bar = mean; blue = the paper's four measures, grey = their components and clustering. **(C)** Macro-F1 for predicting a reaction's top-level EC enzyme class from centrality within each organism (random forest; 5-fold cross-validation repeated 5 times; bar = mean, whisker = SD across repeats). Grey = baselines, light blue = single measures, blue = the four measures combined, dark blue = all eight features, orange = neighbour-vote reference.
