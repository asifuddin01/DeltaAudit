# Figure legends (drafts that travel with the figures)

Numbers in the figures are read from the result and gate files by `paper/figures/facts.py`; these
legends repeat only settings of the registered plan. They are drafts for the authors, not manuscript
text.

## Figure 1. Architecture of the study

**a**, For each held-out knockdown *i*, a neighbour average predicts the expression change from the
*k* = 20 training genes most similar to *i* in the GO prior (Jaccard index of their GO terms,
*S* ≥ 0.1, weights *S*). Skill *s*ᵢ is the correlation between predicted and observed change, both
relative to the training mean, over the measured genes other than the target (pspec_r). The same
predictor is run on ten relabelled priors (gene labels permuted within quintiles of the number of
annotations); the benefit *b*ᵢ is the skill with the prior (+) minus the mean skill with the
relabellings (−), and *B* is its mean over a screen's genes. Every gene is held out once in five folds.
The responses come from four CRISPRi Perturb-seq screens; the line gives the knockdowns of each. In
K562 genome-wide only the genes outside the essential library, which the discovery analysis used, are
scored; the others train like any other gene (gate G9). The glyphs are schematic (an example prior of eight genes and nine terms; three
neighbours drawn).
**b**, Every question recomputes *B* under one intervention and compares it with a matched control.
RQ1: whole GO clusters (average linkage on 1 − *S*, cut at 0.8) held out, against random folds of the
same sizes (20 repeats each). RQ2: only gene–term pairs already in the last GO release before the screen
was public (early pairs), against the same release less as many early pairs removed in whole blocks by
reference. RQ3: pairs supported only by IMP, IGI, HMP or HGI evidence removed, against the removal of
as many other terms matched in annotation frequency. RQ4: the benefit regressed on *x* = log₂(1 + GO
terms), adjusted for effect size, cell number and control expression; θ₄ is the slope times the
10th–90th percentile range of *x*. RQ2 to RQ4 use five repeats of random folds. δ*B* is the equivalence
margin. RQ2 left the confirmatory family at gate G3 (power) and is reported as an estimate only.
**c**, Estimates are pooled over the four screens with equal weights. The bootstrap resamples the GO
clusters of the union of their genes with replacement (a cluster can be drawn twice), with the same draw
in every screen. The RQ2 and RQ3 contrasts are calibrated by 20 block placebos, restrictions built from
papers that are not restricted, with the block sizes and term frequencies of the real ones: their mean is
subtracted and their spread added to the interval. Decisions use simultaneous 98.75% intervals (5%
family-wise).

## Figure 2. The data, and how knowledge is dated

**a**, A screen's public date is the earlier of its preprint and its data release (section 3.3): the
preprint for the two Replogle screens, the release of the data on GEO for the two Nadig screens. The
pre-screen release is the last GO release before that date. A gene–term pair already in it is early;
a pair that first appears later is late. The registered RQ2 test takes both of its graphs from one base
graph, the last release in GO's old file layout, so that layout, pipeline and withdrawn annotations
cannot differ between them; the other questions use the registered graph, a later release. Dotted lines
mark the dates that bound the late windows.
**b**, The four confirmatory screens. Knockdowns: the perturbations kept by the gene rule of gate G9
(the authors' strong perturbations, for HepG2 and Jurkat the same rule with a *z*-test count of changed
genes, then at least 30 cells). Scored: the knockdowns whose benefit enters the estimates; in K562
genome-wide these are the knockdowns outside the essential library, which the discovery analysis used,
and the others train like any other gene. Measured genes: the genes of the screen's file with finite
responses. Median cells: per knockdown. GO coverage: the share of the screen's genes annotated in the
pre-screen release (gate G2 requires 90%).
**c**, The gene–term pairs that each registered restriction removes from a screen's graph, with the
share of the screen's genes that lose at least one term: late pairs (RQ2), and pairs supported only by
IMP, IGI, HMP or HGI evidence (RQ3). The bars of both panels share one scale. Under each panel: the
largest gap, over the four screens, between the restriction and its matched control in the number of
gene pairs at the neighbour threshold (gate G10 allows 5%).

## Figure 3. The registered workflow

Top row, before step 1 and on the discovery screen only (Replogle K562 essential): the blinded pilot
read the benefit and the standard errors of the contrasts, never the contrasts themselves; the planted
and placebo controls PC1 to PC8 tested that each test detects an effect planted in the data and stays
quiet on a placebo; every amendment to the pilot plan was written and hashed before the computation that
it covers. Step 1 deposited the rules, the gates and the hashed gate scripts. Middle row: the blinded
gates, run after step 1 in their registered order with no outcome opened. G9 fixes each screen's gene
list. G2 requires GO coverage of at least 90%, and that each pre-screen release is the last before the
screen's public date. G10 requires each matched control to be within 5% of its restriction in neighbour
pairs. G3 requires each equivalence test to reach power 0.90 at the confirmatory sizes, and G8 that
knowledge built from the outcome, planted in the amount that the restriction removes, moves the contrast
beyond the margin and is called equivalent in at most 10% of 100 replicates; a question that fails
either leaves the confirmatory family and is reported as an estimate. G4 requires that RQ1 can detect a
distance of at most 0.15 from one half. G7 records cell numbers and reliability, a reporting rule rather
than a gate; its reliability is the split-half correlation where single cells exist (HepG2, Jurkat)
and the pseudobulk estimate elsewhere (Supplementary Fig. 2). *r*₀ is the reference share of RQ1 (Fig. 4c). Bottom row: the addendum (step 2) deposited
the gate report, the hash of the analysis code and the checksums of its inputs. The primary analysis ran
next, and its results stayed unread until the plan and code of the secondary analyses were committed;
the lower-priority secondary analyses were dropped for time, in the order fixed by section 3.17. Both
deposits are GitHub releases archived by Zenodo.

## Figure 4. Confirmatory results

**a**, The four contrasts, pooled over the four screens with equal weights, with 95% intervals (thick)
and simultaneous 98.75% intervals (thin), from 10,000 draws of the cluster bootstrap; the RQ2 and RQ3
contrasts are calibrated by their block placebos and their intervals widened by the placebos' spread
(t interval). Grey bands: the equivalence margin ±δ*B* (δ = 0.05), which applies to RQ2 and RQ3 only.
RQ1 and RQ4 are decided by the sign of the simultaneous interval, RQ3 by the equivalence test at the
same level; RQ2 left the family at gate G3 and is shown as an estimate. Right: the decision of each
registered rule, and the estimate with its simultaneous interval.
**b**, The benefit *b*ᵢ of each scored gene of a screen (gate G9; the counts are those of Fig. 1a).
Boxes span the middle half of the genes, lines the 5th to 95th percentiles; the vertical line
in a box is the median, the dot the mean. Pooled: *B*, the mean of the four screen means, with its 95%
interval.
**c**, The share of the benefit kept when whole GO clusters are held out (cluster-disjoint folds),
relative to random folds of the same sizes: per screen with 95% intervals, and pooled. Black ticks:
r₀, the share kept in a simulated world whose responses follow the prior exactly, computed on each
screen's genes, similarity and clusters before the outcomes were opened. Dashed line: one half, the
boundary between H1 and its rival.
**d**, The real RQ2 and RQ3 contrasts before calibration, beside their 20 block placebos (restrictions
built from papers that are not restricted, with the block sizes and term frequencies of the real ones),
each pooled over the screens like the real contrast. The calibrated estimates in **a** are the real
contrast minus the placebo mean. Labels: the rank of the real contrast among the 21 values, counted from
the lowest.

## Figure 5. The benefit and proximity across analysis choices

Every registered secondary analysis that recomputes *B* or θ₁ (secondary plan, items 1, 2 and 7 to
9), beside the registered analysis (open circle, thick line). Points: pooled estimates; lines: 95%
intervals from the cluster bootstrap; dashed lines: the registered values. **a**, The benefit *B*.
**b**, θ₁ = *B*(cluster-disjoint folds) − ½*B*(random folds); below 0, more than half of the benefit
is lost without relatives in training (H1); above 0, at least half is kept. CORUM complexes replace GO
clusters as the units held out (θ₁ only; *B* is unchanged). The neighbour-average settings vary *k*
and the similarity threshold *S*; propagation adds every ancestor of each term (is_a, part_of). The
metrics are the correlation over the 20 genes that change most, the skill after the component along
the training mean is removed, and retrieval (one minus the normalized rank of the true profile among
the fold's held-out genes; 0.5 at chance), so their benefits are in their own units. P1 and P2 are
each compared with their own relabelled prior. Reliability weights and the attenuation correction use
each gene's reliability from the pseudobulk (gate G7). Secondary analyses are descriptions and make no
claims.

## Figure 6. Time and evidence

**a**, θ₂ (RQ2) and **b**, θ₃ (RQ3), pooled, with 95% intervals; the registered tests have open
circles. Grey bands: the equivalence margin ±δ*B*. Versions in benefit units are calibrated by the
primary analysis's block placebos of the same question and their intervals widened by the placebos'
spread; the date groups are calibrated by their own placebos. †, the term-matched control that gate
G10 found unbalanced in neighbour pairs, which Amendment 10 replaced. ‡, the second dating removes far
fewer pairs than the registered restriction, so the registered placebos do not fit it: its
uncalibrated estimate is shown. The screens' own papers are cited by no GO annotation, so removing them
leaves the registered test unchanged. *U* is the restricted benefit minus the benefit of the whole
graph, with no control; it says how much the late pairs add, not whether they are worth more than early
ones. RQ2 left the confirmatory family, so all its versions are estimates. **c, d**, PC8 at each
screen's own size: knowledge built from the outcome (new terms shared with the most response-similar
genes, or existing terms copied from the most response-similar gene) planted in the amount that the
real restriction removes, as the mean of five replicates minus the screen's placebo mean, beside the
screen's calibrated estimate; both as shares of the screen's margin (symmetric log scale). Left of the
black line, a planting moves the contrast beyond the margin.

## Figure 7. Attention

**a**, θ₄, the change in benefit from the 10th to the 90th percentile of *x* = log₂(1 + GO terms),
from a regression of the benefit on *x* adjusted for effect size, cell number and control expression
(registered), and under the secondary versions, with 95% intervals. Closeness is the largest similarity
of a gene to a training gene; "terms counted before the screen" counts *x* in the pre-screen release.
**b**, Within a gene: a held-out gene keeps a random subset of 1 to 32 of its terms, the other genes are
unchanged, and its benefit is compared with that of its full set, among the genes with more terms than
the level (two fold repeats), at the registered threshold *S* ≥ 0.1 and with no threshold. Bands: 95%
intervals. **c**, Among the same genes, the share left with no training gene at or above the threshold,
which therefore fall back to the training mean, summed over the screens and averaged over the two fold
repeats. The genes compared differ between levels: at 32 terms only the most heavily annotated remain,
and for them a random subset of 32 terms falls below the threshold more often than their full sets do.

## Figure 8. Consequences for benchmarks (RQ5)

**a**, The skill of the neighbour average, P1 (kernel ridge on the Jaccard kernel) and P2 (ridge on a
spectral embedding of the GO graph) under the standard evaluation (random folds, the registered graph)
and a restricted one (cluster-disjoint folds and the early pairs of the base graph without phenotype
and interaction evidence), pooled over the four screens with one repeat each. The training-mean
predictor has skill 0 under both by construction. **b**, The difference of P1 and P2 from the
neighbour average under each evaluation, with 95% intervals from the cluster bootstrap.

## Supplementary Figure 1. The confirmatory contrasts in each screen

**a**, θ₁ to θ₄ in each screen, beside the pooled estimates of Fig. 4a; each pooled estimate is the
mean of its four screens (equal weights). A screen's estimate has the 95% interval of the primary
analysis, from the bootstrap over that screen's GO clusters. For RQ2 and RQ3 it is calibrated by the
screen's own block placebos, whose spread widens the interval (*t* interval), and the grey band is the
screen's own margin, δ times its own benefit (δ = 0.05). θ₄ has no interval per screen: its interval is
computed for the pooled estimate only. The pooled estimates have their 95% (thick) and simultaneous
98.75% (thin) intervals and the pooled margin; RQ2 left the confirmatory family at gate G3 and is an
estimate only.
**b**, Each screen's RQ2 and RQ3 contrast before calibration (coloured, in the screen's marker), among
the screen's own 20 block placebos (grey: restrictions built from papers that are not restricted, with
the block sizes and term frequencies of the real one), and the placebos' mean (bar). The calibrated
estimate in **a** is the real contrast minus that mean.

## Supplementary Figure 2. Cells and reliability of the knockdowns

**a**, Cells per knockdown of each screen's gene list (gate G9; in K562 genome-wide, scored and unscored
knockdowns alike). Boxes span the middle half of the knockdowns, lines the 5th to 95th percentiles; the
vertical line in a box is the median.
**b**, Reliability of each knockdown's response (gate G7), boxes as in **a**. For every screen, the
pseudobulk estimate 1 − 1/(*n*·*v*), with *n* the knockdown's cells and *v* the mean square of its
*z*-scores over the measured genes. For HepG2 and Jurkat, which have single cells, also the correlation
between the mean profiles of two random halves of the cells, corrected by Spearman–Brown to the whole
(dashed; G7 kept its quartiles only, so it has no whiskers). G7 takes the split-half where it exists and
the pseudobulk estimate elsewhere (Fig. 3); the secondary analyses (reliability weights, the attenuation
correction and the screen left out as the least reliable) use the pseudobulk estimate for every screen,
clipped to [0.1, 1].
**c**, Mean benefit of the scored knockdowns in each tenth of a screen's reliability (pseudobulk
estimate), at the tenth's median reliability. In three screens the most reliable tenth has a higher mean
benefit than the least reliable; in K562 genome-wide, whose scored knockdowns lie outside the essential
library, the benefit is low throughout.

## Supplementary Figure 3. The tests of the tests, on the discovery screen

Every control ran on the discovery screen (Replogle K562 essential) before step 1, against criteria
written before it ran (the pilot plan and Amendments 1 to 8). Runs are independent replicates with new
random draws.
**a**, PC1: responses simulated with a covariance that mixes the GO similarity with a block structure of
GO clusters, plus noise set to give the observed skill, so that the share of the benefit kept without
relatives in training is known; 60 runs per mixture. Lines: the share of runs whose 95% interval of θ₁
lies below 0 (H1: more than half lost) or above 0 (the rival: at least half kept); the other runs are
undecided.
**b**, PC3: placebo restrictions that remove randomly chosen pairs instead of the real ones, 40 runs per
case, and the share of runs in which the difference test rejected. After run 1, Amendment 2 widened the
intervals by the spread between control draws; Amendment 3 made the control remove only terms that the
restriction keeps; Amendment 4 matched the control on annotation frequency (control F) and set the
criterion at 10% at most.
**c**, PC8 (gate G8): knowledge built from the outcome (new terms shared with the most response-similar
genes, or existing terms copied from the most response-similar gene), planted in the amount that the
real restriction removes (RQ2: its second dating; RQ3) and passed through the registered decision rule.
Points: each run's contrast, calibrated where PC5 required it, in margins (negative: the restriction
loses more benefit than its control); diamonds: the mean; right: the share of runs called equivalent. A
question meets G8 if a planting moves the mean past the margin and is called equivalent in at most 10%
of 100 runs.
**d**, Simulated studies of the four questions, with standard errors at 0.5 to 4 times the discovery
screen's: the share of studies with at least one wrong decision, under the registered rule (simultaneous
98.75% intervals; *t* intervals with placebo calibration for RQ2 and RQ3) and under ordinary 95%
intervals.
**e**, PC5: block placebos (restrictions built from papers that are not restricted, with the real one's
block sizes and term frequencies), 40 runs per case: the mean placebo contrast as a share of the
margin, with the independent control of Amendment 3 (open) and the frequency-matched control F of
Amendment 4 (filled). Amendment 4's criterion is 10% at most. RQ3 stayed above it, so its contrast is
calibrated by its placebos (Amendment 6); after the outside review, every RQ2 and RQ3 contrast is.
