---
title: "Focal stroke, plasticity and therapy on a human connectome"
subtitle: "Neuroplasticity, Assignment 12"
date: "31 December 2026"
---

# Aim

This assignment asks for a simulated brain connectome, a focal stroke lesion, spontaneous plasticity, graph measures over time, and a therapy condition that acts together with that plasticity. The model built here does those five things on an 80 region cortical connectome from the Human Connectome Project.

Three questions were fixed before the main runs.

- **H1.** A lesion lowers the similarity of fast activity functional connectivity to the healthy pattern, and lowers left right (homotopic) connectivity. The drop is larger for a hub lesion than for a peripheral lesion. Modularity is reported without a predicted direction.
- **H2.** Inhibitory homeostasis restores firing rates and restores functional connectivity only partly. Hebbian remapping does not restore connectivity beyond homeostasis, because the lost structural input is not regrown.
- **H3.** Therapy raises the structural weight inside the target network relative to sham stimulation, and does not raise resting functional connectivity inside that network above sham.

The reported connectivity is the correlation of fast simulated activity. It is not a model of fMRI. A BOLD transformation of the same activity was tried during design and is recorded as a limitation.

# Methods

## Connectome

The structural matrix is the `hcp` dataset shipped with neurolib 0.6.2. It contains 80 cortical regions of the AAL2 atlas, ordered as left right pairs, averaged over 7 subjects. The matrix is symmetric, dense, and scaled to a maximum weight of 1. Every pair of regions has a nonzero weight, so a neighbour is defined by connection strength. The structural matrix correlates 0.343 with the mean empirical functional connectivity of the same 7 subjects. That value is the baseline a dynamical model has to beat.

## Node dynamics

Each region is one Wilson Cowan unit with an excitatory population \(E_i\) and an inhibitory population \(I_i\), both kept in \([0, 1]\):

$$
\tau_E \frac{dE_i}{dt} = -E_i + (1-E_i)\,S\!\left(c_{EE}E_i - w_i I_i + G\sum_j C_{ij}E_j + P_i\right) + \xi^E_i
$$

$$
\tau_I \frac{dI_i}{dt} = -I_i + (1-I_i)\,S\!\left(c_{EI}E_i - c_{II}I_i\right) + \xi^I_i
$$

$$
S(x) = \frac{1}{1+e^{-a(x-\mu)}}
$$

\(C_{ij}\) is the input from region \(j\) to region \(i\), \(G\) is the global coupling, and \(P_i\) is the external drive. At rest, \(P_i = 1\). The noise \(\xi\) is an Ornstein Uhlenbeck process with time constant 5 ms and intensity 0.01. The local parameters are the neurolib defaults: \(\tau_E = 2.5\) ms, \(\tau_I = 3.75\) ms, \(c_{EE} = 16\), \(c_{EI} = 15\), \(c_{II} = 3\), initial \(w_i = 12\), gain 1.5 and threshold 3.0. There are no conduction delays. Integration is Euler Maruyama with a 0.1 ms step. With these values each region oscillates at about 55 Hz, and the oscillation remains when the noise is switched off.

Excitatory activity is averaged into 10 ms bins. Functional connectivity is the Pearson correlation of those bins over a rest period. Connectivity used for scoring is taken from rest, never from a therapy session.

## Plasticity

Each region adjusts its own inhibition toward a set point:

$$
\frac{dw_i}{dt} = \eta_h\, I_i\,(E_i - \rho), \qquad w_i \ge 0
$$

with \(\rho = 0.15\). Because the regions oscillate and the rule is weighted by \(I_i\), the time averaged activity settles near 0.10. Burn in uses \(\eta_h = 0.05\) per ms for 60 s. Recovery uses \(\eta_h = 0.005\) per ms. The rule is local: it does not know which connections were lost.

After each 30 s epoch, a Hebbian rule redistributes each region's inputs and a decay term pulls every weight back toward an anatomical scaffold \(S\):

$$
C_{ij} \leftarrow \mathrm{clip}\!\Big(C_{ij}\,[1 + \eta_c(r_{ij}-\bar r_i)] - \lambda(C_{ij}-S_{ij}),\; 0,\; \kappa S_{ij}\Big)
$$

\(\bar r_i\) is the correlation of region \(i\) with its inputs, weighted by the current weights. The rates are \(\eta_c = \lambda = 0.05\), and \(\kappa = 1.5\). Before any lesion, \(S\) is the healthy anatomical matrix. After a lesion, \(S\) is the lesioned anatomical matrix, so the lost connections are not a target of recovery. A weight cannot exceed 1.5 times its scaffold value. The rule moves existing input. It does not regrow a deleted connection.

A healthy network was equilibrated for 120 epochs before any lesion. The settled state was accepted only if, over the second 60 epochs, the relative change in individual weights and the change in total weight were both at most 1 percent, and the functional connectivity at the end of that window correlated at least 0.99 with the connectivity at the start of it.

## Calibration

Global coupling was swept from 0.5 to 4.0 in steps of 0.5. At each value the healthy connectome was burned in and then run for 60 s of rest. The chosen \(G\) was the value with the highest correlation between simulated and empirical functional connectivity. The acceptance threshold was 0.6. The lesion results were not used to choose \(G\).

## Lesion

Three sites were chosen from structural strength. Precentral_L (index 0) is the primary motor site and the site used for the therapy figures. Precuneus_R (index 65) is the strongest hub. Heschl_L (index 68) is a peripheral region.

A lesion sets every connection of the chosen region to zero and holds that region's activity at zero with a drive of \(-100\). Neighbours are also weakened, in proportion to how strongly they were connected to the lesioned region. With diaschisis \(\delta = 0.5\),

$$
s_j = 1 - \delta\,\frac{C^0_{jk}}{\max_l C^0_{lk}},
$$

and each surviving connection is multiplied by \(s_i s_j\). The strongest neighbour loses half of each of its connections. Regions with a negligible connection to the lesion are almost unchanged.

The target network is the five surviving regions with the strongest healthy anatomical connection to the lesioned region.

| Site | Target network |
|---|---|
| Precentral_L | Postcentral_L, Frontal_Mid_2_L, Frontal_Inf_Oper_L, Frontal_Sup_2_L, Supp_Motor_Area_R |
| Precuneus_R | Precuneus_L, Cuneus_R, Cingulate_Mid_R, Calcarine_R, Parietal_Sup_R |
| Heschl_L | Temporal_Sup_L, Rolandic_Oper_L, Insula_L, Postcentral_L, SupraMarginal_L |

## Therapy and sham

Therapy is a zero mean drive to the five target regions. During a session the added drive is \(+0.5\) for one second and \(-0.5\) for the next, so the session does not raise the average input. The shared timing makes the target regions co fluctuate, and the Hebbian rule sees that co fluctuation. Sham applies the same drive, on the same schedule, to five surviving regions outside the target network, drawn once per seed.

Epochs come in cycles of four: one session or rest, one washout rest, and two measured rests. The two measured rests are pooled into 60 s. Forty epochs give 10 cycles. Arms without stimulation follow the same cycle with rest in place of the session.

## Arms

| Arm | Lesion | Homeostasis | Hebbian | Drive |
|---|---|---|---|---|
| Healthy | no | on | on | none |
| Frozen | yes | off | off | none |
| Homeostasis only | yes | on | off | none |
| Spontaneous | yes | on | on | none |
| Therapy | yes | on | on | target network |
| Sham | yes | on | on | five other regions |

All six arms were run at all three sites, for seeds 1 to 5. Every seed starts from the same equilibrated baseline. The seed sets the simulation noise and the sham regions. The healthy arm is simulated once per seed and scored on each site's 79 surviving regions. That is 80 simulations. Raw activity traces were not stored. Functional connectivity, weights and metric tables were stored.

## Graph measures

Graphs are built from rest connectivity over the 79 surviving regions. The lesioned region is also removed from the healthy baseline, so every comparison uses the same node set. Negative correlations are set to zero, and the strongest 15 percent of edges are kept. The same measures were repeated at 10 and 20 percent.

| Measure | Definition |
|---|---|
| FC similarity | Correlation between current and baseline connectivity over the surviving pairs |
| Homotopic FC | Mean connectivity of the intact left–right pairs |
| Modularity | Weighted Louvain, mean of 20 runs |
| Clustering | Mean clustering coefficient of the binary graph |
| Efficiency | Global efficiency of the binary graph |
| Betweenness | Mean betweenness of the binary graph |
| Participation | Mean participation coefficient, relative to the healthy baseline modules |
| Strength | Sum of a region's positive connectivity, without thresholding |
| Strength rank | Spearman correlation of regional strength with the healthy baseline |
| Target FC and weight | Mean connectivity and summed weight among the five target regions |
| Target rate and inhibition | Mean activity and mean inhibitory weight of the target regions |

## Analysis

Results are the mean and standard deviation across the five seeds. Differences between arms are paired within seed, at cycle 10. The noise floor of each measure is the larger of two quantities: the mean, across seeds, of the within run standard deviation of the frozen arm, and the same quantity for the healthy arm. A difference smaller than that floor is reported as no effect. Seeds measure simulation noise. They are not a sample of people, and no population level statistical claim is made.

The primary recovery comparison is spontaneous recovery against the frozen lesion at the motor site, using FC similarity at cycle 10. The therapy comparison is therapy minus sham, and therapy minus spontaneous recovery, on target weight and on resting target FC.

# Results

## Healthy baseline

The coupling sweep selected \(G = 1.5\), with a fit of 0.707 to empirical functional connectivity. The fit was 0.397 at \(G = 0.5\), 0.662 at \(G = 1.0\), 0.692 at \(G = 2.0\), and 0.584 at \(G = 4.0\). From \(G = 1.0\) upward the model beat the structural correlation of 0.343. The mean activity stayed between 0.096 and 0.105 across the sweep, so the choice of \(G\) reflects the connectivity pattern.

After equilibration, the relative change in individual weights over the second 60 epochs was 0.56 percent, and the change in total weight was 0.00 percent. Functional connectivity across that window correlated at 0.991. A further 40 epochs of healthy control stayed at or above 0.990. In the five seed grid, healthy FC similarity on the 79 region sets stayed between 0.989 and 0.993. Figure 1 shows the sweep, the healthy connectivity at \(G = 1.5\), and the equilibration trace.

![Figure 1. Coupling sweep, healthy functional connectivity at G = 1.5, and the equilibration trace.](figures/figure1_calibration.png)

## The lesion

At cycle 10 and 15 percent density, the frozen arm is the lesion with no plasticity. Values below are means across five seeds.

| Site | Healthy FC similarity | Frozen FC similarity | Healthy homotopic FC | Frozen homotopic FC | Healthy target rate | Frozen target rate |
|---|---|---|---|---|---|---|
| Motor | 0.992 | 0.933 | 0.339 | 0.262 | 0.103 | 0.089 |
| Hub | 0.992 | 0.755 | 0.331 | 0.138 | 0.104 | 0.085 |
| Peripheral | 0.992 | 0.955 | 0.349 | 0.315 | 0.104 | 0.092 |

Every lesion lowered FC similarity and homotopic FC in all five seeds, and every drop was larger than the noise floor. The hub lesion produced the largest drop: FC similarity fell by 0.238, against 0.059 at the motor site and 0.037 at the peripheral site. Homotopic FC fell by 0.193 at the hub, 0.077 at the motor site and 0.034 at the peripheral site. Target rate fell at every site. H1 is supported.

Modularity moved in different directions. Relative to the healthy arm, frozen modularity fell by 0.048 at the motor site and rose by 0.076 at the hub. Both changes exceeded the noise floor and had the same sign in all five seeds. At the peripheral site modularity fell by 0.013, which is only slightly above the floor of 0.011, and the sign was not the same in every seed. The hub lesion also raised clustering and global efficiency of the thresholded graph, and it roughly doubled mean betweenness, from 37.5 to 78.2. These thresholded measures are secondary to FC similarity and homotopic FC.

The frozen arm was not perfectly flat. Across the ten cycles, FC similarity in a single frozen run varied by up to 0.017 at the motor site, 0.041 at the hub and 0.014 at the peripheral site. The hub comparison is therefore read against a larger cycle to cycle fluctuation than the motor comparison.

## Spontaneous recovery

Figure 2 shows the motor site. Homeostasis restored the target rate. At cycle 10 the motor target rate was 0.089 in the frozen arm, 0.104 with homeostasis only, and 0.103 in the healthy arm. The same restoration occurred at the hub, from 0.085 to 0.105, and at the peripheral site, from 0.092 to 0.104. In each case the inhibitory weight of the target regions fell.

![Figure 2. Spontaneous recovery at the motor site. Lines are means across five seeds, and bands are one standard deviation.](figures/figure2_recovery.png)

Connectivity recovered only partly. At the motor site, homeostasis raised FC similarity from 0.933 to 0.955, a paired gain of 0.021 in all five seeds, against a noise floor of 0.004. Spontaneous recovery, with the Hebbian rule also on, finished at 0.956. The spontaneous gain over the frozen arm was 0.023, again in all five seeds. The difference between spontaneous recovery and homeostasis alone was 0.001, which is inside the noise floor. Homotopic FC at the motor site rose from 0.262 frozen to 0.294 with homeostasis and 0.296 with spontaneous recovery, and remained below the healthy value of 0.339.

At the hub, homeostasis raised FC similarity from 0.755 to 0.829. Spontaneous recovery finished at 0.823. The spontaneous minus homeostasis difference was \(-0.005\), inside the floor of 0.011. Homotopic FC rose from 0.138 to 0.178 with homeostasis and 0.175 with spontaneous recovery, against 0.331 healthy.

At the peripheral site the frozen FC similarity was already 0.955. Homeostasis alone finished at 0.957, a paired gain of 0.002 that is inside the noise floor of 0.003. Spontaneous recovery finished at 0.961. That gain over homeostasis, 0.004, is above the floor and occurred in four of five seeds. Homotopic FC did rise with homeostasis, from 0.315 to 0.328, and spontaneous recovery finished at 0.331, against 0.349 healthy.

H2 is supported for firing rates at all three sites, and for partial connectivity recovery at the motor and hub sites. Hebbian remapping added no connectivity recovery beyond homeostasis at those two sites. The peripheral site is the exception on the FC similarity comparison: homeostasis alone did not clear the noise floor, and the later spontaneous gain was small.

The Hebbian rule did change weights. Relative to homeostasis alone, spontaneous recovery lowered target network weight by 0.054 at the motor site, 0.042 at the hub and 0.076 at the peripheral site. Homeostasis alone leaves those weights at the lesioned values, 1.919, 0.748 and 1.797. The weight change did not return the target network to its healthy weight, which was 3.333, 2.084 and 3.741.

Most of the rate recovery was already under way at cycle 1, and the connectivity measures were nearly flat after that. At the motor site, frozen FC similarity stayed between 0.933 and 0.938 across the ten cycles, and spontaneous FC similarity stayed between 0.951 and 0.957.

## Therapy

Figure 3 shows the motor site. Therapy raised target network weight across the ten cycles, from 1.930 at cycle 1 to 1.996 at cycle 10. Sham and spontaneous recovery both drifted downward, ending at 1.868 and 1.865. Resting target FC rose over the first cycles in every arm and then stayed together. Target rate recovered in every arm, and the therapy arm settled slightly lower.

![Figure 3. Therapy, sham, spontaneous recovery and homeostasis only at the motor site.](figures/figure3_therapy.png)

At cycle 10, therapy minus sham was:

| Site | Target weight | Seeds higher | Target FC | Target rate |
|---|---|---|---|---|
| Motor | +0.128 | 5 of 5 | \(-0.001\) | \(-0.003\) |
| Hub | +0.078 | 5 of 5 | +0.004 | \(-0.003\) |
| Peripheral | +0.138 | 5 of 5 | \(-0.001\) | \(-0.003\) |

Each weight difference is larger than the noise floor, which is about 0.001 for this measure. Each target FC difference is smaller than the floor, which is about 0.008. Therapy minus spontaneous recovery gave the same pattern: target weight higher by 0.131, 0.079 and 0.142, and target FC unchanged within noise. Whole network FC similarity also stayed within noise of sham at every site.

The target rate after therapy was lower than after sham by 0.003 at every site, and the target inhibitory weight was higher by about 0.23 to 0.26. Both differences exceeded the noise floor and had the same sign in all five seeds. The zero mean drive avoided the larger rate loss seen with a positive drive during design, and a small residual rate difference remained.

H3 is supported at all three sites. Therapy strengthened the weights inside the target network relative to sham. Resting connectivity inside that network stayed at the sham level. The weight change is a change in the model coupling. It is not evidence of behavioural recovery.

## Topology and centrality

At the motor site, spontaneous recovery moved modularity from 0.276 frozen to 0.301, toward the healthy value of 0.324. Global efficiency moved from 0.293 to 0.301, against 0.300 healthy. Clustering stayed near 0.48 to 0.49, below the healthy value of 0.507, and the spontaneous minus frozen clustering difference was inside the noise floor. The strength rank correlation with the healthy baseline rose from 0.901 frozen to 0.927 after spontaneous recovery, and remained below the healthy value of 0.978.

At the hub, modularity was already above the healthy value in the frozen arm, and spontaneous recovery raised it further, from 0.413 to 0.455, against 0.337 healthy. The strength rank correlation fell to 0.577 after the frozen hub lesion and recovered only to 0.703. The hub lesion reordered regional strength much more than the other two lesions.

Figure 4 shows regional strength at the motor site, relative to the healthy baseline. After the frozen lesion, none of the 79 surviving regions had a higher mean strength than at baseline. After spontaneous recovery, 6 regions did, and the largest mean gain was 0.88 in OFCant_R. The five target regions all remained well below baseline. Postcentral_L, for example, had a mean strength gain of \(-15.3\) frozen and \(-10.8\) after spontaneous recovery. Therapy did not restore the target regions' strength. The regions that gained a little strength were outside the target network, and the gains were small compared with the losses.

![Figure 4. Strength change at the last cycle after the motor lesion. The left panel is the target network. The right panel is the ten regions with the largest spontaneous gain.](figures/figure4_centrality.png)

The same pattern held at the other sites. After the hub lesion, spontaneous recovery left 1 of 79 regions with a positive mean strength gain. After the peripheral lesion, 10 regions had a positive mean gain, and the target regions still remained below baseline.

## Site comparison and density

Figure 5 compares the three sites at cycle 10. The upper panels show the lesion and the spontaneous recovery. The lower panels show therapy minus sham and therapy minus spontaneous recovery. The grey band is the noise floor. The therapy weight difference clears that band at every site. The target FC difference stays inside it.

![Figure 5. Lesion site comparison at cycle 10 and 15 percent density.](figures/figure5_sites.png)

FC similarity, homotopic FC, target FC and target weight do not depend on the graph threshold, so their values are the same at 10, 15 and 20 percent density. The thresholded measures kept the direction of the lesion effect at all three densities. Frozen minus healthy modularity stayed negative at the motor and peripheral sites and positive at the hub. Clustering and efficiency kept the same sign as well. Participation did not: at the hub, frozen minus healthy participation was positive at 10 percent and negative at 15 and 20 percent. Figure S1 shows these density checks. The primary topology results in this report are the 15 percent results.

![Figure S1. Density robustness of the thresholded graph measures at cycle 10.](figures/figure_s1_density.png)

At 15 percent density, the healthy baseline graph on the 79 motor regions had 22 isolated nodes, and the frozen motor graph at cycle 10 of seed 1 had 23. Proportional thresholding on this connectivity leaves many regions with no retained edge. Clustering, efficiency, betweenness and participation are therefore measured on a sparse graph, which is one reason modularity was treated as a secondary readout.

# Discussion

The model reproduces the qualitative pattern the assignment asks for. A focal lesion changes the connectivity of the surviving network, the size of that change depends on the lesion site, and a local homeostatic rule restores activity. The hub lesion was the most disruptive, which matches the modelling result that midline and hub lesions change functional connectivity more widely than lesions of primary motor cortex (Alstott et al., 2009). The drop in homotopic connectivity is in the same direction as the loss of interhemispheric integration reported in stroke patients (Siegel et al., 2016).

The recovery is incomplete, and the two plasticity rules do different jobs. Homeostasis lowers inhibition and brings the target rate back to the healthy level. It also recovers part of the connectivity pattern, more so after the larger lesions. The Hebbian rule redistributes weight, and at the motor and hub sites that redistribution did not bring the connectivity pattern closer to the healthy baseline than homeostasis alone. This is the result expected if the lost structural input is not replaced. The peripheral FC similarity gain from the Hebbian rule was small, 0.004, and it does not change that interpretation for the primary motor comparison.

Therapy, as implemented here, is use dependent in the narrow sense that the Hebbian rule strengthens the connections among regions that are driven together. That strengthening is reliable: the target weight was higher than sham in every seed at every site. The resting connectivity of the same regions did not follow. A stronger model weight is therefore not, in this network, a recovery of resting functional connectivity. The therapy arm also ended with a slightly lower target rate and a slightly higher target inhibition than sham. The zero mean drive was chosen because a positive drive left the targets under active at rest during design. The residual difference shows that the session still interacts with homeostasis.

The graph measures add a caution. After the motor lesion, modularity fell and then partly returned, which is the direction reported for patients (Siegel et al., 2018). After the hub lesion, modularity rose. A single modularity change cannot be read as recovery without the lesion site and the healthy reference. Centrality tells a similar story. Strength fell almost everywhere, the target network did not regain its healthy strength, and the few regions that gained strength were not the anatomical neighbours of the lesion.

Patient recovery unfolds over weeks and months, with behaviour as the endpoint. The epochs in this model are not days, and the model has no behaviour. The comparison with patients is limited to the direction of the acute connectivity change and to the observation that recovery of network measures can be partial.

# Limitations

- The connectome is a 7 subject cortical average. Subcortical regions, where many strokes occur, are absent.
- A lesion is one atlas region plus a graded weakening of its neighbours. It is not a vascular territory.
- There are no conduction delays. The reported connectivity is fast-activity connectivity. Empirical connectivity is BOLD connectivity. In a design pilot, a Balloon–Windkessel transformation of this model fitted empirical connectivity at 0.37, against 0.34 for the structural matrix, so BOLD connectivity is not reported.
- The healthy regime is a 55 Hz limit cycle. The 10 ms correlations therefore partly reflect oscillation phase.
- Plasticity is accelerated, and time is counted in epochs.
- The decay toward anatomy is a modelling choice that keeps the healthy network settled. It is not a measured biological time constant.
- All seeds start from one equilibrated baseline. The seed variation is simulation noise.
- Therapy is an abstract drive. There is no task, no performance measure, and no comparison with patient data.
- Thresholded graphs at 15 percent density contain many isolated nodes, so the thresholded measures should be read together with the unthresholded connectivity measures.
- The hypotheses were written after design pilots. They are predictions for the runs reported here, and those pilots are not part of the reported sample.

# References

Alstott J, Breakspear M, Hagmann P, Cammoun L, Sporns O. Modeling the impact of lesions in the human brain. *PLoS Computational Biology*. 2009;5(6):e1000408.

Cakan C, Jajcay N, Obermayer K. neurolib: a simulation framework for whole-brain neural mass modeling. *Cognitive Computation*. 2021. doi:10.1007/s12559-021-09931-9.

Hellyer PJ, Jachs B, Clopath C, Leech R. Local inhibitory plasticity tunes macroscopic brain dynamics and allows the emergence of functional brain networks. *NeuroImage*. 2016;124:85–95.

Páscoa dos Santos F, Verschure PFMJ. Excitatory-inhibitory homeostasis and diaschisis: tying the local and global scales in the post-stroke cortex. *Frontiers in Systems Neuroscience*. 2022;15:806544.

Rolls ET, Joliot M, Tzourio-Mazoyer N. Implementation of a new parcellation of the orbitofrontal cortex in the automated anatomical labeling atlas. *NeuroImage*. 2015;122:1–5.

Rubinov M, Sporns O. Complex network measures of brain connectivity: uses and interpretations. *NeuroImage*. 2010;52(3):1059–1069.

Siegel JS, Ramsey LE, Snyder AZ, et al. Disruptions of network connectivity predict impairment in multiple behavioral domains after stroke. *Proceedings of the National Academy of Sciences*. 2016;113(30):E4367–E4376.

Siegel JS, Seitzman BA, Ramsey LE, et al. Re-emergence of modular brain networks in stroke recovery. *Cortex*. 2018;101:44–59.

Van Essen DC, Smith SM, Barch DM, et al. The WU-Minn Human Connectome Project: an overview. *NeuroImage*. 2013;80:62–79.

Vattikonda A, Surampudi BR, Banerjee A, Deco G, Roy D. Does the regulation of local excitation–inhibition balance aid in recovery of functional connectivity? A computational account. *NeuroImage*. 2016;136:57–67.

Vogels TP, Sprekeler H, Zenke F, Clopath C, Gerstner W. Inhibitory plasticity balances excitation and inhibition in sensory pathways and memory networks. *Science*. 2011;334(6062):1569–1573.

Wilson HR, Cowan JD. Excitatory and inhibitory interactions in localized populations of model neurons. *Biophysical Journal*. 1972;12(1):1–24.
