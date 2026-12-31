# Focal stroke, plasticity and therapy on a human connectome

Neuroplasticity, Assignment 12.

This repository simulates a focal lesion on an 80 region Human Connectome Project connectome, then follows spontaneous plasticity and a therapy condition with graph measures over time.

## Wilson Cowan network

Each of the 80 regions is one Wilson Cowan unit. Region $i$ has an excitatory population $E_i$ and an inhibitory population $I_i$, both kept in $[0, 1]$. The structural weight $C_{ij}$ is the input from region $j$ to region $i$. There are no conduction delays. The equations follow the neurolib Wilson–Cowan model, with a separate inhibitory weight $w_i$ in each region:

$$
\tau_E \frac{dE_i}{dt}
= -E_i + (1 - E_i)\, S\!\left(c_{EE} E_i - w_i I_i + G \sum_j C_{ij} E_j + P_i\right) + \xi^E_i
$$

$$
\tau_I \frac{dI_i}{dt}
= -I_i + (1 - I_i)\, S\!\left(c_{EI} E_i - c_{II} I_i\right) + \xi^I_i
$$

$$
S(x) = \frac{1}{1 + e^{-a(x - \mu)}}
$$

$G$ is the global coupling and $P_i$ is the external drive. At rest, $P_i = P_0$. The noise $\xi$ is an independent Ornstein Uhlenbeck process in each population:

$$
d\xi = -\frac{\xi}{\tau_{ou}}\,dt + \sigma\, dW
$$

During the integration, each region also adjusts its own inhibition:

$$
\frac{dw_i}{dt} = \eta_h\, I_i\,(E_i - \rho), \qquad w_i \ge 0
$$

| Symbol | Value | Meaning |
|---|---|---|
| $\tau_E$, $\tau_I$ | 2.5 ms, 3.75 ms | excitatory and inhibitory time constants |
| $c_{EE}$, $c_{EI}$, $c_{II}$ | 16, 15, 3 | local coupling |
| $w_i$ at the start | 12 | inhibitory weight, then plastic |
| $a$, $\mu$ | 1.5, 3.0 | gain and threshold of $S$ |
| $\tau_{ou}$, $\sigma$ | 5 ms, 0.01 | noise time constant and intensity |
| $P_0$ | 1.0 | background input |
| $G$ | 1.5 | chosen by the Stage 1 sweep |
| $\rho$ | 0.15 | homeostatic set point |
| $\eta_h$ | 0.05 / ms, then 0.005 / ms | burn in, then recovery |

## Integration

The network is integrated with Euler–Maruyama at $\Delta t = 0.1$ ms. One step uses the current state to form the inputs and the derivatives, updates inhibition, then updates the populations and the noise:

$$
\begin{aligned}
x^E_i &= c_{EE} E_i - w_i I_i + G \sum_j C_{ij} E_j + P_i \\
x^I_i &= c_{EI} E_i - c_{II} I_i \\
\dot E_i &= \frac{-E_i + (1 - E_i)\,S(x^E_i) + \xi^E_i}{\tau_E} \\
\dot I_i &= \frac{-I_i + (1 - I_i)\,S(x^I_i) + \xi^I_i}{\tau_I}
\end{aligned}
$$

$$
\begin{aligned}
w_i &\leftarrow \max\!\big(w_i + \Delta t\, \eta_h\, I_i\,(E_i - \rho),\; 0\big) \\
E_i &\leftarrow \mathrm{clip}\!\big(E_i + \Delta t\, \dot E_i,\; 0,\; 1\big) \\
I_i &\leftarrow \mathrm{clip}\!\big(I_i + \Delta t\, \dot I_i,\; 0,\; 1\big) \\
\xi &\leftarrow \xi - \xi\,\frac{\Delta t}{\tau_{ou}} + \sigma \sqrt{\Delta t}\,\mathcal{N}(0,1)
\end{aligned}
$$

Excitatory activity is then averaged into 10 ms bins. Functional connectivity is the Pearson correlation of those bins over a rest period.

## Setup

Python 3.11.

```text
py -3.11 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
```

## Stage 0 check

From the repository root:

```text
.venv\Scripts\python scripts\check_data.py
```

The check prints the connectome shape and the number of empirical functional connectivity matrices. It should report an 80 by 80 connectome and 7 matrices.

## Stage 1 healthy baseline

From the repository root:

```text
.venv\Scripts\python scripts\calibrate.py
```

The script sweeps global coupling, equilibrates the healthy network, and saves `results/calibration/baseline.npz`. It also writes Figure 1 to `docs/figures/figure1_calibration.png`. The run chooses `G = 1.5`, with a fit of 0.707 to the empirical functional connectivity.

## Stage 2 lesion and spontaneous plasticity

From the repository root, after Stage 1:

```text
.venv\Scripts\python scripts\stage2.py
```

The script loads the healthy baseline, lesions Precentral_L, and runs the healthy, frozen, homeostasis only and spontaneous arms for one seed. It writes the metric table, the frozen and healthy noise floors, and Figure 2.

## Stage 3 therapy

```text
.venv\Scripts\python scripts\stage3.py
```

The script lesions Precentral_L and runs homeostasis only, spontaneous recovery, therapy and sham for one seed. Therapy applies a zero mean drive to the five strongest neighbours of the lesion. Sham applies the same drive to five other regions. The script writes Figure 3 and Figure 4.

## Stage 4 full grid

From the repository root, after Stage 1:

```text
.venv\Scripts\python scripts\stage4.py
```

The script runs all six arms at the three lesion sites (Precentral_L, Precuneus_R and Heschl_L) for five seeds. Every seed starts from the same Stage 1 baseline and sets its own noise and sham regions. The healthy arm is simulated once per seed and scored on each site's 79 surviving regions. Graph metrics are computed at 10, 15 and 20 percent density.

Runs are spread over 8 workers; `--workers 4` changes that. Each finished run is saved in `results/stage4/runs/`, so rerunning the command after an interruption continues with the missing runs. `--summarize-only` rebuilds the tables from saved runs.

| File in `results/stage4/` | Contents |
|---|---|
| `stage4_metrics.csv` | every metric for each site, arm, seed, cycle and density |
| `stage4_summary.csv` | mean and standard deviation across seeds |
| `stage4_noise.csv` | noise floor from the frozen and healthy arms |
| `stage4_contrasts.csv` | paired within seed differences at the last cycle |
| `stage4_centrality.csv` | node strength and its change from the baseline at the last cycle |

## Figures

```text
.venv\Scripts\python scripts\figures.py
```

This regenerates Figures 1 to 5 and a supplementary density figure from the saved Stage 1 and Stage 4 results. Figures are written to `docs/figures/` and copied to `results/figures/`.

## Stage 5 report

The report is `report/report.md`, with the figures it uses in `report/figures/`. After Stage 1 and Stage 4 have been run and the figures regenerated.


## Layout

- `config/experiment.yaml`  every model and protocol parameter
- `scripts/`  one script per stage
- `results/`  generated outputs, not stored in git
- `docs/`  plan, methodology and pilot notes
- `report/`  the assignment report
