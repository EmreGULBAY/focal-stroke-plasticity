# Focal stroke, plasticity and therapy on a human connectome

Neuroplasticity, Assignment 12.

This repository simulates a focal lesion on an 80 region Human Connectome Project connectome, then follows spontaneous plasticity and a therapy condition with graph measures over time.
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

## Layout

- `config/experiment.yaml` — every model and protocol parameter
- `scripts/` — one script per stage
- `results/` — generated outputs, not stored in git
- `docs/` — plan, methodology and pilot notes
- `report/` — the assignment report

Later stages add the simulator, the lesion runs and the figures. They are not in this first slice.
