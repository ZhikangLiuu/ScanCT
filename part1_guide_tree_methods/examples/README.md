# Part 1 — runnable demo

`demo_wiring.py` is a **zero-dependency** illustration of how Part 1 fits together. It does **not**
use any real data and does **not** need the GUIDE binary.

```bash
python demo_wiring.py
```

It fabricates a tiny synthetic train/test fold, computes a random-forest probability (a real
`RandomForestClassifier` if scikit-learn is importable, otherwise a deterministic stand-in so it
still runs on a bare Python), injects that probability as a predictor, and writes the
GUIDE description file (`train.dsc`) and `input.txt` that the real pipeline feeds to GUIDE.

Output is written to `_demo_out/` (git-ignored). The point is to make the **data shapes and the
stage-to-stage wiring** concrete:

```
train.csv   # patient_id, features, ADT marker (+/-), rf_prob (injected), Y
test.csv    # held-out fold the real pred.R is applied to
train.dsc   # GUIDE column-type description
input.txt   # GUIDE control file (logistic tree, option 7)
```

See [`../README.md`](../README.md) for the full pipeline.
