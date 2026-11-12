# Development-only utilities

These scripts are not used by `build.sh`, `run.sh`, or the caller. They contain no reference sequences or annotations. Run them from the original writable `work/` directory, where the supplied scorer is `../score.py` and the permitted development set is `../dev/mini/`.

The scripts read that development set for evaluation and generate temporary outputs in the current working directory, outside `genecaller/`. For example:

```
python3 genecaller/development/evaluate.py validation
python3 genecaller/development/make_synthetic.py
python3 genecaller/development/fix_synthetic.py
OPENBLAS_NUM_THREADS=1 python3 genecaller/development/highgc_stress.py
python3 genecaller/development/evaluate_synthetic.py validation_synthetic
python3 genecaller/development/verify_integrity.py
python3 genecaller/development/performance_check.py
```

`make_synthetic.py` cuts and reverses development sequences, and creates artificial codon-usage and stop-reassignment variants. `fix_synthetic.py` restores boundary codons and excludes genes damaged by changes in overlapping frames. `highgc_stress.py` generates stronger third-position GC bias and additional mixtures. These are stress tests, not independent biological validation genomes and not inference-time data.

`evaluate.py` imports the supplied official scorer. The other evaluation utilities do the same. The `diagnose.py` and `short_diagnose.py` scripts produce local error summaries; their outputs are not shipped. `tune_parameters.py` records a small hyperparameter sweep as `tuning.csv`. Earlier commands used copies of these scripts directly in `work/`; the retained copies here make their contents reviewable.
