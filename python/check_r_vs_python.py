"""
Check that the R and Python toolkits give the same answers.
Run after both:  python python/check_r_vs_python.py
"""
import sys

import numpy as np
import pandas as pd

pairs = [("results/R_cv_by_fold.csv", "results/py_cv_by_fold.csv", ["trait", "model", "rep", "fold"]),
         ("results/R_leave_one_subpop_out.csv", "results/py_leave_one_subpop_out.csv",
          ["trait", "model", "predicted_subpopulation"])]
ok = True
for r_file, py_file, keys in pairs:
    r = pd.read_csv(r_file).sort_values(keys).reset_index(drop=True)
    py = pd.read_csv(py_file).sort_values(keys).reset_index(drop=True)
    same_keys = r[keys].astype(str).equals(py[keys].astype(str))
    diff = np.abs(r[["predictive_ability", "prediction_accuracy"]].to_numpy()
                  - py[["predictive_ability", "prediction_accuracy"]].to_numpy()).max()
    print(f"{r_file.split('/')[-1].replace('R_', ''):28s} same rows: {same_keys}   max difference: {diff:.2e}")
    ok &= same_keys and diff < 1e-3

print("R and Python agree." if ok else "R and Python DISAGREE.")
sys.exit(0 if ok else 1)
