# A Unifying LP Framework for Secretaries with Predictions

This repository contains the code for reproducing two computations in the paper's appendix. The first bounds the success term $S_m$ used in the proof of Lemma 11, where $m$ is the number of high candidates. The second verifies the dual certificate for the impossibility result in Lemma 12 at $n=500$.

## Reproduce the results

From the repository root, run the following commands with Python 3.8 or later. Both scripts use the standard library and print their results to the terminal.

```sh
python3 instance_prediction_robustness_s_m.py
python3 instance_prediction_impossibility.py
```

Add `--show-values` to the first command to print all 139 finite values of $S_m$.

To run both checks in Jupyter, open [verify_appendix.ipynb](verify_appendix.ipynb) from the repository root, select a Python 3.8 or later kernel, and run all cells. The notebook displays both outputs and writes [output/appendix_verification_results.md](output/appendix_verification_results.md) after both checks pass.

## Appendix computations

- **Appendix C.2.3, proof of Lemma 11.** [instance_prediction_robustness_s_m.py](instance_prediction_robustness_s_m.py) evaluates the recurrence from Lemma 46 for $1 \leq m \leq 139$ using the thresholds in Table 1. The minimum in this range occurs at $m=5$, with $S_5 \approx 0.306076433108426$. For $m \geq 140$, the script evaluates the monotone lower bound from Lemma 45 at $m=140$, using a rational lower bound for the logarithm. This gives a tail lower bound of approximately $0.307181280446119$. Together, the checks certify $S_m > 0.30607$ for every $m \geq 1$, which implies the $S_m > 0.306$ bound in Lemma 44.
- **Appendix C.3, proof of Lemma 12.** [instance_prediction_impossibility.py](instance_prediction_impossibility.py) constructs the dual solution for Table 2 at $n=500$ and checks all 12,200 state constraints. Its objective is approximately $0.306967727321198$, and the exact objective $U$ satisfies $U < 0.306968 < 0.307$.

Both verifiers use exact rational arithmetic for the certificate checks. Decimal approximations are for display.
