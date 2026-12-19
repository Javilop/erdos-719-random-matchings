# Exact checks

Run `python3 -B checks/verify.py` from the repository root with Python 3.11 or later. The program fails on a mismatch with [counts.txt](counts.txt). It also runs under `python3 -BO`. The comparisons in the code do not rely on Python assertions.

- [bounds.py](bounds.py) implements the integer enclosures in Section 13. For each of six integral comparisons the lower numerator divided by the common denominator is strictly above the target. For the first four, the preceding integer gives an upper bound strictly below the target. This last test concerns the estimate alone.
- [paths.py](paths.py) enumerates short histories of the process in Section 3, keeping zero-action steps, singleton edge choices and vertex discards distinct. It checks the changes of law, path weights, load drift, auxiliary comparison, moments and excess charge. It also checks that five intentional alterations are detected. These omit discard events, miscompute the survival denominator, skip the update on an empty step, omit the change of law or set the local jump parameter to zero.
- [examples.py](examples.py) covers the cyclic and six-colour templates, the two complete families sharing one triple, and rational substitutions in Section 9.

Only the strict lower comparisons in [bounds.py](bounds.py) enter the numerical cutoffs in the paper. All analytic inequalities are proved in the [article](../paper.pdf).
