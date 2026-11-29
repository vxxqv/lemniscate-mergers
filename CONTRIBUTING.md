# Contributing

## Check a change

Use Python 3.12 and the pinned dependencies from the repository root.

```sh
python -m pip install -r requirements.txt
python tests/check_mathematics.py
git diff --exit-code -- records/orthogonal_checks.json
```

For a change to a checked calculation, describe the mathematical invariant or
numerical tolerance you expect to hold and show the result of the check.

## Reproduce an experiment

Write fresh results under `computations/reproduction-*`. Record the polynomial
parameters, precision, and dependency versions so someone else can rerun the
case. See the [reproduction commands and archive](README.md#reproduce).

## Report a problem

Include the commit or release, Python version, exact command, expected result
and observed result. For a reproducibility report, include the smallest input
that shows the discrepancy. See the [security policy](SECURITY.md) for private
reporting.
