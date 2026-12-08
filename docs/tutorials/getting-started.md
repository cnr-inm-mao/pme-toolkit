# Tutorial 01 — Your first PME model

Use PME-toolkit to replace a high-dimensional parametric design space with
a smaller set of coordinates that captures the dominant geometric variability
and retains an analytical mapping to the original design variables.

This tutorial runs the published RAE2822 benchmark using the standard PME
workflow. No new parameterization or aerodynamic simulation is required:
the construction dataset is archived on [Zenodo](https://doi.org/10.5281/zenodo.18958555).

## 1. Install the released implementation

```bash
git clone https://github.com/cnr-inm-mao/pme-toolkit.git
cd pme-toolkit
git switch --detach v1.3.0
python -m pip install -e ./python
```

For MATLAB, use the same checkout and add the source directory to the path:

```matlab
addpath(genpath("matlab/src"));
```

## 2. Run the RAE2822 PME benchmark

Python:

```bash
pme-run benchmarks/standard/pme/airfoil/case.json
```

MATLAB:

```matlab
run_pme("benchmarks/standard/pme/airfoil/case.json");
```

The runner retrieves the archived dataset if necessary. The case uses 20
native variables, geometric observations at 129 surface points and a confidence
index of 0.95. The published database has 16,385 configurations; the documented
PME filtering retains 8,516 construction designs.

## 3. Interpret the reduced space

The recorded full-dataset regression reports five retained coordinates and
95.1777828647% geometric variance for this configuration. Inspect the
generated report and model under the case's results directory. The reduced
coordinates describe dominant geometric variation; the model also stores
the native-variable components needed to backmap to the original 20 variables.

These results are documented in the [full regression](../zenodo-regression.md).
They are not a new experiment run specifically for this page.

## 4. What makes this a parametric embedding?

A reduced coordinate vector can be converted into native design variables
using the fitted PME model. Those variables can then be supplied to the
original parameterizer in a design workflow. See [Backmapping](../backmapping.md)
for the runner and configuration details.

[Tutorial 02](rae2822.md) makes this property explicit using a self-contained
six-variable educational RAE2822 parameterization. It demonstrates why, for
an affine parameterizer, the retained geometric variability is recovered
exactly by regenerating geometry from the backmapped variables.
