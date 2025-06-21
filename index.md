# ChemGED

ChemGED is a Python package for enabling the appoximate graph edit distance (GED) computation between
chemicals. Normally, GED is a NP-hard problem, but ChemGED uses heuristics to approximate the GED in
a reasonable time.

```python
from chemged import ApproximateChemicalGED, UniformElementCostMatrix

ged_calc = ApproximateChemicalGED(cost_matrix=UniformElementCostMatrix())

# Compute the approximate GED
ged = ged_calc.compute_ged("CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O", "CC(=O)Nc1ccc(O)cc1")
print(f"Approximate GED: {ged}")
>>> Approximate GED: 12.0
```

# Contents:

* [Installation](installation.md)
  * [From source](installation.md#from-source)
* [Chemical Graph Attributes](chemical_graph_attributes.md)
* [Custom Cost Matrices](custom_cost_matrix.md)
  * [Creating a Custom Cost Matrix](custom_cost_matrix.md#creating-a-custom-cost-matrix)
  * [Example: Custom Cost Matrix to Ignore Halogen Swaps](custom_cost_matrix.md#example-custom-cost-matrix-to-ignore-halogen-swaps)
  * [Using Your Custom Cost Matrix](custom_cost_matrix.md#using-your-custom-cost-matrix)
  * [Tips for Implementing Custom Cost Matrices](custom_cost_matrix.md#tips-for-implementing-custom-cost-matrices)
  * [References](custom_cost_matrix.md#references)
* [API Reference](api.md)
  * [ApproximateChemicalGED](api.md#approximatechemicalged)
  * [ChemicalGEDCostMatrix](api.md#chemicalgedcostmatrix)
  * [UniformElementCostMatrix](api.md#uniformelementcostmatrix)
* [Contributing Guidelines](contributing.md)
  * [Setting Up Development Environment](contributing.md#setting-up-development-environment)
  * [Development Workflow](contributing.md#development-workflow)
  * [Coding Standards](contributing.md#coding-standards)
  * [Commit Message Guidelines](contributing.md#commit-message-guidelines)
  * [Pull Request Process](contributing.md#pull-request-process)
  * [Reporting Bugs](contributing.md#reporting-bugs)
  * [Feature Requests](contributing.md#feature-requests)
  * [Questions?](contributing.md#questions)

## Indices and tables

* [Index](genindex.md)
* [Module Index](py-modindex.md)
* [Search Page](search.md)
