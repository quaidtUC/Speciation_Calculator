# Project Breakdown: A Non-Coder's Guide

This document explains the design decisions behind this repository -- not the chemistry, but the *engineering* principles that went into building it. If you built this project and a hiring manager asks "why did you structure it this way?", this guide gives you the vocabulary and reasoning to answer confidently.

---

## Why not just one big script?

The original version of this project was a single 1,000-line Python file. It worked, but imagine opening a 1,000-line recipe that covers shopping, prep, cooking, plating, and cleanup all in one scroll. You *can* follow it, but finding the part about making the sauce means hunting through the whole thing.

In software, this is called a **monolith** -- everything piled into one place. The opposite approach is to split the code into **modules** (separate files), each handling one job. This project is split like this:

| File | What it does | Analogy |
|------|-------------|---------|
| `config.py` | Stores all the numbers and settings | The recipe's ingredient list |
| `thermodynamics.py` | Computes which zinc species exist in solution | Calculating how ingredients react |
| `solver.py` | Finds the free ligand concentration | Solving for the unknown in a balanced equation |
| `kinetics.py` | Predicts rate constants from the species populations | Turning concentrations into observable rates |
| `plotting.py` | Makes all the figures | Plating the dish |
| `runner.py` | Orchestrates everything in order | The head chef calling out steps |

The benefit is that anyone reading the code can go straight to the piece they care about. A reviewer doesn't have to read 1,000 lines to understand the thermodynamics -- they open `thermodynamics.py` and see 50 clear lines.

This principle is called **separation of concerns**: each file has one job and does it well.

---

## What is a "package"?

You'll notice a folder called `speciation/` that contains all the module files. In Python, a folder with an `__init__.py` file inside it becomes a **package** -- a bundle of related code that other scripts can import from.

Instead of copying the same function into five different files, you write it once in the package and import it wherever you need it:

```python
from speciation.solver import solve_free_ligand
```

This is like having a shared toolbox instead of buying a separate screwdriver for every room in the house.

---

## Why are there two "run" scripts?

The project has two entry points:

- `run_model.py` -- runs the model with the published thermodynamic constants
- `run_corrected.py` -- runs the same model with ionic-strength corrections

The original version had two nearly identical 1,000-line files -- one for each configuration. That's a problem: if you find a bug and fix it in one file, you have to remember to fix it in the other. Software engineers call this **code duplication**, and it's one of the most common sources of bugs.

The refactored version solves this by having one shared codebase (the `speciation/` package) and two small entry scripts that differ only in their settings. `run_corrected.py` is just 15 lines -- it imports the default configuration, changes three values, and calls the same model. If you fix a bug in the model, both entry points get the fix automatically.

---

## What are tests, and why do they matter?

The `tests/` folder contains code that *checks* the model code. For example, one test verifies that all 10 species fractions always add up to exactly 1.0 (because 100% of the zinc has to be *somewhere*). Another test checks that the mass-balance solver actually finds a solution where the equation balances to zero.

The tool that runs these checks is called **pytest**. You run it with:

```bash
python -m pytest tests/ -v
```

and it reports which checks passed and which failed. This is called **automated testing**, and it serves two purposes:

1. **Catching regressions** -- if you change the code and accidentally break something, the tests will catch it immediately instead of letting a subtle bug hide in your results.

2. **Documenting behavior** -- the tests are executable examples of what the code is supposed to do. A reader can look at `test_fractions_sum_to_one` and immediately understand a fundamental property of the model.

The regression test at the bottom of `test_kinetics.py` is especially important: it checks specific numerical outputs (like k_spec = 291.6 at 15:1) against known-good values. If a code change shifts these numbers, the test fails and forces you to investigate whether the change was intentional or a bug.

For scientific computing, tests are what distinguish "I ran it and it looked right" from "I can prove it's right, and it will stay right."

---

## What is `.gitignore`?

Git (the version control system that tracks changes to your code) will try to track every file in the project. But some files shouldn't be shared:

- **Generated outputs** (CSV files, figures) -- these can be recreated by running the code
- **Virtual environments** (`.venv/`) -- these are hundreds of megabytes of installed libraries specific to your machine
- **IDE settings** (`.idea/`, `.vscode/`) -- these are personal editor preferences

The `.gitignore` file tells Git to pretend these files don't exist. This keeps the repository small and focused on the actual source code. When someone clones your project, they regenerate the outputs by running the code themselves, which also serves as proof that the code works.

---

## What is `requirements.txt`?

Python projects depend on external libraries (in this case: numpy for math, pandas for data tables, matplotlib for plotting). The `requirements.txt` file lists these dependencies so that anyone can reproduce your environment:

```bash
pip install -r requirements.txt
```

This is the equivalent of listing "you'll need a stand mixer and a candy thermometer" at the top of a recipe. Without it, someone cloning your project would have to guess which libraries to install.

The version numbers (like `numpy>=1.24`) ensure that someone installing in the future gets a compatible version. Without this, a breaking change in a library could silently break your code.

---

## What is `LICENSE`?

The LICENSE file tells people what they're allowed to do with your code. This project uses the **MIT License**, which is the most permissive common license: anyone can use, modify, and distribute the code, as long as they include the copyright notice.

Without a license, the legal default is "all rights reserved" -- meaning nobody can legally use your code even though it's publicly visible. Adding a license is standard practice for any open-source project.

---

## What does the project structure look like?

```
Speciation_Calculator/
├── speciation/                    # The core library (package)
│   ├── __init__.py                # Makes this folder a Python package
│   ├── config.py                  # Settings and constants
│   ├── thermodynamics.py          # Partition function and species fractions
│   ├── solver.py                  # Free-ligand mass-balance solver
│   ├── kinetics.py                # Rate predictions and fitting
│   ├── plotting.py                # Figure generation
│   └── runner.py                  # Pipeline orchestrator
├── tests/                         # Automated test suite
│   ├── test_thermodynamics.py     # Tests for species fractions
│   ├── test_solver.py             # Tests for the mass-balance solver
│   └── test_kinetics.py           # Tests for rate predictions + regression
├── data/                          # Input data files
│   └── observed.xlsx              # Experimental rate constants
├── docs/                          # Documentation
│   ├── model_primer.md            # Pedagogical model guide
│   ├── supplementary_derivation.md  # Full mathematical derivation
│   └── breakdown.md               # This file
├── run_model.py                   # Entry point: default configuration
├── run_corrected.py               # Entry point: ionic-strength corrected
├── make_publication_figure.py     # Publication-quality figure generator
├── requirements.txt               # Python dependencies
├── LICENSE                        # MIT license
└── README.md                      # Project overview and usage instructions
```

This layout follows conventions that most Python developers expect. When an engineer opens the repo, they know where to look:
- Want to understand the math? Open `speciation/thermodynamics.py`.
- Want to change a setting? Open `speciation/config.py`.
- Want to verify correctness? Run `pytest tests/`.
- Want to see what it does? Read `README.md`.

---

## Key vocabulary

If you need to discuss this project in an interview, here are the terms that matter:

| Term | What it means | Where it shows up |
|------|--------------|-------------------|
| **Module** | A single Python file with related functions | Each file in `speciation/` |
| **Package** | A folder of modules that work together | The `speciation/` folder |
| **Separation of concerns** | Each piece of code handles one job | Config vs. solver vs. kinetics |
| **DRY (Don't Repeat Yourself)** | Shared code lives in one place | One model, two entry points |
| **Regression test** | Checking that known outputs haven't changed | `TestRegression` in test_kinetics.py |
| **Unit test** | Checking that a single function works correctly | `test_fractions_sum_to_one` |
| **Entry point** | The script you actually run | `run_model.py` |
| **Dependency** | An external library your code needs | numpy, pandas, matplotlib |
| **Version control** | Tracking changes to code over time | Git |
| **Refactoring** | Restructuring code without changing behavior | This entire reorganization |

---

## How to talk about this project

If someone asks "walk me through your project," here's a structure that works:

1. **The problem**: "I needed to predict catalytic rate constants for zinc-imidazole complexes across different compositions. The rate depends on which of 10 possible zinc species are present, and those populations shift with the ligand-to-metal ratio."

2. **The approach**: "I built a speciation model using a partition-function formalism with literature thermodynamic constants. The model solves a mass balance numerically, then weights each catalytically active species by its quantum-chemically derived rate constant."

3. **The engineering**: "I organized the code as a Python package with separate modules for thermodynamics, numerical solving, kinetics, and plotting. The corrected variant shares the same codebase and only overrides three configuration values instead of duplicating the entire model. I wrote automated tests covering the physics (species fractions sum to 1), the numerics (mass balance converges), and regression checks against known outputs."

4. **The result**: "The model reproduces experimental rate constants across an 80-fold range of compositions, and the modular design made it straightforward to test ionic-strength corrections without touching the core code."
