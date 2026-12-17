# MEmilio Python packages (adds to the root CLAUDE.md)

## Packages

- `memilio-epidata`: downloads and processes data (RKI, DIVI, population, mobility, ...)
- `memilio-simulation`: pybind11 bindings to the C++ library; installing it compiles C++ (slow)
- `memilio-plot`: plotting of data and simulation results
- `memilio-generation`: automatic generation of binding code (needs clang/libclang)
- `memilio-surrogatemodel`: machine-learning surrogate models

## Setup and tests

```bash
python -m venv epi_venv && source epi_venv/bin/activate
cd pycode/memilio-<package>
pip install -e .[dev]
cd tests && python -m unittest                    # all tests of the package
python -m unittest test_plot_plotTimeSeries      # one test module
python pycode/run_pylint.py --package-dir memilio-<package>   # from the repo root
```

- Supported Python: 3.9 to 3.13. Do not use syntax newer than 3.9.
- Tests use `unittest`, with mocked downloads and fake file systems (`pyfakefs`). Follow the existing pattern of the
  package; never let a test download real data.

## Style

- PEP 8, maximum line length 79 (autopep8 setting in `pyproject.toml`).
- pre-commit runs pyupgrade (`--py39-plus`) and autopep8. Run `pre-commit run --files <file>` after editing.
- Docstrings for every function in Sphinx style (`:param x:`, `:returns:`), as in the existing code.
- Figures: matplotlib, default colour cycle `Set1`; colour-blind friendly alternatives (`tab10`, `viridis`); no
  red-green contrasts without another visual cue; axis labels with units. Details in `docs/source/development.rst`.

## Data (strict)

- Never run the epidata entry points (`getcasedata`, `getpopuldata`, `getjhdata`, `getdividata`, `getsimdata`,
  `getcommutermobility`, `getvaccinationdata`, `gethospitalizationdata`, `cleandata`) and never call their main
  functions outside tests. They download real data into `data/` inside this repo by default, and `cleandata`
  deletes files.
- Never read or write `CredentialsRegio.ini` or any other credentials file.
- For development and examples, use the files in `tests/test_data/` or a small hand-made dummy file.

## Bindings

- Changes in `memilio-simulation` usually mirror a C++ change. Check the C++ side first and keep both in sync.
- If a binding cannot be built locally, say so; do not claim the bindings work without having built them.
