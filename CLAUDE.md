# MEmilio

MEmilio is a high-performance C++ library for infectious disease simulation (ODE, IDE, LCT, GLCT, SDE, SMM and
agent-based models, plus graph-based metapopulation mobility), with Python packages around it. Results from this code
end up in publications and policy advice, so correctness matters more than speed of delivery.

## Repository layout

- `cpp/memilio/`: framework (compartments, epidemiology, mobility, io, math, utils, timer)
- `cpp/models/`: concrete models, one folder each (e.g. `ode_secir`, `abm`, `ide_secir`, `lct_secir`)
- `cpp/tests/`: GoogleTest unit tests for framework and models, test input data in `cpp/tests/data/`
- `cpp/examples/`, `cpp/benchmarks/`, `cpp/sbml_model_generation/`, `cpp/thirdparty/`
- `pycode/`: Python packages `memilio-epidata`, `memilio-simulation` (pybind11 bindings), `memilio-plot`,
  `memilio-generation`, `memilio-surrogatemodel`
- `docs/`: Sphinx (reStructuredText) and Doxygen documentation, published on ReadTheDocs
- `data/`: a minimal data set; Claude does not read this folder (see data rules below)
- Publication simulations live in a separate repo, `SciCompMod/memilio-simulations`, not here.

Area-specific rules are in `cpp/CLAUDE.md`, `pycode/CLAUDE.md` and `docs/CLAUDE.md`. They only add to this file.

## Build and test (quick reference)

```bash
# C++ (from cpp/)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build --target memilio-test -j 8
./build/bin/memilio-test --gtest_filter='TestSuite.*'

# Python (from pycode/memilio-<package>/)
pip install -e .[dev]
cd tests && python -m unittest
```

Full details are in the nested CLAUDE.md files. A full C++ build takes long: build only the targets you need.

## Git workflow

- Work on a task branch named `issueId-issueName`, created from `main`.
- Never rebase, always merge. Never force-push. Never push or open a PR unless asked.
- Every commit has a meaningful message. A deliberately non-working commit starts with `[ci skip] non-working`.
- PRs follow `.github/pull_request_template.md`. Fill in the author checklist honestly; leave unchecked what you did
  not verify, and say why.
- Breaking interface changes get a `CHANGENOTE:` at the end of the Doxygen comment.

## Stop and ask first

Stop and ask before doing any of the following, even if it seems to be what the task needs:

- Changing expected values, tolerances or assertions in existing tests to make them pass.
- Changing model equations, assumptions, parameter defaults, units or numerical schemes.
- Changing the meaning of a public interface or removing functionality.
- Adding a third-party dependency (licences matter, see the PR template).
- Adding data files (the whole PR must stay under 100 KB of data; no PDFs or Word files).
- Editing CI workflows in `.github/`.
- Anything that would change simulation results, unless that is the stated goal of the task.

If a test fails, report what fails and your best guess why. Do not "fix" it by weakening the test.

## Data rules

- Never read, copy or summarise files in `data/`, in group folders, or any file with real case, health, mobility or
  partner data. These are blocked in `.claude/settings.json`; do not try to get around a blocked read.
- Never run the `memilio-epidata` download scripts (`getcasedata`, `getsimdata`, ...). By default they write into
  `data/` inside this repo.
- Use the test data in `cpp/tests/data/` and `pycode/*/tests/test_data/`, or a small hand-made dummy file in the
  same format.
- Never put credentials (e.g. `CredentialsRegio.ini`) or tokens into code, prompts or commits.

## Definition of done

A task is done only when all of these hold. Say explicitly which ones you could not check.

1. It builds without warnings (warnings are errors in CI).
2. Relevant tests pass, and new functionality has new tests.
3. Formatting is clean (`clang-format` for C++, pre-commit for Python).
4. Doxygen or docstrings are updated for changed functions.
5. The summary lists what changed, what was tested, and what was not verified.

## Working style

- For anything that touches model logic or more than a few files: make a plan first and wait for approval.
- Read the code you change and its tests before editing. Point to exact files and lines when explaining.
- Keep changes small and focused on the task. No drive-by refactors.
- AI-assisted PRs get the `AI-assisted` label and the AI section of the PR template. A human reviews every PR
  before merge; your own summary is not a review.
