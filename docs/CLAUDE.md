# MEmilio documentation (adds to the root CLAUDE.md)

## Structure

- `docs/source/`: Sphinx documentation in reStructuredText (rst, not Markdown), published on ReadTheDocs.
  C++ topics in `source/cpp/`, Python packages in `source/python/`, workflow in `source/development.rst`.
- C++ API docs come from Doxygen comments in the code, styled with `doxygen-awesome-css` (git submodule) and
  included via doxysphinx.
- Literature is collected centrally in `source/literature.rst` and used via substitutions. Add new references there,
  never inline in a page.

## Linking to C++ API docs

```rst
:CPP-API:`mio::osir`
:CPP-API:`Graph Constructor <mio::Graph::Graph>`
```

Opening angle brackets in templates must be escaped: `mio::details::SimulationBase\< FP, M >`.

## Building locally

```bash
cd docs
pip install -r requirements.txt
doxygen
make html          # output in docs/build/html
```

- To test C++ links locally, `source/conf.py` has to point `doxylink` at the local Doxygen output.
  Never commit that change.
- Every PR gets a ReadTheDocs preview build; check it there as well.

## Rules for content

- Documentation must match the code. Only describe functions, classes, options and parameters that exist; check the
  code before writing about it, and name the file you checked.
- Do not invent equations, references, parameter values or performance numbers. Ask or leave a clear TODO for a human.
- Keep the existing tone and heading style of the page you edit.
