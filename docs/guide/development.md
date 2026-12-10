# Development

## Tests

`tests/test_model_generated.py` checks `ModelGenerated` on the vendored `tests/fixtures/KPZ_LO.py` against `ModelKPZ` (LO,
d = 1, 2); `tests/test_model_generated_lambda.py` checks `tests/fixtures/KPZLambda_LO.py` (KPZ with a flowing f_λ);
`tests/test_splines.py` checks the splines. Run them in a virtual environment:

```bash
python -m venv .venv && .venv/bin/pip install -r flow/requirements.txt pytest
.venv/bin/pytest tests                      # --module / --lambda-module <file> check other exports
```

## Documentation

The guides use Markdown. The API reference in `docs/reference/` comes from the docstrings in `flow/`. Edit the source and
run `python3 tools/docgen.py reference` to regenerate the reference. Set `git config core.hooksPath .githooks` to regenerate
it before each commit. Run `python3 tools/docgen.py check` to check the reference and repository links.

`docs/docgen.toml` lists the reference sources and files selected for the public site.

GitHub Actions checks the generated reference and builds the site. To build it locally, install the documentation
dependencies in a Python environment, then render the site into an empty directory.

```bash
python3 -m pip install -r docs/requirements.txt
python3 tools/build_docs.py "$(mktemp -d)"
```

Open `index.html` in the output directory. Review the rendered pages and assets before updating the public site.
GitHub Pages uses GitHub Actions as its source. Set the repository variable `DOCS_PUBLISH` to `true` after the site review
to allow deployment from `main`.
