# PCRsim

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25558734.svg)](https://doi.org/10.5281/zenodo.25558734)

A mechanistic, cycle-by-cycle PCR and qPCR simulator that runs in the browser:
https://pcrsim.martin-sivak.com

Give it a template, primers and reaction conditions; it predicts primer
thermodynamics, every product the primers can make, amplification and
real-time curves cycle by cycle, melt curves, a gel and Monte Carlo
replicates. Everything runs client-side: no login, no cookies, no data leave
the browser.

Every accuracy figure shown on the site is recomputed by the test suite from
the reference data in `tests/fixtures` and `data/`, and the build fails if the
model and the published numbers disagree.

## Develop

Requires Node.js 22.12 or newer.

```sh
npm install
npm run dev        # local server
npm test           # unit tests and published benchmarks
npm run generate   # static site in .output/public (runs the tests first)
```

## Reproduce the analyses

```sh
npm run figures        # data/pcr-figure.json
npm run sensitivity    # Morris screen, data/sensitivity.json (slow)
npm run mismatch-fit   # mismatch penalty fit, data/mismatch-fit.json (slow)
npm run paper          # paper/numbers.tex and paper/figures/*.tex
```

The manuscript is in `paper/`.

## Cite

Archived at Zenodo: [doi:10.5281/zenodo.25558734](https://doi.org/10.5281/zenodo.25558734) (all versions; each
release has its own DOI). Citation metadata is in `CITATION.cff`.

## Licence

MIT, see `LICENSE`.
