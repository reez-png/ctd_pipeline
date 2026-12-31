# Releasing SUNCAT with a DOI

A release is a tagged version on `main`, archived by Zenodo with a DOI. Zenodo keeps every archived version
permanently: a release cannot be withdrawn, only followed by a newer one. So the first release waits until the
decisions it carries are agreed (see "Before the first release").

## How the DOI works

- Zenodo's GitHub integration archives the repository each time a GitHub release is published, and gives that
  version its own DOI. The first release also creates a concept DOI that always resolves to the newest version.
- Zenodo reads `CITATION.cff` for the record's title, authors, ORCIDs, version, license and keywords. There is no
  `.zenodo.json`: when both exist Zenodo uses only `.zenodo.json`, and two files would drift apart.
- Cite the version DOI in a paper, because a result depends on that exact code; cite the concept DOI for the
  software in general.
- What gets archived is the tracked repository: code, docs, the synthetic `_EXAMPLE` cruise, templates, the
  calibration files under `cruises/*/Instrument_Calibration_Files/` and the `suna_cast_map.csv` files. No cruise
  measurements are tracked (`.gitignore`); check `git ls-files cruises` before each release all the same.

## Before the first release

- [ ] The open processing decisions are agreed with the supervisors and recorded in
      `docs/PROCESSING_PARAMETERS.md`: despiking (an open decision), and Drew's and Pierre's review of the
      temperature alignment and Cell Thermal Mass settings decided in Dec 2026.
- [ ] Pierre has seen the release (the plan agreed in Nov 2026).
- [ ] `CITATION.cff`: your ORCID in place of `REPLACE-WITH-YOUR-ORCID`; co-authors added only with their agreement.
- [ ] Zenodo: sign in at zenodo.org with GitHub, open the GitHub settings page, and switch the integration on
      for `reez-png/ctd_pipeline`. (Zenodo's sandbox, sandbox.zenodo.org, can be used first for a trial release
      whose DOI is not real.)

## Each release

1. On a fresh branch from `main`: set the version in `pyproject.toml` and `CITATION.cff` to the calendar version
   `YYYY.M.D` (no zero padding) and `date-released` to that day; add a dated section to `CHANGELOG.md`.
   `tests/test_citation_metadata.py` fails if the two versions differ.
2. `pytest -q` passes; merge the pull request.
3. On GitHub: Releases, Draft a new release, tag `vYYYY.M.D` on `main`, title `SUNCAT YYYY.M.D`, notes from the
   CHANGELOG section. Publishing it is what triggers Zenodo.
4. Within minutes Zenodo shows the record and its DOI. Check the authors, title and license on the record.
5. On a fresh branch: add the DOI badge under the title of `README.md`, and to `CITATION.cff` the concept DOI as
   `doi:` and the version DOI under `identifiers:`. Merge.
