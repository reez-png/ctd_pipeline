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
- [x] `CITATION.cff`: your ORCID (0000-0002-9760-1472, Jan 2027). Co-authors are added only with their agreement.
- [x] A trial release on the Zenodo sandbox (2 Jan 2027, tag `v0.0.0-trial1`, sandbox record 673817): title,
      author, ORCID, affiliation, abstract, keywords, MIT license and resource type came from `CITATION.cff` as
      intended, and the archive was main at `288e7a5`. Two things learnt: Zenodo takes the record's version from the
      release tag, not from `CITATION.cff` (hence tags without a `v`, below), and its publication date is the day
      the release is published. The GitHub release and tag were deleted afterwards.
- [ ] Zenodo: sign in at zenodo.org with GitHub, open the GitHub settings page, and switch the integration on
      for `reez-png/ctd_pipeline`, after switching it off on the sandbox.

## A trial on the Zenodo sandbox

sandbox.zenodo.org is a separate copy of Zenodo whose DOIs are not real, so a trial release there shows what the
real record will look like without making anything permanent. The integration must be on at the sandbox only:
with it on at zenodo.org too, the trial would also make a real, permanent record.

1. Log in at sandbox.zenodo.org with GitHub (an account separate from zenodo.org). In the profile menu click
   GitHub, then Sync now, and switch on `reez-png/ctd_pipeline`; refresh to check it stayed on. Check that it is
   not switched on at zenodo.org.
2. On GitHub: Releases, Draft a new release, a new tag `v0.0.0-trial1` on `main`, title
   `SUNCAT sandbox trial (not a release)`, notes saying so. Publish it (the sandbox archives published releases,
   not drafts).
3. In the sandbox, profile menu, GitHub, the repository: the release appears, and once processed (usually
   minutes) its record DOI opens the record. Check: title, the author and ORCID, MIT license, version, abstract,
   keywords; download the zip and check it holds only tracked files (as many files as `git ls-files`, and under
   `cruises/` only what `git ls-files cruises` lists). A failed release shows its errors there (the release,
   Errors).
4. Delete the GitHub release and its tag (`git push origin --delete v0.0.0-trial1`), switch the sandbox
   integration off, and fix anything the record showed wrong in `CITATION.cff` before the real release.
   A trial number that was used cannot be reused at the sandbox, so a second trial is `v0.0.0-trial2`.

## Each release

1. On a fresh branch from `main`: set the version in `pyproject.toml`, `CITATION.cff` and `src/suncat/__init__.py` to the calendar version
   `YYYY.M.D` (no zero padding) and `date-released` to that day; add a dated section to `CHANGELOG.md`.
   `tests/test_citation_metadata.py` fails if the three versions differ.
2. `pytest -q` passes; merge the pull request.
3. On GitHub: Releases, Draft a new release, tag `YYYY.M.D` on `main` (no `v`: Zenodo shows the tag as the
   version, which must read as the package's), title `SUNCAT YYYY.M.D`, notes from the
   CHANGELOG section. Publishing it is what triggers Zenodo.
4. Within minutes Zenodo shows the record and its DOI. Check the authors, title and license on the record.
5. On a fresh branch: add the DOI badge under the title of `README.md`, and to `CITATION.cff` the concept DOI as
   `doi:` and the version DOI under `identifiers:`. Merge.
