"""CITATION.cff, which Zenodo reads when a GitHub release is archived, must state the package's own version, so a
DOI never carries a version number the code does not have. Both change together at each release
(docs/RELEASING.md)."""
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _field(text: str, pattern: str) -> str:
    m = re.search(pattern, text, re.M)
    assert m, f"no match for {pattern}"
    return m.group(1)


def test_citation_version_matches_the_package():
    cff = (REPO / "CITATION.cff").read_text(encoding="utf-8")
    toml = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    assert _field(cff, r'^version:\s*"?([^"\n]+)"?') == _field(toml, r'^version\s*=\s*"([^"]+)"')


def test_package_version_matches_the_package_metadata():
    """`suncat --version` prints suncat.__version__, so it must be the version the DOI carries."""
    init = (REPO / "src" / "suncat" / "__init__.py").read_text(encoding="utf-8")
    toml = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    assert _field(init, r'^__version__\s*=\s*"([^"]+)"') == _field(toml, r'^version\s*=\s*"([^"]+)"')


def test_citation_names_this_repository_and_its_license():
    cff = (REPO / "CITATION.cff").read_text(encoding="utf-8")
    assert "repository-code: \"https://github.com/reez-png/ctd_pipeline\"" in cff
    assert re.search(r"^license:\s*MIT\s*$", cff, re.M)
    assert (REPO / "LICENSE").exists()
