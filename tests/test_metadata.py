# SPDX-License-Identifier: Apache-2.0
"""Release metadata must agree: CMakeLists.txt (the version), CITATION.cff and .zenodo.json (read by Zenodo)."""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ORCID = "0000-0002-1041-814X"


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


class Metadata(unittest.TestCase):
    def setUp(self):
        self.cff = read("CITATION.cff")
        self.zenodo = json.loads(read(".zenodo.json"))
        self.version = re.search(r"project\(ballistic_engine VERSION (\S+)", read("CMakeLists.txt")).group(1)

    def test_citation_has_the_project_version(self):
        self.assertEqual(re.search(r"^version:\s*(\S+)", self.cff, re.M).group(1), self.version)
        self.assertRegex(self.cff, r"(?m)^date-released:\s*\d{4}-\d{2}-\d{2}\s*$")

    def test_author_and_orcid_agree(self):
        self.assertIn(f'orcid: "https://orcid.org/{ORCID}"', self.cff)
        self.assertEqual(self.zenodo["creators"], [{"name": "Sandner, Daniel", "orcid": ORCID}])

    def test_zenodo_metadata_is_complete(self):
        for key in ("title", "upload_type", "description", "license", "keywords"):
            self.assertTrue(self.zenodo.get(key), key)
        self.assertEqual(self.zenodo["license"], "Apache-2.0")
        self.assertEqual(self.zenodo["title"], re.search(r'^title:\s*"([^"]+)"', self.cff, re.M).group(1))
        self.assertNotIn("version", self.zenodo, "Zenodo takes the version from the release tag")

    def test_doi_for_all_versions_agrees(self):
        doi = re.search(r"^doi:\s*(\S+)", self.cff, re.M).group(1)
        self.assertRegex(doi, r"^10\.5281/zenodo\.\d+$")
        self.assertIn(f"value: {doi}", self.cff)
        self.assertIn(f"https://doi.org/{doi})", read("README.md"))
        self.assertNotIn("doi", self.zenodo, "Zenodo assigns the DOI itself")

    def test_release_adds_files_to_an_existing_release(self):
        wf = read(".github/workflows/release.yml")
        self.assertIn('gh release upload "$tag" out/*.zip --clobber', wf)
        self.assertIn("ref: ${{ inputs.tag || github.ref }}", wf)
        self.assertEqual(wf.count("ref: ${{ inputs.tag || github.ref }}"), 2, "both jobs build the same tag")


if __name__ == "__main__":
    unittest.main()
