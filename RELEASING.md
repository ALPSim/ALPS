# Preparing a release

`cmake/ALPS_VERSION.txt` holds the numeric `X.Y.Z` version shared by the C++
SDK and the Python package. Update it before creating a release tag, and move
the Unreleased entries in [CHANGELOG.md](CHANGELOG.md) under the new version.
For a final release the tag must be `vX.Y.Z`. For a prerelease such as
`vX.Y.Z-beta.1`, keep the file at `X.Y.Z`; the Python version `X.Y.Zb1` is
derived from the tag. The other supported tag suffixes are `alpha.N`, `rc.N`,
and `dev.N`.

Validate the intended tag locally using Python 3.11 or newer:

```bash
python -m pip install packaging
python .github/scripts/check_release_version.py --ref refs/tags/vX.Y.Z
```

The packaging workflow checks these versions before building and checks every
wheel and source distribution, including its embedded metadata, before upload.
Tag pushes publish the full release to PyPI, including the CPython 3.10/3.11 and
3.12+ abi3 wheels. Publication also requires the repository's `pypi`
environment and trusted-publisher configuration; manual validation runs do not
publish. Merge and validate the release commit before tagging it. Keep tags
fixed once their release has been published.

If a published tag contains the wrong version, rerunning its workflow will
rebuild the same incorrect artifacts. Correct the version file first. If
the intended version has no distributions on PyPI, maintainers can approve
resetting the tag to the validated correction and publishing that version.
If the intended version already has distributions, prepare a new patch
release instead: PyPI does not allow replacing uploaded filenames. Do not
use `skip-existing` to hide a version mismatch.
