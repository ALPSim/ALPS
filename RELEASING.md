# Preparing a release

`cmake/ALPS_VERSION.txt` holds the numeric `X.Y.Z` version shared by the C++
SDK and the Python package. The tag decides what kind of release it is:

- **Final release:** tag `vX.Y.Z`.
- **Prerelease:** tag `vX.Y.Z-beta.1` (or `alpha.N`, `rc.N`, `dev.N`). The file
  stays at `X.Y.Z`; the Python version `X.Y.Zb1` is derived from the tag.

## Steps

1. Set `cmake/ALPS_VERSION.txt` and move the Unreleased entries in
   [CHANGELOG.md](CHANGELOG.md) under the new version.
2. Check the intended tag locally, using Python 3.11 or newer:

   ```bash
   python -m pip install packaging
   python .github/scripts/check_release_version.py --ref refs/tags/vX.Y.Z
   ```

3. Merge the release commit and validate it with a manual run of the
   [release workflow](.github/workflows/build_wheels.yml). Manual runs do not
   publish.
4. Push the tag. The workflow checks the versions before building, checks every
   wheel and source distribution before upload, and publishes to PyPI. This
   needs the repository's `pypi` environment and trusted-publisher
   configuration.

Keep tags fixed once their release has been published.

## If a published tag has the wrong version

Rerunning the workflow would rebuild the same incorrect artifacts, so correct
the version file first. Then:

- If the intended version has no distributions on PyPI, maintainers can approve
  resetting the tag to the validated correction and publishing that version.
- If it already has distributions, prepare a new patch release: PyPI does not
  allow replacing uploaded filenames. Do not use `skip-existing` to hide a
  version mismatch.
