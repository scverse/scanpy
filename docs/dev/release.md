# Making a release

First, check out {doc}`versioning` to see which kind of release you want to make.
That page also explains concepts like *pre-releases* and applications thereof.

## Making the release

1. Go to the [release workflow][] and click {guilabel}`Run workflow`.
2. Select the branch: `main` for a major/minor release,
   or the release series branch for a *patch* release (e.g. `1.9.x` when releasing version `1.9.6`).
3. Optionally enter the version, such as `1.10.0rc1`.
   By default, it’s the next minor version on `main` (e.g. `1.10.0`) and the next patch version on a release series branch (e.g. `1.9.6`).

This opens a PR that compiles the release notes, set to merge automatically once CI passes.
When it is merged, the workflow:

- creates the tag and GitHub [release][releases] (marked as a pre-release for versions like `1.10.0rc1`),
  and uploads the package to PyPI;
- for a patch release: backports the release notes to `main` (see {ref}`versioning-tooling`), merge that PR;
- for an `X.Y.0` release: creates the `X.Y.x` release series branch.

[release workflow]: https://github.com/scverse/scanpy/actions/workflows/release.yml
[releases]: https://github.com/scverse/scanpy/releases

## After making a release

After a *major* or *minor* release has been made:

- Tweet about it! Announce it on Zulip! Announce it on Discourse! Think about making a bot for this! Maybe actually do that?

No development version tag is needed: the `release-branch-semver` version scheme makes `main` count up to the next minor version.

## Debugging the build process

If you changed something about the build process (e.g. [Hatchling’s build configuration][hatch-build]),
or something about the package’s structure,
you might want to manually check if the build and upload process behaves as expected:

```console
$ # Clear out old distributions
$ rm -r dist
$ # Build source distribution and wheel both
$ python -m build
$ # Now check those build artifacts
$ twine check dist/*
$ # List the wheel archive’s contents
$ bsdtar -tf dist/*.whl
```

You can also upload the package to <test.pypi.org> ([tutorial][testpypi tutorial])

```console
$ twine upload --repository testpypi dist/*
```

The above approximates what the [release workflow][] does automatically for us.
If you want to replicate the process more exactly, make sure you are careful,
and create a version tag before building (make sure you delete it after uploading to TestPyPI!).

[hatch-build]: https://hatch.pypa.io/latest/config/build/
[testpypi tutorial]: https://packaging.python.org/page/tutorials/packaging-projects/#uploading-the-distribution-archives
