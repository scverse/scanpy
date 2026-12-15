# Versioning

```{note}
We are currently experimenting with our development practices.
These are currently documented on a best effort basis, but may not be completely accurate.
```

## Semantic versioning

We try to follow [semantic versioning](https://semver.org) with our versioning scheme.
This scheme breaks down a version number into `{major.minor.point}` sections.
At a `point` release, there should be no changes beyond bug fixes.
`minor` releases can include new features.
`major` releases can break old APIs.

### Version numbers

Valid version numbers are described in [PEP 440](https://peps.python.org/pep-0440/).

[Pre-releases](https://peps.python.org/pep-0440/#pre-releases)
:   should have versions like `1.7.0rc1` or `1.7.0rc2`.

[Development versions](https://peps.python.org/pep-0440/#developmental-releases)
:   should look like `1.8.0.dev0`, with a commit hash optionally appended as a local version identifier (e.g. `1.8.0.dev2+g00ad77b`).

(versioning-tooling)=
## Tooling

To be sure we can follow this scheme and maintain some agility in development, we use some tooling and development practices.
When a minor release is made, a release branch is created automatically (e.g. `1.7.x` for the `1.7` release series, see {doc}`release`).

Bug fixes and performance improvements should be added to both the development and the newest release branch.
To accomplish this, merged PRs into `main` whose title starts with `fix:` or `perf:` are automatically backported to the newest release branch,
which opens a PR into that branch.
If such a PR shouldn’t be backported, add the {guilabel}`no backport` label before merging.
To backport any other PR to the newest release branch, add the {guilabel}`backport` label.

### Technical details

The [backport workflow][] uses [backport-action][], which also reacts to labels like {guilabel}`backport main`,
for backporting to a specific branch.
Labels can also be added after merging.

If cherry-picking runs into a conflict, a draft PR with the conflicting commit is created,
and the original PR gets a comment with instructions on how to resolve it.
For larger conflicts, the interactive [backport CLI][] (`npx backport`) can also help.

[backport workflow]: https://github.com/scverse/scanpy/actions/workflows/backport.yml
[backport-action]: https://github.com/korthout/backport-action
[backport CLI]: https://github.com/sorenlouv/backport
