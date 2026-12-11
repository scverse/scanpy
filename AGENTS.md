# Agent guidelines for scanpy

## Writing tests

Before adding a new test function, look hard for an existing test to extend, merge with, or parametrize
(grep `tests/` for the function, error message or feature, and check parametrized error tables).
Only add a new test when nothing fits, and say which existing tests you considered and why none fits.

## Parameters that take `anndata.acc` references

These rules apply to every parameter typed like `AdRef | str`, `MultiAcc | str` and so on (`use`, `out`, `groupby`, masks, …).

### What a string means

- A string is resolved with `A.resolve` (e.g. `'obs.batch'` → `A.obs['batch']`).
- Exception: the parameter existed in a stable release and took strings with a different meaning (e.g. `.obs` column names or `.obsm` keys).
  Then it keeps that meaning under `Preset.ScanpyV1`, and strings are resolved under `Preset.ScanpyV2Preview`.
- A keyword-only parameter that was renamed counts as new, so its strings are always resolved.
  The deprecated old name keeps the old meaning (e.g. `batch_key` → `batch`).
- A positional parameter that was renamed keeps V1 compatibility, because existing positional calls bind to it
  (e.g. `combat(adata, batch)`, `regress_out(adata, covariates)`).
- A string's meaning follows from the parameter (its type and history), never from the string's content.
  For example, "contains a dot → accessor, otherwise a column name" is not allowed.

Helpers in `scanpy.get._use`:

- for compat parameters: `_resolve_ref`, and `_get_vec(..., compat=True)`;
- for new parameters: `A.resolve`, `_get_vec(...)` (i.e. `compat=False`) and `_ref_arg`.

### No ambiguous strings

A string parameter must not mean “one of the literal options, or else a resolved accessor”.
Example: under V2, `init_pos='paga'` (an option) vs. `init_pos='obsm.umap'` (an accessor).

- Under `ScanpyV2Preview`, such parameters accept only their options as strings.
  Accessors must be passed as objects, e.g. `init_pos=A.obsm['umap']`.
- The only exception is V1 backwards compatibility.

### No ambiguous names made from accessors

Column names, keys or labels should preferably not come from accessors,
and may only be taken from accessors where they can’t clash.
For example, `A.varm['x'][:, 0]` and `A.varm['y'][:, 0]` would both become `0`,
and a repr like `A.obsm['x'][:, 0]` is no name at all.
If an output needs a name, it must come from one of:

- the user, explicitly: a mapping from names to references, e.g. `qc_vars={'mito': A.varm['masks'][:, 0]}`;
- references that all point into one source, named by their index into it:
  `[A.var['a'], A.var['b']]` → `a`, `b`, and `A.varm['m']` → its columns.
  Use `_ref_names`, which raises for references into different sources (their names could clash);
- a legacy string column name, which is its own name.
