# Set up local structure-based retention-index prediction

Prepare the optional CPU model for
[`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md).
Run this once per cache. Neither GCMSprime installation nor library
import runs this step.

## Usage

``` r
setupRI(
  python = NULL,
  model_file = NULL,
  cache_dir = tools::R_user_dir("GCMSprime", "cache"),
  install = TRUE
)
```

## Arguments

- python:

  Path to Python 3.10, 3.11 (recommended) or 3.12. With
  `install = TRUE`, this interpreter creates a separate virtual
  environment. By default GCMSprime looks for an installed interpreter,
  including local Python installations managed by uv.

- model_file:

  Optional local copy of `GCMSprime-PubChem-v1.npz`. Otherwise download
  the versioned model from the GCMSprime release on GitHub. A verified
  cached copy is reused.

- cache_dir:

  Writable user cache, also used by
  [`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md).

- install:

  Create an isolated environment if necessary and install NumPy 1.26.4
  and RDKit 2024.09.6 (which also installs Pillow). Use `FALSE` to check
  an already prepared environment. In that case pass the same `python`
  path to
  [`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md).

## Value

Invisibly, a list with `python` and `model_file` paths.

## Details

The model (72.3 MB) contains only numerical inference parameters and
feature definitions. The predictor checks the SHA-256 digest and
performs local CPU inference. Setup also tests an n-octane prediction. A
preconfigured interpreter and a local model file allow offline setup. No
Python packages are installed into the supplied interpreter.

## Examples

``` r
if (FALSE) { # \dontrun{
setupRI()
predictRI(smiles = "CCCCCCCC")
} # }
```
