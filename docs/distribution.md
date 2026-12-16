# Build and distribute

## Build the conda package

From the repository root, in an environment that has `conda-build`:

```bash
conda build recipe -c conda-forge -c bioconda
```

The recipe (`recipe/meta.yaml`) builds the working tree (`source: path: ..`) and then tests the package in a clean environment: it imports `orthoaudit` and Biopython, runs `--help` for `scan`, `assign` and `clade`, checks that NumPy is below 2.4 (OrthoFinder 2.5.5 crashes with newer versions), and checks that gffread, OrthoFinder, DIAMOND, MCL, FastME, miniprot and `datasets` are all on the path. A missing dependency fails the build here, not halfway through a scan.

The package is `noarch: python`, for Python 3.10 to 3.12, on Linux, macOS or WSL2 (wherever the external tools install).

## Install it, or put it on your own channel

```bash
# straight from the local build
mamba create -n orthoaudit -c local -c conda-forge -c bioconda orthoaudit

# or upload to your anaconda.org channel
conda install -n base anaconda-client
anaconda login
anaconda upload "$(conda build recipe -c conda-forge -c bioconda --output)"
mamba create -n orthoaudit -c YOUR_USER -c conda-forge -c bioconda orthoaudit
```

After installing, `orthoaudit --version` and the demo in the README are a quick end-to-end check.

## Bioconda

Bioconda builds from a released tarball, not a working tree:

1. Tag a release and push it: `git tag v0.2.3 && git push origin v0.2.3` (the repository must be public).
2. Copy `recipe/meta.yaml` to `recipes/orthoaudit/meta.yaml` in a fork of [bioconda-recipes](https://github.com/bioconda/bioconda-recipes) and replace the `source` block:

   ```yaml
   source:
     url: https://github.com/merondun/OrthoAudit/archive/refs/tags/v{{ version }}.tar.gz
     sha256: PASTE_THE_HASH   # curl -sL <that url> | sha256sum
   ```

3. Open the pull request and follow the [Bioconda guidelines](https://bioconda.github.io/contributor/guidelines.html). The recipe already carries the `run_exports`, project URLs and maintainer entry that Bioconda's linter looks for.

Check first that the name `orthoaudit` is free on the channel you are targeting.

## Plain Python package

```bash
python -m pip install build
python -m build
```

A wheel installs OrthoAudit, matplotlib and Biopython only. The external tools, and the NumPy limit that OrthoFinder needs, come from conda (`environment.yml` or the recipe).

## Not yet done

As of 0.2.3 the updated recipe itself has not been run through `conda build`: only its pip install step and its test commands were checked, with stand-in executables for the external tools. Nothing has been uploaded to a public channel.
