# Koopmans to Yambo (k2y)

Convert your Koopmans eigenvalues data into yambo-readable ndb.QP databases.
This tool is mainly used to interface `kcw.x` results and `yambo`, e.g. for BSE calculations.
This allows to skip heavy GW calculations.
It can also be used to print the k-points needed by yambo to compute koopmans eigenvalues via interpolation (effectively skipping any additional Koopmans run).

The `examples` folder contains some usage examples for the code:

- `01_generate_ndbQP.py`: generate the ndb.QP starting from ns.db1, a template ndb.QP and koopmans output file;
- `02_generate_ndbQP_aiida.py`: generate the ndb.QP `SinglefileData` starting from a `YamboCalculation` and a `KcwCalculation`;
- `03_produce_kpoints.py`: print the list of kpoints to be interpolated in koopmans;

## Releasing

Releases are uploaded to PyPI by `.github/workflows/publish.yml` through PyPI's [trusted publishing](https://docs.pypi.org/trusted-publishers/), so no API token is stored in the repository. To cut a release:

1. Bump `version` in `pyproject.toml` and merge it.
2. Publish a GitHub release whose tag is `v<version>` (for example `v0.1.0`). The workflow refuses a tag that does not match `pyproject.toml`.

One-time setup before the first release:

- On PyPI, add a [pending publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/) for the project name `k2y`: owner `mikibonacci`, repository `k2y`, workflow `publish.yml`, environment `pypi`.
- In this repository's Settings → Environments, create an environment named `pypi`.
