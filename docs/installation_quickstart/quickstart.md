# Quick Start

## Prerequisites

k2y requires:

- Python ≥ 3.8
- A working installation of [Quantum ESPRESSO](https://www.quantum-espresso.org/) (for `pw.x` and `kcw.x`)
- A working installation of [Yambo](https://www.yambo-code.eu/) (for `p2y` and `yambo`)

## Installation

### From PyPI

```bash
pip install k2y
```

### From source

```bash
git clone https://github.com/mikibonacci/k2y.git
cd k2y
pip install -e .
```

### Optional packages

Some routes need packages that are **not on PyPI** and so are not installed by `pip install k2y`. Install the ones you need by hand:

| Package | Needed for | Install |
|---|---|---|
| `ase-koopmans` | Reading a kcw.x output file from a path (`set_koopmans_eval(path=...)`, `k2y generate --eval`) | `pip install git+https://github.com/mikibonacci/ase_koopmans.git@add/pKI_diag` |
| `koopmans` | Running the example scripts (e.g. `00_koopmans_aiida.sh`) | `pip install git+https://github.com/mikibonacci/koopmans.git@aiida/kcp` |
| `aiida-yambo` | The AiiDA route (`KcwQpDatabaseGenerator.from_aiida`, `k2y.aiida`) | `pip install git+https://github.com/mikibonacci/aiida-yambo.git@new_cleanup` |
| `aiida-koopmans` | Running the AiiDA example (`examples/silicon_aiida_bse`) | `pip install git+https://github.com/mikibonacci/aiida-koopmans.git@working/before/refactoring` |

The AiiDA route also needs `aiida-core`, which is on PyPI and comes with the `aiida` extra:

```bash
pip install "k2y[aiida]"
```

### Verify the installation

```bash
k2y --help
```

You should see:

```text
Usage: k2y [OPTIONS] COMMAND [ARGS]...

Options:
  --help  Show this message and exit.

Commands:
  generate   Generate a Yambo ndb.QP from Koopmans eigenvalues.
  kpoints    Print the k-points card needed for a Koopmans interpolation run.
```

## Minimal example

If you already have a Yambo `SAVE` directory and a `kcw.x` output file, generating
the QP database is a single command:

```bash
k2y generate \
    --ns-db1   SAVE/ns.db1 \
    --eval     Si.kcw-ham_proj.out \
    --pwinput  Si.scf.in \
    --output   ndb.QP
```

Then place `ndb.QP` in your Yambo run directory and point to it in `yambo.in`:

```text
KfnQPdb = 'E < ./ndb.QP'
```

See the [Silicon BSE tutorial](../tutorials/silicon_bse.md) for a complete worked example.
