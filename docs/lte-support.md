# Building with LTE support

LTE support uses PLATO and a thermodynamic database. Their repositories require
CHESS access. The dependency helper selects them with:

```bash
INSTALL_PLATO=YES INSTALL_DATABASE=YES \
  ROOT_DIR=/path/to/Theseus \
  bash /path/to/Theseus/scripts/install-deps.sh
```

The other package selections in [Installing TPLs](build-install.md#installing-tpls)
also apply. For an existing MFEM, hypre, METIS, and GKlib installation, add
`INSTALL_MFEM=NO INSTALL_HYPRE=NO INSTALL_METIS=NO INSTALL_GKLIB=NO`.

Enable PLATO when configuring Theseus:

```bash
cmake -S /path/to/Theseus -B /path/to/build \
  -DCMAKE_PREFIX_PATH=/path/to/Theseus/tpl/install \
  -DTHESEUS_WITH_PLATO=ON \
  -DPLATO_DB_PATH=/path/to/Theseus/tpl/install/database
cmake --build /path/to/build --parallel 4
```

[Gas properties](gas-properties.md) and [Helmholtz LTE](helmholtz-eos.md)
describe the thermodynamic interfaces. Existing-build testing discovers PLATO
support and the database location from the CMake cache and includes the LTE
checks automatically; see [Running tests](test-runner.md).
