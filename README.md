# MRSIM-ALIYAH (Public Subset)

This repository contains a public subset of the MRSIM-ALIYAH codebase — a
block-structured adaptive mesh refinement (AMR) framework for compressible
reactive flow simulation.

## Scope

This public release includes utility and infrastructure code only:

- **Data structures**: Grid, mesh, block partitioning, memory management
- **Utilities**: Math helpers, I/O, parallel tasking (TBB), non-dimensionalization
- **Spatial discretization**: WENO/ENO reconstruction interface (header only)
- **Level-set infrastructure**: Cell-level interface tracking data structures
- **Weakly compressible solver**: Roe-type Riemann solver module
- **1D detonation initial condition**: `ApplySlabCJCase` (with placeholder parameters)

The core compressible reactive-flow solver, explosive material parameters,
and shock-physics models are **not** included in this public release.

## Contents

```
.
├── Blockconfig.h          Block dimension macros
├── Mypool.h               TBB-backed memory pool template
├── Timesolver.h           Solver interface (abstract base)
├── globaldata.h           Fundamental types and enumerations
├── glbcls.h               Global class declarations (stripped)
├── glbfunc.h/cpp          Math utility functions
├── global_io.h/cpp        ASCII/binary I/O utilities
├── parallelfunc.h/cpp     TBB parallel helpers
├── mesh.cpp / meshlevel.cpp       Mesh infrastructure
├── gridlevel.cpp / grids.cpp      Grid data structures
├── packlevel.cpp / cellpack.cpp   Block partitioning
├── regiontag.cpp                  Region labelling
├── memlevel.cpp                   Per-level memory management
├── Memfluid.cpp / MemLset.cpp     Fluid and level-set memory
├── GPUfluid.cpp                   GPU solver memory setup
├── LScell.cpp                     Level-set cell operations
├── Referencestate.cpp             Non-dimensionalization
├── material.cpp                   Material property setup
├── init.cpp                       Initialization orchestration
├── Reconstruction.h               WENO/ENO declarations
├── udfIniCondition.cpp            1D slab CJ initial condition
├── modules/weakly_compressible/   Weakly compressible solver
├── Makefile                       Build system
└── LICENSE                        License
```

## Build

This subset is not intended to compile as a standalone project — it depends on
TBB and CUDA libraries, and excludes several required source files and headers.
It is provided for reference and educational purposes.

## License

See [LICENSE](LICENSE).
