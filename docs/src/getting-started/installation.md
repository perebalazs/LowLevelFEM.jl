# Installation

Install the package from the Julia package registry:

```julia
using Pkg
Pkg.add("LowLevelFEM")
```

Load the package:

```julia
using LowLevelFEM
```

LowLevelFEM re-exports `gmsh` via `gmsh_jll`, so no separate `Gmsh.jl` package is required for standard workflows.

## Verify Setup

```julia
using LowLevelFEM

gmsh.initialize()
gmsh.finalize()
```

If this runs without error, your setup is ready.

## Embedded Gmsh interface

`openPreProcessor()` and `openPostProcessor()` use the same in-memory Gmsh
session as the solver. Installing LowLevelFEM brings in the GUI through
`gmsh_jll`. A separate Gmsh installation is unnecessary.

LowLevelFEM currently selects `gmsh_jll` 4.x because the 5.0.0 and 5.0.1
builds omit FLTK. A graphical display is needed only when opening a window.

If an existing development environment still loads a headless build after
the compatibility change, update the dependencies in that environment and
restart Julia.

```julia
using Pkg
Pkg.update("LowLevelFEM"; preserve=Pkg.PRESERVE_DIRECT)
```
