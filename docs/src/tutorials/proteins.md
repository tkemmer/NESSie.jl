# Protein electrostatics


In this tutorial, we apply NESSie’s nonlocal boundary element method (BEM) to a real protein structure. We’ll solve the nonlocal electrostatics problem for the protein [2LZX](https://www.rcsb.org/structure/2LZX), compute the resulting electrostatic potential on a 3D grid, and visualize the positive and negative potential isosurfaces. Afterwards, we take a closer look at the available solver methods and compare the local and nonlocal solvation free energies of the protein.

## Model setup

``` julia
using NESSie.BEM
using CairoMakie
import GeometryBasics

model = Format.readhmo(nessie_data_path("benchmark/2lzx-5k.hmo"))
bem   = solve(NonlocalES, model; method = :blas)

f, ax, plt = mesh(GeometryBasics.mesh(model); color = :gray)
```

![](proteins_files/figure-commonmark/cell-3-output-1.png)

We read the protein structure from an `.hmo` file using [`Format.readhmo`](@ref), which loads the surface mesh and embedded point charges in a single step. The electrostatic problem is then solved via the BEM with `solve(NonlocalES, model)`. The resulting `bem` object can be used to evaluate the electrostatic potential anywhere in space.

The protein surface is rendered in gray to give context for the potential visualization that follows.

Since `.hmo` files do not specify any system parameters, the model uses NESSie’s default values (see [`defaultopt`](@ref)), which can be inspected via `model.params`:

``` julia
model.params
```

    NESSie.Option{Float64}(εΩ = 2.0, εΣ = 78.0, ε∞ = 1.8, λ = 20.0)

The parameters correspond to the dielectric constants of the protein ($\varepsilon_\Omega$) and the solvent ($\varepsilon_\Sigma$), as well as the high-frequency dielectric constant $\varepsilon_\infty$ and the correlation length $\lambda$ of the nonlocal model. Different values can be set via [`Option`](@ref), e.g., `model.params = Option(4.0, 78.0, 1.8, 15.0)`, but need to be in place *before* calling `solve`.

## Electrostatic potential isosurfaces

``` julia
gridsize = 40
box = GeometryBasics.Rect(model; padding = 6.0)

x = range(box.origin[1], box.origin[1] + box.widths[1]; length=gridsize)
y = range(box.origin[2], box.origin[2] + box.widths[2]; length=gridsize)
z = range(box.origin[3], box.origin[3] + box.widths[3]; length=gridsize)

Ξ = [[xi, yi, zi] for xi in x, yi in y, zi in z]
```

We construct a uniform 3D observation grid covering the bounding box of the protein (see [`GeometryBasics.Rect`](@ref)), with a 6 Å padding around it and 40 points along each axis. The total electrostatic potential — including both the molecular (Coulombic) contribution and the reaction field from the solvent response — is then evaluated at every grid point using [`espotential`](@ref).

Finally, we use the Marching Cubes algorithm to extract isosurfaces at potential values of +0.3 V (positive potential, shown in blue) and −0.3 V (negative potential, shown in red). These isosurfaces provide an intuitive 3D view of the protein’s electrostatic landscape, highlighting regions where the potential attracts or repels ions.

``` julia
using MarchingCubes

pot = espotential(Ξ, bem)

mc1 = MC(pot; x, y, z)
march(mc1, 0.3)
isosurf1 = MarchingCubes.makemesh(GeometryBasics, mc1)

mc2 = MC(pot; x, y, z)
march(mc2, -0.3)
isosurf2 = MarchingCubes.makemesh(GeometryBasics, mc2)

mesh!(ax, isosurf1; color = :blue, alpha = 0.1)
mesh!(ax, isosurf2; color = :red, alpha = 0.1)
f
```

![](proteins_files/figure-commonmark/cell-6-output-1.png)

## Choosing a solver

So far, we have solved the BEM system with `method = :blas`, which assembles the full system matrix explicitly and solves it using dense linear algebra routines. This is fast for small and medium-sized systems, but the memory demands scale quadratically with the number of surface triangles: For our mesh with roughly 5000 triangles, the explicit nonlocal solver already requires about 2 GB of memory, and a mesh with 20000 triangles would require about 32 GB.

The default method `:gmres` instead uses implicit representations of the system matrices together with the iterative GMRES solver, so that its memory demands scale only linearly with the number of surface triangles. This makes it possible to solve much larger systems, but at the cost of (potentially substantially) longer computation times. Both methods yield the same results up to the solver tolerance:

``` julia
using Printf

bem_gmres = solve(NonlocalES, model; verbose = false)

@printf "BLAS:  %.4f kJ/mol\n" rfenergy(bem)
@printf "GMRES: %.4f kJ/mol\n" rfenergy(bem_gmres)
```

    BLAS:  -460.2931 kJ/mol
    GMRES: -460.2931 kJ/mol

Here, `verbose = false` suppresses the convergence log GMRES prints by default. All other keyword arguments of `solve` are passed on to the GMRES implementation of [IterativeSolvers.jl](https://iterativesolvers.julialinearalgebra.org/stable/linear_systems/gmres/), e.g., to adjust the solver tolerance.

For large systems, the computation times of the `:gmres` method can be reduced considerably by offloading the computations to a GPU. Currently, such an implementation is available for CUDA-capable GPUs through the [CuNESSie.jl](https://github.com/tkemmer/CuNESSie.jl) package, which provides drop-in replacements for NESSie’s implicit BEM solvers and post-processors, retaining their linear memory demands [\[Kem23\]](@ref "Bibliography"). To use them, simply replace `using NESSie.BEM` by `using CuNESSie` in your code.

## Local vs. nonlocal electrostatics

Using the same model, we can also solve the local electrostatics problem and compare the polar solvation free energies (reaction field energies) of both models via [`rfenergy`](@ref):

``` julia
bem_local = solve(LocalES, model; method = :blas)

@printf "Local:    %.4f kJ/mol\n" rfenergy(bem_local)
@printf "Nonlocal: %.4f kJ/mol\n" rfenergy(bem)
```

    Local:    -1187.7677 kJ/mol
    Nonlocal: -460.2931 kJ/mol

In NESSie’s nonlocal model, the dielectric response of the solvent is reduced on length scales below the correlation length $\lambda$, where it approaches $\varepsilon_\infty$ rather than $\varepsilon_\Sigma$. As a result, the solvent screens the protein’s charges less effectively at short distances, which reduces the magnitude of the polar solvation free energy compared to the local model. The strength of this effect depends on the system and the model parameters: For our protein and $\lambda = 20$ Å, the magnitude drops by more than half.
