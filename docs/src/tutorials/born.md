# Born ions


In this first tutorial, we’ll explore simple monoatomic systems that are spherically symmetric. We’ll work with *Born ions* — idealized models of ions represented as vacuum-filled spheres, with a single point charge at the center. For such systems, the electrostatic potentials can be computed analytically, which allows us to compare them to numerical approximations.

## Analytical potentials

Let’s start by generating a calcium ion and some observation points `Ξ`, evenly spaced along a line perpendicular to the ion “surface”:

``` julia
using NESSie.TestModel

name = "Ca"
ion  = bornion(name)
Ξ    = LinRange([0, 0, ion.radius - 0.2], [0, 0, ion.radius + 0.2], 100)
```

By default, the ion sphere is assumed to be embedded in water. For a given Born ion and observation points, we can compute the local and nonlocal electrostatic potentials using the [`espotential`](@ref) function and visualize the results as shown below:

``` julia
using Plots

born_local_es    = espotential(LocalES, Ξ, ion)
born_nonlocal_es = espotential(NonlocalES, Ξ, ion)

p = plot(getindex.(Ξ, 3), [born_local_es, born_nonlocal_es];
    title  = "Electrostatic potentials of $name Born ions in water",
    label  = ["Born (local)" "Born (nonlocal)"],
    xlabel = "Distance from point charge (Å)",
    ylabel = "Electrostatic potential (V)",
    legend = :bottomleft,
    yscale = :log10
)

# mark ion surface as vertical line
vline!(p, [ion.radius]; color = :black, lw = 2, label = nothing)
```

![](born_files/figure-commonmark/cell-4-output-1.svg)

## BEM approximation

Before computing the numerically approximated potentials, we first need to generate a suitable triangle mesh for the ion surface. This can be achieved through the [`Model`](@ref) constructor:

``` julia
model = Model(ion; lc_min = 0.05, lc_max = 0.08)
```

    Info    : Meshing 1D...
    Info    : [ 40%] Meshing curve 2 (Circle)
    Info    : Done meshing 1D (Wall 0.000150228s, CPU 0.000143s)
    Info    : Meshing 2D...
    Info    : Meshing surface 1 (Sphere, Frontal-Delaunay)
    Info    : Done meshing 2D (Wall 0.121956s, CPU 0.121956s)
    Info    : 2467 nodes 4972 elements
    Info    : Writing '/tmp/jl_uFyl8TCNej.msh'...
    Info    : Done writing '/tmp/jl_uFyl8TCNej.msh'

    NESSie.Model{Float64, NESSie.Triangle{Float64}}(nodes = 2467, elements = 4930, charges = 1)

The `lc_min` and `lc_max` parameters bound the characteristic length (roughly, the edge length in Å) of the generated triangles and thus control the number of triangles the sphere is represented by. They can be adjusted depending on the desired accuracy. We compute the electrostatic potentials the same way, but now pass parameters derived from the `model`:

``` julia
using NESSie.BEM

bem_local    = solve(LocalES,    model; method = :blas)
bem_nonlocal = solve(NonlocalES, model; method = :blas)

bem_local_es    = espotential(Ξ, bem_local)
bem_nonlocal_es = espotential(Ξ, bem_nonlocal)

plot!(p, getindex.(Ξ, 3), [bem_local_es, bem_nonlocal_es];
    label = ["BEM (local)" "BEM (nonlocal)"],
    marker = [:circle :plus],
    markersize = 2,
    markercolor = :black,
    linetype = :scatter
)
```

![](born_files/figure-commonmark/cell-6-output-1.svg)

The BEM-approximated potentials (markers) are overlaid on the analytical Born solutions (solid lines), showing close agreement between the two approaches. Note that the nonlocal Born formulas and the nonlocal BEM solver are based on two different approximations of the nonlocal model [\[Hil05\]](@ref "Bibliography"), so a small deviation between them remains even for very fine meshes (see [`BEM.solve`](@ref) and [`TestModel.BornIon`](@ref) for details).

## Solvation free energy

So far we’ve looked at how the electrostatic potential varies through space. A single, highly informative scalar quantity that captures the entire picture is the *polar solvation free energy* — the electrostatic work required to transfer the ion from vacuum into the solvent. This is also referred to as the *reaction field energy*. In full implicit-solvent calculations the total solvation free energy also includes a nonpolar contribution (cavity formation, dispersion, etc.), but the reaction field energy is typically the dominant term for charged and polar solutes.

NESSie provides a [`rfenergy`](@ref) function that computes this quantity directly for both Born ions and BEM results — always in units of kJ/mol:

``` julia
# Analytical energies
born_local_rfe    = rfenergy(LocalES, ion)
born_nonlocal_rfe = rfenergy(NonlocalES, ion)

# BEM-approximated energies
bem_local_rfe    = rfenergy(bem_local)
bem_nonlocal_rfe = rfenergy(bem_nonlocal);
```

For the local Born model this reduces to the classic Born equation

``` math
\Delta G_\text{solv} = -\frac{q^2}{8\pi\varepsilon_0\,R}\left(1 - \frac{1}{\varepsilon_\Sigma}\right)
```

with sphere radius $R$, charge $q$ and the solvent’s dielectric constant $\varepsilon_\Sigma$, so we expect `rfenergy(LocalES, ion)` to reproduce the analytical solvation energy. The nonlocal model adds solvent correlation effects through the high-frequency dielectric constant $\varepsilon_\infty$ and the correlation length $\lambda$, which is why the local and nonlocal solvation energies differ for the same ion (with the nonlocal energies matching experimental results more closely [\[Hil05\]](@ref "Bibliography")).

``` julia
using Printf

@printf "Born local:    %.4f kJ/mol\n" born_local_rfe
@printf "Born nonlocal: %.4f kJ/mol\n" born_nonlocal_rfe
```

    Born local:    -2702.5444 kJ/mol
    Born nonlocal: -1618.8041 kJ/mol

Finally, we can check how well the BEM approximation reproduces the analytical result:

``` julia
@printf "BEM local:    %.4f kJ/mol (analytical: %.4f)\n" bem_local_rfe    born_local_rfe
@printf "BEM nonlocal: %.4f kJ/mol (analytical: %.4f)\n" bem_nonlocal_rfe born_nonlocal_rfe
```

    BEM local:    -2705.2358 kJ/mol (analytical: -2702.5444)
    BEM nonlocal: -1589.4215 kJ/mol (analytical: -1618.8041)

Both approximations agree well with their analytical counterparts, with relative errors of about 0.1 % (local) and 2 % (nonlocal) for the surface mesh generated above. Finer meshes (smaller `lc_min` and `lc_max`) reduce the error of the local approximation further at the cost of larger BEM systems. The nonlocal difference, on the other hand, remains at about 2 % even for considerably finer meshes, since it is not a discretization error: The nonlocal BEM solver closes its system of equations with an approximate interface condition [\[Hil05\]](@ref "Bibliography") (Eq. 5.181) and converges to the exact solution of this approximate model (about -1588.8 kJ/mol for our ion), which differs slightly from the nonlocal Born formula.
