```@meta
DocTestSetup = :(using AbstractAlgebra, HodgeDiamonds)
```

# Constructions

## Elementary constructions

```@docs
point
lefschetz
Pn
hypersurface
weighted_hypersurface
cyclic_cover
complete_intersection
complete_intersection_product_projective_spaces
complete_intersection_grassmannian
```

## Curves and moduli spaces of sheaves on them

```@docs
curve
symn
jacobian
moduli_vector_bundles
moduli_higgs_bundles
seshadris_desingularisation
narasimhan_ramanans_desingularisation
kirwans_desingularisation
moduli_parabolic_vector_bundles_rank_two
quot_scheme_curve
```

## Surfaces and moduli spaces of sheaves on them

```@docs
surface
ruled
K3
bielliptic
enriques
hilbn
nestedhilbn
hilbtwo
hilbthree
enriques_hilbn_cover
hopf
inoue
kodaira_primary
kodaira_secondary
```

## Abelian varieties and related objects

```@docs
abelian
kummer_resolution
```

## Fano varieties

These are Hodge diamonds of Fano varieties in the sense that their anticanonical bundle is
ample.

```@docs
fano_threefold
gushel_mukai
```

## Fano varieties of linear subspaces

The term "Fano variety" can also mean a variety parametrising linear subspaces on another
variety. These are moduli spaces, and some of them are Fano in the first sense too.

```@docs
fano_variety_intersection_quadrics_even
fano_variety_intersection_quadrics_odd
fano_variety_lines_cubic
```

## Hilbert schemes of subvarieties of low degree

Parametrising quadrics and cubics rather than linear subspaces.

```@docs
hilbert_scheme_quadrics_quadric
hilbert_scheme_twisted_cubics_cubic_fourfold
```

## Homogeneous varieties and closely related constructions

These are also all Fano varieties, but they are grouped together because of their similar
origin.

```@docs
partial_flag_variety
generalised_grassmannian
grassmannian
orthogonal_grassmannian
symplectic_grassmannian
lagrangian_grassmannian
horospherical
odd_symplectic_grassmannian
```

## Moduli spaces attached to quivers

```@docs
quiver_moduli
slope
```

## Hyperkähler varieties

```@docs
K3n
generalised_kummer
ogrady6
ogrady10
```

## Other

```@docs
Mzeronbar
brauer_severi
```
