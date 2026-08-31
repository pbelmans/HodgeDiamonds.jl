# ── smooth complete toric varieties ────────────────────────────────────────────

"""
    ToricFanData(rays, maximal_cones)

Portable combinatorial input for a smooth complete toric variety. The rays are vectors
in ``\\mathbb{Z}^n`` (or the rows of an integer matrix), and every maximal cone is a vector
of **1-based** ray indices.

The constructor checks indices, primitive rays, unimodularity, and that every codimension-one
face belongs to exactly two maximal cones. The caller is responsible for the geometric fan
axiom for raw data. Native Oscar fan objects additionally use Oscar's complete-fan check.

# Examples

```jldoctest
julia> rays = [[1, 0], [0, 1], [-1, -1]];

julia> cones = [[1, 2], [2, 3], [1, 3]];

julia> data = ToricFanData(rays, cones);

julia> data.rays
3×2 Matrix{BigInt}:
  1   0
  0   1
 -1  -1

julia> data.maximal_cones
3-element Vector{Vector{Int64}}:
 [1, 2]
 [2, 3]
 [1, 3]
```
"""
struct ToricFanData
  rays::Matrix{BigInt}
  maximal_cones::Vector{Vector{Int}}

  ToricFanData(rays, maximal_cones, ::Val{:validated}) = new(rays, maximal_cones)
end

_toric_rows(rays::AbstractMatrix) =
  [BigInt[rays[i, j] for j in axes(rays, 2)] for i in axes(rays, 1)]
_toric_rows(rays) = [BigInt[entry for entry in ray] for ray in rays]

function ToricFanData(rays, maximal_cones)
  ray_rows = _toric_rows(rays)
  dimension = isempty(ray_rows) ? 0 : length(first(ray_rows))
  all(length(ray) == dimension for ray in ray_rows) ||
    throw(ArgumentError("all rays must have the same dimension"))
  ray_matrix = Matrix{BigInt}(undef, length(ray_rows), dimension)
  for (i, ray) in enumerate(ray_rows), j in eachindex(ray)
    ray_matrix[i, j] = ray[j]
  end

  cones = [Int[index for index in cone] for cone in maximal_cones]
  isempty(cones) && throw(ArgumentError("at least one maximal cone is required"))
  all(length(cone) == dimension for cone in cones) ||
    throw(ArgumentError("every maximal cone must contain dimension-many rays"))
  all(length(unique(cone)) == length(cone) for cone in cones) ||
    throw(ArgumentError("a maximal cone cannot repeat a ray"))
  all(1 <= index <= length(ray_rows) for cone in cones for index in cone) ||
    throw(ArgumentError("maximal-cone ray indices must be 1-based and in range"))
  length(Set(Tuple(sort(cone)) for cone in cones)) == length(cones) ||
    throw(ArgumentError("maximal cones must be distinct"))

  if dimension == 0
    length(cones) == 1 || throw(ArgumentError("the zero-dimensional fan has one cone"))
    return ToricFanData(ray_matrix, cones, Val(:validated))
  end

  length(Set(Tuple(ray) for ray in ray_rows)) == length(ray_rows) ||
    throw(ArgumentError("rays must be distinct"))
  all(foldl(gcd, abs.(ray); init=BigInt(0)) == 1 for ray in ray_rows) ||
    throw(ArgumentError("ray generators must be primitive and nonzero"))
  Set(index for cone in cones for index in cone) == Set(eachindex(ray_rows)) ||
    throw(ArgumentError("every ray must occur in a maximal cone"))

  for cone in cones
    generator_matrix = matrix(ZZ, ray_matrix[cone, :])
    abs(det(generator_matrix)) == 1 ||
      throw(ArgumentError("every maximal cone must be smooth"))
  end

  facet_to_cones = Dict{Tuple,Vector{Int}}()
  for (cone_index, cone) in enumerate(cones), omitted in eachindex(cone)
    facet = Tuple(sort([cone[j] for j in eachindex(cone) if j != omitted]))
    push!(get!(facet_to_cones, facet, Int[]), cone_index)
  end
  all(length(incidences) == 2 for incidences in values(facet_to_cones)) ||
    throw(ArgumentError("every codimension-one face must belong to two maximal cones"))

  adjacent = [Int[] for _ in cones]
  for incidences in values(facet_to_cones)
    first_cone, second_cone = incidences
    push!(adjacent[first_cone], second_cone)
    push!(adjacent[second_cone], first_cone)
  end
  seen = Set([1])
  queue = [1]
  while !isempty(queue)
    cone = popfirst!(queue)
    for neighbour in adjacent[cone]
      if neighbour ∉ seen
        push!(seen, neighbour)
        push!(queue, neighbour)
      end
    end
  end
  length(seen) == length(cones) ||
    throw(ArgumentError("the maximal-cone adjacency graph must be connected"))

  return ToricFanData(ray_matrix, cones, Val(:validated))
end

function _toric_cone_counts(data::ToricFanData)
  dimension = size(data.rays, 2)
  faces = [Set{Tuple}() for _ in 0:dimension]
  for cone in data.maximal_cones, face_dimension in 0:dimension
    for face in combinations(cone, face_dimension)
      push!(faces[face_dimension + 1], Tuple(sort(face)))
    end
  end
  return BigInt[length(faces_of_dimension) for faces_of_dimension in faces]
end

"""
    toric_variety(data::ToricFanData)
    toric_variety(rays, maximal_cones)

Hodge diamond of the smooth complete toric variety specified by portable fan data.
Oscar extensions also accept a `PolyhedralFan`, `NormalToricVariety`, or full-dimensional
lattice polytope directly when Oscar is loaded.

If ``c_k`` is the number of ``k``-dimensional cones and the variety has dimension ``n``,
the coefficient of ``t^p`` in

```math
\\sum_{k=0}^n c_k t^k(1-t)^{n-k}
```

is ``h^{p,p}``; all off-diagonal Hodge numbers vanish.

# Examples

```jldoctest
julia> rays = [1 0; 0 1; -1 -1];

julia> cones = [[1, 2], [2, 3], [1, 3]];

julia> toric_variety(rays, cones) == Pn(2)
true

julia> toric_variety([[1], [-1]], [[1], [2]]) == Pn(1)
true

julia> toric_variety([[1, 0], [0, 1]], [[1, 2]])
ERROR: ArgumentError: every codimension-one face must belong to two maximal cones
```
"""
function toric_variety(data::ToricFanData)
  dimension = size(data.rays, 2)
  cone_counts = _toric_cone_counts(data)
  diagonal = BigInt[
    sum(
      (-1)^(p - k) * cone_counts[k + 1] * binomial(BigInt(dimension - k), p - k) for
      k in 0:p
    ) for p in 0:dimension
  ]
  return HodgeDiamond(
    sum(diagonal[p + 1] * (x * y)^p for p in 0:dimension);
    from_variety=true,
    description="smooth complete toric variety",
  )
end

toric_variety(rays, maximal_cones) = toric_variety(ToricFanData(rays, maximal_cones))

# ── ample toric complete intersections ─────────────────────────────────────────

function _toric_localisation_weights(data::ToricFanData, divisors)
  dimension = size(data.rays, 2)
  fixed_point_data = []
  all_cotangent_weights = Vector{BigInt}[]

  for cone in data.maximal_cones
    generator_matrix = matrix(ZZ, data.rays[cone, :])
    inverse = inv(generator_matrix)
    dual_basis = transpose(inverse)
    cotangent_weights = [
      BigInt[dual_basis[i, j] for j in 1:dimension] for i in 1:dimension
    ]
    append!(all_cotangent_weights, cotangent_weights)

    local_characters = Vector{BigInt}[]
    for divisor in divisors
      local_character_matrix =
        inverse * matrix(
          ZZ, dimension, 1, [-divisor[index] for index in cone]
        )
      local_character = BigInt[local_character_matrix[i, 1] for i in 1:dimension]
      for ray_index in axes(data.rays, 1)
        ray_index in cone && continue
        pairing = sum(
          local_character[j] * data.rays[ray_index, j] for j in 1:dimension
        )
        pairing > -divisor[ray_index] ||
          throw(ArgumentError("every defining divisor must be ample"))
      end
      push!(local_characters, local_character)
    end
    push!(fixed_point_data, (cotangent_weights, local_characters))
  end

  one_parameter_subgroup = nothing
  for base in 1:(length(all_cotangent_weights) * dimension + 1)
    candidate = BigInt[BigInt(base)^exponent for exponent in 0:(dimension - 1)]
    if all(
      sum(weight[i] * candidate[i] for i in 1:dimension) != 0 for
      weight in all_cotangent_weights
    )
      one_parameter_subgroup = candidate
      break
    end
  end
  isnothing(one_parameter_subgroup) &&
    error("could not find a generic one-parameter subgroup")

  return [
    (
      [
        sum(weight[i] * one_parameter_subgroup[i] for i in 1:dimension) for
        weight in cotangent_weights
      ],
      [
        -sum(weight[i] * one_parameter_subgroup[i] for i in 1:dimension) for
        weight in local_characters
      ],
    ) for (cotangent_weights, local_characters) in fixed_point_data
  ]
end

function _chi_y_toric_complete_intersection(fixed_point_data, dimension, value)
  L, t = laurent_series_field(QQ, 2dimension + 4, :t)
  s = 1 + t
  character(exponent) = exponent >= 0 ? s^exponent : inv(s^(-exponent))
  hodge(c) = (1 + value * c) * inv(1 - c)
  koszul(c) = (1 - c) * inv(1 + value * c)

  total = sum(fixed_point_data; init=zero(L)) do fixed_point
    cotangent_exponents, conormal_exponents = fixed_point
    prod((hodge(character(e)) for e in cotangent_exponents); init=one(L)) *
    prod((koszul(character(e)) for e in conormal_exponents); init=one(L))
  end
  precision(total) > 0 || error("the poles at the identity swallowed the precision")
  return coeff(total, 0)
end

function _toric_ample_complete_intersection(
  ambient::HodgeDiamond, codimension::Int, genus
)
  complete_intersection_dimension = dimension(ambient) - codimension
  numbers = BigInt[
    if p + q < complete_intersection_dimension
      ambient[p, q]
    elseif p + q > complete_intersection_dimension
      ambient[complete_intersection_dimension - p, complete_intersection_dimension - q]
    else
      BigInt(0)
    end for p in 0:complete_intersection_dimension,
    q in 0:complete_intersection_dimension
  ]
  for p in 0:complete_intersection_dimension
    known = sum(
      (-1)^q * numbers[p + 1, q + 1] for q in 0:complete_intersection_dimension
    )
    genus_value = coeff(genus, p)
    denominator(genus_value) == 1 || error("localisation produced a nonintegral genus")
    value = BigInt(numerator(genus_value))
    numbers[p + 1, complete_intersection_dimension - p + 1] =
      (-1)^(complete_intersection_dimension - p) * (value - known)
  end
  return HodgeDiamond(numbers; from_variety=true)
end

"""
    toric_complete_intersection(data::ToricFanData, divisor_coefficients)
    toric_complete_intersection(rays, maximal_cones, divisor_coefficients)

Hodge diamond of a smooth complete intersection of ample torus-invariant Cartier divisors
in a smooth complete toric variety. Each divisor is specified by one integer coefficient
per ray. Oscar extensions also accept native toric varieties, fans, and divisors. For an
Oscar lattice polytope, positive integers specify multiples of its polarization.

Sommese's weak Lefschetz theorem determines all Hodge numbers away from the middle row.
Fixed-point localization computes the ``\\chi_y`` genus and hence the middle entries. No
ranks of maps in long exact sequences are assumed.

# Examples

A plane cubic from portable fan and divisor data:

```jldoctest
julia> rays = [1 0; 0 1; -1 -1];

julia> cones = [[1, 2], [2, 3], [1, 3]];

julia> toric_complete_intersection(rays, cones, [[0, 0, 3]]) == curve(1)
true
```

The result agrees with the projective-space formula, here for a quintic threefold:

```jldoctest
julia> rays = [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1; -1 -1 -1 -1];

julia> cones = [[j for j in 1:5 if j != i] for i in 1:5];

julia> toric_complete_intersection(rays, cones, [[0, 0, 0, 0, 5]]) ==
         complete_intersection([5], 3)
true
```

Nonample inputs are rejected:

```jldoctest
julia> toric_complete_intersection([1 0; 0 1; -1 -1], [[1, 2], [2, 3], [1, 3]], [[0, 0, 0]])
ERROR: ArgumentError: every defining divisor must be ample
```
"""
function toric_complete_intersection(data::ToricFanData, divisor_coefficients)
  divisors = [
    BigInt[coefficient for coefficient in divisor] for divisor in divisor_coefficients
  ]
  isempty(divisors) && return toric_variety(data)
  number_of_rays = size(data.rays, 1)
  all(length(divisor) == number_of_rays for divisor in divisors) ||
    throw(ArgumentError("each divisor needs one coefficient per ray"))
  length(divisors) <= size(data.rays, 2) ||
    throw(ArgumentError("that many hypersurfaces cut out nothing"))

  fixed_point_data = _toric_localisation_weights(data, divisors)
  complete_intersection_dimension = size(data.rays, 2) - length(divisors)
  nodes = QQ.(0:complete_intersection_dimension)
  genus = interpolate(
    polynomial_ring(QQ, :y)[1],
    nodes,
    [
      _chi_y_toric_complete_intersection(fixed_point_data, size(data.rays, 2), value) for
      value in nodes
    ],
  )
  return _toric_ample_complete_intersection(toric_variety(data), length(divisors), genus)
end

toric_complete_intersection(rays, maximal_cones, divisor_coefficients) =
  toric_complete_intersection(ToricFanData(rays, maximal_cones), divisor_coefficients)
