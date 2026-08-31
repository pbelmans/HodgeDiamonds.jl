module HodgeDiamondsOscarExt

using HodgeDiamonds
import Oscar

function _toric_fan_data(fan)
  Oscar.is_complete(fan) || throw(ArgumentError("the fan must be complete"))
  Oscar.is_smooth(fan) || throw(ArgumentError("the fan must be smooth"))

  ray_matrix = Oscar.matrix(Oscar.ZZ, Oscar.rays(fan))
  rays = [
    [BigInt(ray_matrix[i, j]) for j in axes(ray_matrix, 2)] for i in axes(ray_matrix, 1)
  ]
  incidence = Oscar.maximal_cones(Oscar.IncidenceMatrix, fan)
  maximal_cones = [sort!(collect(Oscar.row(incidence, i))) for i in axes(incidence, 1)]
  return ToricFanData(rays, maximal_cones)
end

HodgeDiamonds.toric_variety(fan::Oscar.PolyhedralFan) = toric_variety(_toric_fan_data(fan))

HodgeDiamonds.toric_variety(variety::Oscar.NormalToricVariety) =
  toric_variety(_toric_fan_data(Oscar.polyhedral_fan(variety)))

function HodgeDiamonds.toric_variety(polytope::Oscar.Polyhedron)
  Oscar.is_lattice_polytope(polytope) ||
    throw(ArgumentError("the polytope must be a lattice polytope"))
  Oscar.dim(polytope) == Oscar.ambient_dim(polytope) ||
    throw(ArgumentError("the polytope must be full-dimensional"))
  return toric_variety(_toric_fan_data(Oscar.normal_fan(polytope)))
end

function _same_ordered_fan(left, right)
  left.rays == right.rays || return false
  left_cones = Set(Tuple(sort(cone)) for cone in left.maximal_cones)
  right_cones = Set(Tuple(sort(cone)) for cone in right.maximal_cones)
  return left_cones == right_cones
end

function _toric_divisor_coefficients(definitions, data; variety=nothing)
  coefficients = []
  for definition in definitions
    current = if definition isa Oscar.ToricDivisor
      divisor_variety = Oscar.toric_variety(definition)
      same_ambient = if isnothing(variety)
        divisor_data = _toric_fan_data(Oscar.polyhedral_fan(divisor_variety))
        _same_ordered_fan(divisor_data, data)
      else
        divisor_variety === variety
      end
      same_ambient ||
        throw(ArgumentError("all divisors must belong to the ambient toric variety"))
      BigInt.(Oscar.coefficients(definition))
    else
      BigInt[coefficient for coefficient in definition]
    end
    push!(coefficients, current)
  end
  return coefficients
end

function HodgeDiamonds.toric_complete_intersection(fan::Oscar.PolyhedralFan, definitions)
  data = _toric_fan_data(fan)
  return toric_complete_intersection(data, _toric_divisor_coefficients(definitions, data))
end

function HodgeDiamonds.toric_complete_intersection(
  variety::Oscar.NormalToricVariety, definitions
)
  fan = Oscar.polyhedral_fan(variety)
  data = _toric_fan_data(fan)
  return toric_complete_intersection(
    data, _toric_divisor_coefficients(definitions, data; variety)
  )
end

function _polarization_coefficients(polytope, data)
  vertex_matrix = Oscar.matrix(Oscar.QQ, Oscar.vertices(polytope))
  coefficients = BigInt[]
  for ray in axes(data.rays, 1)
    coefficient =
      -minimum(
        sum(vertex_matrix[vertex, j] * data.rays[ray, j] for j in axes(data.rays, 2)) for
        vertex in axes(vertex_matrix, 1)
      )
    Oscar.denominator(coefficient) == 1 ||
      throw(ArgumentError("the polytope must be a lattice polytope"))
    push!(coefficients, BigInt(Oscar.numerator(coefficient)))
  end
  return coefficients
end

function HodgeDiamonds.toric_complete_intersection(polytope::Oscar.Polyhedron, degrees)
  Oscar.is_lattice_polytope(polytope) ||
    throw(ArgumentError("the polytope must be a lattice polytope"))
  Oscar.dim(polytope) == Oscar.ambient_dim(polytope) ||
    throw(ArgumentError("the polytope must be full-dimensional"))
  degree_values = try
    BigInt.(collect(degrees))
  catch
    throw(ArgumentError("polarization multiples must be positive integers"))
  end
  all(>(0), degree_values) ||
    throw(ArgumentError("polarization multiples must be positive integers"))
  data = _toric_fan_data(Oscar.normal_fan(polytope))
  polarization = _polarization_coefficients(polytope, data)
  divisors = [degree .* polarization for degree in degree_values]
  return toric_complete_intersection(data, divisors)
end

end
