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

end
