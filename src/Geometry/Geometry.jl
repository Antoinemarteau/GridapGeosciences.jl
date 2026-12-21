module Geometry
using Gridap
using Gridap.Geometry, Gridap.Fields, Gridap.Arrays, Gridap.CellData, Gridap.ReferenceFEs
using Gridap.Adaptivity, Gridap.Helpers, Gridap.Visualization
using Gridap.Algebra, Gridap.FESpaces
using LinearAlgebra
using FillArrays
import Gridap.TensorValues: symmetric_part, SymTensorValue, ThirdOrderTensorValue, contracted_product
import Gridap.Geometry: Grid, GridView
import Gridap.Geometry: get_cell_metric, get_cell_inv_metric
import GridapGeosciences.Helpers: J
import GridapGeosciences.Fields: CubedSphereMap, CubedSphereWithThicknessMap
using Gridap.TensorValues: ProductTensorValue, SymNTensorValue, ContraVectorValue, Cov, Con

include("CoarseMeshes.jl")
include("CylinderMesh.jl")
include("MobiusStripMesh.jl")
include("TorusMesh.jl")
include("CubedSphereMesh.jl")
include("CubedSphereWithThicknessMesh.jl")
include("ExtrudedCubedSphereWithThicknessMesh.jl")
include("AtlasGrids.jl")
include("AtlasDiscreteModels.jl")

export AtlasGrid, AtlasDiscreteModel
export IntrinsicAtlasDiscreteModel, ExtrinsicAtlasDiscreteModel
export IntrinsicManifold, ExtrinsicManifold

export CylinderMesh
export MobiusStripMesh
export TorusMesh
export CubedSphereMesh
export CubedSphereWithThicknessMesh
export ExtrudedCubedSphereWithThicknessMesh

export get_atlas_grid
export get_cell_ambient_maps, get_cell_metric, get_cell_inv_metric
export get_cell_chart_metric, get_cell_chart_inv_metric
export get_coarse_mesh
export JtJ
export generate_refined_models

import Gridap.Geometry: TriangulationView
import Gridap.Geometry: FaceToCellGlue, FaceCompressedVector, push_normal

using GridapGeosciences.Fields

using GridapGeosciences.Helpers
import GridapGeosciences.Helpers: inv_metric
import GridapGeosciences.Helpers: perp

include("BoundaryTriangulations.jl")

export pullback_area_form
export pushforward_normal, pushforward_reference_normal, pushforward_parametric_normal

export NPANELS, CUBE_HALF_EDGE

end
