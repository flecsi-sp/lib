flsp_headers(
  functors.hh
  interface.hh
  partition.hh
)

set(COLORING_INPUTS
  ${FLSP_DATA_DIR}/mesh/3d/mesh3d-4x4x4-poly.vtu
  ${FLSP_DATA_DIR}/mesh/3d/mesh3d-irregular-poly.vtu
  ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8.x3d
  ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8.mat1
  ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8.mat2
  ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8.bnd1
  ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8.bnd2
  ${FLSP_DATA_DIR}/mesh/1d/mesh1d-8.msh
)

flsp_add_unit(mesh
  SOURCES
    test/mesh.cc
  LIBRARIES
    FleCSI-SP::FleCSI-SP
  INPUTS
    ${COLORING_INPUTS}
)
