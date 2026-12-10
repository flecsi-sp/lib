flsp_headers(
  base.hh
  exodus.hh
  models.hh
  simple.hh
  types.hh
  vtk.hh
  x3d.hh
)

flsp_add_unit(vtk
  SOURCES
    test/vtk.cc
  LIBRARIES
    FleCSI-SP::FleCSI-SP
  INPUTS
    ${FLSP_DATA_DIR}/mesh/1d/mesh1d-8.vtu
    ${FLSP_DATA_DIR}/mesh/2d/mesh2d-8x8-poly.vtu
    ${FLSP_DATA_DIR}/mesh/3d/mesh3d-2x2x2.vtu
    ${FLSP_DATA_DIR}/mesh/3d/mesh3d-2x2x2-poly.vtu
    ${FLSP_DATA_DIR}/mesh/3d/mesh3d-8x8x8-poly.vtu
    ${FLSP_DATA_DIR}/mesh/3d/mesh3d-irregular-poly.vtu
  PROCS
    1 2
)
