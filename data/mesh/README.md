# Mesh test data

Mesh files use `mesh<dimension>d-<resolution>[-poly].<format>`.  The `poly`
suffix identifies VTK polygon or polyhedron cells rather than the corresponding
fixed cell type.  Nonuniform meshes use a descriptive name in place of a
resolution, such as `mesh3d-irregular-poly.vtu`.

Files with a shared stem form one fixture.  In particular, `.mat*` and `.bnd*`
files provide material and boundary subsets for the corresponding `.x3d`
mesh.

The retained fixtures provide:

- Simple text meshes in one, two, and three dimensions.
- X3D meshes in two and three dimensions, including material and boundary data.
- A three-dimensional ExodusII mesh.
- VTK meshes in every supported dimension, including fixed hexahedra, regular
  polygons/polyhedra, and an irregular polyhedral mesh.
