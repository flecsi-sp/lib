from spack_repo.builtin.build_systems.cmake import CMakePackage
from spack.package import *

class FlecsiSp(CMakePackage):
    """The FleCSI-SP library provides utilities for creating FleCSI specializations
    """

    ############################################################################
    # Info
    ############################################################################

    homepage = "http://flecsi-sp.org/"
    git = "ssh://git@re-git.lanl.gov:10022/flecsi-sp/lib.git"
    maintainers("bergen")

    ############################################################################
    # Versions
    ############################################################################

    version("develop", branch="develop")

    ############################################################################
    # Variants
    ############################################################################

    variant("exodusii", default=True,
            description="Build with support for the ExodusII file format"
    )
    variant("x3d", default=True,
            description="Build with support for the X3D file format"
    )
    variant("format", default=False,
        description="add dependencies for format check")
    variant("documentation", default=False, description="Enable documentation")
    variant("zoltan", default=False, description="Enable domain decomposition via Zoltan")
    variant("vtk", default=False, description="Enable VTK support")

    ############################################################################
    # Dependnencies
    ############################################################################

    depends_on("c")
    depends_on("cxx")

    depends_on("flecsi@2.4.0:")

    depends_on("exodusii", when="+exodusii")

    depends_on("py-sphinx", when="+documentation")
    depends_on("py-sphinx-rtd-theme", when="+documentation")
    depends_on("py-sphinxcontrib-tikz", when="+documentation")
    depends_on("doxygen", when="+documentation")
    depends_on("graphviz", when="+documentation")
    depends_on("llvm@18", when="+format")
    depends_on("parmetis@4.0.3:")
    depends_on("zoltan+parmetis+mpi", when="+zoltan")
    depends_on("vtk", when="+vtk")

    ############################################################################
    # Build
    ############################################################################

    def cmake_args(self):
        spec = self.spec

        options = [
            self.define_from_variant("ENABLE_EXODUSII", "exodusii"),
            self.define_from_variant("ENABLE_X3D", "x3d"),
            self.define_from_variant("ENABLE_DOCUMENTATION", "documentation"),
            self.define_from_variant("ENABLE_ZOLTAN", "zoltan"),
            self.define_from_variant("ENABLE_VTK", "vtk"),
            self.define("ENABLE_UNIT_TESTS", self.run_tests)
        ]

        return options

