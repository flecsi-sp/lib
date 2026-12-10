#include "mesh.hh"

#include "../../io/exodus.hh"
#include "../../io/simple.hh"
#include "../../io/types.hh"
#include "../../io/vtk.hh"
#include "../../io/x3d.hh"

#include <flecsi/util/mpi.hh>
#include <flecsi/util/unit.hh>

#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace unit;

int
polyhedron_edge_test(flecsi::scheduler &) {
  UNIT("POLYHEDRON EDGES") {
    util::crs c2v;
    c2v.add_row({0, 1, 2, 3, 4});

    util::crs c2f;
    c2f.add_row({0, 1, 2, 3, 4});
    std::map<policy<3>::index_space, util::crs> auxiliaries;
    auxiliaries.try_emplace(policy<3>::faces, std::move(c2f));

    std::optional<util::crs> f2v{std::in_place};
    f2v->add_row({0, 1, 2, 3});
    f2v->add_row({0, 4, 1});
    f2v->add_row({1, 4, 2});
    f2v->add_row({2, 4, 3});
    f2v->add_row({3, 4, 0});

    std::optional<std::map<util::gid, util::id>> fg2l{std::in_place};
    for(util::id f{0}; f < 5; ++f) {
      fg2l->try_emplace(f, f);
    } // for

    auto [edges, auxiliary_connectivity] =
      io::create_cell_entities<policy, 3, policy<3>::edges>(
        std::make_tuple(util::gid{0}, util::id{0}, util::id{0}),
        c2v,
        auxiliaries,
        f2v,
        fg2l);

    std::set<std::pair<util::gid, util::gid>> actual;
    for(auto const & edge : edges) {
      EXPECT_EQ(edge.size(), std::size_t{2});
      actual.emplace(edge[0], edge[1]);
    } // for

    EXPECT_EQ(edges.size(), std::size_t{8});
    EXPECT_EQ(actual.size(), std::size_t{8});
    EXPECT_TRUE(actual.count({0, 1}));
    EXPECT_TRUE(actual.count({0, 3}));
    EXPECT_TRUE(actual.count({0, 4}));
    EXPECT_TRUE(actual.count({1, 2}));
    EXPECT_TRUE(actual.count({1, 4}));
    EXPECT_TRUE(actual.count({2, 3}));
    EXPECT_TRUE(actual.count({2, 4}));
    EXPECT_TRUE(actual.count({3, 4}));
    EXPECT_TRUE(auxiliary_connectivity.empty());
  };
} // polyhedron_edge_test

template<std::size_t D>
int
mesh_initialization_test(flecsi::scheduler & sch) {
  std::string filename;
  std::vector<std::string> matfiles;
  std::vector<std::string> bndfiles;

  UNIT("TASK") {
    if constexpr(D == 1) {
      filename = "mesh1d-8.msh";
    }
    else if constexpr(D == 2) {
      filename = "mesh2d-8x8.x3d";
      matfiles.push_back("mesh2d-8x8.mat1");
      matfiles.push_back("mesh2d-8x8.mat2");
      bndfiles.push_back("mesh2d-8x8.bnd1");
      bndfiles.push_back("mesh2d-8x8.bnd2");
    }
    else /* D == 3 */ {
      // filename = "mesh3d-8x8x8-poly.vtu";
      filename = "mesh3d-irregular-poly.vtu";
    } // if

    typename mesh<D>::user_data user_data;
    typename mesh<D>::ptr m;
    sch.allocate(m,
      typename mesh<D>::mpi_coloring(
        sch, sch.runtime(), filename, matfiles, bndfiles, user_data),
      user_data);
  }; // UNIT
} // mesh_initialization_test

int
mesh_initialization(flecsi::scheduler & sch) {
  UNIT() {
    EXPECT_EQ(polyhedron_edge_test(sch), 0);
    EXPECT_EQ(mesh_initialization_test<1>(sch), 0);
    EXPECT_EQ(mesh_initialization_test<2>(sch), 0);
    EXPECT_EQ(mesh_initialization_test<3>(sch), 0);
  };
} // mesh_initialization

flecsi::util::unit::driver<mesh_initialization> driver;

// I/O support.
const inline bool register_simple_1d =
  io::io_factory<policy, 1>::instance().register_type("msh",
    io::simple_handler<policy, 1>);
const inline bool register_simple_2d =
  io::io_factory<policy, 2>::instance().register_type("msh",
    io::simple_handler<policy, 2>);
const inline bool register_simple_3d =
  io::io_factory<policy, 3>::instance().register_type("msh",
    io::simple_handler<policy, 3>);

const inline bool register_x3d_1d =
  io::io_factory<policy, 2>::instance().register_type("x3d",
    io::x3d_handler<policy, 2>);
const inline bool register_x3d_2d =
  io::io_factory<policy, 3>::instance().register_type("x3d",
    io::x3d_handler<policy, 3>);

const inline bool register_vtu_1d =
  io::io_factory<policy, 1>::instance().register_type("vtu",
    io::vtk_handler<policy, 1>);
const inline bool register_vtu_2d =
  io::io_factory<policy, 2>::instance().register_type("vtu",
    io::vtk_handler<policy, 2>);
const inline bool register_vtu_3d =
  io::io_factory<policy, 3>::instance().register_type("vtu",
    io::vtk_handler<policy, 3>);

const inline bool register_exodusii_1d =
  io::io_factory<policy, 1>::instance().register_type("exo",
    io::exodus_handler<policy, 1>);
const inline bool register_exodusii_2d =
  io::io_factory<policy, 2>::instance().register_type("exo",
    io::exodus_handler<policy, 2>);
const inline bool register_exodusii_3d =
  io::io_factory<policy, 3>::instance().register_type("exo",
    io::exodus_handler<policy, 3>);
