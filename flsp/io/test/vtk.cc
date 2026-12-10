#include "../vtk.hh"
#include "../../internal/policy.hh"

#include <flecsi/flog.hh>
#include <flecsi/util/unit.hh>

#include <map>
#include <utility>
#include <vector>

using namespace flecsi;
using namespace flsp::io;

std::tuple<std::size_t, std::size_t, std::size_t>
face_statistics(face_info const & finfo) {
  std::vector<std::pair<flsp::util::gid, bool>> local_faces;
  for(const auto & row : finfo.c2f) {
    for(auto face : row) {
      local_faces.emplace_back(
        flsp::util::get_id(face), flsp::util::sign_bit(face));
    }
  }

  std::map<flsp::util::gid, std::pair<std::size_t, std::size_t>> face_counts;
  for(const auto & process_faces : flsp::util::mpi::all_gatherv(local_faces)) {
    for(const auto [face, reversed] : process_faces) {
      auto & count = face_counts[face];
      ++(reversed ? count.second : count.first);
    }
  }

  std::size_t boundary{0};
  std::size_t interior{0};
  for(const auto & [face, count] : face_counts) {
    (void)face;
    if(count.first + count.second == 1)
      ++boundary;
    else if(count.first == 1 && count.second == 1)
      ++interior;
  }
  return {face_counts.size(), boundary, interior};
}

template<std::size_t D>
int
vtk_test(flecsi::scheduler &) {
  UNIT("TASK") {
    if constexpr(D == 1) {
      vtk_definition<unit::policy, 1> md("mesh1d-8.vtu");
      const auto cells = md.num_entities(unit::policy<1>::cells);
      const auto vertices = md.num_entities(unit::policy<1>::vertices);
      EXPECT_EQ(cells, std::size_t{8});
      EXPECT_EQ(vertices, std::size_t{9});

      auto [rank, size] = util::mpi::info(MPI_COMM_WORLD);
      util::equal_map cem(cells, size);
      util::equal_map vem(vertices, size);
      auto [c2v, finfo, minfo] = md.cell_data({cem(rank), cem(rank + 1)});
      EXPECT_EQ(c2v.size(), cem(rank + 1) - cem(rank));
      EXPECT_FALSE(finfo.has_value());
      for(std::size_t c{0}; c < c2v.size(); ++c) {
        EXPECT_EQ(c2v[c].size(), std::size_t{2});
        EXPECT_EQ(c2v[c][0], cem(rank) + c);
        EXPECT_EQ(c2v[c][1], cem(rank) + c + 1);
      }

      auto [coords, binfo] = md.vertex_data({vem(rank), vem(rank + 1)});
      EXPECT_EQ(coords.size(), vem(rank + 1) - vem(rank));
      for(std::size_t v{0}; v < coords.size(); ++v)
        EXPECT_EQ(coords[v][0], double(vem(rank) + v) / 8);
    }
    else if constexpr(D == 2) {
      vtk_definition<unit::policy, 2> md("mesh2d-8x8-poly.vtu");
      const auto cells = md.num_entities(unit::policy<2>::cells);
      const auto vertices = md.num_entities(unit::policy<2>::vertices);
      EXPECT_EQ(cells, std::size_t{64});
      EXPECT_EQ(vertices, std::size_t{81});

      auto [rank, size] = util::mpi::info(MPI_COMM_WORLD);
      util::equal_map cem(cells, size);
      util::equal_map vem(vertices, size);
      auto [c2v, finfo, minfo] = md.cell_data({cem(rank), cem(rank + 1)});
      EXPECT_EQ(c2v.size(), cem(rank + 1) - cem(rank));
      EXPECT_TRUE(finfo.has_value());
      if(finfo.has_value()) {
        EXPECT_EQ(finfo->c2f.size(), c2v.size());
        const auto [faces, boundary, interior] = face_statistics(*finfo);
        EXPECT_EQ(faces, std::size_t{144});
        EXPECT_EQ(boundary, std::size_t{32});
        EXPECT_EQ(interior, std::size_t{112});
      }

      auto [coords, binfo] = md.vertex_data({vem(rank), vem(rank + 1)});
      EXPECT_EQ(coords.size(), vem(rank + 1) - vem(rank));
    }
    else /* D == 3 */ {
      vtk_definition<unit::policy, 3> md("mesh3d-2x2x2-poly.vtu");
      std::size_t cells = md.num_entities(unit::policy<3>::cells);
      std::size_t vertices = md.num_entities(unit::policy<3>::vertices);
      flog(info) << "Cells: " << cells << std::endl;
      flog(info) << "Vertices: " << vertices << std::endl;

      auto [rank, size] = util::mpi::info(MPI_COMM_WORLD);
      util::equal_map cem(cells, size);
      util::equal_map vem(vertices, size);

      auto [c2v, finfo, rinfo] = md.cell_data({cem(rank), cem(rank + 1)});
      flog(info) << "c2v (rank " << rank << ")\n" << c2v << std::endl;
      if(finfo.has_value()) {
        const auto [faces, boundary, interior] = face_statistics(*finfo);
        EXPECT_EQ(faces, std::size_t{36});
        EXPECT_EQ(boundary, std::size_t{24});
        EXPECT_EQ(interior, std::size_t{12});
      }
      vtk_definition<unit::policy, 3> regular("mesh3d-2x2x2.vtu");
      EXPECT_EQ(regular.num_entities(unit::policy<3>::cells), std::size_t{8});
      EXPECT_EQ(
        regular.num_entities(unit::policy<3>::vertices), std::size_t{27});
      auto [regular_c2v, regular_finfo, regular_minfo] =
        regular.cell_data({cem(rank), cem(rank + 1)});
      EXPECT_EQ(regular_c2v.size(), cem(rank + 1) - cem(rank));
      for(const auto & row : regular_c2v)
        EXPECT_EQ(row.size(), std::size_t{8});

      vtk_definition<unit::policy, 3> irregular("mesh3d-irregular-poly.vtu");
      EXPECT_EQ(irregular.num_entities(unit::policy<3>::cells), std::size_t{5});
      EXPECT_EQ(
        irregular.num_entities(unit::policy<3>::vertices), std::size_t{25});
      util::equal_map irregular_cells(5, size);
      auto [irregular_c2v, irregular_finfo, irregular_minfo] =
        irregular.cell_data({irregular_cells(rank), irregular_cells(rank + 1)});
      EXPECT_EQ(irregular_c2v.size(),
        irregular_cells(rank + 1) - irregular_cells(rank));
      EXPECT_TRUE(irregular_finfo.has_value());
      if(irregular_finfo.has_value()) {
        EXPECT_TRUE(std::get<0>(face_statistics(*irregular_finfo)) > 0);
      }

      vtk_definition<unit::policy, 3> md8("mesh3d-8x8x8-poly.vtu");
      EXPECT_EQ(md8.num_entities(unit::policy<3>::cells), std::size_t{512});
      EXPECT_EQ(md8.num_entities(unit::policy<3>::vertices), std::size_t{729});
      util::equal_map cem8(512, size);
      auto [c2v8, finfo8, rinfo8] = md8.cell_data({cem8(rank), cem8(rank + 1)});
      EXPECT_TRUE(finfo8.has_value());
      if(finfo8.has_value()) {
        const auto [faces, boundary, interior] = face_statistics(*finfo8);
        EXPECT_EQ(faces, std::size_t{1728});
        EXPECT_EQ(boundary, std::size_t{384});
        EXPECT_EQ(interior, std::size_t{1344});
      }

      for(int r{0}; r < size; ++r) {
        auto [coords, binfo] = md.vertex_data({vem(r), vem(r + 1)});
        flog(info) << flog::container{coords} << std::endl;
      }
    }
  };
}

int
vtk_driver(flecsi::scheduler & sch) {
  UNIT("DRIVER") {
    EXPECT_EQ(vtk_test<1>(sch), 0);
    EXPECT_EQ(vtk_test<2>(sch), 0);
    EXPECT_EQ(vtk_test<3>(sch), 0);
  };
}

flecsi::util::unit::driver<vtk_driver> driver;
