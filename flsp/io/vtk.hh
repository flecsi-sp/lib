#ifndef FLSP_IO_VTK_HH
#define FLSP_IO_VTK_HH

#include "base.hh"

#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
#include <pugixml.hpp>
#include <utility>
#include <vector>
#include <vtkCell.h>
#include <vtkInformation.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkStreamingDemandDrivenPipeline.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

namespace flsp::io {

template<template<std::size_t> typename P,
  std::size_t D,
  typename = typename std::enable_if_t<(D == 1) || (D == 2) || (D == 3)>>
struct vtk_definition : definition_base<P, D> {
  static_assert(required_keys<P, D, P<D>::cells, P<D>::vertices>::value,
    "required entity kind undefined");

  vtk_definition(std::string const & filename, MPI_Comm comm = MPI_COMM_WORLD)
    : comm_(comm) {
    reader_ = vtkSmartPointer<vtkXMLUnstructuredGridReader>::New();
    reader_->SetFileName(filename.c_str());
    reader_->UpdateInformation();
    // Add check that there is only one piece.
    reader_->SetupUpdateExtent(
      /*piece=*/0, /*numberOfPieces=*/1, /*ghostLevel=*/0);
    num_vertices_ = reader_->GetNumberOfPoints();
    num_cells_ = reader_->GetNumberOfCells();
  }

  util::gid num_entities(P<D>::index_space is) const override {
    flog_assert(
      is == P<D>::cells || is == P<D>::vertices, "invalid index space");
    return is == P<D>::vertices ? num_vertices_ : num_cells_;
  }

  std::tuple<util::crs, std::optional<face_info>, std::optional<mat_ids>>
  cell_data(iota_view const & r) const override {

    // Use the source grid so that the point ids in face keys are mesh-global;
    // extraction filters are allowed to renumber points in their output.
    reader_->Update();
    auto * ug = reader_->GetOutput();
    util::crs c2v;
    face_info finfo;
    auto & c2f = finfo.c2f;
    auto & f2v = finfo.f2v;
    auto & p2m = finfo.p2m;
    std::optional<mat_ids> minfo;

    vtkCellArray * poly_faces = ug->GetPolyhedronFaces();
    vtkCellArray * poly_faces_offset = ug->GetPolyhedronFaceLocations();

    std::map<face_key, std::size_t> unique;
    std::vector<face_key> keys;
    std::vector<std::vector<face_occurrence>> occurrences;
    occurrences.reserve(r.size());
    for(auto cell_id : r) {
      const auto c = static_cast<vtkIdType>(cell_id);
      vtkCell * cell = ug->GetCell(c);
      flog_assert(cell, "VTK: invalid cell id " << cell_id);
      flog_assert(cell->GetCellDimension() == D,
        "VTK: cell " << cell_id << " has dimension " << cell->GetCellDimension()
                     << ", expected " << D);
      std::vector<face_occurrence> these;

      // Add cell-to-vertex connectivity
      {
        std::vector<util::gid> vertices(cell->GetNumberOfPoints());
        std::size_t pid{0};
        for(auto & v : vertices) {
          v = cell->GetPointId(pid++);
        }
        c2v.add_row(vertices);
      }

      auto add_face = [&](face_key face) {
        auto [key, reversed] = canonical_face(std::move(face));
        const auto [it, inserted] = unique.try_emplace(key, keys.size());
        if(inserted)
          keys.push_back(std::move(key));
        these.push_back({it->second, reversed});
      };

      if constexpr(D == 2) {
        // VTK stores the boundary of a 2D cell implicitly in its point order.
        // GetEdge handles each supported 2D cell type's ordering for us.
        const auto cell_edges = cell->GetNumberOfEdges();
        flog_assert(cell_edges > 0,
          "VTK: cell " << cell_id << " has no edge definitions");
        these.reserve(cell_edges);
        for(int e{0}; e < cell_edges; ++e) {
          vtkCell * edge = cell->GetEdge(e);
          flog_assert(edge && edge->GetNumberOfPoints() == 2,
            "VTK: cell " << cell_id << " has an invalid edge " << e);
          add_face({static_cast<util::gid>(edge->GetPointId(0)),
            static_cast<util::gid>(edge->GetPointId(1))});
        }
      }
      else if constexpr(D == 3) {
        // Polyhedra carry explicit face definitions in the VTU cell arrays.
        if(cell->GetCellType() == VTK_POLYHEDRON && poly_faces &&
           poly_faces_offset) {
          vtkIdType cell_faces = 0;
          const vtkIdType * fids = nullptr;
          vtkNew<vtkIdList> tmp;
          poly_faces_offset->GetCellAtId(c, cell_faces, fids, tmp);

          these.reserve(cell_faces);
          for(vtkIdType f{0}; f < cell_faces; ++f) {
            vtkIdType face_vertices{0};
            const vtkIdType * vids{nullptr};
            poly_faces->GetCellAtId(fids[f], face_vertices, vids, tmp);

            face_key face;
            face.reserve(face_vertices);
            for(int v{0}; v < face_vertices; ++v)
              face.push_back(vids[v]);
            add_face(std::move(face));
          }
        }
      }
      occurrences.push_back(std::move(these));
    }

    if constexpr(D > 1) {
      const auto face_ids = resolve_faces(keys);
      for(const auto & cell_faces : occurrences) {
        std::vector<util::gid> row;
        row.reserve(cell_faces.size());
        for(const auto [face, reversed] : cell_faces) {
          const auto id = face_ids[face];
          row.push_back(reversed ? ~id : id);
        }
        c2f.add_row(row);
      }
      for(std::size_t f{0}; f < keys.size(); ++f) {
        f2v.add_row(keys[f]);
        p2m.push_back(face_ids[f]);
      }
    }

    if constexpr(D == 1)
      return std::make_tuple(std::move(c2v), std::nullopt, std::nullopt);
    else
      return std::make_tuple(std::move(c2v), std::move(finfo), std::nullopt);
  }

  std::tuple<std::vector<util::point<D>>, std::optional<bnd_ids>> vertex_data(
    iota_view const & r) const override {

    reader_->Update();
    vtkUnstructuredGrid * ugrid = reader_->GetOutput();

    std::vector<util::point<D>> coords;
    for(auto v : r) {
      double * point = ugrid->GetPoint(v);
      if constexpr(D == 1) {
        coords.push_back({point[0]});
      }
      else if constexpr(D == 2) {
        coords.push_back({point[0], point[1]});
      }
      else /* D == 3 */ {
        coords.push_back({point[0], point[1], point[2]});
      }
    }
    return std::make_tuple(std::move(coords), std::nullopt);
  }

private:
  using face_key = std::vector<util::gid>;

  struct face_occurrence {
    std::size_t face;
    bool reversed;
  };

  // Return the lexicographically least cyclic rotation of a polygon loop.
  static face_key least_rotation(face_key const & face) {
    flog_assert(!face.empty(), "VTK: encountered a face with no vertices");
    auto result = face;
    face_key candidate(face.size());
    for(std::size_t shift{1}; shift < face.size(); ++shift) {
      for(std::size_t v{0}; v < face.size(); ++v)
        candidate[v] = face[(v + shift) % face.size()];
      if(candidate < result)
        result = candidate;
    }
    return result;
  }

  // Canonicalize rotations and reversal separately so that identity and
  // orientation can both be recovered from the same face key.
  static std::pair<face_key, bool> canonical_face(face_key face) {
    if(face.size() == 2) {
      if(face[1] < face[0]) {
        std::reverse(face.begin(), face.end());
        return {std::move(face), true};
      }
      return {std::move(face), false};
    }

    auto forward = least_rotation(face);
    std::reverse(face.begin(), face.end());
    auto reverse = least_rotation(face);
    if(reverse < forward)
      return {std::move(reverse), true};
    return {std::move(forward), false};
  }

  static std::uint64_t face_hash(face_key const & face) {
    // FNV-1a over a fixed-width representation gives the same owner on every
    // rank.  The complete key, rather than this hash, is used for equality.
    std::uint64_t hash{14695981039346656037ull};
    for(auto v : face) {
      for(unsigned shift{0}; shift < 64; shift += 8) {
        hash ^= (static_cast<std::uint64_t>(v) >> shift) & 0xffu;
        hash *= 1099511628211ull;
      }
    }
    hash ^= face.size();
    hash *= 1099511628211ull;
    return hash;
  }

  std::vector<util::gid> resolve_faces(
    std::vector<face_key> const & keys) const {
    using request = std::pair<face_key, std::size_t>;
    using response = std::pair<std::size_t, util::gid>;

    const auto [rank, size] = util::mpi::info(comm_);
    std::vector<std::vector<request>> requests(size);
    for(std::size_t f{0}; f < keys.size(); ++f) {
      const auto owner = face_hash(keys[f]) % size;
      requests[owner].emplace_back(keys[f], f);
    }

    const auto received = util::mpi::all_to_allv(requests, comm_);
    std::vector<face_key> new_keys;
    for(const auto & source : received) {
      for(const auto & [key, local] : source) {
        (void)local;
        if(face_ids_.find(key) == face_ids_.end())
          new_keys.push_back(key);
      }
    }
    std::sort(new_keys.begin(), new_keys.end());
    new_keys.erase(
      std::unique(new_keys.begin(), new_keys.end()), new_keys.end());

    util::gid local_count = new_keys.size();
    util::gid offset{0};
    util::mpi::test(MPI_Exscan(
      &local_count, &offset, 1, util::mpi::type<util::gid>(), MPI_SUM, comm_));
    if(rank == 0)
      offset = 0;

    util::gid global_count{0};
    util::mpi::test(MPI_Allreduce(&local_count,
      &global_count,
      1,
      util::mpi::type<util::gid>(),
      MPI_SUM,
      comm_));
    for(std::size_t f{0}; f < new_keys.size(); ++f)
      face_ids_.try_emplace(new_keys[f], next_face_id_ + offset + f);
    next_face_id_ += global_count;

    std::vector<std::vector<response>> responses(size);
    for(int source{0}; source < size; ++source) {
      for(const auto & [key, local] : received[source])
        responses[source].emplace_back(local, face_ids_.at(key));
    }

    std::vector<util::gid> result(keys.size());
    for(const auto & owner : util::mpi::all_to_allv(responses, comm_)) {
      for(const auto [local, id] : owner)
        result[local] = id;
    }
    return result;
  }

  vtkSmartPointer<vtkXMLUnstructuredGridReader> reader_;
  MPI_Comm comm_;
  mutable std::map<face_key, util::gid> face_ids_;
  mutable util::gid next_face_id_{0};
  std::size_t num_vertices_;
  std::size_t num_cells_;
  bool face_data_ = false;
};

template<template<std::size_t> typename P, std::size_t D>
std::unique_ptr<definition_base<P, D>>
vtk_handler(std::string const & filename,
  std::optional<std::vector<std::string>> /* matfiles */,
  std::optional<std::vector<std::string>> /* bndfiles */,
  MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  if(rank == 0) {
    // The existing definition interface reads subsets serially on rank 0 and
    // distributes them with one_to_alli.  MPI_COMM_SELF lets the same face
    // dictionary support that path without introducing nested collectives.
    return std::make_unique<vtk_definition<P, D>>(filename, MPI_COMM_SELF);
  }
  else {
    return std::make_unique<undefined_definition<P, D>>();
  }
}
} // namespace flsp::io

#endif // FLSP_IO_VTK_HH
