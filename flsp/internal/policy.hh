#ifndef FLSP_INTERNAL_POLICY_HH
#define FLSP_INTERNAL_POLICY_HH

#include "../util/common.hh"

#include <flecsi/topo/unstructured/interface.hh>

#include <cstddef>

namespace unit {

using allocation = std::tuple<std::size_t, std::size_t, bool>;

/*----------------------------------------------------------------------------*
  Helper.
 *----------------------------------------------------------------------------*/

template<std::size_t D>
struct policy;

template<>
struct policy<1> : flecsi::topo::help {
  static constexpr std::size_t dimension() {
    return 1;
  }
  // clang-format off
  enum index_space {
    vertices,
    interfaces = vertices,
    edges = vertices,
    faces = edges,
    cells
  };
  static auto num_index_spaces() { return 2; }
  // clang-format on
  using index_spaces = has<vertices, cells>;
  using connectivities =
    list<from<cells, to<vertices>>, from<vertices, to<cells>>>;
  enum entity_list { owned, exclusive, shared, ghost };
  using entity_lists =
    list<entity<vertices, has<owned, exclusive, shared, ghost>>,
      entity<cells, has<owned, exclusive, shared, ghost>>>;
  static std::vector<allocation> allocations() {
    return {{index_spaces::index<vertices>, index_spaces::index<cells>, true},
      {index_spaces::index<cells>, index_spaces::index<vertices>, false}};
  }
  struct user_data {
    std::vector<flsp::util::point<1>> coords;
    std::vector<flsp::util::crs> c2v;
  };

  template<index_space IS>
  static constexpr std::size_t unsorted() {
    return 0;
  } // unsorted

  template<index_space IS>
  static constexpr bool subcell() {
    return false;
  } // subcell

  template<index_space IS>
  static std::string entity_kind_name() {
    switch(IS) {
      case vertices:
        return "vertices";
      case cells:
        return "cells";
      default:
        flog_fatal("invalied entity kind");
    } // switch
  } // entity_kind_name
};

template<>
struct policy<2> : flecsi::topo::help {
  static constexpr std::size_t dimension() {
    return 2;
  }
  enum index_space {
    vertices,
    edges,
    interfaces = edges,
    faces = edges,
    cells
  };
  static auto num_index_spaces() {
    return 3;
  }
  // this defines the idx_spaces order
  using index_spaces = has<vertices, edges, cells>;
  using connectivities = list<
    // this defines the cnx_allocs order
    from<vertices, to<edges, cells>>,
    from<edges, to<vertices, cells>>,
    from<cells, to<vertices, edges>>>;
  enum entity_list { owned, exclusive, shared, ghost };
  using entity_lists =
    list<entity<vertices, has<owned, exclusive, shared, ghost>>,
      entity<edges, has<owned, exclusive, shared, ghost>>,
      entity<cells, has<owned, exclusive, shared, ghost>>>;
  static std::vector<allocation> allocations() {
    return {{index_spaces::index<vertices>, index_spaces::index<edges>, true},
      {index_spaces::index<vertices>, index_spaces::index<cells>, true},
      {index_spaces::index<edges>, index_spaces::index<vertices>, false},
      {index_spaces::index<edges>, index_spaces::index<cells>, true},
      {index_spaces::index<cells>, index_spaces::index<vertices>, false},
      {index_spaces::index<cells>, index_spaces::index<edges>, false}};
  }
  struct user_data {
    std::vector<flsp::util::point<2>> coords;
    std::vector<flsp::util::crs> c2v;
    std::vector<flsp::util::crs> c2e;
    std::vector<flsp::util::crs> e2v;
  };

  template<index_space IS>
  static constexpr std::size_t unsorted() {
    return 0;
  } // unsorted

  template<index_space IS>
  static constexpr bool subcell() {
    return false;
  } // subcell

  template<index_space IS>
  static std::string entity_kind_name() {
    switch(IS) {
      case vertices:
        return "vertices";
      case edges:
        return "edges";
      case cells:
        return "cells";
      default:
        flog_fatal("invalied entity kind");
    } // switch
  } // entity_kind_name
};

template<>
struct policy<3> : flecsi::topo::help {
  static constexpr std::size_t dimension() {
    return 3;
  }
  enum index_space { vertices, edges, faces, interfaces = faces, cells };
  static auto num_index_spaces() {
    return 4;
  }
  using index_spaces = has<vertices, edges, faces, cells>;
  using connectivities = list<from<vertices, to<edges, faces, cells>>,
    from<edges, to<vertices, cells>>,
    from<faces, to<vertices, cells>>,
    from<cells, to<vertices, edges, faces>>>;
  enum entity_list { owned, exclusive, shared, ghost };
  using entity_lists =
    list<entity<vertices, has<owned, exclusive, shared, ghost>>,
      entity<edges, has<owned, exclusive, shared, ghost>>,
      entity<cells, has<owned, exclusive, shared, ghost>>>;
  static std::vector<allocation> allocations() {
    return {{index_spaces::index<vertices>, index_spaces::index<edges>, true},
      {index_spaces::index<vertices>, index_spaces::index<faces>, true},
      {index_spaces::index<vertices>, index_spaces::index<cells>, true},
      {index_spaces::index<edges>, index_spaces::index<vertices>, false},
      {index_spaces::index<edges>, index_spaces::index<cells>, true},
      {index_spaces::index<faces>, index_spaces::index<vertices>, false},
      {index_spaces::index<faces>, index_spaces::index<cells>, true},
      {index_spaces::index<cells>, index_spaces::index<vertices>, false},
      {index_spaces::index<cells>, index_spaces::index<edges>, false},
      {index_spaces::index<cells>, index_spaces::index<faces>, false}};
  }
  struct user_data {
    std::vector<flsp::util::point<3>> coords;
    std::vector<flsp::util::crs> c2v;
    std::vector<flsp::util::crs> c2e;
    std::vector<flsp::util::crs> c2f;
    std::vector<flsp::util::crs> f2v;
    std::vector<flsp::util::crs> e2v;
  };

  template<index_space IS>
  static constexpr std::size_t unsorted() {
    return 0;
  } // unsorted

  template<index_space IS>
  static constexpr bool subcell() {
    return false;
  } // subcell

  template<index_space IS>
  static std::string entity_kind_name() {
    switch(IS) {
      case vertices:
        return "vertices";
      case edges:
        return "edges";
      case faces:
        return "faces";
      case cells:
        return "cells";
      default:
        flog_fatal("invalied entity kind");
    } // switch
  } // entity_kind_name
};

} // namespace unit

#endif // FLSP_INTERNAL_POLICY_HH
