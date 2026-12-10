#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iterator>
#include <map>
#include <numeric>
#include <set>
#include "Error.hpp"
#include "io.hpp"
#include "mesh.hpp"
#include "geometry.hpp"
#include "strings.hpp"

// Declarations
void remove_faces(FacesType&, const std::vector<bool>&);
void remove_edges(FacesType&, EdgesType&, const std::vector<bool>&, EdgesListType&);

// Buffers for collapse_edge
struct CollapseBuffers {
  std::vector<Uint> inodes, jnodes, icoedges, jcoedges, joint_nodes;
  std::vector<Uint> kfaces, iedges_vec, ifaces;
  std::vector<std::pair<Uint, Uint>> replace_edges;
  std::vector<Vector3d> cross_old;
  std::vector<double> dAs_old, dAs_new, dA0_new, v_new;
};

void mesh2hdf( H5::H5File& h5f, const std::string& groupname
             , const ParticleSet& ps
             , const FacesType& faces
             , const EdgesType& edges
             , const bool output_tau
             , const std::vector<Uint>* doublings
             ){
  const bool output_doublings = doublings != nullptr;
  const DatasetCentre centre(faces.size() > 0 ? 'f' : 'e');
  // This function is here because it contains ps. Consider stripping that.
  // Faces
  if (faces.size() > 0){
    hsize_t faces_dims[2];
    faces_dims[0] = faces.size();
    faces_dims[1] = 3;
    std::vector<Uint> faces_arr(faces_dims[0]*faces_dims[1]);

    std::vector<double> dA(faces_dims[0]);
    std::vector<double> dA0(faces_dims[0]);
    std::vector<double> tau_(faces_dims[0]);
    
    #pragma omp parallel for
    for (Uint iface=0; iface < faces_dims[0]; ++iface){
      // Unique sorted face nodes
      std::array<Uint, 6> nodes;
      for (Uint i=0; i<3; ++i){
        Uint iedge = faces[iface].first[i];
        nodes[2*i] = edges[iedge].first[0];
        nodes[2*i+1] = edges[iedge].first[1];
      }
      std::sort(nodes.begin(), nodes.end());
      Uint count = 0;
      for (Uint k=0; k < 6 && count < 3; ++k){
        if (k == 0 || nodes[k] != nodes[k-1]){
          faces_arr[iface*faces_dims[1] + count] = nodes[k];
          ++count;
        }
      }
      dA[iface] = ps.triangle_area(iface, faces, edges);
      dA0[iface] = faces[iface].second;
      if (output_tau){
        tau_[iface] = faces[iface].tau;
      }
    }
    ulong2hdf5(h5f, groupname + "/faces", faces_arr, faces_dims[0], faces_dims[1]);

    scalar2hdf5(h5f, groupname + "/dA", dA, faces_dims[0]);
    scalar2hdf5(h5f, groupname + "/dA0", dA0, faces_dims[0]);

    if (output_tau)
      scalar2hdf5(h5f, groupname + "/tau", tau_, faces_dims[0]);
  }
  // Edges
  else if (edges.size() > 0){
    hsize_t edges_dims[2];
    edges_dims[0] = edges.size();
    edges_dims[1] = 2;
    std::vector<Uint> edges_arr(edges_dims[0]*edges_dims[1]);

    std::vector<double> dl(edges_dims[0]);
    std::vector<double> dl0(edges_dims[0]);
    std::vector<double> tau_(edges_dims[0]);
    std::vector<double> logelong(output_doublings ? edges_dims[0] : 0);
    #pragma omp parallel for
    for (Uint iedge=0; iedge < edges_dims[0]; ++iedge){
      for (Uint j=0; j<2; ++j){
        edges_arr[iedge*edges_dims[1] + j] = edges[iedge].first[j];
      }
      dl[iedge] = ps.dist(edges[iedge].first[0], edges[iedge].first[1]);
      dl0[iedge] = edges[iedge].second;
      if (output_tau)
        tau_[iedge] = edges[iedge].tau;
      if (output_doublings){
        logelong[iedge] = log(dl[iedge]/dl0[iedge]) + (*doublings)[iedge] * log(2);
      }
    }

    ulong2hdf5(h5f, groupname + "/edges", edges_arr, edges_dims[0], edges_dims[1]);

    scalar2hdf5(h5f, groupname + "/dl", dl, edges_dims[0]);
    scalar2hdf5(h5f, groupname + "/dl0", dl0, edges_dims[0]);
    if (output_doublings){
      scalar2hdf5(h5f, groupname + "/logelong", logelong, edges_dims[0]);
      ulong2hdf5(h5f, groupname + "/doublings", *doublings, edges_dims[0]);
    }
    if (output_tau)
      scalar2hdf5(h5f, groupname + "/tau", tau_, edges_dims[0]);
  }
}

inline std::array<Uint, 2> sort_edges(Uint inode, Uint kedge, Uint ledge,
                                 EdgesType &edges){
  if (inode == edges[kedge].first[0] || inode == edges[kedge].first[1]){
    return {kedge, ledge};
  }
  return {ledge, kedge};
}

Uint get_common_entry(Uint kedge, Uint ledge,
                      EdgesType &edges){
  for (Uint i=0; i<2; ++i){
    Uint knode = edges[kedge].first[i];
    for (Uint j=0; j<2; ++j){
      if (knode == edges[ledge].first[j]){
        return knode;
      }
    }
  }
  partrac::fail("internal: get_common_entry found no edge shared by the two faces");
  return -1;
}

inline std::array<Uint, 3> get_close_entities(Uint iedge, Uint jedge, Uint kedge, Uint ledge,
                                              EdgesType &edges){
  Uint inode = edges[iedge].first[0];
  Uint knode;
  std::array<Uint, 2> mnedges;
  if (iedge == jedge){
    knode = get_common_entry(kedge, ledge, edges);
    mnedges = sort_edges(inode, kedge, ledge, edges);
  }
  else if (iedge == kedge){
    knode = get_common_entry(ledge, jedge, edges);
    mnedges = sort_edges(inode, ledge, jedge, edges);
  }
  else if (iedge == ledge){
    knode = get_common_entry(jedge, kedge, edges);
    mnedges = sort_edges(inode, jedge, kedge, edges);
  }
  else {
    partrac::fail("internal: get_close_entities found no close edges");
  }
  return {knode, mnedges[0], mnedges[1]};
}

// Where a sheet's edge (i, j) splits or merges: its chord midpoint, lifted onto
// a quadratic least-squares fit of the sheet's height over the plane of best
// fit through i, j and their neighbours. Not lifted with under 6 or over 32
// nodes, or by more than ds/16, the sagitta of a turn of half a radian across
// the edge: the sheet is unresolved there
inline Vector3d sheet_point(const ParticleSet& ps, const EdgesType& edges, const Node2EdgesType& node2edges,
                            const Uint i, const Uint j){
  constexpr int NMAX = 32;
  const Vector3d m = 0.5*(ps.x(i) + ps.x(j));
  const double ds = ps.dist(i, j);
  std::array<Uint, NMAX> nodes{i, j};
  Uint np = 2;
  for (const Uint n : {i, j})
    for (const Uint e : node2edges[n]){
      const Uint k = get_other(edges[e].first[0], edges[e].first[1], n);
      if (std::find(nodes.begin(), nodes.begin() + np, k) != nodes.begin() + np)
        continue;
      if (np == NMAX)
        return m;
      nodes[np++] = k;
    }
  if (np < 6 || ds <= 0.)
    return m;
  // The normal: the least spread of the nodes about their mean
  Vector3d mean = Vector3d::Zero();
  for (Uint r = 0; r < np; ++r)
    mean += ps.x(nodes[r]);
  mean /= double(np);
  Matrix3d C = Matrix3d::Zero();
  for (Uint r = 0; r < np; ++r)
    C += (ps.x(nodes[r]) - mean)*(ps.x(nodes[r]) - mean).transpose();
  const Vector3d n = Eigen::SelfAdjointEigenSolver<Matrix3d>(C).eigenvectors().col(0);
  const Vector3d d = ps.x(j) - ps.x(i);
  const Vector3d t = d - d.dot(n)*n;
  if (t.norm() < 1e-6*ds)
    return m;
  const Vector3d e1 = t.normalized(), e2 = n.cross(e1);
  // Fixed capacity NMAX: no allocation per edge
  Eigen::Matrix<double, Eigen::Dynamic, 6, 0, NMAX, 6> A(np, 6);
  Eigen::Matrix<double, Eigen::Dynamic, 1, 0, NMAX, 1> w(np);
  for (Uint r = 0; r < np; ++r){
    const Vector3d dx = ps.x(nodes[r]) - m;
    const double p = dx.dot(e1)/ds, q = dx.dot(e2)/ds;
    A(r, 0) = 1.; A(r, 1) = p; A(r, 2) = q; A(r, 3) = p*p; A(r, 4) = p*q; A(r, 5) = q*q;
    w(r) = dx.dot(n);
  }
  Eigen::ColPivHouseholderQR<decltype(A)> qr(A);
  if (qr.rank() < 6)
    return m;
  const double h = qr.solve(w)(0);
  return std::abs(h) <= ds/16 ? Vector3d(m + h*n) : m;
}

// Inlet edges are split along with their template
Uint sheet_refinement(Connectivity& m,
                      ParticleSet& ps,
                      const double ds_max,
                      const StuckEdge stuck,
                      const bool check_if_inside){
  FacesType& faces = m.faces;
  EdgesType& edges = m.edges;
  Edge2FacesType& edge2faces = m.edge2faces;
  Node2EdgesType& node2edges = m.node2edges;
  EdgesListType& edges_inlet = m.edges_inlet;
  NodesListType& nodes_inlet = m.nodes_inlet;
  std::vector<Vector3d>& pos_inj = m.pos_inj;
  EdgesType& edges_inj = m.edges_inj;

  bool changed;
  Uint n_add = 0;
  std::set<Uint> edges_to_remove;

  // Template edge of each edge, or -1
  const bool has_inlet = !edges_inlet.empty();
  std::vector<int> inlet_of;
  if (has_inlet){
    inlet_of.assign(edges.size(), -1);
    for (Uint j=0; j < edges_inlet.size(); ++j)
      inlet_of[edges_inlet[j]] = int(j);
  }

  // Not ds/2: the node may be moved
  auto ds_ratio_of = [&](const Uint inode, const Uint jnode){
    return ps.dist(inode, jnode)/ds_max;
  };

  // Edge ratios in parallel; the sweep stays serial
  std::vector<double> ds_ratio_(edges.size());
  #pragma omp parallel for
  for (Uint i = 0; i < edges.size(); ++i)
    ds_ratio_[i] = ds_ratio_of(edges[i].first[0], edges[i].first[1]);

  // Edges over threshold; later passes rescan only leftovers and new edges
  std::vector<std::pair<double, Uint>> over;
  for (Uint iedge = 0; iedge < ds_ratio_.size(); ++iedge){
    if (ds_ratio_[iedge] >= 1.0)
      over.push_back({ds_ratio_[iedge], iedge});
  }

  do {
    changed = false;
    const Uint n_edges_before = edges.size();

    // Longest first, ties by index
    std::sort(over.begin(), over.end(), [](const auto& a, const auto& b){
      return a.first > b.first || (a.first == b.first && a.second < b.second);
    });

    for ( const auto & entry : over ){
      const Uint iedge = entry.second;

      if (!ps.has_space()){
        // No more points can fit
        break;
      }
      double ds_ratio = ds_ratio_[iedge];
      if (ds_ratio < 1.0)
        break;

      Uint inode = edges[iedge].first[0];
      Uint jnode = edges[iedge].first[1];
      double ds0 = edges[iedge].second;

      Uint new_inode = ps.N();
      // A sheet's on its fitted surface; an initial shape's (on_surface
      // false) on the chord
      bool added;
      if (m.on_surface){
        const Vector3d at = sheet_point(ps, edges, node2edges, inode, jnode);
        added = ps.insert_node_between(inode, jnode, check_if_inside, &at);
      }
      else
        added = ps.insert_node_between(inode, jnode, check_if_inside);
      if (added){
        changed = true;
        ++n_add;
        //
        edges[iedge].first[1] = new_inode;
        edges[iedge].second = ds0/2;
        ds_ratio_[iedge] = ds_ratio_of(inode, new_inode);
        Uint new_iedge = edges.size();
        edges.push_back({{new_inode, jnode}, ds0/2});
        ds_ratio_.push_back(ds_ratio_of(new_inode, jnode));
        edge2faces.push_back({});
        if (has_inlet) inlet_of.push_back(-1);
        // Append new node to node2edges list
        node2edges.push_back({iedge, new_iedge});
        // Keep jnode's row sorted
        {
          auto & row = node2edges[jnode];
          row.erase(std::find(row.begin(), row.end(), iedge));
          row.push_back(new_iedge);
        }

        for (auto itface = edge2faces[iedge].begin();
             itface != edge2faces[iedge].end(); ++itface){
          Uint jedge = faces[*itface].first[0];
          Uint kedge = faces[*itface].first[1];
          Uint ledge = faces[*itface].first[2];
          double dA0 = faces[*itface].second;
          double tau = faces[*itface].tau;
          double rho_prev = faces[*itface].rho_prev;
          Uint new_jedge = edges.size();
          std::array<Uint, 3> close_entities = get_close_entities(iedge, jedge, kedge, ledge, edges);
          Uint knode = close_entities[0];
          Uint medge = close_entities[1];
          Uint nedge = close_entities[2];
          edges.push_back({{new_inode, knode}, ds0/2});  // ds0/2 - or what else?
          ds_ratio_.push_back(ds_ratio_of(new_inode, knode));

          edge2faces.push_back({});
          if (has_inlet) inlet_of.push_back(-1);

          Uint new_iface = faces.size();
          faces[*itface].first = {iedge, new_jedge, medge};
          faces[*itface].second = dA0/2;
          faces.push_back({{new_iedge, nedge, new_jedge}, dA0/2, tau, rho_prev});

          {
            auto & row = edge2faces[nedge];
            row.erase(std::remove(row.begin(), row.end(), *itface), row.end());
          }
          edge2faces[nedge].push_back(new_iface);
          edge2faces[new_iedge].push_back(new_iface);
          edge2faces[new_jedge].push_back(*itface);
          edge2faces[new_jedge].push_back(new_iface);
          //
          node2edges[new_inode].push_back(new_jedge);
          node2edges[knode].push_back(new_jedge);
        }

        // Split the inlet template too
        if (has_inlet && inlet_of[iedge] >= 0){
          const Uint j = Uint(inlet_of[iedge]);
          const Uint a = edges_inj[j].first[0];
          const Uint b = edges_inj[j].first[1];
          const Uint m = pos_inj.size();
          // Midpoint: assumes a straight inlet
          pos_inj.push_back(0.5*(pos_inj[a] + pos_inj[b]));
          nodes_inlet.push_back(new_inode);
          const double ds0_inj = edges_inj[j].second;
          edges_inj[j].first = {a, m};
          edges_inj[j].second = ds0_inj/2;
          edges_inj.push_back({{m, b}, ds0_inj/2});
          inlet_of[new_iedge] = int(edges_inlet.size());
          edges_inlet.push_back(new_iedge);
        }
      }
      else if (stuck == StuckEdge::Stop)
        partrac::fail("an edge is stuck; cut_if_stuck=true cuts it and goes on");
      else if (stuck == StuckEdge::Cut)
        edges_to_remove.insert(iedge);
    }

    std::vector<std::pair<double, Uint>> next;
    for (const auto & entry : over){
      if (ds_ratio_[entry.second] >= 1.0)
        next.push_back({ds_ratio_[entry.second], entry.second});
    }
    for (Uint iedge = n_edges_before; iedge < edges.size(); ++iedge){
      if (ds_ratio_[iedge] >= 1.0)
        next.push_back({ds_ratio_[iedge], iedge});
    }
    over.swap(next);
  } while (changed);
  if (edges_to_remove.size() > 0){
    std::vector<bool> face_isactive(faces.size(), true);
    std::vector<bool> edge_isactive(edges.size(), true);
    std::vector<bool> node_isactive(ps.N(), true);
    for (auto & jedge : edges_to_remove )
      edge_isactive[jedge] = false;
    remove_inactive(m, face_isactive, edge_isactive, node_isactive, ps);
  }
  return n_add;
}

// The node beyond n along a strip, away from edge e, and that edge's dl0; -1 at an end
inline long strip_neighbour(const Connectivity& m, const Uint n, const Uint e, double& dl0){
  const auto& row = m.node2edges[n];
  if (row.size() != 2)
    return -1;
  const Uint f = row[0] == e ? row[1] : row[0];
  dl0 = m.edges[f].second;
  return get_other(m.edges[f].first[0], m.edges[f].first[1], n);
}

// The curvature limit's scale for edge (i, j): the sharper bend of its two ends
inline double strip_scale(const Connectivity& m, const ParticleSet& ps, const CurvLimit& curv, const Uint i, const Uint j){
  if (curv.factor <= 0.) return 1.;
  return curv.scale(std::max(strip_curvature(m.edges, m.node2edges, ps, i),
                             strip_curvature(m.edges, m.node2edges, ps, j)));
}

// Edge e = (i, j) split at its material midpoint: Lagrange in the material
// length (dl0) through i, j and the nodes beyond them whose edges are within a
// factor 4 of e's: cubic, quadratic or the chord. The chord's midpoint instead
// where that leaves the chord's middle half, or lies off it by more than half
// the chord: on a straight edge a stretch varying linearly along it, however
// steeply, puts the material midpoint in [1/4, 3/4] of the chord, and on an
// arc of at most a half circle it is within half the chord of it. Beyond,
// the neighbours extrapolate: a fold past an end, a zero edge's node moved
// off it
inline Vector3d strip_midpoint(const Connectivity& m, const ParticleSet& ps, const Uint e, const Uint i, const Uint j){
  const double h = m.edges[e].second;
  std::vector<std::pair<double, Vector3d>> p{{0., ps.x(i)}, {h, ps.x(j)}};
  double ha = 0., hb = 0.;
  const long a = strip_neighbour(m, i, e, ha), b = strip_neighbour(m, j, e, hb);
  if (a >= 0 && ha <= 4 * h && h <= 4 * ha)
    p.push_back({-ha, ps.x(a)});
  if (b >= 0 && hb <= 4 * h && h <= 4 * hb)
    p.push_back({h + hb, ps.x(b)});
  Vector3d x = Vector3d::Zero();
  for (Uint k = 0; k < p.size(); ++k){
    double w = 1.;
    for (Uint l = 0; l < p.size(); ++l)
      if (l != k)
        w *= (h / 2 - p[l].first) / (p[k].first - p[l].first);
    x += w * p[k].second;
  }
  const Vector3d d = ps.x(j) - ps.x(i), r = x - ps.x(i);
  const double d2 = d.squaredNorm(), u = r.dot(d) / d2;
  if (u >= 0.25 && u <= 0.75 && (r - u * d).squaredNorm() <= d2 / 4)
    return x;
  return 0.5 * (ps.x(i) + ps.x(j));
}

inline Uint strip_refinement(Connectivity& m,
                             ParticleSet& ps,
                             const double ds_max,
                             const CurvLimit& curv,
                             const StuckEdge stuck){
  FacesType& faces = m.faces;
  EdgesType& edges = m.edges;
  Edge2FacesType& edge2faces = m.edge2faces;
  Node2EdgesType& node2edges = m.node2edges;
  EdgesListType& edges_inlet = m.edges_inlet;

  Uint n_add = 0;
  Uint iedge = 0;
  std::set<Uint> edges_to_remove;
  // Don't refine inlet edges
  std::vector<bool> is_inlet(edges.size(), false);
  for ( auto & jedge : edges_inlet )
    is_inlet[jedge] = true;
  while (iedge < edges.size()){
    if (iedge < is_inlet.size() && is_inlet[iedge]){
      ++iedge;
      continue;
    }
    Uint inode = edges[iedge].first[0];
    Uint jnode = edges[iedge].first[1];
    double ds0 = edges[iedge].second;
    double ds = ps.dist(inode, jnode);
    // Shorter where the strip bends
    const double ds_max_loc = ds_max*strip_scale(m, ps, curv, inode, jnode);
    if (ds > ds_max_loc && ps.has_space()){
      Uint new_inode = ps.N();
      const Vector3d at = strip_midpoint(m, ps, iedge, inode, jnode);
      bool added = ps.insert_node_between(inode, jnode, true, &at);
      if (added){
        edges[iedge].first[1] = new_inode;
        edges[iedge].second = ds0/2;
        Uint new_iedge = edges.size();

        // A copy of the parent: tau, rho_prev and cross_filter's fields too
        EdgeType half = edges[iedge];
        half.first = {new_inode, jnode};
        edges.push_back(half);
        edge2faces.push_back({});

        node2edges.push_back({iedge, new_iedge});

        std::replace(node2edges[jnode].begin(), node2edges[jnode].end(), iedge, new_iedge);

        ++n_add;
      }
      else {
        if (stuck != StuckEdge::Keep)
          edges_to_remove.insert(iedge);
        ++iedge;
      }
    }
    else {
      ++iedge;
    }
  }
  if (edges_to_remove.size() > 0){
    if (stuck == StuckEdge::Stop){
      partrac::fail("an edge is stuck; cut_if_stuck=true cuts it and goes on");
    }
    std::vector<bool> face_isactive(faces.size(), true);   // a strip has none
    std::vector<bool> edge_isactive(edges.size(), true);
    std::vector<bool> node_isactive(ps.N(), true);
    for (std::set<Uint>::const_iterator sit = edges_to_remove.begin();
         sit != edges_to_remove.end(); ++sit){
      edge_isactive[*sit] = false;
    }
    remove_inactive(m, face_isactive, edge_isactive, node_isactive, ps);
  }
  return n_add;
}

Uint refinement(Connectivity& m,
                ParticleSet& ps,
                const double ds_max,
                const CurvLimit& curv,
                const StuckEdge stuck){
  Uint n_add = 0;
  if (m.faces.size() > 0){
    n_add = sheet_refinement(m, ps, ds_max, stuck);
  }
  else {
    n_add = strip_refinement(m, ps, ds_max, curv, stuck);
  }
  return n_add;
}

void compute_edge2faces(Edge2FacesType &edge2faces,
                        const FacesType &faces,
                        const EdgesType &edges){
  // Keep row capacity
  edge2faces.resize(edges.size());
  for (auto & row : edge2faces)
    row.clear();

  for (Uint iface=0; iface < faces.size(); ++iface){
    for (Uint i=0; i < 3; ++i){
      edge2faces[faces[iface].first[i]].push_back(iface);
    }
  }
}

void compute_node2edges(Node2EdgesType &node2edges,
                        const EdgesType &edges,
                        const Uint Nrw){
  node2edges.resize(Nrw);
  for (auto & row : node2edges)
    row.clear();

  for (Uint iedge=0; iedge < edges.size(); ++iedge){
    for (Uint i=0; i < 2; ++i){
      node2edges[edges[iedge].first[i]].push_back(iedge);
    }
  }
}

// Sorted neighbour nodes of inode, and connecting edges
inline void get_conodes(std::vector<Uint> &conodes,
                        std::vector<Uint> &coedges,
                        const Uint inode,
                        const Node2EdgesType &node2edges,
                        const EdgesType &edges,
                        const std::vector<bool>& edge_isactive){
  conodes.clear();
  coedges.clear();
  for ( auto & iedge : node2edges[inode] ){
    if (edge_isactive[iedge]){
      for ( auto & jnode : edges[iedge].first ){
        if (jnode != inode){
          conodes.push_back(jnode);
          coedges.push_back(iedge);
        }
      }
    }
  }
  // Sort by node; a doubled edge keeps the later one
  for (Uint a = 1; a < conodes.size(); ++a){
    const Uint n = conodes[a], e = coedges[a];
    Uint b = a;
    for (; b > 0 && conodes[b-1] > n; --b){
      conodes[b] = conodes[b-1];
      coedges[b] = coedges[b-1];
    }
    conodes[b] = n;
    coedges[b] = e;
  }
  Uint m = 0;
  for (Uint a = 0; a < conodes.size(); ++a){
    if (m > 0 && conodes[m-1] == conodes[a])
      coedges[m-1] = coedges[a];
    else {
      conodes[m] = conodes[a];
      coedges[m] = coedges[a];
      ++m;
    }
  }
  conodes.resize(m);
  coedges.resize(m);
}

// The edge joining node to the node get_conodes was called for
inline Uint coedge_to(const std::vector<Uint> &conodes,
                      const std::vector<Uint> &coedges,
                      const Uint node){
  for (Uint i = 0; i < conodes.size(); ++i){
    if (conodes[i] == node)
      return coedges[i];
  }
  assert(false);
  return 0;
}

inline bool is_border_node(const Uint inode,
                           const Node2EdgesType &node2edges,
                           const Edge2FacesType &edge2faces){
  for ( auto & iedge : node2edges[inode] ){
    if (edge2faces[iedge].size() == 1){
      return true;
    }
  }
  return false;
}

// Turning angle of the rim at a node
inline double rim_turn(const Uint inode,
                       const ParticleSet& ps,
                       const EdgesType &edges,
                       const Edge2FacesType &edge2faces,
                       const Node2EdgesType &node2edges){
  std::vector<Uint> nbrs;
  for ( auto & iedge : node2edges[inode] ){
    if (edge2faces[iedge].size() < 2)
      nbrs.push_back(edges[iedge].first[0] == inode ? edges[iedge].first[1]
                                                    : edges[iedge].first[0]);
  }
  if (nbrs.size() != 2)
    return 0.;
  Vector3d a = ps.x(inode) - ps.x(nbrs[0]);
  Vector3d b = ps.x(nbrs[1]) - ps.x(inode);
  if (a.norm() <= 0. || b.norm() <= 0.)
    return 0.;
  return acos(std::max(-1., std::min(1., a.dot(b)/(a.norm()*b.norm()))));
}

// A midpoint on the surface if on_surface, x_plain on the chord
inline bool get_new_pos(Vector3d &x,
                        Vector3d &x_plain,
                        const bool on_surface,
                        const ParticleSet& ps,
                        const Uint iedge,
                        const EdgesType &edges,
                        const Edge2FacesType &edge2faces,
                        const Node2EdgesType &node2edges){
  Uint inode = edges[iedge].first[0];
  Uint jnode = edges[iedge].first[1];

  bool inode_is_border = is_border_node(inode, node2edges, edge2faces);
  bool jnode_is_border = is_border_node(jnode, node2edges, edge2faces);

  auto mid = [&](){
    x_plain = 0.5*(ps.x(inode) + ps.x(jnode));
    x = on_surface ? sheet_point(ps, edges, node2edges, inode, jnode) : x_plain;
  };
  auto at_node = [&](const Uint n){
    x_plain = x = ps.x(n);
  };
  bool both_are_border = inode_is_border && jnode_is_border;
  bool none_are_border = !inode_is_border && !jnode_is_border;

  if (both_are_border && edge2faces[iedge].size() != 1){
    return false;
  }
  else if (none_are_border){
    mid();
  }
  else if (both_are_border){
    // Merge at midpoint, unless one is a corner
    const double sharp = 0.25;   // radians
    const double turn_i = rim_turn(inode, ps, edges, edge2faces, node2edges);
    const double turn_j = rim_turn(jnode, ps, edges, edge2faces, node2edges);
    if (std::max(turn_i, turn_j) < sharp)
      mid();
    else
      at_node(turn_i >= turn_j ? inode : jnode);
  }
  else if (inode_is_border) {
    at_node(inode);
  }
  else {
    assert(jnode_is_border);
    at_node(jnode);
  }
  return true;
}

// Twice the area times normal of a face; with moved, iedge ends are at x
inline Vector3d face_cross(const Uint jface,
                           const Uint iedge,
                           const Vector3d &x,
                           const bool moved,
                           const ParticleSet& ps,
                           const FacesType &faces,
                           const EdgesType &edges){
  const Uint inode = edges[iedge].first[0];
  const Uint jnode = edges[iedge].first[1];
  auto pos = [&](const Uint n){
    return (moved && (n == inode || n == jnode)) ? x : ps.x(n);
  };
  const Uint jedge = faces[jface].first[0];
  const Uint kedge = faces[jface].first[1];
  const Vector3d drj = pos(edges[jedge].first[1]) - pos(edges[jedge].first[0]);
  const Vector3d drk = pos(edges[kedge].first[1]) - pos(edges[kedge].first[0]);
  return drj.cross(drk);
}

// Check for flipped faces when both nodes move to x; also computes new areas
inline bool normals_are_ok(const Uint iedge,
                           const Vector3d &x,
                           const ParticleSet& ps,
                           const std::vector<Uint> &jfaces,
                           const FacesType &faces,
                           const EdgesType &edges,
                           const std::vector<Vector3d> &cross_old,
                           std::vector<double> &dAs_new){
  dAs_new.resize(jfaces.size());
  for (Uint k = 0; k < jfaces.size(); ++k){
    const Vector3d c = face_cross(jfaces[k], iedge, x, true, ps, faces, edges);
    const double s2 = cross_old[k].squaredNorm();
    if (s2 > 0. && cross_old[k].dot(c) <= 1e-10*s2)
      return false;   // flipped or flattened
    dAs_new[k] = c.norm()/2;
  }
  return true;
}

inline void get_incident_faces(std::vector<Uint> &kfaces,
                               const Uint iedge,
                               const EdgesType &edges,
                               const Edge2FacesType &edge2faces,
                               const Node2EdgesType &node2edges){
  Uint inode = edges[iedge].first[0];
  Uint jnode = edges[iedge].first[1];
  kfaces.clear();
  for ( auto & kedge : node2edges[inode] ){
    for ( auto & kface : edge2faces[kedge] )
      kfaces.push_back(kface);
  }
  for ( auto & kedge : node2edges[jnode] ){
    for ( auto & kface : edge2faces[kedge] )
      kfaces.push_back(kface);
  }
  std::sort(kfaces.begin(), kfaces.end());
  kfaces.erase(std::unique(kfaces.begin(), kfaces.end()), kfaces.end());
  for ( auto & kface : edge2faces[iedge] )
    kfaces.erase(std::remove(kfaces.begin(), kfaces.end(), kface), kfaces.end());
}

inline bool collapse_edge(const Uint iedge,
                          FacesType &faces,
                          EdgesType &edges,
                          Edge2FacesType &edge2faces,
                          Node2EdgesType &node2edges,
                          std::vector<bool> &face_isactive,
                          std::vector<bool> &edge_isactive,
                          std::vector<bool> &node_isactive,
                          ParticleSet& ps,
                          CollapseBuffers &buf,
                          const double ds_max,
                          const bool on_surface){

  // This function will collapse the edge 'iedge' and thus remove it.
  // The 1-2 facets next to it will be removed.
  // The two nodes it connects to will be replaced by one of them.
  // The dicts node2edges and edge2faces will be updated.

  // Should only be called if edge is active (collapsable).
  assert(edge_isactive[iedge]);

  // Get nodes of that edge
  Uint inode = std::min(edges[iedge].first[0], edges[iedge].first[1]);
  Uint jnode = std::max(edges[iedge].first[0], edges[iedge].first[1]);
  
  // Neighbour nodes and edges, sorted by node
  auto &inodes = buf.inodes, &jnodes = buf.jnodes;
  auto &icoedges = buf.icoedges, &jcoedges = buf.jcoedges;

  get_conodes(inodes, icoedges, inode, node2edges, edges, edge_isactive);
  get_conodes(jnodes, jcoedges, jnode, node2edges, edges, edge_isactive);
  auto &joint_nodes = buf.joint_nodes;
  joint_nodes.clear();
  
  // Nodes that are connected to both nodes (should be <= 2)
  set_intersection(inodes.begin(), inodes.end(),
                   jnodes.begin(), jnodes.end(),
                   back_inserter(joint_nodes));

  // Check if it has too many/too few common joint nodes.
  std::size_t num_faces = edge2faces[iedge].size();

  if (joint_nodes.size() > num_faces ){
    // Wrong number of joint nodes
    return false;
  }

  Vector3d x, x_plain;
  bool new_node_is_good = get_new_pos(x, x_plain, on_surface, ps, iedge, edges, edge2faces, node2edges);
  if (!new_node_is_good){
    // Corner edge
    return false;
  }
  // Whether a merge at y lengthens no edge past ds_max
  const auto keeps_lengths = [&](const Vector3d& y){
    if (!(ds_max > 0.))
      return true;
    for (const auto& [owner, conodes] : {std::pair{inode, &inodes}, std::pair{jnode, &jnodes}})
      for (const Uint knode : *conodes)
        if (knode != inode && knode != jnode
            && (y - ps.x(knode)).norm() > std::max(ds_max, ps.dist(owner, knode)))
          return false;
    return true;
  };
  if (!keeps_lengths(x))
    return false;

  double dA_res = 0.;
  double dA0_res = 0.;
  for ( auto & iface : edge2faces[iedge] ){
    dA_res += ps.triangle_area(iface, faces, edges);
    dA0_res += faces[iface].second;
  }

  auto &kfaces = buf.kfaces;
  get_incident_faces(kfaces, iedge, edges, edge2faces, node2edges);
  // Old areas and normals of incident faces
  auto &cross_old = buf.cross_old;
  auto &dAs_old = buf.dAs_old;
  cross_old.resize(kfaces.size());
  dAs_old.resize(kfaces.size());
  for (Uint k = 0; k < kfaces.size(); ++k){
    cross_old[k] = face_cross(kfaces[k], iedge, x, false, ps, faces, edges);
    dAs_old[k] = cross_old[k].norm()/2;
  }

  // No incident faces to receive the removed mass
  if (kfaces.empty())
    return false;

  // Share tau only if all faces have one
  bool share_tau = false;
  {
    const double tau_first = faces[kfaces.front()].tau;
    bool all_equal = true, any_zero = false;
    auto look = [&](const Uint f){
      if (faces[f].tau != tau_first) all_equal = false;
      if (faces[f].tau <= 0.) any_zero = true;
    };
    for ( auto & iface : edge2faces[iedge] ) look(iface);
    for ( auto & kface : kfaces ) look(kface);
    if (!all_equal){
      if (any_zero)
        return false;
      share_tau = true;
    }
  }
  double v_res = 0.;   // variance content of the removed faces
  if (share_tau){
    for ( auto & iface : edge2faces[iedge] )
      v_res += faces[iface].second/sqrt(faces[iface].tau);
  }

  // No flipped normals; also computes new areas. The chord's position where
  // the surface's flips a face (a fold, or nodes welded together) or leaves
  // the fluid (a wall the lift crosses); none if the chord's fails too
  auto &dAs_new = buf.dAs_new;
  int cell = ps.get_cell_id(inode);
  if (!normals_are_ok(iedge, x, ps, kfaces, faces, edges, cross_old, dAs_new) || !ps.locate(x, cell)){
    cell = ps.get_cell_id(inode);
    if (x_plain == x || !keeps_lengths(x_plain)
        || !normals_are_ok(iedge, x_plain, ps, kfaces, faces, edges, cross_old, dAs_new)
        || !ps.locate(x_plain, cell))
      return false;
    x = x_plain;
  }

  ps.replace_nodes(x, inode, jnode);

  for (auto & jedge : node2edges[jnode] ){
    for (Uint j=0; j<2; ++j){
      if ( edges[jedge].first[j] == jnode ){
        edges[jedge].first[j] = inode;
      }
    }
  }

  auto &iedges_vec = buf.iedges_vec;
  iedges_vec.clear();
  set_symmetric_difference(node2edges[inode].begin(),
                           node2edges[inode].end(),
                           node2edges[jnode].begin(),
                           node2edges[jnode].end(),
                           back_inserter(iedges_vec));
  // sorted and unique

  // Doubled edges at the joint nodes (at most two)
  auto &replace_edges = buf.replace_edges;
  replace_edges.clear();
  for (auto & knode : joint_nodes ){
    const Uint ie = coedge_to(inodes, icoedges, knode);
    const Uint je = coedge_to(jnodes, jcoedges, knode);
    Uint kedge_min = std::min(ie, je);
    Uint kedge_max = std::max(ie, je);
    replace_edges.push_back({kedge_max, kedge_min});

    assert(edge_isactive[kedge_max]);
    edge_isactive[kedge_max] = false;
    iedges_vec.erase(std::remove(iedges_vec.begin(), iedges_vec.end(), kedge_max),
                     iedges_vec.end());
  }
  auto replaced = [&](const Uint e){
    for (auto & mit : replace_edges)
      if (mit.first == e) return mit.second;
    return e;
  };

  edge_isactive[iedge] = false;

  // Replace doubled edges in incident faces
  for (auto & jface : kfaces ){
    for (Uint j=0; j<3; ++j)
      faces[jface].first[j] = replaced(faces[jface].first[j]);
  }
  // Distribute removed mass over surviving faces, conserving patch reference area
  const double r_res = dA_res > 0. ? dA0_res/dA_res : 0.; // density of removed face
  double dA0_patch = dA0_res;
  double dA0_est = 0.;
  auto &dA0_new = buf.dA0_new;
  dA0_new.resize(kfaces.size());
  for (Uint k=0; k < kfaces.size(); ++k){
    const double dA0_k = faces[kfaces[k]].second;
    const double w = dAs_new[k] - dAs_old[k];
    dA0_patch += dA0_k;
    if (w > 0.)
      dA0_new[k] = dA0_k + r_res*w; // area gain, removed face density
    else if (w < 0. && dAs_old[k] > 0.)
      dA0_new[k] = dA0_k*dAs_new[k]/dAs_old[k]; // area loss, own density
    else
      dA0_new[k] = dA0_k;
    dA0_est += dA0_new[k];
  }
  // Same for the variance content dA0/sqrt(tau)
  const double q_res = dA_res > 0. ? v_res/dA_res : 0.;
  double v_patch = v_res;
  double v_est = 0.;
  auto &v_new = buf.v_new;
  v_new.resize(kfaces.size());
  if (share_tau){
    for (Uint k=0; k < kfaces.size(); ++k){
      const double v_k = faces[kfaces[k]].second/sqrt(faces[kfaces[k]].tau);
      const double w = dAs_new[k] - dAs_old[k];
      v_patch += v_k;
      if (w > 0.)
        v_new[k] = v_k + q_res*w;
      else if (w < 0. && dAs_old[k] > 0.)
        v_new[k] = v_k*dAs_new[k]/dAs_old[k];
      else
        v_new[k] = v_k;
      v_est += v_new[k];
    }
    assert (v_est > 0.);
  }

  assert (dA0_est > 0.);
  for (Uint k=0; k < kfaces.size(); ++k)
    faces[kfaces[k]].second = dA0_patch*dA0_new[k]/dA0_est;
  if (share_tau){
    for (Uint k=0; k < kfaces.size(); ++k){
      const double v = v_patch*v_new[k]/v_est;
      faces[kfaces[k]].tau = pow(faces[kfaces[k]].second/v, 2);
    }
  }
  // Recompute rho_prev
  for (Uint k=0; k < kfaces.size(); ++k)
    faces[kfaces[k]].rho_prev = dAs_new[k]/faces[kfaces[k]].second;

  // Deactivate faces adjacent to iedge
  for (auto & jface : edge2faces[iedge] ){
    assert(face_isactive[jface]);
    face_isactive[jface] = false;
  }

  node2edges[inode].assign(iedges_vec.begin(), iedges_vec.end());
  node2edges[jnode].clear();
  assert(node_isactive[jnode]);
  node_isactive[jnode] = false;
  
  for (auto & knode : joint_nodes){
    // Drop the doubled edges from the joint nodes' lists
    auto & row = node2edges[knode];
    for (auto & mit : replace_edges )
      row.erase(std::remove(row.begin(), row.end(), mit.first), row.end());
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
  }

  for (auto & mit : replace_edges ){
    Uint kedge_max = mit.first;
    Uint kedge_min = mit.second;
    auto &ifaces = buf.ifaces;
    ifaces.clear();
    set_symmetric_difference(edge2faces[kedge_min].begin(),
                             edge2faces[kedge_min].end(),
                             edge2faces[kedge_max].begin(),
                             edge2faces[kedge_max].end(),
                             back_inserter(ifaces));
    edge2faces[kedge_min].assign(ifaces.begin(), ifaces.end());
    edge2faces[kedge_max].clear();
  }

  edge2faces[iedge].clear();

  return true;
}

void remove_faces(FacesType &faces, const std::vector<bool>& face_isactive){
  assert(faces.size() == face_isactive.size());
  // Compact in one pass
  Uint n = 0;
  for (Uint i=0; i < faces.size(); ++i){
    if (face_isactive[i]){
      if (n != i)
        faces[n] = faces[i];
      ++n;
    }
  }
  faces.erase(faces.begin() + n, faces.end());
}

void remove_edges(FacesType &faces, EdgesType &edges,
                  const std::vector<bool> &edge_isactive,
                  EdgesListType &edges_inlet){
  assert(edges.size() == edge_isactive.size());
  // Map old edge indices to new; a removed edge keeps its old index
  std::vector<Uint> new_index(edges.size());
  Uint n = 0;
  for (Uint i=0; i < edges.size(); ++i){
    new_index[i] = i;
    if (edge_isactive[i]){
      if (n != i)
        edges[n] = edges[i];
      new_index[i] = n++;
    }
  }
  edges.erase(edges.begin() + n, edges.end());
  for (auto & face : faces){
    for (Uint j=0; j<3; ++j)
      face.first[j] = new_index[face.first[j]];
  }
  for (auto & iedge : edges_inlet)
    iedge = new_index[iedge];
}

inline void remove_nodes(EdgesType& edges,
                         NodesListType& nodes_inlet,
                         ParticleSet& ps,
                         const std::vector<bool> &node_isactive
                         ){
  assert(ps.N() == node_isactive.size());
  std::vector<Uint> used_nodes;
  for (Uint i=0; i<ps.N(); ++i){
    if (node_isactive[i])
      used_nodes.push_back(i);
  }
  std::vector<Uint> new_index(ps.N());
  for (Uint i=0; i < ps.N(); ++i)
    new_index[i] = i;
  Uint first_moved = used_nodes.size();
  for (Uint i=0; i<used_nodes.size(); ++i){
    new_index[used_nodes[i]] = i;
    if (first_moved == used_nodes.size() && used_nodes[i] != i)
      first_moved = i;
  }
  ps.compact(used_nodes, first_moved);
  ps.set_N(used_nodes.size());

  for (auto & edge : edges){
    for (Uint j=0; j<2; ++j)
      edge.first[j] = new_index[edge.first[j]];
  }
  for (auto & inode : nodes_inlet)
    inode = new_index[inode];
}

// Remove inactive entities and whatever they leave dangling
void remove_inactive(Connectivity& m,
                     std::vector<bool> &face_isactive,
                     std::vector<bool> &edge_isactive,
                     std::vector<bool> &node_isactive,
                     ParticleSet& ps){
  FacesType& faces = m.faces;
  EdgesType& edges = m.edges;
  Edge2FacesType& edge2faces = m.edge2faces;
  Node2EdgesType& node2edges = m.node2edges;
  EdgesListType& edges_inlet = m.edges_inlet;
  NodesListType& nodes_inlet = m.nodes_inlet;

  assert(faces.size() == face_isactive.size());
  assert(edges.size() == edge_isactive.size());
  assert(ps.N() == node_isactive.size());
  const bool has_faces = faces.size() > 0;
  const bool has_edges = edges.size() > 0;

  // Keep the inlet
  for ( auto & iedge : edges_inlet )
    edge_isactive[iedge] = true;
  for ( auto & inode : nodes_inlet )
    node_isactive[inode] = true;

  // A dead node takes its edges, a dead edge its faces
  for (Uint inode=0; inode < ps.N(); ++inode){
    if (!node_isactive[inode]){
      for ( auto & iedge : node2edges[inode] )
        edge_isactive[iedge] = false;
    }
  }
  if (has_faces){
    for (Uint iedge=0; iedge < edges.size(); ++iedge){
      if (!edge_isactive[iedge]){
        for ( auto & iface : edge2faces[iedge] )
          face_isactive[iface] = false;
      }
    }
  }

  // Remove zero-area faces not at the inlet
  if (has_faces){
    std::vector<bool> at_inlet(faces.size(), false);
    for ( auto & iedge : edges_inlet ){
      for ( auto & iface : edge2faces[iedge] )
        at_inlet[iface] = true;
    }
    for (Uint iface=0; iface < faces.size(); ++iface){
      if (faces[iface].second <= 0. && !at_inlet[iface])
        face_isactive[iface] = false;
    }
  }

  // Remove unused edges and nodes, except inlets
  if (has_faces){
    std::vector<bool> is_used(edges.size(), false);
    for (Uint iface=0; iface < faces.size(); ++iface){
      if (face_isactive[iface]){
        for (Uint k=0; k < 3; ++k)
          is_used[faces[iface].first[k]] = true;
      }
    }
    for ( auto & iedge : edges_inlet )
      is_used[iedge] = true;
    for (Uint iedge=0; iedge < edges.size(); ++iedge){
      if (!is_used[iedge])
        edge_isactive[iedge] = false;
    }
  }
  if (has_edges){
    std::vector<bool> is_used(ps.N(), false);
    for (Uint iedge=0; iedge < edges.size(); ++iedge){
      if (edge_isactive[iedge]){
        for (Uint k=0; k < 2; ++k)
          is_used[edges[iedge].first[k]] = true;
      }
    }
    for ( auto & inode : nodes_inlet )
      is_used[inode] = true;
    for (Uint inode=0; inode < ps.N(); ++inode){
      if (!is_used[inode])
        node_isactive[inode] = false;
    }
  }

  remove_faces(faces, face_isactive);
  remove_edges(faces, edges, edge_isactive, edges_inlet);
  remove_nodes(edges, nodes_inlet, ps, node_isactive);

  if (has_faces)
    compute_edge2faces(edge2faces, faces, edges);
  compute_node2edges(node2edges, edges, ps.N());
}

Uint sheet_coarsening(Connectivity& m,
                      ParticleSet& ps,
                      const double ds_min,
                      const double ds_max){
  FacesType& faces = m.faces;
  EdgesType& edges = m.edges;
  Edge2FacesType& edge2faces = m.edge2faces;
  Node2EdgesType& node2edges = m.node2edges;
  NodesListType& nodes_inlet = m.nodes_inlet;

  std::vector<bool> face_isactive(faces.size(), true);
  std::vector<bool> edge_isactive(edges.size(), true);
  std::vector<bool> node_isactive(ps.N(), true);

  // Do not allow inlet edges or adjacent edges to be collapsed
  std::vector<bool> edge_allow_collapse(edges.size(), true);
  for ( auto & inode : nodes_inlet ){
    for ( auto & jedge : node2edges[inode] ){
      edge_allow_collapse[jedge] = false;
    }
  }
  bool changed;
  Uint n_coll = 0;
  Uint iedge;
  CollapseBuffers buf;

  // One linear sweep per pass; collapsed entities are only marked inactive
  do {
    changed = false;
    for (iedge = 0; iedge < edges.size(); ++iedge){
      if (!edge_isactive[iedge] || !edge_allow_collapse[iedge])
        continue;
      Uint inode = edges[iedge].first[0];
      Uint jnode = edges[iedge].first[1];
      double ds = ps.dist(inode, jnode);
      if (ds < ds_min){
        bool coll = collapse_edge(iedge, faces, edges,
                           edge2faces,
                           node2edges,
                           face_isactive,
                           edge_isactive,
                           node_isactive,
                           ps, buf, ds_max, m.on_surface);

        if (coll){
          changed = true;
          ++n_coll;
        }
      }
    }
  } while(changed);

  if (n_coll > 0)
    remove_inactive(m, face_isactive, edge_isactive, node_isactive, ps);
  return n_coll;
}

// Merge only edges with similar tau
inline bool tau_compatible(const double a, const double b){
  if (a == b) return true;                 // including a run not tracking tau
  const double lo = std::min(a, b), hi = std::max(a, b);
  return lo > 0. && hi <= 3.*lo;
}

inline Uint strip_coarsening(Connectivity& m,
                             ParticleSet& ps,
                             const double ds_min,
                             const double ds_max,
                             const CurvLimit& curv){
  FacesType& faces = m.faces;
  EdgesType& edges = m.edges;
  Node2EdgesType& node2edges = m.node2edges;
  NodesListType& nodes_inlet = m.nodes_inlet;

  bool changed;
  Uint n_coll = 0;
  Uint iedge;

  std::vector<bool> face_isactive(faces.size(), true);   // a strip has none
  std::vector<bool> edge_isactive(edges.size(), true);
  std::vector<bool> node_isactive(ps.N(), true);

  std::vector<bool> edge_allow_collapse(edges.size(), true);
  for ( auto & inode : nodes_inlet ){
    for ( auto & jedge : node2edges[inode] ){
      edge_allow_collapse[jedge] = false;
    }
  }

  do {
    changed = false;
    iedge = 0;
    while (iedge < edges.size()){
      if (edge_isactive[iedge] && edge_allow_collapse[iedge]){
        Uint inode = edges[iedge].first[0];
        Uint jnode = edges[iedge].first[1];
        double ds0 = edges[iedge].second;
        double ds = ps.dist(inode, jnode);
        // Shorter where the strip bends, by the scale refinement uses
        const double scale = strip_scale(m, ps, curv, inode, jnode);
        const double ds_min_loc = ds_min*scale;
        Uint new_inode = std::min(inode, jnode);
        Uint old_inode = std::max(inode, jnode);
        // Collapse interior edges only
        const bool has_j = node2edges[old_inode].size() > 1;
        const bool has_k = node2edges[new_inode].size() > 1;

        if (ds < ds_min_loc && edge_isactive[iedge] && has_j && has_k){
          std::vector<Uint> jedges(node2edges[old_inode].begin(),
                              node2edges[old_inode].end());
          std::vector<Uint> kedges(node2edges[new_inode].begin(),
                              node2edges[new_inode].end());
          Uint jedge = get_other(jedges[0], jedges[1], iedge);
          Uint kedge = get_other(kedges[0], kedges[1], iedge);

          // Check tau before rewiring
          if (!tau_compatible(edges[jedge].tau, edges[iedge].tau) ||
              !tau_compatible(edges[kedge].tau, edges[iedge].tau)){
            ++iedge;
            continue;
          }
          // Merge at the material midpoint, as refinement inserts (coincident
          // nodes where they are), or, out of the fluid, at the chord's, as
          // collapse_nodes then does; lengthen no neighbour past its ds_max
          Vector3d mid = strip_midpoint(m, ps, iedge, inode, jnode);
          int cell = ps.get_cell_id(new_inode);
          if (!ps.locate(mid, cell))
            mid = 0.5*(ps.x(inode) + ps.x(jnode));
          if (ds_max > 0.){
            const double ds_max_loc = ds_max*scale;
            const Uint jfar = get_other(edges[jedge].first[0], edges[jedge].first[1], old_inode);
            const Uint kfar = get_other(edges[kedge].first[0], edges[kedge].first[1], new_inode);
            if ((mid - ps.x(jfar)).norm() > std::max(ds_max_loc, ps.dist(old_inode, jfar))
                || (mid - ps.x(kfar)).norm() > std::max(ds_max_loc, ps.dist(new_inode, kfar))){
              ++iedge;
              continue;
            }
          }

          edge_isactive[iedge] = false;
          node_isactive[old_inode] = false;

          std::replace(edges[jedge].first.begin(), edges[jedge].first.end(),
                  old_inode, new_inode);

          for (const Uint nedge : {jedge, kedge}){
            if (edges[nedge].tau == edges[iedge].tau) continue;
            const double wn = edges[nedge].second, wi = ds0/2;
            // update tau to preserve concentration variance
            const double inv = (wn/sqrt(edges[nedge].tau)
                                + wi/sqrt(edges[iedge].tau)) / (wn + wi);
            edges[nedge].tau = 1./(inv*inv);
          }
          // each neighbour takes half the reference length
          edges[jedge].second += ds0/2;
          edges[kedge].second += ds0/2;

          ps.collapse_nodes(inode, jnode, node2edges, &mid);

          // Recompute elongation
          for (const Uint nedge : {jedge, kedge})
            edges[nedge].rho_prev = ps.dist(edges[nedge].first[0],
                                            edges[nedge].first[1])
                                    / edges[nedge].second;

          node2edges[old_inode].clear();
          std::replace(node2edges[new_inode].begin(),
                  node2edges[new_inode].end(), iedge, jedge);

          changed = true;
          ++n_coll;
        }
      }
      ++iedge;
    }
  } while(changed);

  if (n_coll > 0)
    remove_inactive(m, face_isactive, edge_isactive, node_isactive, ps);
  return n_coll;
}

Uint coarsening(Connectivity& m,
                ParticleSet& ps,
                const double ds_min,
                const double ds_max,
                const CurvLimit& curv){
  if (m.faces.size() > 0){ // TODO: better requirement for injection?
    return sheet_coarsening(m, ps, ds_min, ds_max);
  }
  else if (m.edges_inlet.size() == 0){ // Omits first steps of injection which might have no faces
    return strip_coarsening(m, ps, ds_min, ds_max, curv);
  }
  return 0;
}

bool strip_filtering(Connectivity& m,
                     ParticleSet& ps,
                     const Uint filter_target,
                     std::mt19937& gen){
  EdgesType& edges = m.edges;

  const Uint n_edges = edges.size();
  if (n_edges <= filter_target)
    return false;
  // Target 0: a cloud
  if (filter_target == 0)
    edges.clear();
  // Drop the excess at random (partial shuffle)
  std::vector<bool> edge_isactive(edges.size(), true);
  if (!edges.empty()){
    std::vector<Uint> ids(n_edges);
    std::iota(ids.begin(), ids.end(), 0);
    for (Uint k = 0; k < n_edges - filter_target; ++k){
      std::swap(ids[k], ids[k + std::uniform_int_distribution<Uint>(0, n_edges - k - 1)(gen)]);
      edge_isactive[ids[k]] = false;
    }
  }
  // Remove orphaned nodes; a strip has no faces
  std::vector<bool> no_faces;
  std::vector<bool> node_isactive(ps.N(), true);
  remove_inactive(m, no_faces, edge_isactive, node_isactive, ps);
  return true;
}

bool resizing(EdgesType &edges,
              Node2EdgesType &node2edges,
              ParticleSet& ps,
              const double ds){
  bool resized = false;
  for ( auto & edge : edges ){
    Uint inode = edge.first[0];
    Uint jnode = edge.first[1];

    Vector3d xi = ps.x(inode);
    Vector3d xj = ps.x(jnode);
    Vector3d dx = xj - xi;  // such that xj = xi + dx

    double rescale_factor = ds / dx.norm();
    if (rescale_factor < 1.0){
      resized = true;
      // Scale reference length too
      edge.second *= rescale_factor;
      ps.move(jnode, xi + dx * rescale_factor); // such that xj = xi + dx
    }
  }
  return resized;
}

// Halve long edges to ds; count halvings per edge
bool resizing_doublings(const EdgesType &edges, std::vector<Uint>& doublings, ParticleSet& ps, const double ds){
  bool resized = false;
  for (Uint iedge = 0; iedge < edges.size(); ++iedge){
    const Uint inode = edges[iedge].first[0];
    const Uint jnode = edges[iedge].first[1];
    const Vector3d xi = ps.x(inode);
    const Vector3d dx = xi - ps.x(jnode);
    const double length = dx.norm();
    if (length > ds){
      const int n = ceil(log2(length / ds));
      doublings[iedge] += n;
      ps.move(jnode, xi - dx / exp2(n));
      resized = true;
    }
  }
  return resized;
}

inline std::array<double, 3> mixed_area_contrib(const double ang0,
                                           const double ang1,
                                           const double ang2,
                                           const double s01,
                                           const double s02,
                                           const double s12){
  double a0, a1, a2;
  if (ang0 <= M_PI_2 && ang1 <= M_PI_2 && ang2 <= M_PI_2){
    double da0 = s12 / tan(ang0);
    double da1 = s02 / tan(ang1);
    double da2 = s01 / tan(ang2);
    a0 = (da1 + da2) / 8;
    a1 = (da2 + da0) / 8;
    a2 = (da0 + da1) / 8;
  }
  else {
    double face_area = sqrt(s01*s02)*sin(ang0)/2;
    a0 = face_area/4;
    a1 = face_area/4;
    a2 = face_area/4;
    if (ang0 > M_PI_2){
      a0 *= 2;
    }
    else if (ang1 > M_PI_2){
      a1 *= 2;
    }
    else {
      a2 *= 2;
    }
  }
  return {a0, a1, a2};
}

inline double get_angle(const Vector3d &a, const Vector3d &b){
  return acos(a.dot(b)/(a.norm()*b.norm()));
}

void compute_interior_prop(InteriorAnglesType &interior_ang,
                           std::vector<double> &mixed_areas,
                           std::vector<Vector3d> &face_normals,
                           const Connectivity& m,
                           ParticleSet& ps){
  const FacesType& faces = m.faces;
  const EdgesType& edges = m.edges;
  const Edge2FacesType& edge2faces = m.edge2faces;
  interior_ang.clear();
  mixed_areas.clear();
  face_normals.clear();
  mixed_areas.assign(ps.N(), 0.);
  std::set<Uint> not_visited;
  for (Uint iface=0; iface < faces.size(); ++iface){
    not_visited.insert(iface);
    std::set<Uint> inodes_set;
    for (Uint i=0; i < 3; ++i){
      for (Uint j=0; j < 2; ++j){
        inodes_set.insert(edges[faces[iface].first[i]].first[j]);
      }
    }
    assert(inodes_set.size()==3);
    std::vector<Uint> inodes(inodes_set.begin(), inodes_set.end());
    std::array<Vector3d, 3> v;
    for (Uint i=0; i<3; ++i){
      Uint inode = inodes[i];
      v[i] = ps.x(inode);
    }
    double ang0 = get_angle(v[1]-v[0], v[2]-v[0]);
    double ang1 = get_angle(v[2]-v[1], v[0]-v[1]);
    double ang2 = get_angle(v[0]-v[2], v[1]-v[2]);
    interior_ang.push_back({{inodes[0], ang0},
                            {inodes[1], ang1},
                            {inodes[2], ang2}});
    double s01 = (v[1]-v[0]).squaredNorm();
    double s02 = (v[2]-v[0]).squaredNorm();
    double s12 = (v[2]-v[1]).squaredNorm();

    std::array<double, 3> a_loc = mixed_area_contrib(ang0, ang1, ang2, s01, s02, s12);
    for (Uint i=0; i<3; ++i){
      mixed_areas[inodes[i]] += a_loc[i];
    }
    Vector3d n_loc = ps.facet_normal(iface, faces, edges);
    face_normals.push_back(n_loc);
  }
  std::set<Uint> to_visit;
  while (not_visited.size() > 0){
    to_visit.insert(*not_visited.begin());
    not_visited.erase(not_visited.begin());
    while (to_visit.size() > 0){
      Uint iface = *to_visit.begin();
      to_visit.erase(to_visit.begin());
      not_visited.erase(iface);
      for (Uint i=0; i<3; ++i){
        Uint iedge = faces[iface].first[i];
        for (auto faceit = edge2faces[iedge].begin();
             faceit != edge2faces[iedge].end(); ++faceit){
          Uint jface = *faceit;
          if (iface != jface && contains(not_visited, jface)){
            to_visit.insert(jface);
            if (face_normals[iface].dot(face_normals[jface]) < 0){
              face_normals[jface] *= -1;
            }
          }
        }
      }
    }
  }
}

inline void compute_sheet_curv(const Connectivity& m,
                               ParticleSet& ps,
                               const InteriorAnglesType &interior_ang,
                               const std::vector<double> &mixed_areas,
                               const std::vector<Vector3d> &face_normals){
  const FacesType& faces = m.faces;
  const EdgesType& edges = m.edges;
  const Edge2FacesType& edge2faces = m.edge2faces;
  const Node2EdgesType& node2edges = m.node2edges;

  std::vector<double> edge_w(edges.size(), 0.);
  for (Uint iedge=0; iedge < edges.size(); ++iedge){
    for (auto faceit = edge2faces[iedge].begin();
         faceit != edge2faces[iedge].end(); ++faceit){
      std::vector<Uint> other_edges;
      for (Uint i=0; i<3; ++i){
        Uint jedge = faces[*faceit].first[i];
        if (iedge != jedge)
          other_edges.push_back(jedge);
      }
      // GL: Hack to avoid crashing. Curvature calculations need improvement if they are going to be used!
      if (other_edges.size() == 2){
        Uint inode = get_intersection(edges[other_edges[0]].first,
                                      edges[other_edges[1]].first);
        if (contains(interior_ang[*faceit], inode)){
          std::map<Uint, double> angles = interior_ang[*faceit];
          edge_w[iedge] += 1.0/tan(angles[inode]);
        }
      }
    }
  }
  ps.set_normals(interior_ang, face_normals);
  ps.compute_curvature(edges, node2edges, edge_w, mixed_areas);
}

inline void compute_strip_curv(const EdgesType &edges,
                               const Node2EdgesType &node2edges,
                               ParticleSet& ps){
  ps.compute_strip_curvature(edges, node2edges);
}

void compute_mean_curv(const Connectivity& m,
                       ParticleSet& ps,
                       const InteriorAnglesType &interior_ang,
                       const std::vector<double> &mixed_areas,
                       const std::vector<Vector3d> &face_normals){
  if (m.faces.size() > 1){
    compute_sheet_curv(m, ps, interior_ang, mixed_areas, face_normals);
  }
  else {
    compute_strip_curv(m.edges, m.node2edges, ps);
  }
}

// Inject a generation; with inject_edges, stitch it to the previous one
bool injection(Connectivity& m,
               ParticleSet &ps,
               const bool inject_edges,
               const bool verbose){
  const std::vector<Vector3d>& pos_inj = m.pos_inj;
  const EdgesType& edges_inj = m.edges_inj;
  EdgesListType& edges_inlet = m.edges_inlet;
  NodesListType& nodes_inlet = m.nodes_inlet;
  EdgesType& edges = m.edges;
  FacesType& faces = m.faces;
  Edge2FacesType& edge2faces = m.edge2faces;
  Node2EdgesType& node2edges = m.node2edges;

  const Uint n_inj = pos_inj.size();
  if (n_inj == 0)
    return true;
  assert(nodes_inlet.size() == n_inj);

  // Reuse inlet nodes that stayed put
  std::vector<bool> reused(n_inj, false);
  if (inject_edges){
    double tol = 0.;
    for ( auto & edge : edges_inj )
      tol += edge.second;
    if (!edges_inj.empty())
      tol *= 1e-10/edges_inj.size();
    for (Uint i=0; i < n_inj; ++i)
      reused[i] = (ps.x(nodes_inlet[i]) - pos_inj[i]).norm() <= tol;
  }
  std::vector<Uint> fresh;
  for (Uint i=0; i < n_inj; ++i){
    if (!reused[i])
      fresh.push_back(i);
  }
  // Room for the new nodes only
  if (!ps.has_space(fresh.size()))
    return true;

  const Uint irw0 = ps.N();
  ps.add(pos_inj, fresh, irw0);
  for (Uint k=0; k < fresh.size(); ++k)
    node2edges.push_back({});
  if (verbose)
    std::cout << "Added " << fresh.size() << " nodes." << std::endl;

  // Node for each template node
  NodesListType node_new(n_inj);
  for (Uint i=0, k=0; i < n_inj; ++i)
    node_new[i] = reused[i] ? nodes_inlet[i] : irw0 + k++;

  {
    const Uint iedge0 = edges.size();
    const Uint iface0 = faces.size();
    auto add_edge = [&](const Uint inode, const Uint jnode, const double ds0){
      const Uint iedge = edges.size();
      edges.push_back({{inode, jnode}, ds0});
      edge2faces.push_back({});
      node2edges[inode].push_back(iedge);
      node2edges[jnode].push_back(iedge);
      return iedge;
    };
    auto add_face = [&](const Uint iedge, const Uint jedge, const Uint kedge,
                 const double dA0){
      const Uint iface = faces.size();
      faces.push_back({{iedge, jedge, kedge}, dA0});
      edge2faces[iedge].push_back(iface);
      edge2faces[jedge].push_back(iface);
      edge2faces[kedge].push_back(iface);
    };
    // Twice the area of a corner
    auto wedge = [&](const Uint i, const Uint j, const Uint k){
      return (ps.x(j) - ps.x(i)).cross(ps.x(k) - ps.x(i)).norm();
    };

    // New curve, reusing old edges
    EdgesListType edge_new(edges_inj.size());
    for (Uint j=0; j < edges_inj.size(); ++j){
      const Uint a = edges_inj[j].first[0];
      const Uint b = edges_inj[j].first[1];
      edge_new[j] = (reused[a] && reused[b])
                  ? edges_inlet[j]
                  : add_edge(node_new[a], node_new[b], edges_inj[j].second);
    }
    // Rungs
    std::vector<Uint> rung(n_inj, 0);
    for (Uint i=0; inject_edges && i < n_inj; ++i){
      if (!reused[i])
        rung[i] = add_edge(node_new[i], nodes_inlet[i],
                    ps.dist(node_new[i], nodes_inlet[i]));
    }
    // Quads
    for (Uint j=0; inject_edges && j < edges_inj.size(); ++j){
      const Uint a = edges_inj[j].first[0];
      const Uint b = edges_inj[j].first[1];
      if (reused[a] && reused[b])
        continue;                     // nothing injected
      const Uint Oa = nodes_inlet[a], Ob = nodes_inlet[b];
      const Uint Na = node_new[a], Nb = node_new[b];
      const Uint old_edge = edges_inlet[j];
      Uint diag;
      if (reused[a])
        diag = old_edge;              // the diagonal is already there
      else if (reused[b])
        diag = edge_new[j];
      else
        diag = add_edge(Na, Ob, ps.dist(Na, Ob));
      if (!reused[a])
        add_face(diag, old_edge, rung[a], wedge(Na, Oa, Ob)/2);
      if (!reused[b])
        add_face(diag, edge_new[j], rung[b], wedge(Na, Nb, Ob)/2);
    }
    if (verbose){
      std::cout << "Added " << edges.size()-iedge0 << " edges." << std::endl;
      std::cout << "Added " << faces.size()-iface0 << " faces." << std::endl;
    }
    edges_inlet = edge_new;
  }
  nodes_inlet = node_new;
  return true;
}
