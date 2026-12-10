/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

/* Copied from AIMMS at 908940e (GPL v2), material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/
 * march/face_distance_index.hpp, with MoDELib's names (include/SRCD/COPIED_FROM_AIMMS.md): the distance d(x) of the
 * gate m_gb of P14 and of eq:boundary-traffic (sec:slow) to the nearest absorbing face.
 *
 * The distance of points to the nearest of a set of triangles: the exact point-triangle distance (Ericson, Real-Time
 * Collision Detection, 5.1.5) and a bounding-volume hierarchy over the triangles that finds the same nearest distance as
 * the loop over every triangle, bit for bit.
 *
 * The hierarchy is a binary tree of axis-aligned boxes over the triangles (median split of the centroids along the
 * longest axis of their box, four triangles or fewer in a leaf), built once. A query walks it nearer child first and
 * skips a box only when its distance exceeds the best distance found so far by more than a slack of 1e-9 relative plus
 * 1e-12 of the extent of the triangles, so that no triangle whose computed distance could tie or beat the best is
 * skipped: the result is the minimum of the same computed values as the loop's, and a minimum does not depend on the
 * order in which the values are met.
 */
#ifndef model_SRCDFaceDistance_H_
#define model_SRCDFaceDistance_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace model
{

// The point-to-triangle distance (Ericson, Real-Time Collision Detection, 5.1.5).
inline double pointTriangleDistance(const std::array<double, 3>& p, const std::array<double, 3>& a,
                                      const std::array<double, 3>& b, const std::array<double, 3>& c) {
  auto sub = [](const std::array<double, 3>& u, const std::array<double, 3>& v) {
    return std::array<double, 3>{u[0] - v[0], u[1] - v[1], u[2] - v[2]};
  };
  auto dot = [](const std::array<double, 3>& u, const std::array<double, 3>& v) { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; };
  auto norm = [&](const std::array<double, 3>& u) { return std::sqrt(dot(u, u)); };
  const auto ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
  const double d1 = dot(ab, ap), d2 = dot(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0) return norm(ap);
  const auto bp = sub(p, b);
  const double d3 = dot(ab, bp), d4 = dot(ac, bp);
  if (d3 >= 0.0 && d4 <= d3) return norm(bp);
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const double v = d1 / (d1 - d3);
    return norm(sub(p, {a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]}));
  }
  const auto cp = sub(p, c);
  const double d5 = dot(ab, cp), d6 = dot(ac, cp);
  if (d6 >= 0.0 && d5 <= d6) return norm(cp);
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const double w = d2 / (d2 - d6);
    return norm(sub(p, {a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]}));
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    return norm(sub(p, {b[0] + w * (c[0] - b[0]), b[1] + w * (c[1] - b[1]), b[2] + w * (c[2] - b[2])}));
  }
  const double denominator = 1.0 / (va + vb + vc);
  const double v = vb * denominator, w = vc * denominator;
  return norm(sub(p, {a[0] + ab[0] * v + ac[0] * w, a[1] + ab[1] * v + ac[1] * w, a[2] + ab[2] * v + ac[2] * w}));
}

// The nearest distance by the loop over every triangle (the reference the hierarchy is held to).
inline double nearestFaceDistanceBruteForce(const std::array<double, 3>& p, const std::vector<std::array<double, 3>>& vertices,
                                                const std::vector<std::array<int, 3>>& faces) {
  double best = std::numeric_limits<double>::infinity();
  for (const auto& f : faces)
    best = std::min(best, pointTriangleDistance(p, vertices[static_cast<std::size_t>(f[0])], vertices[static_cast<std::size_t>(f[1])],
                                                  vertices[static_cast<std::size_t>(f[2])]));
  return best;
}

class SRCDFaceDistance {
 public:
  // vertices: kept by reference (they must outlive the index); faces: vertex triples, in the order and vertex order
  // the loop would take them (the computed distance of a triangle depends on which vertex is first).
  SRCDFaceDistance(const std::vector<std::array<double, 3>>& vertices, std::vector<std::array<int, 3>> faces)
      : vertices_(vertices), faces_(std::move(faces)) {
    const std::size_t n = faces_.size();
    if (n == 0) return;
    for (const auto& f : faces_)
      for (int v : f)
        if (v < 0 || static_cast<std::size_t>(v) >= vertices_.size()) throw std::invalid_argument("a face names no vertex");
    std::vector<int> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = static_cast<int>(i);
    centroid_.resize(n);
    const double inf = std::numeric_limits<double>::infinity();
    std::array<double, 3> low{{inf, inf, inf}}, high{{-inf, -inf, -inf}};
    for (std::size_t i = 0; i < n; ++i)
      for (int k = 0; k < 3; ++k) {
        double s = 0.0;
        for (int v : faces_[i]) {
          const double x = vertices_[static_cast<std::size_t>(v)][k];
          s += x;
          low[k] = std::min(low[k], x);
          high[k] = std::max(high[k], x);
        }
        centroid_[i][k] = s / 3.0;
      }
    for (int k = 0; k < 3; ++k) extent_ = std::max({extent_, high[k] - low[k], std::abs(low[k]), std::abs(high[k])});
    nodes_.reserve(2 * n / kLeaf + 2);
    build(order, 0, n);
    ordered_.reserve(n);
    for (int i : order) ordered_.push_back(faces_[static_cast<std::size_t>(i)]);
  }

  std::size_t size() const { return faces_.size(); }
  std::size_t tree_nodes() const { return nodes_.size(); }

  // The nearest distance from p to the triangles (infinity when there are none).
  double nearest(const std::array<double, 3>& p) const {
    double best = std::numeric_limits<double>::infinity();
    if (nodes_.empty()) return best;
    const double slack_abs = 1e-12 * extent_;
    int stack[256];
    int top = 0;
    stack[top++] = 0;
    while (top > 0) {
      const Node& node = nodes_[static_cast<std::size_t>(stack[--top])];
      if (box_distance(node, p) > best + 1e-9 * best + slack_abs) continue;
      if (node.count > 0) {
        for (int i = node.first; i < node.first + node.count; ++i) {
          const auto& f = ordered_[static_cast<std::size_t>(i)];
          best = std::min(best, pointTriangleDistance(p, vertices_[static_cast<std::size_t>(f[0])], vertices_[static_cast<std::size_t>(f[1])],
                                                        vertices_[static_cast<std::size_t>(f[2])]));
        }
        continue;
      }
      const double dl = box_distance(nodes_[static_cast<std::size_t>(node.left)], p);
      const double dr = box_distance(nodes_[static_cast<std::size_t>(node.right)], p);
      if (top + 2 > 256) throw std::logic_error("the face hierarchy is deeper than its stack");
      if (dl <= dr) {      // the nearer child is popped first
        stack[top++] = node.right;
        stack[top++] = node.left;
      } else {
        stack[top++] = node.left;
        stack[top++] = node.right;
      }
    }
    return best;
  }

 private:
  static constexpr int kLeaf = 4;
  struct Node {
    std::array<double, 3> low{}, high{};
    int left = -1, right = -1;     // children (an inner node)
    int first = 0, count = 0;      // the range of ordered_ (a leaf: count > 0)
  };

  static double box_distance(const Node& node, const std::array<double, 3>& p) {
    double s = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double d = p[k] < node.low[k] ? node.low[k] - p[k] : (p[k] > node.high[k] ? p[k] - node.high[k] : 0.0);
      s += d * d;
    }
    return std::sqrt(s);
  }

  int build(std::vector<int>& order, std::size_t begin, std::size_t end) {
    const int index = static_cast<int>(nodes_.size());
    nodes_.push_back(Node{});
    const double inf = std::numeric_limits<double>::infinity();
    Node node;
    node.low = {{inf, inf, inf}};
    node.high = {{-inf, -inf, -inf}};
    std::array<double, 3> c_low = node.low, c_high = node.high;
    for (std::size_t i = begin; i < end; ++i) {
      const std::size_t face = static_cast<std::size_t>(order[i]);
      for (int v : faces_[face])
        for (int k = 0; k < 3; ++k) {
          node.low[k] = std::min(node.low[k], vertices_[static_cast<std::size_t>(v)][k]);
          node.high[k] = std::max(node.high[k], vertices_[static_cast<std::size_t>(v)][k]);
        }
      for (int k = 0; k < 3; ++k) {
        c_low[k] = std::min(c_low[k], centroid_[face][k]);
        c_high[k] = std::max(c_high[k], centroid_[face][k]);
      }
    }
    if (end - begin <= static_cast<std::size_t>(kLeaf)) {
      node.first = static_cast<int>(begin);
      node.count = static_cast<int>(end - begin);
      nodes_[static_cast<std::size_t>(index)] = node;
      return index;
    }
    int axis = 0;
    for (int k = 1; k < 3; ++k)
      if (c_high[k] - c_low[k] > c_high[axis] - c_low[axis]) axis = k;
    const std::size_t middle = begin + (end - begin) / 2;
    std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(begin), order.begin() + static_cast<std::ptrdiff_t>(middle),
                     order.begin() + static_cast<std::ptrdiff_t>(end), [&](int a, int b) {
                       const double ca = centroid_[static_cast<std::size_t>(a)][axis], cb = centroid_[static_cast<std::size_t>(b)][axis];
                       return ca < cb || (ca == cb && a < b);
                     });
    const int left = build(order, begin, middle);
    const int right = build(order, middle, end);
    node.left = left;
    node.right = right;
    nodes_[static_cast<std::size_t>(index)] = node;
    return index;
  }

  const std::vector<std::array<double, 3>>& vertices_;
  std::vector<std::array<int, 3>> faces_;
  std::vector<std::array<int, 3>> ordered_;
  std::vector<std::array<double, 3>> centroid_;
  std::vector<Node> nodes_;
  double extent_ = 0.0;
};
}
#endif
