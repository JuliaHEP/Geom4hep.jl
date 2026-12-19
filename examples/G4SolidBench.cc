// Timing loops of the functions of a Geant4 solid (G4VSolid), for examples/Benchmarks.jl (--geant4).
// Built by the script into a shared library linked with the libraries of Geant4_jll, and called with
// a solid created by Geant4.jl and the points and directions of Geom4hep's `benchmark_samples`.
//
// The loops are the ones of `benchmark_shape` (src/Benchmark.jl): each call is a virtual call of the
// solid, and the points in the world are transformed to the frame of the solid in the timed loop,
// p' = R (p - t), as the navigator does for the daughters. R is given by rows, as 9 doubles, then t.
#include "G4VSolid.hh"
#include "G4ThreeVector.hh"
#include "G4TessellatedSolid.hh"
#include "G4TriangularFacet.hh"
#include "G4QuadrangularFacet.hh"
#include <chrono>

namespace {
struct Transform {
  double r[9], t[3];
  G4ThreeVector point(const double* p) const {
    const double x = p[0] - t[0], y = p[1] - t[1], z = p[2] - t[2];
    return {r[0] * x + r[1] * y + r[2] * z, r[3] * x + r[4] * y + r[5] * z, r[6] * x + r[7] * y + r[8] * z};
  }
  G4ThreeVector direction(const double* d) const {
    return {r[0] * d[0] + r[1] * d[1] + r[2] * d[2], r[3] * d[0] + r[4] * d[1] + r[5] * d[2],
            r[6] * d[0] + r[7] * d[1] + r[8] * d[2]};
  }
};
inline G4ThreeVector vec(const double* p) { return {p[0], p[1], p[2]}; }

template <typename F>
double timeit(F&& f, int n, int nrep) {
  auto t0 = std::chrono::steady_clock::now();
  for (int r = 0; r < nrep; ++r)
    for (int i = 0; i < n; ++i) f(i);
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

// Total time in seconds of `nrep` × `n` calls of a function (op), with the results in `out`:
//   0 inside (Inside of the transformed point, as 0/1/2 = kOutside/kSurface/kInside)
//   1 contains (Inside == kInside)
//   2 distance_to_in (DistanceToIn(p, v) of the transformed point and direction)
//   3 safety_to_in (DistanceToIn(p) of the transformed point)
//   4 distance_to_out (DistanceToOut(p, v) without normal, points in the frame of the solid)
//   5 safety_to_out (DistanceToOut(p), points in the frame of the solid)
extern "C" double g4bench_time(const G4VSolid* solid, int op, const double* tr, const double* pts,
                               const double* dirs, int n, int nrep, double* out) {
  Transform t;
  for (int i = 0; i < 9; ++i) t.r[i] = tr[i];
  for (int i = 0; i < 3; ++i) t.t[i] = tr[9 + i];
  switch (op) {
    case 0:
      return timeit([&](int i) { out[i] = int(solid->Inside(t.point(pts + 3 * i))); }, n, nrep);
    case 1:
      return timeit([&](int i) { out[i] = solid->Inside(t.point(pts + 3 * i)) == kInside; }, n, nrep);
    case 2:
      return timeit([&](int i) { out[i] = solid->DistanceToIn(t.point(pts + 3 * i), t.direction(dirs + 3 * i)); },
                    n, nrep);
    case 3:
      return timeit([&](int i) { out[i] = solid->DistanceToIn(t.point(pts + 3 * i)); }, n, nrep);
    case 4:
      return timeit([&](int i) { out[i] = solid->DistanceToOut(vec(pts + 3 * i), vec(dirs + 3 * i)); }, n, nrep);
    case 5:
      return timeit([&](int i) { out[i] = solid->DistanceToOut(vec(pts + 3 * i)); }, n, nrep);
  }
  return -1;
}

// A G4TessellatedSolid of `nf` facets, triangles or quadrangles (G4QuadrangularFacet is not wrapped by
// Geant4.jl): facet i has nv[i] (3 or 4) vertices, given as x, y, z in `v`, one facet after the other
extern "C" G4VSolid* g4bench_tessellated(const char* name, const double* v, const int* nv, int nf) {
  auto solid = new G4TessellatedSolid(name);
  for (int i = 0; i < nf; ++i) {
    auto p = [&](int k) { return vec(v + 3 * k); };
    if (nv[i] == 3)
      solid->AddFacet(new G4TriangularFacet(p(0), p(1), p(2), ABSOLUTE));
    else
      solid->AddFacet(new G4QuadrangularFacet(p(0), p(1), p(2), p(3), ABSOLUTE));
    v += 3 * nv[i];
  }
  solid->SetSolidClosed(true);
  return solid;
}
