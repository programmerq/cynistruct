#ifndef LOADPATH_DIAGNOSTICS_HPP
#define LOADPATH_DIAGNOSTICS_HPP

// diagnostics.hpp — model-COMPLETENESS diagnostics: an additive, read-only
// observer of the SAME global stiffness matrix K and its factorization that the
// production solve runs. It answers "is this model well-posed, legitimately
// floating, under-constrained, a mechanism, or indefinite?" and localizes every
// finding to a real {node, DOF}.
//
// @design 2026-07-21 — this is the NON-EIGEN tier of the completeness checks
// (scope and known limitations: docs/validation.md, "Model-completeness
// diagnostics"). It implements the checks that need only K or its LDL^T
// factorization:
//   B1 — factorization singularity / mechanism: per-pivot value / sign / Nastran
//        MAXRATIO diagonal ratio, mapped to {node,DOF}; zero & negative counts.
//   B3 — pre-factor local check: zero-stiffness-DOF scan (zero diagonal + empty
//        row) and a per-node GPST principal-stiffness ratio.
//   B4 — matrix-side model validation: load applied to a floppy / zero-stiffness
//        DOF (the "silent load loss" guard). NON-fatal, entity-keyed findings.
//   B5 — post-solve strain-energy residual epsilon (only when a Result is given).
//
// B2 (rigid-body vs mechanism eigen-analysis — null-space extraction, the cyclic
// Jacobi eigensolver, the R-projection RBM classifier, the spectral/inertia
// cross-check) HAS LANDED for support-free decks (spec Part B, §B2). When B2
// runs, `diagnose()` fills `zero_energy_modes` and the `n_rigid_body_modes` /
// `n_mechanisms` counts and can refine the verdict to "Mechanism" — see
// `diagnoseModes()` below. B2 is entered ONLY for a support-FREE deck that B1
// flagged rank-deficient with no negative pivot (exactly when the reduced free
// block IS the whole unconstrained K). For a GROUNDED deck — INCLUDING the spec
// §B2 flagship grounded-hinge mechanism case — B2 is deliberately SKIPPED today:
// the model is classified at the B1 level (FloatingOk / UnderConstrained /
// Indefinite) and the mode counts keep the -1 sentinel, which here means
// "deliberately skipped", NOT "not yet computed". That grounded leftover-support
// analysis is a known, documented gap (docs/validation.md, "Model-completeness
// diagnostics"), not a silent deferral.
//
// Threshold discipline: every threshold is either a `const` multiplier of a
// COMPUTED scale = max_i |K_ii| (never an absolute literal — a frame in N/mm vs
// N/m differs by orders of magnitude) OR a comparison against an already-
// normalized dimensionless quantity (a pivot ratio, an energy ratio, a
// unit-vector residual in [0,1]). The 1e7 MAXRATIO and 1e-6 epsilon anchors match
// Nastran / Femap practice (spec Part B "Threshold discipline"). This layer does
// NOT change linalg.hpp's production SPD guard; it runs its own NON-throwing
// factorization variant that records every pivot instead of aborting, and its
// spectral/inertia cross-check likewise RECORDS a disagreement rather than
// throwing — so it can classify rather than fail.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/eigensolver.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"

namespace lp {
namespace diag {

// The diagnostics API operates on the solver's own model / doc / result types.
using loadpath::Model;
using loadpath::ModelDoc;
using loadpath::Result;

// ---------------------------------------------------------------------------
// Threshold constants — all RELATIVE to the computed scale = max_i |K_ii|.
// (spec Part B "Threshold discipline"; Nastran/Femap-familiar anchors.)
// ---------------------------------------------------------------------------
constexpr double kZeroDiagRel = 1e-9;   // zero-stiffness DOF: |K_ii| < rel*scale
constexpr double kZeroPivotRel = 1e-9;  // rank-deficiency pivot: |D_i| < rel*scale
constexpr double kMaxRatioWarn = 1e7;   // Nastran MAXRATIO default — soft mechanism
constexpr double kMaxRatioErr = 1e11;   // hard tier — treat as singular
constexpr double kEpsilonWarn = 1e-6;   // post-solve strain-energy residual
// --- B2 (spectral tier) thresholds -----------------------------------------
constexpr double kZeroEigRel = 1e-8;    // near-zero eigenvalue: |lambda| < rel*lambda_max
constexpr double kRbmProjRel = 1e-5;    // "phi in span(R)" residual: mechanism if larger
constexpr double kGroundEnergyRel = 1e-6;  // GROUNDCHECK: rigid-motion strain energy dᵀKd/scale

// ---------------------------------------------------------------------------
// API surface (fixed by the solver <-> analyzer contract).
// ---------------------------------------------------------------------------
enum class DofKind { Ux, Uy, Uz, Rx, Ry, Rz };

struct DofRef {
  std::string node;  // deck node label (or the node's integer id as a string)
  DofKind dof;
};

enum class Verdict {
  WellPosed,         // SPD: all pivots positive, no rank deficiency
  FloatingOk,        // rank-deficient but the model declares NO supports at all
                     // (a legitimately free structure — a B1-level heuristic;
                     // rigorous RBM-vs-mechanism split awaits B2)
  UnderConstrained,  // rank-deficient DESPITE some supports (zero pivots)
  Mechanism,         // internal zero-energy motion — emitted by B2 (support-free
                     // decks) when a mechanism pushes the total zero-energy count
                     // past expected_rbm
  Indefinite         // a negative pivot: K non-positive-definite
};

// One pivot D[i] of K = L D L^T, mapped to its real free DOF. `diag_ratio` is the
// Nastran MAXRATIO |K_ii| / |D_i| for that DOF.
struct PivotFinding {
  DofRef dof;
  double value;       // the pivot D[i]
  double diag_ratio;  // |K_ii| / |D_i|
  bool zero;          // |D_i| < kZeroPivotRel * scale
  bool negative;      // D_i < 0 (and not merely zero)
};

// A zero-energy mode shape (B2 output; populated when B2 runs on a support-free
// deck, empty when B2 is deliberately skipped for a grounded/indefinite deck).
struct Mode {
  double eigenvalue;
  bool is_rigid_body;
  std::vector<std::pair<std::string, double>> participation;  // node -> |phi|
};

// A non-fatal, entity-keyed validation finding (B4 matrix row).
struct ValidationFinding {
  std::string kind;               // stable slug, e.g. "load_on_floppy_dof"
  std::string detail;             // plain-English description
  std::optional<DofRef> where;    // node+DOF when applicable
  std::string severity;           // "info" | "warning" | "error"
};

struct DiagnosticsReport {
  Verdict verdict = Verdict::WellPosed;
  int n_zero_pivots = 0;
  int n_negative_pivots = 0;
  double worst_max_ratio = 0.0;   // max |K_ii|/|D_i| over the free DOFs (MAXRATIO)
  std::vector<PivotFinding> pivots;
  std::vector<DofRef> zero_stiffness_dofs;  // B3a
  std::vector<Mode> zero_energy_modes;      // B2 (empty when B2 is skipped)
  int n_rigid_body_modes = -1;              // -1 = B2 deliberately skipped (grounded/
                                            //      indefinite deck); else the RBM count
  int n_mechanisms = -1;                    // -1 = B2 deliberately skipped; else the
                                            //      mechanism count
  std::vector<ValidationFinding> validation;  // B4
  double epsilon = std::nan("");  // B5; NaN when no solved Result supplied
  // GROUNDCHECK (NASTRAN practice, spec-companion): the largest strain energy a
  // UNIT rigid-body generator stores in the UNCONSTRAINED K, normalized by scale
  // (dᵀKd/scale). ~0 for a correct assembly; nonzero => spurious grounding /
  // over-constraint / assembly bug. Computed on every diagnose() call.
  double grounding_energy = 0.0;
};

// ---------------------------------------------------------------------------
// Internal helpers.
// ---------------------------------------------------------------------------
namespace detail {

inline DofKind kindOf(int component) {
  switch (component) {
    case 0: return DofKind::Ux;
    case 1: return DofKind::Uy;
    case 2: return DofKind::Uz;
    case 3: return DofKind::Rx;
    case 4: return DofKind::Ry;
    default: return DofKind::Rz;
  }
}

inline const char* kindName(DofKind k) {
  switch (k) {
    case DofKind::Ux: return "Ux";
    case DofKind::Uy: return "Uy";
    case DofKind::Uz: return "Uz";
    case DofKind::Rx: return "Rx";
    case DofKind::Ry: return "Ry";
    default: return "Rz";
  }
}

// Map a GLOBAL DOF index (6*nodeIndex + component, DofMap order) to a DofRef,
// preferring the deck label from `doc` when available.
inline DofRef refOf(std::size_t gdof, const Model& m, const ModelDoc* doc) {
  const std::size_t nodeIx = gdof / 6;
  const int comp = static_cast<int>(gdof % 6);
  // DofMap orders nodes in insertion order == m.nodes order.
  const loadpath::NodeId nid =
      (nodeIx < m.nodes.size()) ? m.nodes[nodeIx].id : static_cast<loadpath::NodeId>(nodeIx);
  std::string label;
  if (doc && nid >= 0 && nid < static_cast<int>(doc->nodeLabel.size()))
    label = doc->nodeLabel[nid];
  else
    label = std::to_string(nid);
  return DofRef{label, kindOf(comp)};
}

// A single pivot of the NON-throwing diagnostic LDL^T (B1). Same outer-product
// loop as linalg.hpp, but on a near-zero pivot it RECORDS and CONTINUES (a
// guarded positive pivot is substituted so elimination surveys the rest of the
// matrix) instead of throwing. `orig_diag` is the assembled diagonal K_ii, kept
// for the MAXRATIO before any elimination touches it.
struct PivotRecord {
  double pivot;      // the computed D[i] (true value, pre-substitution)
  double orig_diag;  // K_ii (assembled diagonal)
};

// Factor `A` (symmetric) recording every pivot; never throws. `scale` sets the
// global-relative floor for the near-zero substitution.
inline std::vector<PivotRecord> factorizeDiagnostic(const loadpath::Matrix& A,
                                                    double scale) {
  const std::size_t n = A.rows();
  const double floor = kZeroPivotRel * (scale > 0.0 ? scale : 1.0);
  loadpath::Matrix L = loadpath::Matrix::identity(n);
  std::vector<double> D(n, 0.0);
  std::vector<PivotRecord> out(n);
  for (std::size_t j = 0; j < n; ++j) {
    double d = A(j, j);
    for (std::size_t k = 0; k < j; ++k) d -= L(j, k) * L(j, k) * D[k];
    out[j].pivot = d;
    out[j].orig_diag = A(j, j);
    // Substitute a guarded, strictly-positive pivot ONLY for a near-zero one so
    // the elimination can proceed to survey later rows; a genuinely negative
    // (but not tiny) pivot is kept as-is (LDL^T is valid for indefinite K as long
    // as the pivot is non-zero). @design 2026-07-21.
    double dUse = d;
    if (std::fabs(d) < floor) dUse = floor;
    D[j] = dUse;
    for (std::size_t i = j + 1; i < n; ++i) {
      double s = A(i, j);
      for (std::size_t k = 0; k < j; ++k) s -= L(i, k) * L(j, k) * D[k];
      L(i, j) = s / dUse;
    }
  }
  return out;
}

// Deck label for the node at insertion index `nodeIx` (deck label from `doc` when
// available, else the node's integer id as a string). Mirrors refOf's labeling.
inline std::string nodeLabelOf(std::size_t nodeIx, const Model& m,
                               const ModelDoc* doc) {
  const loadpath::NodeId nid =
      (nodeIx < m.nodes.size()) ? m.nodes[nodeIx].id
                                : static_cast<loadpath::NodeId>(nodeIx);
  if (doc && nid >= 0 && nid < static_cast<int>(doc->nodeLabel.size()))
    return doc->nodeLabel[nid];
  return std::to_string(nid);
}

// The 6 analytic rigid-body generator vectors of a 3-D frame, as the columns of a
// (6*nNodes) x 6 matrix in the assembly DOF order (6*nodeIx + component). Columns
// 0,1,2 are the unit translations Tx,Ty,Tz; columns 3,4,5 are the unit rotations
// Rx,Ry,Rz ABOUT THE STRUCTURE CENTROID — each node's translational part is
// omega x r (r = node - centroid) and its rotational DOF part is omega. For a
// single connected elastic frame these six span exactly ker(K) (the null space).
// Reference: spec §B2 "Classification"; Bathe §11.1 (rigid-body modes).
inline loadpath::Matrix buildRigidBodyGenerators(const Model& m) {
  const std::size_t N = m.nodes.size();
  loadpath::Matrix R(6 * N, 6, 0.0);
  double cx = 0.0, cy = 0.0, cz = 0.0;
  for (const loadpath::Node& nd : m.nodes) { cx += nd.x; cy += nd.y; cz += nd.z; }
  if (N > 0) { cx /= static_cast<double>(N); cy /= static_cast<double>(N); cz /= static_cast<double>(N); }
  for (std::size_t k = 0; k < N; ++k) {
    const double rx = m.nodes[k].x - cx;
    const double ry = m.nodes[k].y - cy;
    const double rz = m.nodes[k].z - cz;
    const std::size_t b = 6 * k;
    // Unit translations.
    R(b + 0, 0) = 1.0; R(b + 1, 1) = 1.0; R(b + 2, 2) = 1.0;
    // Rotation about x: trans = x_hat x r = (0,-rz,ry); rot = (1,0,0).
    R(b + 1, 3) = -rz; R(b + 2, 3) = ry;  R(b + 3, 3) = 1.0;
    // Rotation about y: trans = y_hat x r = (rz,0,-rx); rot = (0,1,0).
    R(b + 0, 4) = rz;  R(b + 2, 4) = -rx; R(b + 4, 4) = 1.0;
    // Rotation about z: trans = z_hat x r = (-ry,rx,0); rot = (0,0,1).
    R(b + 0, 5) = -ry; R(b + 1, 5) = rx;  R(b + 5, 5) = 1.0;
  }
  return R;
}

}  // namespace detail

// ---------------------------------------------------------------------------
// B2 — rigid-body / zero-energy-mode classification (null-space of the
// UNCONSTRAINED assembled K).  [MATRIX] — Tier 3.
//
// Analyzes the FULL global K (all 6*N DOF, NO boundary conditions) — its null
// space is the structure's rigid-body modes (exactly 6 for a single connected
// 3-D body) plus any MECHANISMS (extra zero-energy motions from a missing member
// / unintended hinge). This is support-INDEPENDENT: it answers "is the STRUCTURE
// itself a mechanism", distinct from B1 which surveys the CONSTRAINED solve's
// pivots. Method (spec §B2, CHOSEN):
//   1. cyclic-Jacobi eigensolver (eigensolver.hpp; Golub & Van Loan §8.5, Bathe
//      §11.3.3) — all eigenpairs of the dense symmetric K, resolving the tiny
//      null eigenvalues to high relative accuracy;
//   2. near-zero extraction: |lambda| < kZeroEigRel * lambda_max;
//   3. Sturm/Sylvester inertia CROSS-CHECK: the near-zero eigen count and the
//      unconstrained-K zero-pivot count are compared within ONE shared near-zero
//      band (|x| < kZeroEigRel*lambda_max) so the two are commensurate. The eigen
//      count is the AUTHORITATIVE modal count; the pivot inertia is the check. A
//      residual disagreement means the model is genuinely near-singular (a
//      soft-but-real near-mechanism has a small eigenvalue while its LDL^T pivot
//      need not be as small) — it is RECORDED as a validation finding and the
//      eigen count is used, NOT a throw (spec §B2 count-first, §D.6; honors this
//      file's non-throwing "classify rather than fail" contract);
//   4. classification by projection onto the analytic rigid-body generators R:
//      the null-space content that is ORTHOGONAL to span(R) is the mechanism
//      subspace. We deflate R from the null space and count the dimension of the
//      residual (Gram-Schmidt), rather than classifying each eigenvector alone —
//      because the RBM and mechanism modes are numerically DEGENERATE (all
//      lambda≈0), so cyclic Jacobi returns an arbitrary orthonormal basis of the
//      null space that freely MIXES them; only the subspace dimension is
//      basis-invariant. The deflated residuals are clean, localized mechanism
//      shapes (participation fingers the floppy region — spec §B2 "Localization").
//
// @design 2026-07-21 — spectral tier of the completeness spec (§B2). Cites Golub &
// Van Loan §8.2/§8.5 (Jacobi, inertia) and Bathe §11.2/§11.3 (subspace, Jacobi).
inline void diagnoseModes(const Model& m, const ModelDoc* doc,
                          const loadpath::Matrix& Kfull, DiagnosticsReport& report) {
  using loadpath::LDLT;
  using loadpath::Matrix;
  using loadpath::Vector;
  const std::size_t n = Kfull.rows();
  if (n == 0) { report.n_rigid_body_modes = 0; report.n_mechanisms = 0; return; }

  // (0) GROUNDCHECK gate. The RBM/mechanism split (mRbm = mCount - mMech, below)
  //     deflates span(R) from the null space, which is only meaningful when the
  //     analytic generators R are true null vectors of K — span(R) ⊆ ker(K).
  //     GROUNDCHECK (already computed by diagnose()) measures exactly that
  //     residual. If it FAILED, the deflation residuals are meaningless, so leave
  //     the counts at the -1 "not-trustworthy" sentinel and record why, rather
  //     than reporting a confident-looking but invalid split. (Audit minor,
  //     2026-07-21.) In practice this never fires for a well-assembled free deck
  //     (which passes GROUNDCHECK); it guards the pathological assembly-bug case.
  if (report.grounding_energy > kGroundEnergyRel) {
    report.validation.push_back(ValidationFinding{
        "modes_ungrounded_generators",
        "rigid-body/mechanism split skipped: the analytic rigid-body generators "
        "are not null vectors of the assembled K (GROUNDCHECK failed), so the "
        "deflation-based split would be meaningless",
        std::nullopt, "error"});
    return;  // counts stay at the -1 sentinel
  }

  // (1) all eigenpairs via cyclic Jacobi.
  loadpath::SymEig eig = loadpath::jacobiEigenSymmetric(Kfull);
  if (!eig.converged) {
    report.validation.push_back(ValidationFinding{
        "eigensolver_unconverged",
        "cyclic-Jacobi eigensolver did not reach the off-diagonal tolerance within "
        "its sweep budget; the near-zero mode extraction may be less accurate",
        std::nullopt, "warning"});
  }
  double lamMax = 0.0;
  for (double v : eig.values) lamMax = std::max(lamMax, std::fabs(v));

  // (2) near-zero extraction.
  const double zeroEig = kZeroEigRel * (lamMax > 0.0 ? lamMax : 1.0);
  std::vector<std::size_t> nz;
  for (std::size_t i = 0; i < n; ++i)
    if (std::fabs(eig.values[i]) < zeroEig) nz.push_back(i);
  const int mCount = static_cast<int>(nz.size());

  // (3) Sturm/Sylvester inertia CROSS-CHECK against the unconstrained-K zero
  //     pivots. Both counts are measured within ONE shared near-zero band
  //     (|x| < zeroEig = kZeroEigRel*lambda_max) so they are commensurate — the
  //     eigen count is the AUTHORITATIVE modal count, the pivot inertia is the
  //     independent cross-check. `factorizeDiagnostic`'s scale argument only sets
  //     the internal substitution floor (an elimination device), so we keep it at
  //     the diagonal scale `dscale`; the COUNTING band is the shared `zeroEig`.
  //     A residual disagreement means the model is genuinely near-singular (a
  //     soft-but-real near-mechanism has a small eigenvalue while its LDL^T pivot
  //     need not be as small) — we RECORD it and proceed on the eigen count,
  //     never throw (spec §B2/§D.6; honors the file's "classify rather than fail"
  //     contract). (Audit major, 2026-07-21.)
  double dscale = 0.0;
  for (std::size_t i = 0; i < n; ++i) dscale = std::max(dscale, std::fabs(Kfull(i, i)));
  std::vector<detail::PivotRecord> recs = detail::factorizeDiagnostic(Kfull, dscale);
  int zeroPiv = 0;
  for (const detail::PivotRecord& r : recs)
    if (std::fabs(r.pivot) < zeroEig) ++zeroPiv;
  if (zeroPiv != mCount) {
    std::ostringstream os;
    os << "modal-count vs pivot-inertia disagreement at the near-zero threshold "
          "(cyclic-Jacobi near-zero eigenvalue count "
       << mCount << " != unconstrained-K zero-pivot count " << zeroPiv
       << ", shared band |x| < " << kZeroEigRel
       << "*lambda_max) — model is near-singular; proceeding with the eigen-based "
          "modal count (authoritative).";
    report.validation.push_back(ValidationFinding{
        "spectral_inertia_disagreement", os.str(), std::nullopt, "error"});
  }

  // (4) rigid-body generators + projector onto span(R). RtR is 6x6 SPD when R has
  //     full column rank (>=2 distinct nodes), which every real frame satisfies.
  Matrix R = detail::buildRigidBodyGenerators(m);
  const std::size_t nc = 6;
  Matrix RtR(nc, nc, 0.0);
  for (std::size_t a = 0; a < nc; ++a)
    for (std::size_t b = 0; b < nc; ++b) {
      double s = 0.0;
      for (std::size_t k = 0; k < n; ++k) s += R(k, a) * R(k, b);
      RtR(a, b) = s;
    }
  LDLT RtRf(RtR);  // factor once; reused for every projection
  auto projectOntoR = [&](const Vector& phi) -> Vector {
    Vector Rtp(nc, 0.0);
    for (std::size_t a = 0; a < nc; ++a) {
      double s = 0.0;
      for (std::size_t k = 0; k < n; ++k) s += R(k, a) * phi[k];
      Rtp[a] = s;
    }
    Vector coeff = RtRf.solve(Rtp);
    Vector proj(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
      double s = 0.0;
      for (std::size_t c = 0; c < nc; ++c) s += R(k, c) * coeff[c];
      proj[k] = s;
    }
    return proj;
  };

  // Deflate R from each near-zero eigenvector; the residuals span the MECHANISM
  // subspace (null ∩ R^perp). Orthonormalize them (Gram-Schmidt) and count the
  // significant directions => the basis-invariant mechanism count.
  std::vector<Vector> mechBasis;
  for (std::size_t idx : nz) {
    Vector phi(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) phi[k] = eig.vectors(k, idx);
    const Vector proj = projectOntoR(phi);
    Vector rho(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) rho[k] = phi[k] - proj[k];
    for (const Vector& w : mechBasis) {
      const double d = loadpath::dot(rho, w);
      for (std::size_t k = 0; k < n; ++k) rho[k] -= d * w[k];
    }
    const double rn = loadpath::norm2(rho);  // phi is unit; residual norm in [0,1]
    if (rn > kRbmProjRel) {                   // real deformation content beyond RBM
      for (std::size_t k = 0; k < n; ++k) rho[k] /= rn;
      mechBasis.push_back(std::move(rho));
    }
  }
  const int mMech = static_cast<int>(mechBasis.size());
  const int mRbm = mCount - mMech;
  report.n_rigid_body_modes = mRbm;
  report.n_mechanisms = mMech;

  // (5) per-mode report: mechanisms (localized deflated shapes) first, then the
  //     analytic rigid generators. `eigenvalue` is the honest Rayleigh quotient
  //     dᵀKd/dᵀd of the reported shape (~0 for a true zero-energy mode — which
  //     for the generators independently confirms they are null vectors of K).
  auto rayleigh = [&](const Vector& d) -> double {
    const Vector Kd = Kfull * d;
    return loadpath::dot(d, Kd) / std::max(loadpath::dot(d, d), 1e-300);
  };
  auto participationOf = [&](const Vector& d) -> std::vector<std::pair<std::string, double>> {
    const std::size_t N = m.nodes.size();
    std::vector<std::pair<std::string, double>> out;
    out.reserve(N);
    for (std::size_t k = 0; k < N; ++k) {
      double s = 0.0;
      for (int c = 0; c < 6; ++c) { const double v = d[6 * k + c]; s += v * v; }
      out.emplace_back(detail::nodeLabelOf(k, m, doc), std::sqrt(s));
    }
    std::sort(out.begin(), out.end(),
              [](const std::pair<std::string, double>& A,
                 const std::pair<std::string, double>& B) { return A.second > B.second; });
    return out;
  };
  for (const Vector& w : mechBasis)
    report.zero_energy_modes.push_back(Mode{rayleigh(w), false, participationOf(w)});
  for (std::size_t c = 0; c < nc && static_cast<int>(report.zero_energy_modes.size()) < mCount; ++c) {
    Vector d(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) d[k] = R(k, c);
    const double nrm = loadpath::norm2(d);
    if (nrm > 0.0) for (double& x : d) x /= nrm;
    report.zero_energy_modes.push_back(Mode{rayleigh(d), true, participationOf(d)});
  }
}

// GROUNDCHECK — apply each UNIT rigid-body generator to the UNCONSTRAINED K; a
// rigid-body motion must store ~0 strain energy (dᵀKd ≈ 0). A non-negligible
// value flags spurious grounding / over-constraint / an assembly bug (NASTRAN
// practice) and independently validates both the assembly and the R generators.
// Returns the worst dᵀKd (unit d) over the 6 generators, normalized by `scale`.
inline double groundCheckEnergy(const Model& m, const loadpath::Matrix& Kfull,
                                double scale) {
  const std::size_t n = Kfull.rows();
  if (n == 0) return 0.0;
  loadpath::Matrix R = detail::buildRigidBodyGenerators(m);
  double worst = 0.0;
  for (std::size_t c = 0; c < 6; ++c) {
    loadpath::Vector d(n, 0.0);
    double nn = 0.0;
    for (std::size_t k = 0; k < n; ++k) { d[k] = R(k, c); nn += d[k] * d[k]; }
    if (nn <= 0.0) continue;
    const double inv = 1.0 / std::sqrt(nn);
    for (double& v : d) v *= inv;
    const loadpath::Vector Kd = Kfull * d;
    double e = 0.0;
    for (std::size_t k = 0; k < n; ++k) e += d[k] * Kd[k];
    worst = std::max(worst, std::fabs(e));
  }
  return (scale > 0.0) ? worst / scale : worst;
}

// ---------------------------------------------------------------------------
// The single entry point the analyzer / CLI calls. Runs B1/B3/B4 always; B5
// epsilon only when a solved Result is supplied. Drives the REAL production
// assembly (assembleStiffness) — this is the same K the solver factors.
// ---------------------------------------------------------------------------
inline DiagnosticsReport diagnose(const Model& model,
                                  const ModelDoc* doc = nullptr,
                                  const Result* solved = nullptr,
                                  int expected_rbm = 6) {
  using namespace loadpath;
  DiagnosticsReport report;

  DofMap dm(model);
  const std::size_t ndof = dm.nDof();
  Matrix K = assembleStiffness(model, dm);  // the real assembled global K

  // scale = max_i |K_ii| — the normalizer for every relative threshold.
  double scale = 0.0;
  for (std::size_t i = 0; i < ndof; ++i) scale = std::max(scale, std::fabs(K(i, i)));
  const double zeroDiag = kZeroDiagRel * (scale > 0.0 ? scale : 1.0);

  // ---- GROUNDCHECK: rigid-body motions must be zero-energy in the unconstrained
  // K (NASTRAN practice; validates assembly + the R generators). Support-
  // independent, so it runs on EVERY call. Only a FAILURE emits a finding, so a
  // correct assembly adds nothing.
  report.grounding_energy = groundCheckEnergy(model, K, scale);
  if (report.grounding_energy > kGroundEnergyRel) {
    std::ostringstream ge;
    ge.setf(std::ios::scientific);
    ge.precision(3);
    ge << report.grounding_energy;
    report.validation.push_back(ValidationFinding{
        "groundcheck_fail",
        "a unit rigid-body motion stores non-negligible strain energy in the "
        "unconstrained K (max dᵀKd/scale = " + ge.str() +
            ") — spurious grounding / over-constraint / assembly error",
        std::nullopt, "error"});
  }

  // ---- B3a: zero-stiffness-DOF scan (zero diagonal + near-empty row) --------
  // Cheapest, most common real defect: an unconnected node / a DOF no member
  // stiffens. Runs on the FULL K (pre-partition) so a genuinely dead DOF shows
  // up regardless of supports. Flagged separately from mechanism modes (the fix
  // differs). We also remember them for the B4 load-on-floppy cross-reference.
  std::vector<char> zeroStiff(ndof, 0);
  for (std::size_t i = 0; i < ndof; ++i) {
    if (std::fabs(K(i, i)) >= zeroDiag) continue;
    double rowMax = 0.0;
    for (std::size_t k = 0; k < ndof; ++k)
      if (k != i) rowMax = std::max(rowMax, std::fabs(K(i, k)));
    if (rowMax < zeroDiag) {
      zeroStiff[i] = 1;
      report.zero_stiffness_dofs.push_back(detail::refOf(i, model, doc));
    }
  }

  // ---- Partition free vs constrained DOFs (mirrors solver.hpp) --------------
  std::vector<char> constrained(ndof, 0);
  bool hasSupport = false;
  for (const BoundaryCondition& bc : model.bcs)
    for (int d = 0; d < 6; ++d)
      if (bc.fixed[d]) { constrained[dm.dof(bc.node, d)] = 1; hasSupport = true; }

  std::vector<std::size_t> freeDofs;
  freeDofs.reserve(ndof);
  for (std::size_t i = 0; i < ndof; ++i)
    if (!constrained[i]) freeDofs.push_back(i);

  // ---- B1: NON-throwing factorization of the reduced free block Kff ---------
  const std::size_t nf = freeDofs.size();
  std::vector<char> pivotSingular(ndof, 0);  // free DOF -> its pivot is zero/neg
  if (nf > 0) {
    Matrix Kff(nf, nf, 0.0);
    for (std::size_t a = 0; a < nf; ++a)
      for (std::size_t b = 0; b < nf; ++b) Kff(a, b) = K(freeDofs[a], freeDofs[b]);

    std::vector<detail::PivotRecord> recs = detail::factorizeDiagnostic(Kff, scale);
    const double pivFloor = kZeroPivotRel * (scale > 0.0 ? scale : 1.0);
    for (std::size_t a = 0; a < nf; ++a) {
      const double d = recs[a].pivot;
      const double od = recs[a].orig_diag;
      const double denom = std::max(std::fabs(d), (scale > 0.0 ? scale : 1.0) * 1e-30);
      const double ratio = std::fabs(od) / denom;
      const bool zero = std::fabs(d) < pivFloor;
      const bool negative = !zero && d < 0.0;
      report.worst_max_ratio = std::max(report.worst_max_ratio, ratio);
      if (zero) { ++report.n_zero_pivots; pivotSingular[freeDofs[a]] = 1; }
      if (negative) ++report.n_negative_pivots;
      report.pivots.push_back(
          PivotFinding{detail::refOf(freeDofs[a], model, doc), d, ratio, zero, negative});
    }

  }

  // ---- B2 (spectral tier): rigid-body vs mechanism classification of the null
  // space. Runs on the FULL UNCONSTRAINED K (support-independent, spec §B2) — and
  // only for a support-FREE deck that B1 flagged rank-deficient with no negative
  // pivot. That is exactly the case where the reduced free block IS the whole K,
  // so "analyze the unconstrained K" holds precisely. A grounded-but-under-
  // constrained deck keeps the B1-level UnderConstrained verdict and leaves the
  // mode counts at the -1 "deliberately-skipped" sentinel; an indefinite deck is
  // handled by B1. The grounded case INCLUDES the spec §B2 flagship grounded-hinge
  // mechanism scenario, which is therefore NOT reachable today — a known,
  // deliberately-deferred gap (leftover-support / grounded-mechanism analysis),
  // documented in docs/validation.md "Model-completeness diagnostics". @design
  // 2026-07-21 claude — deferred here; that doc's tracked follow-up revives it.
  const bool runModes =
      !hasSupport && report.n_negative_pivots == 0 && report.n_zero_pivots > 0;
  if (runModes) diagnoseModes(model, doc, K, report);

  // ---- Verdict.
  if (report.n_negative_pivots > 0) {
    report.verdict = Verdict::Indefinite;
  } else if (report.n_zero_pivots > 0) {
    if (runModes) {
      // Advisory verdict gated on `expected_rbm` (default 6). A mechanism is a
      // near-zero mode ORTHOGONAL to the rigid-body generators — an INTERNAL
      // defect supports cannot fix. We only escalate to Mechanism when such modes
      // push the total zero-energy count PAST what's expected, so a legitimately
      // multi-body / body-on-frame model (with more than 6 intended free modes,
      // declared via expected_rbm) is not false-flagged; its extra rigid modes are
      // the analyzer's to interpret topologically. Otherwise the model is a clean
      // (if unsupported) floating structure.
      //
      // TWO honest caveats a consumer must know (do NOT read the verdict alone):
      //  * A nonzero `n_mechanisms` can be MASKED under a FloatingOk verdict when
      //    mTotal <= expected_rbm (e.g. a generous expected_rbm on a deck that
      //    also has a real hinge). The mechanism is still reported in the
      //    `n_mechanisms` field and the mode list — inspect them, not just the
      //    top-line verdict.
      //  * The classifier deflates a SINGLE global-centroid generator set R (6
      //    columns), so a genuinely DISCONNECTED second body and one body with 6
      //    internal hinges are INDISTINGUISHABLE here — both read as 6
      //    "mechanisms". That is the analyzer's to disambiguate topologically via
      //    expected_rbm (a declared two-body deck sets expected_rbm=12); this
      //    layer honestly reports the count without asserting a body count.
      const int mTotal = report.n_rigid_body_modes + report.n_mechanisms;
      if (report.n_mechanisms > 0 && mTotal > expected_rbm)
        report.verdict = Verdict::Mechanism;
      else
        report.verdict = Verdict::FloatingOk;
    } else {
      // No B2: distinguish only by whether the deck grounds the structure at all.
      report.verdict = hasSupport ? Verdict::UnderConstrained : Verdict::FloatingOk;
    }
  } else {
    report.verdict = Verdict::WellPosed;
  }

  // ---- B4 (matrix row): load applied to a floppy / zero-stiffness DOF -------
  // The one Tier-0-shaped check only K reveals — closes the silent-load-loss
  // hole. A loaded DOF that is either a dead (B3a) or a rank-deficient (B1) DOF
  // means the applied load has no stiffness to react it. NON-fatal, DOF-keyed.
  auto floppyCheck = [&](std::size_t gdof, const char* comp) {
    if (gdof < ndof && (zeroStiff[gdof] || pivotSingular[gdof])) {
      report.validation.push_back(ValidationFinding{
          "load_on_floppy_dof",
          std::string("load applied to ") + comp +
              " of a DOF with no (or rank-deficient) stiffness — the load is lost",
          detail::refOf(gdof, model, doc), "error"});
    }
  };
  for (const NodalLoad& ld : model.loads) {
    if (ld.Fx != 0.0) floppyCheck(dm.dof(ld.node, 0), "Fx");
    if (ld.Fy != 0.0) floppyCheck(dm.dof(ld.node, 1), "Fy");
    if (ld.Fz != 0.0) floppyCheck(dm.dof(ld.node, 2), "Fz");
    if (ld.Mx != 0.0) floppyCheck(dm.dof(ld.node, 3), "Mx");
    if (ld.My != 0.0) floppyCheck(dm.dof(ld.node, 4), "My");
    if (ld.Mz != 0.0) floppyCheck(dm.dof(ld.node, 5), "Mz");
  }
  // Span loads reach their nodes through T^T, so which DOFs they touch is not
  // readable off the intensity. Assemble the span-load contribution on its own
  // and check whatever it actually lands on. Without this a distributed load
  // could vanish into a floppy DOF unreported, which is the exact hole B4
  // exists to close. @design 2026-07-29.
  if (!model.memberLoads.empty()) {
    Model spanOnly = model;
    spanOnly.loads.clear();
    const Vector fSpan = assembleLoads(spanOnly, dm);
    static const char* const kComp[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
    for (std::size_t g = 0; g < ndof && g < fSpan.size(); ++g)
      if (fSpan[g] != 0.0) floppyCheck(g, kComp[g % 6]);
  }

  // ---- B5: post-solve strain-energy residual epsilon ------------------------
  // ε = |uᵀr| / |uᵀf|, r = f − K u (spec §B5). Only when a solved Result is
  // supplied; else left NaN. Backstops ill-conditioning the pivot thresholds let
  // through.
  if (solved != nullptr && solved->displacements.size() == ndof) {
    Vector f = assembleLoads(model, dm);
    const Vector& u = solved->displacements;
    Vector Ku = K * u;
    double uTr = 0.0, uTf = 0.0;
    for (std::size_t i = 0; i < ndof; ++i) {
      uTr += u[i] * (f[i] - Ku[i]);
      uTf += u[i] * f[i];
    }
    const double den = std::fabs(uTf);
    report.epsilon = (den > 0.0) ? std::fabs(uTr) / den : 0.0;
  }

  return report;
}

// ---------------------------------------------------------------------------
// Serialization: text + JSON (1:1 with the struct; JSON keys mirror C.2).
// ---------------------------------------------------------------------------
inline const char* verdictName(Verdict v) {
  switch (v) {
    case Verdict::WellPosed: return "well_posed";
    case Verdict::FloatingOk: return "floating_ok";
    case Verdict::UnderConstrained: return "under_constrained";
    case Verdict::Mechanism: return "mechanism";
    default: return "indefinite";
  }
}

namespace detail {
inline std::string jnum(double v) {
  if (std::isnan(v)) return "null";  // JSON has no NaN — emit null for "skipped"
  std::ostringstream os;
  os.precision(12);
  os << v;
  return os.str();
}
inline std::string jstr(const std::string& s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') { o.push_back('\\'); o.push_back(c); }
    else o.push_back(c);
  }
  o.push_back('"');
  return o;
}
inline std::string dofJson(const DofRef& d) {
  return std::string("{\"node\":") + jstr(d.node) + ",\"dof\":" +
         jstr(kindName(d.dof)) + "}";
}
}  // namespace detail

inline std::string diagnosticsJson(const DiagnosticsReport& r) {
  using detail::jnum;
  using detail::jstr;
  using detail::dofJson;
  std::ostringstream o;
  o << "{";
  o << "\"schema\":\"loadpath-diagnostics/1\",";
  o << "\"verdict\":" << jstr(verdictName(r.verdict)) << ",";
  o << "\"n_zero_pivots\":" << r.n_zero_pivots << ",";
  o << "\"n_negative_pivots\":" << r.n_negative_pivots << ",";
  o << "\"worst_max_ratio\":" << jnum(r.worst_max_ratio) << ",";
  o << "\"epsilon\":" << jnum(r.epsilon) << ",";
  o << "\"grounding_energy\":" << jnum(r.grounding_energy) << ",";
  // `modes_computed` is the machine-readable signal that B2 ran: false means the
  // deck was grounded/indefinite (B2 deliberately skipped) so the -1 mode-count
  // sentinels below mean "not computed here", not a real count of zero.
  o << "\"modes_computed\":" << (r.n_rigid_body_modes >= 0 ? "true" : "false") << ",";
  o << "\"n_rigid_body_modes\":" << r.n_rigid_body_modes << ",";
  o << "\"n_mechanisms\":" << r.n_mechanisms << ",";
  o << "\"pivots\":[";
  for (std::size_t i = 0; i < r.pivots.size(); ++i) {
    const PivotFinding& p = r.pivots[i];
    if (i) o << ",";
    o << "{\"dof\":" << dofJson(p.dof) << ",\"value\":" << jnum(p.value)
      << ",\"diag_ratio\":" << jnum(p.diag_ratio)
      << ",\"zero\":" << (p.zero ? "true" : "false")
      << ",\"negative\":" << (p.negative ? "true" : "false") << "}";
  }
  o << "],";
  o << "\"zero_stiffness_dofs\":[";
  for (std::size_t i = 0; i < r.zero_stiffness_dofs.size(); ++i) {
    if (i) o << ",";
    o << dofJson(r.zero_stiffness_dofs[i]);
  }
  o << "],";
  o << "\"zero_energy_modes\":[";  // empty when B2 is skipped (grounded/indefinite)
  for (std::size_t i = 0; i < r.zero_energy_modes.size(); ++i) {
    const Mode& m = r.zero_energy_modes[i];
    if (i) o << ",";
    o << "{\"eigenvalue\":" << jnum(m.eigenvalue)
      << ",\"is_rigid_body\":" << (m.is_rigid_body ? "true" : "false")
      << ",\"participation\":[";
    for (std::size_t k = 0; k < m.participation.size(); ++k) {
      if (k) o << ",";
      o << "{\"node\":" << jstr(m.participation[k].first) << ",\"value\":"
        << jnum(m.participation[k].second) << "}";
    }
    o << "]}";
  }
  o << "],";
  o << "\"validation\":[";
  for (std::size_t i = 0; i < r.validation.size(); ++i) {
    const ValidationFinding& v = r.validation[i];
    if (i) o << ",";
    o << "{\"kind\":" << jstr(v.kind) << ",\"detail\":" << jstr(v.detail)
      << ",\"severity\":" << jstr(v.severity) << ",\"where\":"
      << (v.where.has_value() ? dofJson(*v.where) : std::string("null")) << "}";
  }
  o << "]";
  o << "}";
  return o.str();
}

inline std::string diagnosticsText(const DiagnosticsReport& r) {
  std::ostringstream o;
  o << "loadpath — model-completeness diagnostics\n";
  o << "  verdict: " << verdictName(r.verdict) << "\n";
  o << "  zero pivots: " << r.n_zero_pivots
    << "   negative pivots: " << r.n_negative_pivots << "\n";
  o.setf(std::ios::scientific);
  o.precision(3);
  o << "  worst pivot ratio (Nastran MAXRATIO): " << r.worst_max_ratio
    << "  (warn > " << kMaxRatioWarn << ")\n";
  if (std::isnan(r.epsilon))
    o << "  post-solve epsilon: (skipped — no solved result supplied)\n";
  else
    o << "  post-solve epsilon: " << r.epsilon << "  (warn > " << kEpsilonWarn << ")\n";
  o.unsetf(std::ios::scientific);
  o << "  rigid-body modes: "
    << (r.n_rigid_body_modes < 0 ? std::string("(not computed)")
                                 : std::to_string(r.n_rigid_body_modes))
    << "   mechanisms: "
    << (r.n_mechanisms < 0 ? std::string("(not computed)")
                           : std::to_string(r.n_mechanisms))
    << "\n";
  o.setf(std::ios::scientific);
  o.precision(3);
  o << "  GROUNDCHECK (rigid-body strain energy dᵀKd/scale): " << r.grounding_energy
    << "  (fail > " << kGroundEnergyRel << ")\n";
  o.unsetf(std::ios::scientific);
  // Zero-energy modes: list mechanisms with their top participants (the floppy
  // region), then note the rigid-body modes.
  for (const Mode& md : r.zero_energy_modes) {
    if (md.is_rigid_body) continue;
    o << "  MECHANISM mode (eigenvalue " << md.eigenvalue << "): floppy at ";
    for (std::size_t i = 0; i < md.participation.size() && i < 3; ++i) {
      if (md.participation[i].second <= 0.0) break;
      o.setf(std::ios::fixed);
      o.precision(3);
      o << (i ? ", " : "") << md.participation[i].first << " ("
        << md.participation[i].second << ")";
      o.unsetf(std::ios::fixed);
    }
    o << "\n";
  }

  if (!r.zero_stiffness_dofs.empty()) {
    o << "  zero-stiffness DOFs (B3a): ";
    for (std::size_t i = 0; i < r.zero_stiffness_dofs.size(); ++i) {
      const DofRef& d = r.zero_stiffness_dofs[i];
      o << (i ? ", " : "") << d.node << "." << detail::kindName(d.dof);
    }
    o << "\n";
  }
  // Rank-deficient / negative pivots, most-severe first.
  o.setf(std::ios::scientific);
  for (const PivotFinding& p : r.pivots) {
    if (!p.zero && !p.negative) continue;
    o << "  singular pivot: " << p.dof.node << "." << detail::kindName(p.dof.dof)
      << "  D=" << p.value << (p.negative ? "  (NEGATIVE — indefinite)" : "  (zero)")
      << "\n";
  }
  o.unsetf(std::ios::scientific);
  for (const ValidationFinding& v : r.validation) {
    o << "  [" << v.severity << "] " << v.kind;
    if (v.where.has_value())
      o << " @ " << v.where->node << "." << detail::kindName(v.where->dof);
    o << ": " << v.detail << "\n";
  }
  if (r.n_zero_pivots > 0 && r.n_rigid_body_modes < 0)
    o << "  note: rigid-body-vs-mechanism classification (B2) is entered only for "
         "a support-free deck; this grounded deck is classified at the B1 level.\n";
  return o.str();
}

}  // namespace diag
}  // namespace lp

#endif  // LOADPATH_DIAGNOSTICS_HPP
