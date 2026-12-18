# Schur-complement Gauss–Seidel for CardilloCxx — agent guide

## Status (2026-12-12)

v1 is implemented (uncommitted): `misc/elimination_ordering`, `misc/ldlt_factor`, `physics/assembly/schur_assembler`,
`physics/solver/schur_gauss_seidel`, config keys `schur.*`, timers `Schur*`, docs page
`docs/chapters/solvers/schur_gauss_seidel.rst`. Tests: `test_ldlt_factor` (T1, T2), `test_schur_gauss_seidel` (T3, T4, T5,
T8, T9), `test_position_level` / `test_natural_map` (T7), `test_ffclib_export` (T6). Findings so far:

- The port is bit-identical to ffclib: same height and nnz L for both orderings, G_c difference exactly 0 (T6 on ball,
  boxes, joints and a 20-element rod).
- NaiveSchur oracle (T3): percussions and velocities agree to 2e-13 relative after 1, 5, 50 sweeps; condensed oracle
  with K = M (T4): 5e-16.
- Implementation notes: the elimination tree is computed in `analyze()` from the pattern of P K P^T (Liu's algorithm,
  checked against the tree of L); `forward()` reads the contact rows of W (CSR) directly. `solver.criterion =
  velocity_rms` throws. The confirmation sweep after a pass from a non-fresh t is the first sweep of a new
  `nesterovIterate()` call (no momentum), which is ffclib's rule.
- 2026-12-18: one step length per contact, ρ_c = 1/λ_max(G_c) (as ffclib and the final check);
  `condensed.projection_rho_strategy` no longer applies (the benchmark rows `sgs` below used the scenes' strategy).
- 2026-12-18: options as enums (`config::SchurOrdering`, `config::SchurSweepMode`), no iterative refinement of the
  final balance (`schur.refinement_steps` removed), no periodic refresh of t (`schur.refresh_interval` removed),
  `solver.type = condensed` warns that it is superseded.
- Since 2026-12-18 it is the default `solver.type` (nested dissection), and `natural_map` is the default
  `solver.criterion` of all solvers (`velocity_rms` is deprecated). The configs that relied on the PJ default and set
  `moreau.implicit_gyroscopy=true` now set it false, except euler_disk, which needs it and pins `solver.type=pj`.

### Benchmarks (2026-12-12, §11.1)

One thread, RelWithDebInfo build, `solver.criterion = solver.final_check = natural_map`, each scene's own tolerances
and local-step keys (`pj.alpha`, `pj.relaxation`, `condensed.projection_rho_strategy`), 300 s cap per run. `sgs` =
`schur_gauss_seidel` with the scene's keys, `sgsF` = the same with `pj.alpha=1`, `pj.relaxation=1`,
`condensed.projection_rho_strategy=full`, `cond` = `condensed` with `true_schur=true`. Time = solver time of the run.

| scene (steps) | sgs sweeps/step, time | sgsF | cond | pj |
|---|---|---|---|---|
| slinky `scene_condensed` (20) | 2139, 11.9 s | 1299, 6.9 s | 4430, 63.1 s | diverged ("PJ nes diverged") |
| 3DPrinter (20) | 1046, 1.31 s | 242, 0.61 s | 3347, 29.0 s | 3088, 31.8 s |
| net_wires (20) | 5.5, 9.1 s | 6.7, 9.5 s | 19.9, 33.1 s | 13.6, 28.0 s |
| cable (1000, T = 1) | 14.7, 1.75 s | 9.0, 1.71 s | 124, 16.4 s | 121, 14.8 s |
| chain (1000, T = 0.5) | 522, 20.8 s | 524, 20.6 s | 538, 68.4 s | diverged after 21 steps |
| ciliaWalker ring (20) | 18, 0.11 s | 39, 0.13 s | 109, 0.22 s | 70, 0.14 s |
| hangbridge (20) | 46, 0.08 s | 4, 0.08 s | 90.5, 0.62 s | 90, 0.12 s |
| domino `scene_condensed` (1) | 8358, 102 s | 9058, 109 s | timeout (> 7000 sweeps in 300 s) | diverged |

Structure (nested dissection): slinky n 9906, nnz L 118773, height 67, 108 Y rows per contact, max row multiplicity
~2950; 3DPrinter n 25490, nnz L 327k, height 244, 181 rows, mult 172; net_wires n 1.34M, nnz L 16.0M, height 61,
100 rows, mult 40; cable n 5784, nnz L 117k, height 97, 95 rows; ciliaWalker n 3654, height 526, 131 rows; hangbridge
n 2490, height 86, 62 rows; domino and chain have no bilateral rows (L = I, 12 rows per contact).

Final-check residuals: within each scene's tolerance for every solver that finished; bilateral residual of Schur GS
≤ 2e-12 everywhere (condensed up to 1e-10, PJ up to 6e-9).

Findings:

- Acceptance §11.2.3 holds: on slinky, cable and net_wires Schur GS needs 2–8× fewer sweeps than condensed
  `true_schur` and 3.5–9× less solver time; 3DPrinter 22× less time.
- AMD is unusable on rods: slinky AMD has height 9895 (a path through the whole rod), 6334 Y rows per contact, and
  timed out at about 18 s per step. Nested dissection is the right default.
- domino and chain (no bilateral rows): about the same sweeps as condensed (on domino the natural-map error at sweep
  7000 is identical, i.e. the same iterates); Schur GS is 3.2–3.6× cheaper per sweep.
- net_wires is dominated by the factorization: of 9.1 s, factor 6.0 s, blocks 1.2 s, finish (balance with 2
  refinement steps) 1.7 s, sweeps < 0.3 s. Parallel or supernodal factorization would be the next lever there.
- Pattern growth: K's pattern (FixedPatternMatrix) grows when entries become nonzero for the first time, and every
  growth or change of the rows without compliance repeats the analysis. 3DPrinter: 10 analyses in 20 steps;
  hangbridge: an analysis in every one of the first steps (51 in 200, nnz L 5502 → 9918, then saturating). Correct,
  but a structural pattern (all entries a constraint can ever touch) would avoid it.
- `sgsF` (α = 1, relaxation 1, full ρ) needs 1.6–4.3× fewer sweeps and 1.7–2.1× less time on slinky and 3DPrinter
  and is a wash elsewhere (slightly slower on domino and ciliaWalker; hangbridge 4 vs 46 sweeps, same time because
  the analysis dominates).
- Benchmark configs: `examples/scenes/{slinky,domino,net_wires,cable,chain}/scene_schur.config` (copies of the
  condensed configs with `solver.type = schur_gauss_seidel`, natural-map criterion and the `schur.*` keys, without the
  ffclib export block, so runs never write into `ffclib-library/`).

Audience: the coding agent working in the CardilloCxx repository. Read the whole guide before changing the solver;
§12 gives the order of work.

**Goal.** A new solver `solver.type = schur_gauss_seidel`. It eliminates all bilateral rows (springs, dampers,
perfect joints) **once per step** with Eigen's `SimplicialLDLT`. It then runs true projected Gauss–Seidel on the
contacts of the exact condensed problem: every contact visit sees the exact bilateral reaction, and there is no
linear solve per sweep. The per-contact operators come from sparse forward substitutions that follow the
**elimination tree** of L (the *reach* of the contact's columns). This solver is meant to **replace the condensed
solver** (`solver.type = condensed`, in particular `condensed.true_schur`) once it passes the acceptance criteria
in §11.

**Scope of v1:** sequential sweep only. Graph coloring is documented in §10 and prepared in the data structures,
but **not implemented** in v1.

Reference implementation: the CPU Schur Gauss–Seidel of ffclib (`FlexibleFrictionalContactLibrary/ffclib`, branch
`main`): `src/ffclib/schur.{hpp,cpp}` (`LdltFactor`, `SchurComplement`), `src/ffclib/ordering.{hpp,cpp}`,
`src/ffclib/solver/schur_gauss_seidel.{hpp,cpp}`. ffclib solves exactly the problem that CardilloCxx's ffclib export
(`src/cardillo/io/ffclib/ffclib_capture.cpp`) writes. The new solver therefore builds the same K, and its factor and
blocks can be checked against ffclib (§9, T6).

---

## Decisions (2026-12-11, change only after asking Jonas)

1. **Factorization:** Eigen `SimplicialLDLT<CscMatrix, Eigen::Lower, Eigen::NaturalOrdering<int>>` on the
   pre-permuted matrix P K Pᵀ. The permutation is computed by us (§2.2), not by Eigen. No supernodal or external
   solver in v1.
2. **Per-contact operators by reach:** Y_c = L⁻¹ P Ŵ_c is computed by path-restricted forward substitution along the
   elimination tree and stored compactly. This replaces `BlockSparseLDLT` and `exactBilateralStep()` of the condensed
   solver. The new solver uses neither.
3. **Local step = CardilloCxx conventions** (negative variant, `misc::proxCoulomb`/`misc::proxNormal`, step lengths
   from `misc::computeContactRho`, optional local AC-Newton). The local step is exactly that of `NaiveSchurSolver`.
   That makes `NaiveSchur` (dense, exact) the iterate-by-iterate oracle (§9, T3). ffclib's SOC projection with
   De Saxcé's shift is **not** part of v1 (open point 5).
4. **Port, don't depend:** `LdltFactor` and the orderings are ported into `src/cardillo/misc/`. ffclib stays an
   optional dependency (`CARDILLO_WITH_FFCLIB`) and is only used in the cross-check test.
5. **No coloring in v1**, but the sweep already iterates over an explicit contact order, and the statistics report
   the row multiplicities that bound any exact coloring (§10.2).

---

## 0. Ground rules

1. Follow `CLAUDE.md` (style, no magic numbers, `-Wall -Wextra` clean, `OMP_NUM_THREADS=1` for all runs, comments
   describe the current code, stacked PRs `pr/NN-topic`, do not commit or push unless asked).
2. **Do not change the behaviour of existing solvers.** The condensed solver, `BlockSparseLDLT` and `NaiveSchur` stay
   untouched until the replacement PR (§11.3), which needs Jonas' explicit go.
3. Shared code is reused, not copied: `DynamicsAssembler` (all rows, biases, compliance scales), `misc::proxCoulomb`,
   `misc::proxNormal`, `misc::naturalMapError2`, `misc::computeContactRho`, `solveContactBlockNewtonAC`,
   `solver::nesterovIterate`, `misc::FixedPatternMatrix`.
4. Flat layout: `.hpp` and `.cpp` side by side in their directory (as everywhere in `src/cardillo/`).
5. **When reporting changes**, list every file by path and say what changed. Do not re-deliver whole files or the tree.
6. Add config keys the CardilloCxx way: a field with a default in `config.hpp`, a parser branch in `config.cpp`, and
   a row in `docs/chapters/using_the_engine/setup.rst`. Changing `Config` means rebuilding all scene executables.

---

## 1. The one-step problem in CardilloCxx notation

Unknowns of a step: velocities u (n_V), bilateral percussions π_b = (π_g, π_γ) (n_b rows), and contact percussions
π_c (rows of `DynamicsAssembler::W()`: frictionless contacts first with one row, then (N, T1, T2) per frictional
contact).

| quantity | CardilloCxx source | size |
|---|---|---|
| M | `MDiag()` (diagonal, principal axes) | n_V |
| f̄ = M u_n + h (f_ext + f_gyr) | as `ffclib_export::balanceRhs()` / `PjAssembler::rhs()` top block | n_V |
| W (contact rows) | `W().asSparseRowMajor()` | m_c × n_V |
| w = χ + e ⊙ (W u_n + χ) | `contactVVec()`, `restitutionVec()` (as `NaiveSchur`'s `c` and the ffclib export) | m_c |
| W_b = [W_g; W_γ] | `Wg()`, `Wgamma()` | n_b × n_V |
| b = [b_g; b_γ] | `springBias(h, θ)`, `damperBias(h, θ)` | n_b |
| Ĉ = diag(c_g C, c_γ A) | `Cdiag()·springComplianceScale(h, θ)`, `Adiag()·damperComplianceScale(h, θ)` | n_b |

Equations (theory manual sign conventions: every block acts as +Wᵀπ):

```
M u = f̄ + Wᵀ π_c + W_bᵀ π_b
W_b u + b + Ĉ π_b = 0
ξ = W u + w,     contact law per contact in the negative variant (misc/contact_projection.hpp)
```

**KKT matrix.** With n = n_V + n_b,

```
K = [ M     W_bᵀ ]        K [ u ; −π_b ] = [ f̄ + Wᵀ π_c ; −b ]
    [ W_b   −Ĉ   ]
```

This is ffclib's `kktMatrix()` with H = Wᵀ, G = W_bᵀ, λ = π_b, r = π_c. PJ's saddle-point matrix S
(`PjAssembler::buildAndFactorS`) is the same matrix in the unknowns (u, π_b): S = Σ K Σ with Σ = diag(I, −I). We
factorize K, not S, so that the problem is literally the exported ffclib problem.

**Condensed contact problem.** With Ŵ = [Wᵀ; 0] (n × m_c, contact directions padded by n_b zero rows), eliminating
(u, π_b) gives

```
ξ = q + G π_c,      G = Ŵᵀ K⁻¹ Ŵ = W (K⁻¹)_uu Wᵀ,      q = W u₀ + w,      K [u₀; −π_b0] = [f̄; −b]
```

G is what `NaiveSchurSolver` forms densely (`p.G`); its diagonal block of contact c is G_c (1×1 or 3×3). G is
positive semidefinite even though K is indefinite: (K⁻¹)_uu = (M + W_bᵀ Ĉ⁻¹ W_b)⁻¹ for Ĉ ≻ 0, and the limit is a
projected M⁻¹ for rows without compliance.

**Factor form.** P K Pᵀ = L D Lᵀ (L unit lower triangular, D diagonal with 1×1 pivots, P our permutation). Then

```
Y = L⁻¹ P Ŵ           (n × m_c, sparse; Y_c its columns of contact c)
G = Yᵀ D⁻¹ Y,         G_c = Y_cᵀ D⁻¹ Y_c = Σ_j D⁻¹_jj y_cj y_cjᵀ
t = D⁻¹ Y π_c         (length n, the only global iteration state besides π_c)
ξ_c = q_c + Y_cᵀ t                    gather over the rows R_c of Y_c
t  += D⁻¹ Y_c Δπ_c                    scatter over R_c
```

A contact visit costs O(|R_c|) and no linear solve. The bilateral rows are exact for the current π_c at every
update, however stiff Ĉ is. That is the difference from `condensed.true_schur`, which solves the whole bilateral
subsystem once per sweep and then lets the contacts relax against the mass-only blocks.

---

## 2. Factorization with Eigen's SimplicialLDLT

### 2.1 Assembly of K (lower triangle, fixed pattern)

New class `physics::assembly::SchurAssembler` (`src/cardillo/physics/assembly/schur_assembler.{hpp,cpp}`). Per
`CLAUDE.md`, each solver has its own assembler. Build the **lower triangle** of K with a `misc::FixedPatternMatrix`
(same pattern rules as PJ's S):

- (i, i) ← M_ii for i < n_V;
- (n_V + k, col) ← W_b(k, col) for every entry of `Wg()`/`Wgamma()` (the row index is always > col: lower triangle);
- (n_V + k, n_V + k) ← −Ĉ_kk, added **only if Ĉ_kk ≠ 0**. Perfect constraints have no diagonal entry. The
  factorization handles that with the moved order (§2.2), exactly as in ffclib.

`finish()` returns whether the pattern changed. It changes only when bodies, constraints or used rows change, which
in practice means almost never after the first step.

**Implicit gyroscopy is not supported** (M_eff is non-symmetric, so no LDLᵀ). If `cfg.moreau_implicit_gyroscopy`,
throw `std::invalid_argument("schur_gauss_seidel: moreau.implicit_gyroscopy needs a non-symmetric factorization; use
solver.type = pj")`. The ffclib exporter rejects it for the same reason.

### 2.2 Ordering: fill, tree height, and rows without compliance

The cost of a contact is |R_c|, the length of the union of its elimination-tree paths (§3). The ordering therefore
has to keep the **tree low**, not only the fill small:

- **AMD** (Eigen's `AMDOrdering`) minimizes fill but orders a chain (a rod) almost sequentially. The tree is then a
  path through the whole rod, and |R_c| ~ n.
- **Nested dissection** puts separators last. The tree height is about the sum of the separator sizes along one
  branch (a chain: log₂ n separators). Port ffclib's `ordering.{hpp,cpp}` (recursive level-structure bisection after
  George–Liu, AMD on small leaves; ~300 lines, depends only on Eigen) to `src/cardillo/misc/elimination_ordering.{hpp,cpp}`,
  namespace `cardillo::misc`, with `enum class EliminationOrdering { AMD, NestedDissection }`. METIS stays out.

Then port ffclib's **moved order** (`movedOrder()` in `schur.cpp`). Every row with a zero diagonal (a perfect
constraint) is moved directly behind the last of its velocity neighbours in the fill-reducing order. Its pivot is then
−(sum of the updates of its velocities) < 0 instead of an exact 0. Rows behind the same velocity keep their order in
K, which keeps the rows of one joint together. With every row compliant, K is quasi-definite and every symmetric
order has an LDLᵀ with 1×1 pivots (Vanderbei 1995). With rows without compliance, the moved order guarantees it for
every nonsingular K.

### 2.3 Factor class

Port ffclib's `LdltFactor` to `src/cardillo/misc/ldlt_factor.{hpp,cpp}` (namespace `cardillo::misc`, types
`real_t`, `VectorXr`, `CscMatrix`, `CsrMatrix`). Adapt it as follows:

```cpp
class LdltFactor {
   public:
    // Symbolic part: ordering (+ moved order), permuted pattern, SimplicialLDLT::analyzePattern, elimination tree,
    // height. Call when the pattern of K or its set of zero diagonal entries changed.
    void analyze(const CscMatrix& lowerK, EliminationOrdering ordering);
    // Numeric part: permute the values, factorize, D^-1, checks (§2.4). Throws std::runtime_error on failure.
    void factorize(const CscMatrix& lowerK, int numPositivePivots /* n_V */);

    struct Columns { Eigen::VectorXi rows; Eigen::Matrix<real_t, Eigen::Dynamic, 3, Eigen::RowMajor> values; };
    // Y = L^-1 P [B^T; 0] for the k <= 3 rows first..first+k-1 of B (contact rows of W, CSR), on its nonzero rows;
    // returns Y^T D^-1 Y (k x k top left). Uses a workspace of the object: not thread safe (§3.4).
    Matrix33r forward(const CsrMatrix& B, int first, int k, Columns* Y = nullptr);

    VectorXr forwardSolve(const VectorXr& x) const;   // D^-1 L^-1 P x
    VectorXr backwardSolve(const VectorXr& t) const;  // P^T L^-T t
    VectorXr solve(const VectorXr& x) const { return backwardSolve(forwardSolve(x)); }

    const VectorXr& inverseD() const;   // rows of P K P^T
    const Eigen::VectorXi& permutation() const;  // row i of K is row permutation()[i] of P K P^T
    const Eigen::VectorXi& parent() const;       // elimination tree, -1 at a root
    int height() const;  long nonZerosL() const;
};
```

Differences from ffclib:

- ffclib's `forward()` takes CSC columns of H. Here the contact directions are **rows** of `W()` (CSR). Read the rows
  `first .. first+k−1` of the CSR matrix directly (a CSR row of W is a CSC column of H = Wᵀ). No transpose is formed.
- ffclib calls `compute()` per problem. Here `analyze()` runs only when the pattern changed (§2.5) and `factorize()`
  every step.
- ffclib permutes with `twistedBy`. In v1 that is acceptable. Later, precompute the value map K → P K Pᵀ in
  `analyze()` and write the permuted values directly (measure first).

### 2.4 Checks after factorize

- `m_ldlt.info() == Eigen::Success`, otherwise throw: "a zero pivot: K singular (linearly dependent rows without
  compliance, i.e. redundant perfect constraints)".
- **Inertia:** exactly n_V positive and n_b negative entries in `vectorD()` (Sylvester's law of inertia for
  K = [M, W_bᵀ; W_b, −Ĉ] with M ≻ 0: the Schur complement −(Ĉ + W_b M⁻¹ W_bᵀ) is negative definite iff K is
  nonsingular). This costs nothing; keep it in release builds and throw with the counts if it fails.
- `D⁻¹ = vectorD().cwiseInverse()`.

### 2.5 Caching across steps

K's pattern is fixed as long as the bilateral structure is fixed (domino: K = M; rods: the patterns of M, W_b, Ĉ do
not change, only their values). `SchurAssembler` keeps the `LdltFactor` between steps. It calls `analyze()` only if
`FixedPatternMatrix::finish()` reported a changed pattern **or** the set of rows with Ĉ_kk = 0 changed (the moved
order depends on it), and `factorize()` every step. The elimination tree and the height belong to the analysis.
Report in the verbosity-2 log whether the analysis ran.

---

## 3. The reach: Y_c along the elimination tree

### 3.1 Why paths are enough

The elimination tree of L: the parent of column j is the row of its first entry below the diagonal (−1 at a root).
Port `eliminationTree()` and `treeHeight()` from ffclib. Eigen's `SimplicialLDLT` stores the exact symbolic pattern
of L (no supernodes, no pruning), so the tree computed from L is the true elimination tree.

For a sparse right-hand side b, the nonzero pattern of x = L⁻¹ b is the **reach** of the nonzeros of b in the graph
of L (Gilbert–Peierls). For a Cholesky-type factor this reach is the union of the tree paths from the nonzero rows of
b to their roots (Liu 1990). No DFS over L is needed: walk `parent` from every nonzero row of P Ŵ_c and mark rows
until an already marked row is hit. Parents have larger indices than their children, so **ascending row order is a
topological order**. Sort the marked rows once and substitute forward in that order: row j of Y_c is final when it is
reached, because column j of L only updates rows below j, which are its ancestors and lie on the path.

```
markPath(contact c):  for each nonzero (col, value) of W's rows of c:
                          j = perm[col]; y(j, k) += value
                          while j != -1 and !onPath[j]: onPath[j] = true; path.push(j); j = parent[j]
                      sort(path)
forward:              for j in path (ascending):
                          y_j = y.row(j)
                          if y_j != 0: for (i, L_ij) in column j of L, i > j: y.row(i) -= L_ij * y_j
                                       G_c += D⁻¹_jj * y_jᵀ y_j;  store (j, y_j)
                          y.row(j) = 0; onPath[j] = false        (workspace clean for the next contact)
```

The cost is the number of entries of L in the path columns, not a full solve. Rows of the path that come out
**exactly** zero (cancellation, frequent in rod problems) are skipped and not stored, as in ffclib (`isZero(0)`, an
exact test; no drop tolerance on the CPU).

### 3.2 What the ordering does to |R_c| (measured on ffclib with its nested dissection)

| scene (ffclib export of CardilloCxx) | n_c | nnz(Y) rows | rows per contact |
|---|---|---|---|
| domino_000518 (K = M) | 215 256 | 2 570 784 | ≈ 12 (two bodies × 6) |
| slinky_000950 (one rod) | 2 683 | 287 711 | ≈ 107 |

With K = M (no bilateral rows), L = I and Y_c is just the rows of W_c, so G_c is the mass-only Delassus block. The
solver then reduces to the condensed Gauss–Seidel without bilateral rows. That makes it a cheap oracle (§9, T4).

### 3.3 Step lengths, blocked contacts

Per contact, after `forward()`:

- **Step lengths ρ_c** exactly as `NaiveSchurSolver`: frictionless ρ = 1/G_c(0,0) (0 if not positive); frictional
  `misc::computeContactRho(G_c, strategy)` with `condensed.projection_rho_strategy`, fallback `IsotropicDiagonal` if a
  component is non-positive, then clamped at 0. A contact with ρ = 0 is skipped in the sweeps and keeps its value.
- **Blocked contacts** (ffclib's test). If W_c lies in the span of the rows without compliance, the rows fix the
  contact's relative velocity: G_c = 0 and π_c is undetermined, so numerically G_c is rounding noise. Reference
  mobility: ρ_c^free = 1/λ_max(W_c diag(M)⁻¹ W_cᵀ) (from `MinvDiag()`; for diagonal M this is the exact mass-only
  block). If λ_max(sym G_c) · ρ_c^free < √ε, the contact is blocked. **Do not throw** (the engine must keep running):
  set ρ_c = 0 and π_c = 0, count it, and warn once per solver instance with the contact's bodies. ffclib throws here;
  the engine skips (open point 4).

### 3.4 Storage (contact-major, ready for coloring)

```cpp
// src/cardillo/physics/solver/schur_gauss_seidel.cpp (anonymous namespace)
struct SchurContactBlocks {
    std::vector<int> offset;      // m + 1 (m = number of contacts), into row/value
    std::vector<int> row;         // rows of P K P^T, ascending within a contact
    std::vector<real_t> value;    // 3 per row (row-major triplets; frictionless contacts: columns 1, 2 are zero)
    std::vector<int> base, dim;   // impulse_base_index / impulse_size of each contact (rows of W, of pi_c)
    std::vector<Matrix33r> G;     // G_c (top-left dim x dim)
    std::vector<Vector3r> rho;    // (rhoN, rhoT, rhoT); 0: skip
    std::vector<real_t> mu;
    const VectorXr* inverseD;
};
```

Contacts are the entries of `dyn.contacts()` with `impulse_base_index >= 0`, sorted by `impulse_base_index`
(frictionless first, as in W and in the ffclib export). Uniform 3 values per row keep the gather and scatter
branch-free; the frictionless waste is negligible.

Setup is sequential in v1 (`forward()` has one workspace). Later optimization, measure first: one `LdltFactor`
workspace (y: n × 3, onPath, path) per OpenMP thread, contacts split statically, results concatenated in contact
order. The contacts are independent.

---

## 4. The iteration

### 4.1 Setup of a step (`SchurGaussSeidelSolver::solve(dt, theta)`)

1. `SchurAssembler::assemble(dt, θ)`: lower K, f̄, b, w; `analyze()` if needed; `factorize()`.
2. Free solution with the bilateral rows: x₀ = K⁻¹ [f̄; −b], u₀ = x₀.head(n_V), q = W u₀ + w.
   No contacts → set Λ_g, Λ_γ from −x₀.tail(n_b) and return u₀.
3. Contact blocks (§3).
4. Warm start π_c = `contactPercussions()` if `pj.warmstart`, else 0; blocked contacts get 0.
   t = D⁻¹ Y π_c computed from π_c (`blocks.t(pi)`, as ffclib's `ContactBlocks::t`).

### 4.2 Contact visit (identical arithmetic to NaiveSchur's `updateBlock`)

```
ξ_c   = q_c + Y_cᵀ t                                            gather
s     = σ α ρ_c ⊙ ξ_c                                           σ = pj.relaxation, α = pj.alpha
dim 3: π_c ← proxCoulomb(s − π_c, μ_c);  dim 1: π_N ← proxNormal(s_N − π_N)
       (condensed.local_solve = newton: try solveContactBlockNewtonAC(G_c, ξ_c, μ_c, π_c) first, as NaiveSchur)
error: r = (π_old − π_new) ⊙ invStep, invStep_j = 1/(σ α ρ_j)  (after Newton: r = G_c (π_old − π_new))
       e² = misc::naturalMapError2(r, ξ_c, pj.tol_abs, pj.tol_rel)   (frictional: the 3-row overload)
t    += D⁻¹ Y_c (π_new − π_old)                                  scatter, skipped if the change is exactly 0
```

The sweep visits the contacts in `m_order` (v1: 0..m−1, which is W's row order and NaiveSchur's order). It returns
max e² and whether any π_c changed. A NaN error is infinity (`naturalMapError2` already does that). Divergence:
throw `std::runtime_error("SchurGaussSeidel diverged")` after printing the iteration, as the condensed solver does.

### 4.3 Stopping, freshness, Nesterov

- **Criterion:** the natural map only. The contact velocities are a by-product of the
  gather. u, which `velocity_rms` needs, is not available per sweep without a backward solve. With
  `solver.criterion = velocity_rms`, throw `std::invalid_argument` at construction with a message that says to set
  `solver.criterion = natural_map` (open point 2).
- **Freshness (ffclib):** a passing sweep (error ≤ 1) counts only if its input was *fresh*: t computed from π, not
  accumulated by scatters or extrapolated. Otherwise recompute t = D⁻¹ Y π, drop the momentum, and sweep once more.
  This keeps round-off in t (D⁻¹ is indefinite, so the scatters cancel less favourably than in an SPD setting) from
  faking convergence.
- **Nesterov (`pj.nesterov`):** reuse `solver::nesterovIterate(a, b, nVelocity, settings, sweep, error)` with
  `a = π_c`, `nVelocity = π_c.size()`, `b = t`. The restart test inside then reads
  (π_y − π_{k+1})·(π_{k+1} − π_k) > 0, the gradient-mapping restart of O'Donoghue & Candès in percussion space.
  t is linear in π_c, so extrapolating both is consistent. `error(vIn)` ignores its argument and returns
  √(sweep max e²). Freshness wrapper:

```cpp
int sweeps = 0;
for (;;) {
    NesterovSettings s{m_cfg.pj_max_iterations - sweeps, m_cfg.pj_nesterov_beta_threshold, m_cfg.pj_nesterov_restart_limit, m_cfg.solver_verbosity, "SchurGaussSeidel"};
    sweeps += nesterovIterate(pi, t, pi.size(), s, sweep, error);
    if (!(lastError <= 1) || sweeps >= m_cfg.pj_max_iterations) break;   // sweep limit
    t = blocks.t(pi);                  // fresh input, no momentum
    sweep(); ++sweeps;                 // confirmation sweep
    if (lastError <= 1) break;         // converged
}
```

  Without Nesterov: the plain loop with the same rule (ffclib's `schurGaussSeidel()` loop with `fresh`).
- **No periodic refresh** (`schur.refresh_interval` removed 2026-12-18, Jonas: the freshness rule is the only
  recomputation of t; ffclib has none either).

### 4.4 Finish

- Solve K [u; −π_b] = [f̄ + Wᵀ π_c; −b] once with the factor (ffclib's `SchurComplement::balance`; its iterative
  refinement was dropped in CardilloCxx on 2026-12-18, Jonas: not necessary). This makes the returned velocities satisfy the bilateral rows exactly for the
  final percussions, like PJ (the property `test_condensed_true_schur` checks).
- `setLambda_g(π_b.head(n_s))`, `setLambda_gamma(π_b.tail(n_d))`, `setContactPercussions(π_c)`, `m_last_iters`.
  Return u.
- Mind the sign: K's unknown is −π_b. Check it once against PJ in a test (§9, T5) rather than by reasoning only.

---

## 5. Theory notes (for the docs page)

- **Convexified law:** G ⪰ 0, and the sweep is cyclic block coordinate descent on ½ πᵀGπ + qᵀπ over the cones.
  It decreases monotonically if every contact step satisfies σα·λ_max(P_c^{1/2} G_c P_c^{1/2}) < 2, with
  P_c = diag(ρ_c) (block descent lemma; Beck & Tetruashvili 2013). With `projection_rho_strategy = full`
  (P_c = I/λ_max(G_c)) this is σα < 2. With `diagonal` or `split` the bound is weaker. A rule of thumb for this
  solver is σα = 1 with `full`. **Coulomb's law** (the negative-variant AC projection) has no convergence guarantee.
- The scalar-per-row step keeps the projection closed form. A full 3×3 metric G_c⁻¹ would turn the step into the
  local problem that `condensed.local_solve = newton` solves.
- Nesterov on GS sweeps is a heuristic with restarts (no classical guarantee for cyclic methods); say so in the docs.
- The theory of the coloring is in §10.1.

---

## 6. Integration

### 6.1 Solver class

`src/cardillo/physics/solver/schur_gauss_seidel.{hpp,cpp}`:

```cpp
// Projected Gauss-Seidel on the contacts of the exact condensed problem: bilateral rows eliminated once per step by
// P K P^T = L D L^T (SchurAssembler), per-contact blocks Y_c = L^-1 P [W_c^T; 0] along the elimination tree.
class SchurGaussSeidelSolver : public SolverBase {
   public:
    SchurGaussSeidelSolver(physics::DynamicsAssembler& dyn, const config::Config& cfg);  // throws for velocity_rms
    VectorXr solve(real_t dt, real_t theta) override;
    const char* name() const override { return "SchurGaussSeidel"; }
   private:
    physics::DynamicsAssembler& m_dyn;
    config::Config m_cfg;
    physics::assembly::SchurAssembler m_assembler;   // owns K (FixedPatternMatrix) and the LdltFactor across steps
};
```

### 6.2 Config

- `SolverType::SchurGaussSeidel`; parser value `schur_gauss_seidel`; `physics_pipeline.cpp` case.
- Shared keys (same meaning as for condensed and naive Schur): `pj.max_iterations`, `pj.tol_abs`, `pj.tol_rel`,
  `pj.relaxation`, `pj.alpha`, `pj.warmstart`, `pj.nesterov`, `pj.nesterov_beta_threshold`,
  `pj.nesterov_restart_limit`, `condensed.projection_rho_strategy`, `condensed.local_solve`, `condensed.newton_*`,
  `solver.criterion` (must be `natural_map`), `solver.final_check`.
- New keys:

| key | default | meaning |
|---|---|---|
| `schur.ordering` | `nested_dissection` | `nested_dissection` or `amd` (§2.2) |
| `schur.sweep_mode` | `gauss_seidel` | v1: only `gauss_seidel`; reserved: `colored`, `colored_relaxed`, `jacobi` (§10); other values throw |

### 6.3 Timings and log

- `TimingManager::TimerId`: `SchurFactor` (assemble, analyze, factorize, free solve), `SchurBlocks` (forward
  substitutions, ρ), `SchurSolve` (iteration), `SchurSweep`, `SchurFinish`, with names in the switch.
- `solver.verbosity >= 2`, one line per step in ffclib's style:
  `[SchurGaussSeidel] nested dissection (analysis reused), n 9906, nnz L …, height …, Y rows … (… per contact),
  max row multiplicity …, blocked 0, factor … s, blocks … s, sweeps …`.
  The **max row multiplicity** max_j |{c : j ∈ R_c}| is the lower bound for the number of colors of any exact
  coloring (§10.1, Lemma 3). Report it from v1 on; it decides whether §10 is worth doing per scene.

### 6.4 Docs

`docs/chapters/solvers/schur_gauss_seidel.rst` (+ `index.rst`): problem, factorization, reach, iteration, stopping,
keys, limitations (no implicit gyroscopy, natural map only), comparison with condensed / naive Schur, §10 as
"parallel variants (planned)". `CLAUDE.md`: add the solver to the Architecture paragraph and the tests list.

---

## 7. Files

| path | content |
|---|---|
| `src/cardillo/misc/elimination_ordering.hpp/.cpp` | port of ffclib `ordering`: AMD, nested dissection |
| `src/cardillo/misc/ldlt_factor.hpp/.cpp` | port of ffclib `LdltFactor`: moved order, analyze/factorize split, elimination tree, height, `forward()` by reach (CSR rows), solves, inertia check |
| `src/cardillo/physics/assembly/schur_assembler.hpp/.cpp` | K (lower, `FixedPatternMatrix`), f̄, b, w, analysis cache, free solve, final balance |
| `src/cardillo/physics/solver/schur_gauss_seidel.hpp/.cpp` | contact blocks, sweep, freshness + Nesterov wrapper, finish |
| `src/cardillo/config/config.hpp/.cpp` (**modified**) | `SolverType::SchurGaussSeidel`, `schur.*` keys |
| `src/cardillo/physics/pipeline/physics_pipeline.cpp` (**modified**) | solver selection |
| `src/cardillo/misc/timings/TimingManager.hpp` (**modified**) | timer ids and names |
| `src/CMakeLists.txt` (**modified**) | new sources |
| `tests/test_ldlt_factor.cpp`, `tests/test_schur_gauss_seidel.cpp`, `tests/CMakeLists.txt` | §9 |
| `tests/test_position_level.cpp`, `tests/test_natural_map.cpp` (**modified**) | add the new solver |
| `tests/test_ffclib_export.cpp` (**modified**, only with `CARDILLO_WITH_FFCLIB`) | T6 |
| `docs/chapters/solvers/schur_gauss_seidel.rst`, `index.rst`, `using_the_engine/setup.rst` | §6.4 |
| `examples/scenes/{slinky,domino,net_wires,cable,chain}/scene_schur.config` | benchmark configs (§11) |
| `CLAUDE.md`, `.claude/docs/schur-gauss-seidel.md` | this guide, solver list, tests list |

---

## 8. Code sketch of the hot loop

```cpp
real_t sweep(const SchurContactBlocks& cb, const std::vector<int>& order, const VectorXr& q, VectorXr& pi, VectorXr& t, const LocalParams& lp, bool& changed) {
    real_t error2 = 0;
    for (const int c : order) {
        if (cb.rho[c].isZero(0)) continue;
        const int d = cb.dim[c], o = cb.base[c];
        Vector3r xi = Vector3r::Zero();
        xi.head(d) = q.segment(o, d);
        for (int p = cb.offset[c]; p < cb.offset[c + 1]; ++p) {           // gather
            const real_t tj = t[cb.row[p]];
            const real_t* y = &cb.value[3 * (size_t)p];
            xi[0] += tj * y[0]; xi[1] += tj * y[1]; xi[2] += tj * y[2];
        }
        Vector3r lamOld = Vector3r::Zero(), lamNew;
        lamOld.head(d) = pi.segment(o, d);
        const bool newton = localUpdate(cb, c, xi, lamOld, lp, lamNew);   // §4.2, shared with nothing else in v1
        error2 = std::max(error2, contactError2(cb, c, xi, lamOld, lamNew, newton, lp));
        const Vector3r dl = lamNew - lamOld;
        if (dl.isZero(0)) continue;
        pi.segment(o, d) = lamNew.head(d);
        for (int p = cb.offset[c]; p < cb.offset[c + 1]; ++p) {           // scatter
            const real_t* y = &cb.value[3 * (size_t)p];
            t[cb.row[p]] += (*cb.inverseD)[cb.row[p]] * (y[0] * dl[0] + y[1] * dl[1] + y[2] * dl[2]);
        }
        changed = true;
    }
    return error2;
}
```

Scalar arithmetic in the loops (as in `blockError2()` of the condensed solver: fixed-size expressions per row cost
measurably more). No heap allocation per visit.

---

## 9. Tests

All with `OMP_NUM_THREADS=1`; plain executables registered with `cardillo_add_test`.

| id | test | criterion |
|---|---|---|
| T1 | `test_ldlt_factor`: random small K (diagonal M, random sparse W_b, mixed Ĉ with zero and nonzero rows), both orderings. `forward()` Y_c vs dense L⁻¹PŴ_c; G_c vs dense Ŵ_cᵀK⁻¹Ŵ_c; inertia (n_V, n_b); `solve` vs dense; without the moved order the factorization with a perfect row first must fail (shows why it exists); analyze once and factorize twice with changed values = fresh analyze | 1e-12 relative |
| T2 | elimination tree: every stored row of Y_c lies on a tree path of the contact's rows; rows ascending; workspace clean after `forward()` (y = 0, onPath = false) | exact |
| T3 | **NaiveSchur oracle**: a damped rod with contacts (the scene of `test_condensed_true_schur` with obstacle), `pj.nesterov = false`, `condensed.sweep_mode = gauss_seidel`, same σ, α, ρ strategy and warm start, `pj.max_iterations = k` with unreachable tolerance (both stop on the iteration limit). π_c after k = 1, 5, 50 sweeps of one step | 1e-10 relative (factorizations differ: LU vs LDLᵀ) |
| T4 | **condensed oracle without bilateral rows** (K = M, L = I): spheres or a small domino row, restitution 0 (condensed ignores it), `condensed.true_schur = false`, `gauss_seidel`, Nesterov off. Iterates must match the condensed solver | 1e-12 relative |
| T5 | `test_condensed_true_schur` pattern for the new solver: without contacts the trajectory equals PJ to round-off; with contacts the bilateral residual \|W_b u + b + Ĉπ_b\| is at round-off level for the final percussions (sign of π_b, §4.4) | as the existing test |
| T6 | with `CARDILLO_WITH_FFCLIB`: capture a step (`ffclib_export::capture`), build `ffclib::SchurComplement(pb, NestedDissection)`; G_c from ffclib's `delassusBlock(c)` vs ours (padding of frictionless contacts!), the same height and nnz L for the same ordering | 1e-12 relative; equal integers |
| T7 | `test_position_level` and `test_natural_map`: add the new solver to the solver lists (natural map stopping, final check) | as for condensed |
| T8 | invalid configurations throw: `velocity_rms`, implicit gyroscopy, `schur.sweep_mode = colored` in v1, redundant perfect constraints (zero pivot or inertia) | exceptions with clear messages |
| T9 | blocked contact: two bodies joined by a perfect fixed joint plus a contact between them → skipped, warned once, π = 0, no throw | behaviour |

---

## 10. Graph coloring (documented now, implemented later; do not implement in v1)

### 10.1 Theory

Let R_c be the stored rows of Y_c. Then

- **Lemma 1 (coupling).** G_cd = Σ_{j ∈ R_c ∩ R_d} D⁻¹_jj y_cj y_djᵀ. So R_c ∩ R_d = ∅ ⇒ G_cd = 0. The
  **row-intersection graph** (edge iff the row sets intersect) is a safe conflict graph. It is built without forming G
  and is exactly the condition for race-free scatters into t.
- **Lemma 2 (colored GS = sequential GS).** If no two contacts of one color share a row, updating d does not change
  ξ_c for c in the same color. A colored sweep (all contacts of a color in parallel, colors in sequence) produces
  **the same iterates** as the sequential sweep in the order "color 1, color 2, …", in exact arithmetic. That gives
  the test oracle: the sequential solver with `m_order` = the color order.
- **Lemma 3 (lower bound).** All contacts touching row j form a clique, so every exact coloring needs at least
  max_j m_j colors, m_j = |{c : j ∈ R_c}|. v1 already reports this number.
- **Lemma 4 (limit).** For one connected flexible body (a rod with compliant or perfect rows), (K⁻¹)_uu is
  generically dense on it, so G_cd ≠ 0 for all contacts on it. An exact coloring then degenerates to one color per
  contact. Measured on ffclib: slinky 2 683 colors for 2 683 contacts (nested dissection); domino 28 colors for
  215 256 contacts. This is an **algorithmic** limit, not an implementation one.

**Why the current condensed coloring is not reusable.** `buildBlockAdjacency()` connects blocks that share a
*body*. For the exact Schur complement, contacts on *different* bodies of one rod are coupled through the eliminated
bilateral rows (Lemma 4), so shared-body adjacency would race on t and give wrong iterates. The conflict graph must
come from the Y row sets (Lemma 1).

### 10.2 Algorithm (exact coloring, host, once per step)

Greedy over contacts sorted by |R_c| descending, without materializing edges ("row-greedy"):

```
colorsAtRow[j]: colors already used at row j (small lists)
for c in order:
    mark the colors in colorsAtRow[j] for all j in R_c (stamp = c)
    color[c] = smallest unmarked color
    append color[c] to colorsAtRow[j] for all j in R_c
```

The cost is O(Σ_j m_j · colors at j). Afterwards **renumber the contacts by color** (contiguous ranges; blocks,
q, π segments permuted, or an index array if permuting costs more than it saves). If max_j m_j > `schur.max_colors`
(planned default 512), exact coloring is pointless: report it and fall back (relaxed or sequential).

### 10.3 OpenMP sweep (same structure as the condensed `coloredSweep()`)

One `#pragma omp parallel reduction(max : error2)` for the whole sweep, an `omp for schedule(dynamic, chunk)` per
color, and the implicit barrier between colors. Colors smaller than a threshold run in one thread (`if` clause or
`omp single`) because a barrier costs more than they do. Scatters within a color are race-free (Lemma 1) and the
error max does not depend on the order, so the result is **deterministic for every thread count**. Freshness and
Nesterov are unchanged; the sweep function is the only thing that changes.

### 10.4 Relaxed coloring and Jacobi (for rods, Lemma 4)

- **Relaxed:** rows with m_j > τ (`schur.interface_multiplicity`) are *interface rows* (with nested dissection, the
  top separators). The coloring ignores conflicts on them. Within a color, contacts then see stale t on interface
  rows (Jacobi-like) and scatter there with `#pragma omp atomic`. Convergence needs a smaller step per color:
  ω_χ = min(σα, θ/L_χ), L_χ = λ_max(P_χ^{1/2} G_χχ P_χ^{1/2}) by power iteration restricted to the color (Gv
  from gather/scatter with Y; θ = 1.9). Proposition: ω_χ L_χ < 2 ⇒ monotone descent for the convexified law (block
  descent lemma).
- **Jacobi** is the one-color limit: all contacts from the same t, then t recomputed (row-parallel, no atomics if
  done by rows of Yᵀ), step 1/L, with Nesterov = preconditioned FISTA/APGD. On the GPU this was the right method for
  slinky (ffclib, A100: 0.44 s vs 0.67 s sequential CPU).
- Sequential GS, colored GS, relaxed GS and Jacobi are **one method with different partitions** of the contacts.
  Implement them as one code path with a partition (list of contact ranges plus a step per range), not as four
  solvers.

### 10.5 Hooks already in v1

`m_order` in the sweep, contact-major blocks with ascending rows, max row multiplicity in the log,
`schur.sweep_mode` reserved, the local step free of shared state (it reads only ξ_c, π_c, G_c, ρ_c, μ_c).

---

## 11. Benchmarks, acceptance and replacement of the condensed solver

### 11.1 Runs (one thread, release build, `solver.final_check = natural_map`, same tolerances)

Scenes: `slinky`, `domino`, `net_wires`, `cable`, `chain`, `3DPrinter`, `ciliaWalker` (ring), `hangbride`
(branching compliant network; diverges with condensed per `known-issues.md`). Compare `schur_gauss_seidel` against
`condensed` with `true_schur = true` (where the scene uses it), `pj`, and `naive_schur` on small scenes. Report per
scene: sweeps per step, time per step split into factor / blocks / iteration / finish, nnz L, height, Y rows per
contact, max row multiplicity, and the final-check residuals.

### 11.2 Acceptance (all must hold before §11.3)

1. T1–T9 pass, warning-free build.
2. Final-check residuals within the tolerances on all scenes above, with no divergence where condensed converges.
3. On rod scenes (slinky, cable, net_wires) fewer sweeps per step than `condensed.true_schur`, and lower or explained
   wall time (the factorization per step is the new cost; the per-sweep bilateral solve disappears).

### 11.3 Replacement (separate PR, only with Jonas' go)

Switch the scene configs that use `condensed.true_schur=true` (3DPrinter, cable, ciliaWalker ×3,
dynamic_constraint, net_wires, net, net_detailed, slinky `scene_condensed`) to `schur_gauss_seidel`. Then decide
with Jonas whether `condensed` (with `BlockSparseLDLT`) is removed or kept as the matrix-free reference.

---

## 12. PR plan

| PR | content | done when |
|---|---|---|
| `pr/NN-ldlt-reach` | `elimination_ordering`, `ldlt_factor` (analyze/factorize, moved order, tree, reach forward, inertia) | T1, T2 |
| `pr/NN+1-schur-gauss-seidel` | `SchurAssembler`, solver (sequential, Nesterov, freshness, finish), config, pipeline, timers | T3–T5, T7–T9 |
| `pr/NN+2-schur-docs-bench` | docs page, `setup.rst`, `CLAUDE.md`, scene configs, T6, benchmark table (§11.1) | acceptance §11.2 |
| later | coloring (§10), parallel setup (§3.4), value map instead of `twistedBy` | Jonas decides after §11 |
| later | replacement (§11.3) | Jonas' go |

---

## 13. Open points (ask Jonas if one blocks you; otherwise use the default given above)

1. Names: `solver.type = schur_gauss_seidel`, key prefix `schur.` (default above).
2. `solver.criterion = velocity_rms`: throw (default above) or silently use the natural map.
3. `pj.alpha` is shared (default 0.3, tuned for Jacobi). For GS on the exact G, σα = 1 with `full` is the safe
   choice (§5). Should the solver get its own step factor and default?
4. Blocked contacts: skip and warn (default above) or throw as ffclib does.
5. A second local step `schur.local_step = soc` (SOC projection with De Saxcé's shift, ffclib's `ProjectSoc`) for
   direct comparison with the ffclib CPU/GPU numbers.

---

## References

- J. R. Gilbert, T. Peierls, Sparse partial pivoting in time proportional to arithmetic operations, SIAM J. Sci. Stat. Comput. 9 (1988).
- J. W. H. Liu, The role of elimination trees in sparse factorization, SIAM J. Matrix Anal. Appl. 11 (1990).
- T. A. Davis, Direct Methods for Sparse Linear Systems, SIAM 2006 (chapters on reach, elimination tree, sparse triangular solve).
- A. George, J. W. H. Liu, Computer Solution of Large Sparse Positive Definite Systems, Prentice-Hall 1981 (nested dissection).
- R. J. Vanderbei, Symmetric quasidefinite matrices, SIAM J. Optim. 5 (1995).
- A. Beck, L. Tetruashvili, On the convergence of block coordinate descent type methods, SIAM J. Optim. 23 (2013).
- B. O'Donoghue, E. Candès, Adaptive restart for accelerated gradient schemes, Found. Comput. Math. 15 (2015).
- ffclib project docs: `gpu_schur_gauss_seidel_guide.md` (§2 theory, §6 coloring, §7 kernels), handoffs 2026-12-10/11.
