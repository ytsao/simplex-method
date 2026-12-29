#ifndef _SOPLPSOLVER_H_
#define _SOPLPSOLVER_H_

#include "SOPMatrix.hpp"
#include "SOPModel.hpp"
#include "SOPBarrier.hpp"
#include "SOPNetwork.hpp"
#include "SOPStatus.hpp"

// Revised primal and dual simplex method (Vanderbei, "Linear Programming:
// Foundations and Extensions", ch. 6) for  min c^T x,  A x <= b,  x >= 0
// (SOPModel writes variables with other bounds in this form),
// working on the model's dictionary:
//   model.get_rhs()    x_B*   values of the basic variables
//   model.get_header() z_N*   reduced costs of the nonbasic variables
//   model.get_basis()  B^{-1}
// The basis is primal feasible when x_B* >= 0, dual feasible when z_N* >= 0,
// and optimal when both hold.
//
// solve(model, 1): primal simplex. It needs a primal feasible start; if the
//   starting basis is not, Phase 1 runs first: dual simplex on a temporary
//   objective with z_N* = 1 (which every basis is dual feasible for) finds a
//   primal feasible basis or proves the problem infeasible. Then the real
//   reduced costs are restored and primal simplex finishes (Phase 2).
// solve(model, 2): dual simplex if the starting basis is dual feasible,
//   otherwise the same two phases as above.
// solve(model, 3): network simplex (SOPNetwork.hpp) if the model is a
//   minimum-cost flow problem in disguise (see SOPModelNetwork), otherwise
//   SOPStatus::NotNetwork with the reason in get_message(). The solution goes
//   to model.set_solution(); no basis is built.
// solve(model, 4): barrier (primal-dual interior point) method, SOPBarrier.hpp.
//   Works on a sparse copy of the model, so it suits large LPs; the solution
//   (inside the optimal face, not necessarily a vertex) goes to
//   model.set_solution(); no basis is built.
//
// Entering/leaving variables are chosen by the most negative entry (Dantzig's
// rule). After `bland_after` (default 50) consecutive pivots that do not move,
// Bland's rule (smallest variable id) takes over until one does, so the
// method cannot cycle.
//
// Numerical safeguards (B^{-1} is dense and updated by eta matrices, so
// rounding errors accumulate and a tiny pivot can blow it up):
//   - Harris' two-pass ratio test with a relative pivot tolerance: entries of
//     the step direction below kPivotTol * (its largest entry) do not pivot
//     unless no other entry qualifies (then the floor is kMinPivot), and among
//     ratios within the feasibility tolerance of the minimum the largest
//     pivot wins;
//   - B^{-1}, x_B* and z_N* are recomputed from scratch (model.refactor(), an
//     LU factorization) every `refactor_every` pivots (default max(100,
//     rows / 4)), and when the pivot element computed from the row and from
//     the column disagree;
//   - feasibility tolerances are relative to the data: x_B* >= -1e-9 |b|_inf
//     and z_N* >= -1e-9 |c|_inf count as nonnegative;
//   - "unbounded" and "infeasible" are only concluded right after a
//     refactorization, "optimal" also when the residuals of B x_B* = b and
//     B^T y = c_B are at rounding level (z_N* then recomputed from y); if an
//     "optimal" basis turns out primal (dual) infeasible, the dual (primal)
//     simplex continues from it;
//   - a pivot still inconsistent (or tiny) on fresh factors is passed over
//     for the next candidate (the least inconsistent one is used if all are,
//     unless it is mere rounding noise, i.e. a true 0);
//   - a basis that turns singular is repaired (dependent columns swapped for
//     slacks, SOPModel::repair_basis) and solving goes on from it;
//   - if all that fails, the method stops with SOPStatus::NumericalTrouble,
//     and solve() starts over from the slack basis with the other method
//     before giving up.
class SOPlpSolve : public SOPSolver {
private:
    static constexpr double kFeasibilityTol = 1e-9;  // x_B* >= -tol |b|, z_N* >= -tol |c| count as >= 0
    static constexpr double kPivotTol = 1e-7;        // smallest pivot, relative to the step direction's largest entry
    static constexpr double kMinPivot = 1e-9;        // smallest pivot at all (absolute)
    static constexpr double kAgreementTol = 1e-8;    // relative mismatch of row/column pivot elements that forces a refactorization
    static constexpr double kFreshAgreementTol = 1e-6;  // ... that rejects the pivot on fresh factors
    static constexpr double kResidualTol = 1e-11;    // relative residual of B x_B = b, B^T y = c_B accepted as accurate
    static constexpr double kPhaseOneResidualTol = 1e-6;  // ... at the end of Phase 1 (the final check stays strict)
    static constexpr int kMaxRepairs = 1;               // basis repairs per solve (then the slack-basis restart)
    static constexpr double kNoiseMismatch = 1e-3;      // ... beyond which the pivot element is rounding noise (a true 0)
    static constexpr int kMaxRounds = 5;             // primal/dual alternations to repair a fresh "optimal" basis

    size_t iterations = 0;
    size_t max_iterations = 100000;
    int bland_after = 50;
    int refactor_every = 0;          // 0: automatic, max(100, rows / 4)
    int refactor_interval = 100;     // in effect for the current solve
    int since_refactor = 0;          // pivots since B^{-1} was last computed from scratch
    double primal_tol = kFeasibilityTol;  // kFeasibilityTol * max(1, |b|_inf), set by solve()
    double dual_tol = kFeasibilityTol;    // kFeasibilityTol * max(1, |c|_inf)
    size_t refactorizations = 0;
    bool repaired = false;           // refresh() repaired a singular basis
    bool in_phase_one = false;
    std::vector<double> costs;       // objective being minimized, by variable id (Phase 1 uses its own)
    std::string message;
    std::ostream* log = nullptr;

    static bool nonnegative(const SOPVector& v, double tol){
      for (int k = 0; k < v.size(); ++k)
        if (v(k) < -tol) return false;
      return true;
    }

    static std::vector<int> basic_ids(SOPModel& model){
      std::vector<int> ids(model.get_num_rows());
      for (int i = 0; i < model.get_num_rows(); ++i) ids[i] = model.get_basic(i).get_var_id();
      return ids;
    }

    static std::vector<int> nonbasic_ids(SOPModel& model){
      std::vector<int> ids(model.get_num_cols());
      for (int j = 0; j < model.get_num_cols(); ++j) ids[j] = model.get_nonbasic(j).get_var_id();
      return ids;
    }

    // Position of the most negative entry of v (or, under Bland's rule, of the
    // negative entry with the smallest variable id); -1 if v >= 0.
    static int most_negative(const SOPVector& v, double tol, bool bland, const std::vector<int>& ids){
      int best = -1;
      for (int k = 0; k < v.size(); ++k){
        if (v(k) >= -tol) continue;
        if (best == -1 || (bland ? ids[k] < ids[best] : v(k) < v(best))) best = k;
      }
      return best;
    }

    // Ratio test over the positions k whose direction(k) exceeds a pivot
    // tolerance: the step is limited by value(k) / direction(k).
    // Harris' two passes: the first finds the largest step theta that keeps
    // every value >= -feasibility_tol, the second picks, among the positions
    // whose ratio is <= theta, the one with the largest direction entry (the
    // most stable pivot). Under Bland's rule the exact minimum ratio is used
    // and ties go to the smallest variable id. Positions marked in `rejected`
    // are skipped.
    // The pivot tolerance is relative first (kPivotTol times the largest
    // |direction| entry), so tiny pivots are avoided; if no entry passes it,
    // the absolute kMinPivot is used, since a column with entries spread over
    // many orders of magnitude may only have small ones. Returns -1 only if
    // no entry exceeds kMinPivot: then the step is truly unlimited.
    static int ratio_test(const SOPVector& value, const SOPVector& direction, double feasibility_tol, bool bland,
                          const std::vector<int>& ids, const std::vector<char>* rejected = nullptr){
      double largest = direction.size() ? direction.cwiseAbs().maxCoeff() : 0.0;
      int best = ratio_test(value, direction, feasibility_tol, bland, ids, rejected, kPivotTol * std::max(1.0, largest));
      if (best == -1) best = ratio_test(value, direction, feasibility_tol, bland, ids, rejected, kMinPivot);
      return best;
    }

    static int ratio_test(const SOPVector& value, const SOPVector& direction, double feasibility_tol, bool bland,
                          const std::vector<int>& ids, const std::vector<char>* rejected, double tol){
      double theta = std::numeric_limits<double>::infinity();
      for (int k = 0; k < direction.size(); ++k)
        if (direction(k) > tol && !(rejected && (*rejected)[k]))
          theta = std::min(theta, (std::max(value(k), 0.0) + (bland ? 0.0 : feasibility_tol)) / direction(k));

      int best = -1;
      for (int k = 0; k < direction.size(); ++k){
        if (direction(k) <= tol || (rejected && (*rejected)[k])) continue;
        double ratio = std::max(value(k), 0.0) / direction(k);
        if (ratio > theta + (bland ? feasibility_tol : 0.0)) continue;
        if (best == -1 || (bland ? ids[k] < ids[best] : direction(k) > direction(best))) best = k;
      }
      return best;
    }

    enum class Check { Accept, Refactor, Reject };

    // Relative mismatch of the pivot element from the column and from the row.
    static double pivot_mismatch(double from_column, double minus_from_row){
      double from_row = -minus_from_row;
      double scale = std::max(std::fabs(from_column), std::fabs(from_row));
      double mismatch = std::fabs(from_column - from_row) / (scale > 0 ? scale : 1.0);
      return std::isfinite(mismatch) ? mismatch : std::numeric_limits<double>::infinity();
    }

    // The pivot element computed from the column (delta_x_B at the leaving
    // position) and from the row (-delta_z_N at the entering position) are the
    // same number in exact arithmetic. A mismatch after eta updates means
    // B^{-1} has drifted: refactor and redo the iteration. On fresh factors,
    // a pivot that is still inconsistent (or below kMinPivot) is suspect:
    // reject it, and the caller tries the next candidate (falling back on the
    // least inconsistent one if all are rejected). Accept otherwise.
    Check check_pivot(const SOPVector& delta_x_B, int leave, const SOPVector& delta_z_N, int enter) const {
      double from_column = delta_x_B(leave), from_row = -delta_z_N(enter);
      double mismatch = std::fabs(from_column - from_row);
      if (this->since_refactor > 0)
        return mismatch <= kAgreementTol * std::max(1.0, std::fabs(from_column)) && std::isfinite(mismatch) ? Check::Accept
                                                                                                             : Check::Refactor;
      bool consistent = pivot_mismatch(from_column, -from_row) <= kFreshAgreementTol;
      bool large_enough = std::fabs(from_column) > kMinPivot && std::fabs(from_row) > kMinPivot;
      return consistent && large_enough && std::isfinite(mismatch) ? Check::Accept : Check::Reject;
    }

    // Steps 8-9: moves to the new basis, in which the nonbasic variable at
    // position `enter` replaces the basic variable at position `leave`.
    static void pivot(SOPModel& model, int enter, int leave, const SOPVector& delta_x_B, const SOPVector& delta_z_N,
                      double t, double s){
      // step 8. update current primal and dual solution
      for (int i = 0; i < model.get_num_rows(); ++i) model.set_rhs(i, model.get_rhs()(i) - t * delta_x_B(i));
      for (int j = 0; j < model.get_num_cols(); ++j) model.set_header(j, model.get_header()(j) - s * delta_z_N(j));
      model.set_rhs(leave, t);
      model.set_header(enter, s);

      // step 9. update basis: new B^{-1} = eta^{-1} * old B^{-1}
      model.set_eta(leave, std::vector<double>(delta_x_B.data(), delta_x_B.data() + delta_x_B.size()));
      model.update_basis();

      // the leaving variable's column of A takes the entering variable's place in N
      SOPVariables entering_variable = model.get_nonbasic(enter);
      SOPVariables leaving_variable = model.get_basic(leave);
      model.set_N_column(enter, model.get_all_range().col(leaving_variable.get_var_id()));
      model.set_basic(leave, entering_variable);
      model.set_nonbasic(enter, leaving_variable);
    }

    // Tolerances relative to the size of the data, and the refactorization interval.
    void set_tolerances(SOPModel& model){
      double b = model.get_original_rhs().size() ? model.get_original_rhs().cwiseAbs().maxCoeff() : 0.0, c = 0.0;
      for (int j = 0; j < model.get_num_cols(); ++j) c = std::max(c, std::fabs(model.get_cost(j)));
      this->primal_tol = kFeasibilityTol * std::max(1.0, b);
      this->dual_tol = kFeasibilityTol * std::max(1.0, c);
      this->refactor_interval = this->refactor_every > 0 ? this->refactor_every : std::max(100, model.get_num_rows() / 4);
    }

    // costs <- the model's objective (slacks cost 0).
    void use_real_costs(SOPModel& model){
      this->costs.assign(model.get_num_cols() + model.get_num_rows(), 0.0);
      for (std::size_t id = 0; id < this->costs.size(); ++id) this->costs[id] = model.get_cost((int)id);
    }

    // Whether x_B* and y = B^{-T} c_B solve  B x_B = b  and  B^T y = c_B  up to
    // rounding (componentwise residuals below kResidualTol times the size of
    // the terms summed), so that an "optimal" basis can be trusted without a
    // refactorization (O(m^2), like a pivot, instead of O(m^3)). If so, z_N*
    // is recomputed from y. Phase 1 only has to hand Phase 2 a nearly
    // feasible basis, so its looser tolerance hides no error: Phase 2 ends
    // with the strict check against the original data.
    bool accurate(SOPModel& model){
      double tol = this->in_phase_one ? kPhaseOneResidualTol : kResidualTol;
      int m = model.get_num_rows();
      const SOPMatrix& A = model.get_all_range();
      const SOPVector& x_B = model.get_rhs();
      SOPVector Bx = SOPVector::Zero(m), size = model.get_original_rhs().cwiseAbs(), c_B(m);
      for (int i = 0; i < m; ++i){
        int id = model.get_basic(i).get_var_id();
        Bx += x_B(i) * A.col(id);
        size += std::fabs(x_B(i)) * A.col(id).cwiseAbs();
        c_B(i) = this->costs[id];
      }
      if (!((model.get_original_rhs() - Bx).cwiseAbs().array() <= tol * (size.array() + 1.0)).all()) return false;
      SOPVector y = model.get_basis().transpose() * c_B;
      for (int i = 0; i < m; ++i){
        const auto column = A.col(model.get_basic(i).get_var_id());
        double residual = c_B(i) - column.dot(y), terms = std::fabs(c_B(i)) + column.cwiseAbs().dot(y.cwiseAbs());
        if (!(std::fabs(residual) <= tol * (terms + 1.0))) return false;
      }
      recompute_reduced_costs(model);
      return true;
    }

    // z_N* = c_N - (B^{-1} N)^T c_B for the objective in `costs`.
    void recompute_reduced_costs(SOPModel& model){
      SOPVector c_B(model.get_num_rows());
      for (int i = 0; i < model.get_num_rows(); ++i) c_B(i) = this->costs[model.get_basic(i).get_var_id()];
      SOPVector y = model.get_basis().transpose() * c_B;
      for (int j = 0; j < model.get_num_cols(); ++j)
        model.set_header(j, this->costs[model.get_nonbasic(j).get_var_id()] - y.dot(model.get_N().col(j)));
    }

    // Recomputes B^{-1}, x_B* and z_N* from scratch; false if B is singular.
    // A singular B is repaired (dependent columns swapped for slacks, see
    // SOPModel::repair_basis) when possible, but still reported as false: the
    // repaired basis may be neither primal nor dual feasible, so the running
    // method stops and solve() restarts from it (`repaired` tells it to).
    bool refresh(SOPModel& model){
      if (!model.refactor()){
        this->message = "the basis matrix became numerically singular";
        if (model.repair_basis() > 0 && model.refactor()){
          recompute_reduced_costs(model);
          this->since_refactor = 0;
          this->refactorizations++;
          this->repaired = true;
        }
        return false;
      }
      recompute_reduced_costs(model);
      this->since_refactor = 0;
      this->refactorizations++;
      return true;
    }

    // Phase 1: makes the basis primal feasible (see the class comment). The
    // temporary objective costs 1 for the variables nonbasic now and 0 for the
    // basic ones, so z_N* = 1; it is kept in `costs` for refactorizations.
    SOPStatus phase_one(SOPModel& model){
      std::fill(this->costs.begin(), this->costs.end(), 0.0);
      for (int j = 0; j < model.get_num_cols(); ++j){
        this->costs[model.get_nonbasic(j).get_var_id()] = 1.0;
        model.set_header(j, 1.0);
      }
      this->in_phase_one = true;
      SOPStatus status = dual_simplex(model);
      this->in_phase_one = false;
      use_real_costs(model);
      recompute_reduced_costs(model);
      return status;
    }

    // Dual simplex from a dual feasible basis, or Phase 1 + primal simplex.
    SOPStatus run_simplex(SOPModel& model, bool dual){
      if (dual) return confirm(model, dual_simplex(model));
      if (!nonnegative(model.get_rhs(), this->primal_tol)){
        SOPStatus status = phase_one(model);
        if (status != SOPStatus::Optimal) return status;
      }
      return confirm(model, primal_simplex(model));
    }

    // A conclusion of primal/dual simplex is trusted only on a fresh basis
    // factorization: "optimal" must have both x_B* >= 0 and z_N* >= 0; if one
    // fails, the other method continues from this basis.
    SOPStatus confirm(SOPModel& model, SOPStatus status){
      for (int round = 0; round < kMaxRounds; ++round){
        if (status != SOPStatus::Optimal) return status;
        bool primal_ok = nonnegative(model.get_rhs(), this->primal_tol), dual_ok = nonnegative(model.get_header(), this->dual_tol);
        if (primal_ok && dual_ok) return status;
        if (dual_ok) status = dual_simplex(model);
        else if (primal_ok) status = primal_simplex(model);
        else{
          status = phase_one(model);
          if (status == SOPStatus::Optimal) status = primal_simplex(model);
        }
      }
      if (status == SOPStatus::Optimal && nonnegative(model.get_rhs(), this->primal_tol) && nonnegative(model.get_header(), this->dual_tol)) return status;
      if (status != SOPStatus::Optimal) return status;
      this->message = "the basis stays infeasible after recomputing it from scratch";
      return SOPStatus::NumericalTrouble;
    }

public:
    SOPlpSolve() {
    }

    // algorithm: 1 primal simplex, 2 dual simplex, 3 network simplex, 4 barrier
    // method. For 1 and 2 the model holds the final basis.
    SOPStatus solve(SOPModel& model, int algorithm){
      this->iterations = 0;
      this->message.clear();
      model.clear_solution();
      if (algorithm == 3) return network_simplex(model);
      if (algorithm == 4) return barrier_method(model);

      model.create_basis();
      set_tolerances(model);
      this->refactorizations = 0;
      use_real_costs(model);
      // the model may hold a basis from an earlier solve, maybe singular
      this->repaired = false;
      if (!refresh(model) && !this->repaired) return SOPStatus::NumericalTrouble;

      bool dual = algorithm == 2 && nonnegative(model.get_header(), this->dual_tol);
      this->repaired = false;
      SOPStatus status = run_simplex(model, dual);
      // the basis turned singular and was repaired: go on from the repaired
      // basis with whichever method its feasibility allows
      for (int repair = 0; repair < kMaxRepairs && status == SOPStatus::NumericalTrouble && this->repaired; ++repair){
        this->repaired = false;
        use_real_costs(model);
        recompute_reduced_costs(model);
        bool dual_ok = nonnegative(model.get_header(), this->dual_tol);
        status = run_simplex(model, dual_ok);
      }
      if (status != SOPStatus::NumericalTrouble){
        this->message.clear();
        return status;
      }

      // Numerical trouble: start over from the slack basis with the other method
      // (unless both would take the same path).
      model.reset_basis();
      use_real_costs(model);
      this->since_refactor = 0;
      bool dual_possible = nonnegative(model.get_header(), this->dual_tol);
      if (!dual && !dual_possible) return status;
      std::string first = this->message;
      status = run_simplex(model, !dual);
      if (status == SOPStatus::NumericalTrouble) this->message = first + "; " + (dual ? "primal" : "dual") + " simplex: " + this->message;
      else this->message.clear();
      return status;
    }

    // Why the last solve stopped short of a solution, when there is more to say
    // than the status (e.g. why the model is not a network problem).
    const std::string& get_message() const {
      return this->message;
    }

    size_t get_iterations() const {
      return this->iterations;
    }

    void set_iteration_limit(size_t limit){
      this->max_iterations = limit;
    }

    // Progress output (one line per barrier iteration) goes to `out`; nullptr: none.
    void set_log(std::ostream* out){
      this->log = out;
    }

    // Pivots between two recomputations of B^{-1} from scratch; 0 (the
    // default) means max(100, rows / 4), as a dense LU costs O(rows^3).
    void set_refactor_every(int pivots){
      this->refactor_every = std::max(0, pivots);
    }

    // Recomputations of B^{-1} from scratch during the last solve.
    size_t get_refactorizations() const {
      return this->refactorizations;
    }

    // Number of consecutive degenerate pivots after which Bland's rule is used (0: always).
    void set_bland_after(int pivots){
      this->bland_after = pivots;
    }

    // Needs x_B* >= 0.
    SOPStatus primal_simplex(SOPModel& model) {
        int degenerate_pivots = 0;
        std::vector<char> rejected;
        while (true) {
            if (this->iterations >= this->max_iterations)
                return SOPStatus::IterationLimit;
            bool bland = degenerate_pivots >= this->bland_after;

            if (this->since_refactor >= this->refactor_interval && !refresh(model))
                return SOPStatus::NumericalTrouble;

            // step 1. optimality test, step 2. select entering variable j with z_j* < 0
            int entering_index = most_negative(model.get_header(), this->dual_tol, bland, nonbasic_ids(model));
            if (entering_index == -1){
                if (this->since_refactor == 0) return SOPStatus::Optimal;
                // check the values first: accurate ones need no refactorization
                if (accurate(model)){
                    if (most_negative(model.get_header(), this->dual_tol, bland, nonbasic_ids(model)) == -1) return SOPStatus::Optimal;
                } else if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }

            // step 3. compute primal step direction: delta_x_B = B^{-1} N e_j
            SOPVector delta_x_B = model.get_basis() * model.get_N().col(entering_index);

            // step 4. compute primal step length t = min x_i* / delta_x_i over delta_x_i > 0,
            // step 5. select leaving variable i attaining it,
            // step 6. compute dual step direction: delta_z_N = -(B^{-1} N)^T e_i
            rejected.assign(model.get_num_rows(), 0);
            int leaving_index = -1, fallback = -1;
            double fallback_mismatch = std::numeric_limits<double>::infinity();
            SOPVector delta_z_N, fallback_z;
            Check check = Check::Accept;
            while (true){
                leaving_index = ratio_test(model.get_rhs(), delta_x_B, this->primal_tol, bland, basic_ids(model), &rejected);
                if (leaving_index == -1) break;
                delta_z_N = -(model.get_basis().row(leaving_index) * model.get_N()).transpose();
                check = check_pivot(delta_x_B, leaving_index, delta_z_N, entering_index);
                if (check != Check::Reject) break;
                // suspect even on fresh factors: try another row, remember the least bad
                // (a mismatch above kNoiseMismatch means the true pivot is 0: never used)
                double mismatch = pivot_mismatch(delta_x_B(leaving_index), delta_z_N(entering_index));
                if (mismatch < std::min(fallback_mismatch, kNoiseMismatch) && std::fabs(delta_x_B(leaving_index)) > kMinPivot){
                    fallback = leaving_index;
                    fallback_mismatch = mismatch;
                    fallback_z = delta_z_N;
                }
                rejected[leaving_index] = 1;
            }
            if (check == Check::Refactor){
                if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }
            if (leaving_index == -1 && fallback >= 0){
                leaving_index = fallback;
                delta_z_N = fallback_z;
            }
            if (leaving_index == -1){
                // on fresh factors (rejections only happen there) no usable pivot means none exists
                if (this->since_refactor == 0) return SOPStatus::Unbounded;  // x_j can grow forever
                if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }
            double t = std::max(model.get_rhs()(leaving_index), 0.0) / delta_x_B(leaving_index);

            // step 7. compute dual step length s = z_j* / delta_z_j
            double s = model.get_header()(entering_index) / delta_z_N(entering_index);

            degenerate_pivots = t <= kFeasibilityTol ? degenerate_pivots + 1 : 0;
            pivot(model, entering_index, leaving_index, delta_x_B, delta_z_N, t, s);
            this->iterations++;
            this->since_refactor++;
        }
    }

    // Needs z_N* >= 0.
    SOPStatus dual_simplex(SOPModel& model) {
        int degenerate_pivots = 0;
        std::vector<char> rejected;
        while (true) {
            if (this->iterations >= this->max_iterations)
                return SOPStatus::IterationLimit;
            bool bland = degenerate_pivots >= this->bland_after;

            if (this->since_refactor >= this->refactor_interval && !refresh(model))
                return SOPStatus::NumericalTrouble;

            // step 1. optimality test, step 2. select leaving variable i with x_i* < 0
            int leaving_index = most_negative(model.get_rhs(), this->primal_tol, bland, basic_ids(model));
            if (leaving_index == -1){
                if (this->since_refactor == 0) return SOPStatus::Optimal;
                // check the values first: accurate ones need no refactorization
                // (z_N* recomputed may turn out negative: confirm() deals with that)
                if (accurate(model)) return SOPStatus::Optimal;
                if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }

            // step 3. compute dual step direction: delta_z_N = -(B^{-1} N)^T e_i
            SOPVector delta_z_N = -(model.get_basis().row(leaving_index) * model.get_N()).transpose();

            // step 4. compute dual step length s = min z_j* / delta_z_j over delta_z_j > 0,
            // step 5. select entering variable j attaining it,
            // step 6. compute primal step direction: delta_x_B = B^{-1} N e_j
            rejected.assign(model.get_num_cols(), 0);
            int entering_index = -1, fallback = -1;
            double fallback_mismatch = std::numeric_limits<double>::infinity();
            SOPVector delta_x_B, fallback_x;
            Check check = Check::Accept;
            while (true){
                entering_index = ratio_test(model.get_header(), delta_z_N, this->dual_tol, bland, nonbasic_ids(model), &rejected);
                if (entering_index == -1) break;
                delta_x_B = model.get_basis() * model.get_N().col(entering_index);
                check = check_pivot(delta_x_B, leaving_index, delta_z_N, entering_index);
                if (check != Check::Reject) break;
                // suspect even on fresh factors: try another column, remember the least bad
                // (a mismatch above kNoiseMismatch means the true pivot is 0: never used)
                double mismatch = pivot_mismatch(delta_x_B(leaving_index), delta_z_N(entering_index));
                if (mismatch < std::min(fallback_mismatch, kNoiseMismatch) && std::fabs(delta_x_B(leaving_index)) > kMinPivot){
                    fallback = entering_index;
                    fallback_mismatch = mismatch;
                    fallback_x = delta_x_B;
                }
                rejected[entering_index] = 1;
            }
            if (check == Check::Refactor){
                if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }
            if (entering_index == -1 && fallback >= 0){
                entering_index = fallback;
                delta_x_B = fallback_x;
            }
            if (entering_index == -1){
                // on fresh factors (rejections only happen there) no usable pivot means none exists
                if (this->since_refactor == 0) return SOPStatus::Infeasible;  // dual unbounded: row i can never become >= 0
                if (!refresh(model)) return SOPStatus::NumericalTrouble;
                continue;
            }
            double s = std::max(model.get_header()(entering_index), 0.0) / delta_z_N(entering_index);

            // step 7. compute primal step length t = x_i* / delta_x_i
            double t = model.get_rhs()(leaving_index) / delta_x_B(leaving_index);

            degenerate_pivots = s <= kFeasibilityTol ? degenerate_pivots + 1 : 0;
            pivot(model, entering_index, leaving_index, delta_x_B, delta_z_N, t, s);
            this->iterations++;
            this->since_refactor++;
        }
    }

    SOPStatus network_simplex(SOPModel& model) {
        SOPModelNetwork extraction;
        if (!extraction.extract(model)){
            this->message = extraction.get_message();
            return SOPStatus::NotNetwork;
        }
        if (extraction.is_infeasible()){
            this->message = extraction.get_message();
            return SOPStatus::Infeasible;
        }
        SOPNetworkSimplex solver;
        solver.set_iteration_limit(this->max_iterations);
        SOPStatus status = solver.solve(extraction.get_network());
        this->iterations = solver.get_iterations();
        if (status == SOPStatus::Optimal) model.set_solution(extraction.solution(solver.get_flows()));
        return status;
    }

    // At most 300 iterations, or the iteration limit if it is lower.
    SOPStatus barrier_method(SOPModel& model) {
        SOPBarrier barrier;
        barrier.set_iteration_limit(std::min<size_t>(this->max_iterations, 300));
        barrier.set_log(this->log);
        SOPStatus status = barrier.solve(model);
        this->iterations = barrier.get_iterations();
        this->message = barrier.get_message();
        return status;
    }
};

#endif
