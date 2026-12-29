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
class SOPlpSolve : public SOPSolver {
private:
    static constexpr double kFeasibilityTol = 1e-9;  // x_B*, z_N* >= -tol count as >= 0
    static constexpr double kPivotTol = 1e-9;        // smallest step direction entry to pivot on

    size_t iterations = 0;
    size_t max_iterations = 100000;
    int bland_after = 50;
    std::string message;
    std::ostream* log = nullptr;

    static bool nonnegative(const SOPVector& v){
      for (int k = 0; k < v.size(); ++k)
        if (v(k) < -kFeasibilityTol) return false;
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
    static int most_negative(const SOPVector& v, bool bland, const std::vector<int>& ids){
      int best = -1;
      for (int k = 0; k < v.size(); ++k){
        if (v(k) >= -kFeasibilityTol) continue;
        if (best == -1 || (bland ? ids[k] < ids[best] : v(k) < v(best))) best = k;
      }
      return best;
    }

    // Ratio test: among positions k with direction(k) > 0, the one minimizing
    // value(k) / direction(k). Ties go to the smallest variable id under
    // Bland's rule, otherwise to the largest direction entry (the most stable
    // pivot). Returns -1 if no direction entry is positive.
    static int ratio_test(const SOPVector& value, const SOPVector& direction, bool bland, const std::vector<int>& ids){
      double min_ratio = std::numeric_limits<double>::infinity();
      for (int k = 0; k < direction.size(); ++k)
        if (direction(k) > kPivotTol) min_ratio = std::min(min_ratio, std::max(value(k), 0.0) / direction(k));

      int best = -1;
      for (int k = 0; k < direction.size(); ++k){
        if (direction(k) <= kPivotTol || std::max(value(k), 0.0) / direction(k) > min_ratio + kFeasibilityTol) continue;
        if (best == -1 || (bland ? ids[k] < ids[best] : direction(k) > direction(best))) best = k;
      }
      return best;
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

    // z_N* = c_N - (B^{-1} N)^T c_B for the model's real objective.
    static void restore_reduced_costs(SOPModel& model){
      SOPVector c_B(model.get_num_rows());
      for (int i = 0; i < model.get_num_rows(); ++i) c_B(i) = model.get_cost(model.get_basic(i).get_var_id());
      SOPVector y = model.get_basis().transpose() * c_B;
      for (int j = 0; j < model.get_num_cols(); ++j)
        model.set_header(j, model.get_cost(model.get_nonbasic(j).get_var_id()) - y.dot(model.get_N().col(j)));
    }

    // Phase 1: makes the basis primal feasible (see the class comment).
    SOPStatus phase_one(SOPModel& model){
      for (int j = 0; j < model.get_num_cols(); ++j) model.set_header(j, 1.0);
      SOPStatus status = dual_simplex(model);
      restore_reduced_costs(model);
      return status;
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

      if (algorithm == 2 && nonnegative(model.get_header())) return dual_simplex(model);
      if (!nonnegative(model.get_rhs())){
        SOPStatus status = phase_one(model);
        if (status != SOPStatus::Optimal) return status;
      }
      return primal_simplex(model);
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

    // Number of consecutive degenerate pivots after which Bland's rule is used (0: always).
    void set_bland_after(int pivots){
      this->bland_after = pivots;
    }

    // Needs x_B* >= 0.
    SOPStatus primal_simplex(SOPModel& model) {
        int degenerate_pivots = 0;
        while (true) {
            if (this->iterations >= this->max_iterations)
                return SOPStatus::IterationLimit;
            bool bland = degenerate_pivots >= this->bland_after;

            // step 1. optimality test, step 2. select entering variable j with z_j* < 0
            int entering_index = most_negative(model.get_header(), bland, nonbasic_ids(model));
            if (entering_index == -1)
                return SOPStatus::Optimal;

            // step 3. compute primal step direction: delta_x_B = B^{-1} N e_j
            SOPVector delta_x_B = model.get_basis() * model.get_N().col(entering_index);

            // step 4. compute primal step length t = min x_i* / delta_x_i over delta_x_i > 0,
            // step 5. select leaving variable i attaining it
            int leaving_index = ratio_test(model.get_rhs(), delta_x_B, bland, basic_ids(model));
            if (leaving_index == -1)
                return SOPStatus::Unbounded;  // x_j can grow forever
            double t = std::max(model.get_rhs()(leaving_index), 0.0) / delta_x_B(leaving_index);

            // step 6. compute dual step direction: delta_z_N = -(B^{-1} N)^T e_i
            SOPVector delta_z_N = -(model.get_basis().row(leaving_index) * model.get_N()).transpose();

            // step 7. compute dual step length s = z_j* / delta_z_j
            double s = model.get_header()(entering_index) / delta_z_N(entering_index);

            degenerate_pivots = t <= kFeasibilityTol ? degenerate_pivots + 1 : 0;
            pivot(model, entering_index, leaving_index, delta_x_B, delta_z_N, t, s);
            this->iterations++;
        }
    }

    // Needs z_N* >= 0.
    SOPStatus dual_simplex(SOPModel& model) {
        int degenerate_pivots = 0;
        while (true) {
            if (this->iterations >= this->max_iterations)
                return SOPStatus::IterationLimit;
            bool bland = degenerate_pivots >= this->bland_after;

            // step 1. optimality test, step 2. select leaving variable i with x_i* < 0
            int leaving_index = most_negative(model.get_rhs(), bland, basic_ids(model));
            if (leaving_index == -1)
                return SOPStatus::Optimal;

            // step 3. compute dual step direction: delta_z_N = -(B^{-1} N)^T e_i
            SOPVector delta_z_N = -(model.get_basis().row(leaving_index) * model.get_N()).transpose();

            // step 4. compute dual step length s = min z_j* / delta_z_j over delta_z_j > 0,
            // step 5. select entering variable j attaining it
            int entering_index = ratio_test(model.get_header(), delta_z_N, bland, nonbasic_ids(model));
            if (entering_index == -1)
                return SOPStatus::Infeasible;  // dual unbounded: row i can never become >= 0
            double s = std::max(model.get_header()(entering_index), 0.0) / delta_z_N(entering_index);

            // step 6. compute primal step direction: delta_x_B = B^{-1} N e_j
            SOPVector delta_x_B = model.get_basis() * model.get_N().col(entering_index);

            // step 7. compute primal step length t = x_i* / delta_x_i
            double t = model.get_rhs()(leaving_index) / delta_x_B(leaving_index);

            degenerate_pivots = s <= kFeasibilityTol ? degenerate_pivots + 1 : 0;
            pivot(model, entering_index, leaving_index, delta_x_B, delta_z_N, t, s);
            this->iterations++;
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
