#ifndef _SOPBARRIER_H_
#define _SOPBARRIER_H_

#include <eigen3/Eigen/Sparse>
#include "SOPStatus.hpp"
#include "SOPModel.hpp"

// Primal-dual interior point (barrier) method: Mehrotra's predictor-corrector
// on the homogeneous self-dual embedding (Wright, "Primal-Dual Interior-Point
// Methods", ch. 9-10; Andersen & Andersen, "The MOSEK interior point
// optimizer for linear programming", 2000).
//
// The model is rewritten in the standard form
//   min c^T x   s.t.  A x = b,  0 <= x <= u   (u_j may be +infinity)
// with sparse A: x_j = lb + x' (or ub - x', or x+ - x- if free), fixed
// variables are substituted, and a <= or >= constraint gets a slack column.
// Rows and columns are scaled (geometric mean, then equilibration, by powers
// of 2). The dual is  max b^T y - u^T v  s.t.  A^T y + z - v = c,  z, v >= 0,
// and w = u - x is the slack of the upper bounds. The embedding adds two
// scalars tau, kappa >= 0:
//   A x = b tau,  x + w = u tau,  A^T y + z - v = c tau,  b^T y - u^T v - c^T x = kappa
// and drives x z, w v and tau kappa to 0 from the start x = w = z = v = 1,
// y = 0, tau = kappa = 1 (the iterates need not be feasible). Then either
//   tau > 0:    (x, w, y, z, v) / tau is optimal, or
//   kappa > 0:  y, z, v prove the primal infeasible (A^T y + z - v = 0,
//               b^T y - u^T v > 0), or x, w prove the dual infeasible
//               (A x = 0, x + w = 0 on bounded columns, c^T x < 0). In the
//               last case a second run with c = 0 tells whether the problem
//               is feasible, hence unbounded, or infeasible.
// Each iteration solves the Newton system through the normal equations
// (A Theta A^T) dy = ..., Theta = (Z/X + V/W)^{-1}, with a sparse LDL^T
// factorization (AMD ordering) plus a small diagonal regularization and
// iterative refinement; the factor serves two solves per direction.
//
// Optimal when, in the original (unscaled) data and for (x, y, z, w, v) / tau,
//   ||b - A x|| / (1 + ||b||), ||u - x - w|| / (1 + ||u||)  (primal),
//   ||c - A^T y - z + v|| / (1 + ||c||)                        (dual),
//   |primal obj - dual obj| / (1 + |primal obj|)              (gap)
// are all <= the tolerance (default 1e-8).
//
// The solution is a point inside the optimal face (not necessarily a
// vertex: there is no crossover); it goes to model.set_solution().
class SOPBarrier {
public:
    SOPBarrier() {
    }

    SOPStatus solve(SOPModel& model){
      this->iterations = 0;
      this->message.clear();
      if (!build(model)) return SOPStatus::Infeasible;
      scale();
      SOPStatus status = run(false);
      if (status == SOPStatus::Optimal) model.set_solution(solution());
      if (status == SOPStatus::Unbounded){
        // The dual is infeasible: the LP is unbounded if it has a feasible point.
        SOPStatus feasible = run(true);
        if (feasible == SOPStatus::Infeasible) return SOPStatus::Infeasible;
        if (feasible != SOPStatus::Optimal){
          this->message = "the dual is infeasible, but whether the primal is feasible is unknown: " + this->message;
          return feasible;
        }
      }
      return status;
    }

    size_t get_iterations() const { return this->iterations; }

    void set_iteration_limit(size_t limit){
      this->max_iterations = limit;
    }

    // Relative tolerance on primal and dual infeasibility and the duality gap.
    void set_tolerance(double tolerance){
      this->tolerance = tolerance;
    }

    // Print one line per iteration to `out` (nullptr: silent).
    void set_log(std::ostream* out){
      this->log = out;
    }

    // Why the last solve stopped short of an optimal solution, if there is more to say.
    const std::string& get_message() const { return this->message; }

    // Size of the standard form of the last solve (after substituting fixed variables).
    int get_num_rows() const { return (int)this->A.rows(); }
    int get_num_cols() const { return (int)this->A.cols(); }

private:
    typedef Eigen::SparseMatrix<double> SpMat;
    static constexpr double INF = std::numeric_limits<double>::infinity();

    // model variable -> columns: x_j = value + sign * col - col2
    struct VarMap {
      int col = -1;
      int col2 = -1;
      double value = 0.0;  // the shift (lb or ub), or the value of a fixed variable
      double sign = 1.0;
    };

    std::vector<VarMap> var_map;
    SpMat A;
    SOPVector b, c, u;
    std::vector<char> bounded;  // u_j finite
    SOPVector row_scale, col_scale;
    double norm_b = 0.0, norm_c = 0.0, norm_u = 0.0;  // unscaled infinity norms

    SOPVector u0;         // u with 0 where it is infinite
    SOPVector cost;       // c, or 0 in the feasibility run
    SOPVector x, w, y, z, v;  // scaled iterates; w, v are 0 where u is infinite
    double tau = 1.0, kappa = 1.0;
    size_t iterations = 0;
    size_t max_iterations = 300;
    double tolerance = 1e-8;
    std::ostream* log = nullptr;
    std::string message;

    // normal equations
    SpMat At, identity;
    Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> ldlt;
    SpMat normal;  // A Theta A^T, without regularization
    bool analyzed = false;
    double regularization = 0.0;

    static bool infinite_lb(double lb){ return !(lb > -INT_MAX); }
    static bool infinite_ub(double ub){ return !(ub < INT_MAX); }

    // Builds the standard form; false if a constraint without variables (or a
    // variable's own bounds) cannot be satisfied.
    bool build(SOPModel& model){
      int nv = model.get_num_variables();
      this->var_map.assign(nv, VarMap());
      std::vector<double> costs, uppers;
      auto new_col = [&](double cost, double upper){
        costs.push_back(cost);
        uppers.push_back(upper);
        return (int)costs.size() - 1;
      };
      for (int j = 0; j < nv; ++j){
        SOPVariables var = model.get_variable(j);
        double lb = var.get_lb(), ub = var.get_ub(), cost = model.get_var_cost(j);
        bool lb_inf = infinite_lb(lb), ub_inf = infinite_ub(ub);
        VarMap& map = this->var_map[j];
        if (!lb_inf && !ub_inf && lb > ub){
          this->message = "variable '" + var.get_var_name() + "' has lower bound > upper bound";
          return false;
        }
        if (!lb_inf && !ub_inf && lb == ub) map.value = lb;  // fixed
        else if (!lb_inf){
          map.col = new_col(cost, ub_inf ? INF : ub - lb);
          map.value = lb;
        }
        else if (!ub_inf){
          map.col = new_col(-cost, INF);
          map.value = ub;
          map.sign = -1.0;
        }
        else{
          map.col = new_col(cost, INF);
          map.col2 = new_col(-cost, INF);
        }
      }

      std::vector<Eigen::Triplet<double>> triplets;
      std::vector<double> rhs_values;
      std::vector<std::pair<int, double>> entries;
      for (const SOPRange& con : model.get_constraints()){
        double rhs = con.get_rhs();
        entries.clear();
        for (int k = 0; k < con.getSize(); ++k){
          int j = con.get_var(k).get_var_id();
          if (j < 0 || j >= nv) throw std::invalid_argument("constraint '" + con.get_name() + "' uses a variable the model does not have");
          double a = con.get_coef(k);
          const VarMap& map = this->var_map[j];
          rhs -= a * map.value;
          if (map.col >= 0) entries.push_back({map.col, a * map.sign});
          if (map.col2 >= 0) entries.push_back({map.col2, -a});
        }
        // merge repeated columns, drop zeros
        std::sort(entries.begin(), entries.end());
        std::size_t kept = 0;
        for (std::size_t k = 0; k < entries.size(); ++k){
          if (kept > 0 && entries[kept - 1].first == entries[k].first) entries[kept - 1].second += entries[k].second;
          else entries[kept++] = entries[k];
        }
        entries.resize(kept);
        entries.erase(std::remove_if(entries.begin(), entries.end(), [](const std::pair<int, double>& e){ return e.second == 0.0; }),
                      entries.end());

        char dir = con.get_direction();
        if (entries.empty()){  // 0 <= rhs, 0 >= rhs or 0 = rhs
          double slack = 1e-9 * (1.0 + std::fabs(con.get_rhs()));
          bool ok = dir == 'L' ? rhs >= -slack : dir == 'G' ? rhs <= slack : std::fabs(rhs) <= slack;
          if (!ok){
            this->message = "constraint '" + con.get_name() + "' cannot hold: its variables are fixed or absent";
            return false;
          }
          continue;
        }
        int row = (int)rhs_values.size();
        for (const auto& e : entries) triplets.emplace_back(row, e.first, e.second);
        if (dir == 'L') triplets.emplace_back(row, new_col(0.0, INF), 1.0);
        else if (dir == 'G') triplets.emplace_back(row, new_col(0.0, INF), -1.0);
        rhs_values.push_back(rhs);
      }

      int m = (int)rhs_values.size(), n = (int)costs.size();
      this->A.resize(m, n);
      this->A.setFromTriplets(triplets.begin(), triplets.end());
      this->A.makeCompressed();
      this->b = Eigen::Map<SOPVector>(rhs_values.data(), m);
      this->c = Eigen::Map<SOPVector>(costs.data(), n);
      this->u = Eigen::Map<SOPVector>(uppers.data(), n);
      this->bounded.assign(n, 0);
      for (int j = 0; j < n; ++j) this->bounded[j] = std::isfinite(this->u(j));
      this->norm_b = m ? this->b.lpNorm<Eigen::Infinity>() : 0.0;
      this->norm_c = n ? this->c.lpNorm<Eigen::Infinity>() : 0.0;
      this->norm_u = 0.0;
      for (int j = 0; j < n; ++j)
        if (this->bounded[j]) this->norm_u = std::max(this->norm_u, std::fabs(this->u(j)));
      return true;
    }

    static double power_of_two(double factor){
      return std::exp2(std::round(std::log2(factor)));
    }

    // A <- R A C with R, C diagonal: geometric scaling passes, then equilibration.
    void scale(){
      int m = (int)this->A.rows(), n = (int)this->A.cols();
      this->row_scale = SOPVector::Ones(m);
      this->col_scale = SOPVector::Ones(n);
      SOPVector rmin(m), rmax(m), factor_r(m), factor_c(n);
      for (int pass = 0; pass < 8; ++pass){
        bool last = pass == 7;  // equilibrate: largest entry of each row/column becomes about 1
        rmin.setConstant(INF);
        rmax.setZero();
        for (int j = 0; j < n; ++j)
          for (SpMat::InnerIterator it(this->A, j); it; ++it){
            double a = std::fabs(it.value());
            rmin(it.row()) = std::min(rmin(it.row()), a);
            rmax(it.row()) = std::max(rmax(it.row()), a);
          }
        for (int i = 0; i < m; ++i)
          factor_r(i) = rmax(i) > 0 ? power_of_two(last ? 1.0 / rmax(i) : 1.0 / std::sqrt(rmin(i) * rmax(i))) : 1.0;
        for (int j = 0; j < n; ++j){
          double cmin = INF, cmax = 0.0;
          for (SpMat::InnerIterator it(this->A, j); it; ++it){
            double a = std::fabs(it.value()) * factor_r(it.row());
            cmin = std::min(cmin, a);
            cmax = std::max(cmax, a);
          }
          factor_c(j) = cmax > 0 ? power_of_two(last ? 1.0 / cmax : 1.0 / std::sqrt(cmin * cmax)) : 1.0;
        }
        for (int j = 0; j < n; ++j)
          for (SpMat::InnerIterator it(this->A, j); it; ++it) it.valueRef() *= factor_r(it.row()) * factor_c(j);
        this->row_scale = this->row_scale.cwiseProduct(factor_r);
        this->col_scale = this->col_scale.cwiseProduct(factor_c);
      }
      this->b = this->b.cwiseProduct(this->row_scale);
      this->c = this->c.cwiseProduct(this->col_scale);
      this->u0 = SOPVector::Zero(n);
      for (int j = 0; j < n; ++j)
        if (this->bounded[j]){
          this->u(j) /= this->col_scale(j);
          this->u0(j) = this->u(j);
        }
    }

    // Factorizes A Theta A^T + delta I; raises delta until the factorization works.
    // delta is absolute (the scaled A has entries of about 1), not relative to
    // the diagonal: near the optimum Theta spans many orders of magnitude, and a
    // delta above the small eigenvalues of rows covered only by vanishing
    // columns would keep the refinement from removing the residual there.
    bool factorize(const SOPVector& theta){
      if (this->A.rows() == 0) return true;
      SpMat scaled = this->A * theta.asDiagonal();
      this->normal = scaled * this->At;
      double delta = kRegularization;
      for (int attempt = 0; attempt < 8; ++attempt, delta *= 100.0){
        SpMat regularized = this->normal + delta * this->identity;
        if (!this->analyzed){
          this->ldlt.analyzePattern(regularized);
          this->analyzed = true;
        }
        this->ldlt.factorize(regularized);
        if (this->ldlt.info() == Eigen::Success && this->ldlt.vectorD().minCoeff() > 0 && this->ldlt.vectorD().allFinite()){
          this->regularization = delta;
          return true;
        }
      }
      return false;
    }

    // Solves (A Theta A^T) dy = rhs with the regularized factor plus refinement.
    SOPVector solve_normal(const SOPVector& rhs){
      if (this->A.rows() == 0) return SOPVector(0);
      SOPVector dy = this->ldlt.solve(rhs);
      double residual = (rhs - this->normal * dy).norm();
      for (int step = 0; step < 3 && residual > 1e-14 * (1.0 + rhs.norm()); ++step){
        SOPVector better = dy + this->ldlt.solve(rhs - this->normal * dy);
        double r = (rhs - this->normal * better).norm();
        if (!(r < residual)) break;
        dy = better;
        residual = r;
      }
      return dy;
    }

    struct Direction {
      SOPVector dx, dw, dy, dz, dv;
    };

    // Solves the augmented system  -Theta^{-1} dx + A^T dy = rho,  A dx = r_b
    // through the normal equations, then refines on the augmented system
    // itself: the normal equations alone lose accuracy in A dx as Theta
    // spreads out near the optimum, which would stall primal feasibility.
    void solve_augmented(const SOPVector& theta, const SOPVector& rho, const SOPVector& r_b, SOPVector& dx, SOPVector& dy){
      dy = solve_normal(r_b + this->A * theta.cwiseProduct(rho));
      dx = theta.cwiseProduct(this->At * dy - rho);
      auto residuals = [&](const SOPVector& px, const SOPVector& py, SOPVector& e1, SOPVector& e2){
        e1 = rho - (this->At * py - px.cwiseQuotient(theta));
        e2 = r_b - this->A * px;
        // e1 is measured relative to Theta^{-1} dx, which may be huge for x -> 0
        return std::max(e1.cwiseProduct(theta).lpNorm<Eigen::Infinity>(), e2.size() ? e2.lpNorm<Eigen::Infinity>() : 0.0);
      };
      SOPVector e1, e2;
      double error = residuals(dx, dy, e1, e2);
      for (int step = 0; step < 5 && error > 0; ++step){
        SOPVector ddy = solve_normal(e2 + this->A * theta.cwiseProduct(e1));
        SOPVector ddx = theta.cwiseProduct(this->At * ddy - e1);
        SOPVector x2 = dx + ddx, y2 = dy + ddy, f1, f2;
        double better = residuals(x2, y2, f1, f2);
        if (!(better < 0.5 * error)) break;
        dx = x2;
        dy = y2;
        e1 = f1;
        e2 = f2;
        error = better;
      }
    }

    // Newton direction for the right-hand sides r_xz = target - XZe, r_wv = target - WVe.
    Direction direction(const SOPVector& theta, const SOPVector& r_b, const SOPVector& r_u, const SOPVector& r_c,
                        const SOPVector& r_xz, const SOPVector& r_wv){
      int n = (int)this->A.cols();
      SOPVector rho(n);
      for (int j = 0; j < n; ++j){
        rho(j) = r_c(j) - r_xz(j) / this->x(j);
        if (this->bounded[j]) rho(j) += (r_wv(j) - this->v(j) * r_u(j)) / this->w(j);
      }
      Direction d;
      solve_augmented(theta, rho, r_b, d.dx, d.dy);
      d.dz.resize(n);
      d.dw = SOPVector::Zero(n);
      d.dv = SOPVector::Zero(n);
      for (int j = 0; j < n; ++j){
        d.dz(j) = (r_xz(j) - this->z(j) * d.dx(j)) / this->x(j);
        if (this->bounded[j]){
          d.dw(j) = r_u(j) - d.dx(j);
          d.dv(j) = (r_wv(j) - this->v(j) * d.dw(j)) / this->w(j);
        }
      }
      return d;
    }

    // Largest alpha <= 1 with p + alpha dp >= 0 (entries with dp >= 0 never block).
    static double max_step(const SOPVector& p, const SOPVector& dp, const std::vector<char>* only = nullptr){
      double alpha = 1.0;
      for (int j = 0; j < p.size(); ++j){
        if (only && !(*only)[j]) continue;
        if (dp(j) < 0) alpha = std::min(alpha, -p(j) / dp(j));
      }
      return alpha;
    }

    double complementarity(const SOPVector& px, const SOPVector& pw, const SOPVector& dz_, const SOPVector& dv_) const {
      double sum = px.dot(dz_);
      for (int j = 0; j < px.size(); ++j)
        if (this->bounded[j]) sum += pw(j) * dv_(j);
      return sum;
    }

    struct Step {
      Direction d;
      double dtau, dkappa;
    };

    // Direction of the embedding: residuals times eta, complementarity right-hand
    // sides r_xz, r_wv, r_tk. d2 solves the system for the tau column (b, u, c).
    Step embedding_direction(const SOPVector& theta, double eta, const SOPVector& r_p, const SOPVector& r_u,
                             const SOPVector& r_d, double r_g, const SOPVector& r_xz, const SOPVector& r_wv, double r_tk,
                             const Direction& d2, double denominator){
      Step step;
      Direction d1 = direction(theta, eta * r_p, eta * r_u, eta * r_d, r_xz, r_wv);
      double numerator = eta * r_g + r_tk / this->tau + this->cost.dot(d1.dx) - (this->b.size() ? this->b.dot(d1.dy) : 0.0) +
                         this->u0.dot(d1.dv);
      step.dtau = numerator / denominator;
      step.d.dx = d1.dx + step.dtau * d2.dx;
      step.d.dw = d1.dw + step.dtau * d2.dw;
      step.d.dy = d1.dy + step.dtau * d2.dy;
      step.d.dz = d1.dz + step.dtau * d2.dz;
      step.d.dv = d1.dv + step.dtau * d2.dv;
      step.dkappa = (r_tk - this->kappa * step.dtau) / this->tau;
      return step;
    }

    // Largest alpha <= 1 keeping every x, w, z, v, tau, kappa nonnegative.
    double step_length(const Step& s) const {
      double alpha = std::min({max_step(this->x, s.d.dx), max_step(this->w, s.d.dw, &this->bounded),
                               max_step(this->z, s.d.dz), max_step(this->v, s.d.dv, &this->bounded)});
      if (s.dtau < 0) alpha = std::min(alpha, -this->tau / s.dtau);
      if (s.dkappa < 0) alpha = std::min(alpha, -this->kappa / s.dkappa);
      return alpha;
    }

    // Runs the method on the embedding; with `feasibility`, c is replaced by 0.
    // Unbounded here means: the dual is infeasible (a primal ray exists).
    SOPStatus run(bool feasibility){
      int m = (int)this->A.rows(), n = (int)this->A.cols();
      this->cost = feasibility ? SOPVector::Zero(n) : this->c;
      double norm_c = feasibility ? 0.0 : this->norm_c;
      this->tau = this->kappa = 1.0;
      if (n == 0){  // every variable fixed and every constraint checked
        this->x = this->w = this->z = this->v = SOPVector(0);
        this->y = SOPVector::Zero(m);
        return SOPStatus::Optimal;
      }
      this->At = this->A.transpose();
      this->identity.resize(m, m);
      this->identity.setIdentity();
      this->analyzed = false;

      this->x = SOPVector::Ones(n);
      this->z = SOPVector::Ones(n);
      this->w = SOPVector::Zero(n);
      this->v = SOPVector::Zero(n);
      int nb = 0;
      for (int j = 0; j < n; ++j)
        if (this->bounded[j]){
          this->w(j) = this->v(j) = 1.0;
          ++nb;
        }
      this->y = SOPVector::Zero(m);
      double count = n + nb + 1;  // complementarity pairs

      SOPVector r_p(m), r_u(n), r_d(n), theta(n), r_xz(n), r_wv(n), zero = SOPVector::Zero(n);
      double last_p = 0.0;
      int stalled = 0;
      if (this->log)
        *this->log << (feasibility ? "feasibility run\n" : "")
                   << "iter      primal obj        dual obj  primal inf  dual inf     gap       mu        tau     step" << std::endl;

      while (true){
        // residuals of the embedding
        r_p = this->b * this->tau - this->A * this->x;
        r_d = this->cost * this->tau - this->At * this->y - this->z + this->v;
        r_u = this->u0 * this->tau - this->x - this->w;
        for (int j = 0; j < n; ++j)
          if (!this->bounded[j]) r_u(j) = 0.0;
        double by = (m ? this->b.dot(this->y) : 0.0) - this->u0.dot(this->v);  // b^T y - u^T v
        double cx = this->cost.dot(this->x);
        double r_g = this->kappa + cx - by;
        double mu = (complementarity(this->x, this->w, this->z, this->v) + this->tau * this->kappa) / count;

        // the original problem at (x, y, z, w, v) / tau, unscaled
        double inf_b = m ? r_p.cwiseQuotient(this->row_scale).lpNorm<Eigen::Infinity>() : 0.0;
        double inf_u = r_u.cwiseProduct(this->col_scale).lpNorm<Eigen::Infinity>();
        double inf_c = r_d.cwiseQuotient(this->col_scale).lpNorm<Eigen::Infinity>();
        double primal_inf = std::max(inf_b / (1.0 + this->norm_b), inf_u / (1.0 + this->norm_u)) / this->tau;
        double dual_inf = inf_c / (1.0 + norm_c) / this->tau;
        double primal_obj = cx / this->tau, dual_obj = by / this->tau;
        double gap = std::fabs(primal_obj - dual_obj) / (1.0 + std::fabs(primal_obj));
        if (this->log)
          *this->log << std::setw(4) << this->iterations << std::scientific << std::setprecision(7) << std::setw(16) << primal_obj
                     << std::setw(16) << dual_obj << std::setprecision(2) << std::setw(10) << primal_inf << std::setw(10) << dual_inf
                     << std::setw(10) << gap << std::setw(10) << mu << std::setw(10) << this->tau << std::fixed << std::setprecision(4)
                     << std::setw(8) << last_p << std::defaultfloat << std::endl;
        if (!std::isfinite(mu) || !std::isfinite(primal_obj) || !std::isfinite(dual_obj)){
          this->message = "the iterates are no longer finite";
          return SOPStatus::NumericalTrouble;
        }
        if (primal_inf <= this->tolerance && dual_inf <= this->tolerance && gap <= this->tolerance) return SOPStatus::Optimal;

        // certificates, once kappa dominates tau
        if (this->tau < this->kappa){
          if (by > 0){
            SOPVector ray = (this->At * this->y + this->z - this->v).cwiseQuotient(this->col_scale);
            if (ray.lpNorm<Eigen::Infinity>() <= kRayTol * by){
              this->message = "dual ray: A^T y + z - v = 0 with b^T y - u^T v > 0";
              return SOPStatus::Infeasible;
            }
          }
          if (cx < 0){
            double ray = m ? (this->A * this->x).cwiseQuotient(this->row_scale).lpNorm<Eigen::Infinity>() : 0.0;
            for (int j = 0; j < n; ++j)
              if (this->bounded[j]) ray = std::max(ray, (this->x(j) + this->w(j)) * this->col_scale(j));
            if (ray <= kRayTol * -cx) return SOPStatus::Unbounded;
          }
        }
        // tau has vanished but kappa has not (Andersen & Andersen): no optimal
        // solution exists. b^T y - u^T v - c^T x = kappa > 0 says which side
        // fails, even when rounding hides the rays above (y may drift along a
        // direction with A^T y - v = 0 and b^T y - u^T v = 0 when equations
        // pin variables).
        if (mu < 1e-10 && this->tau <= 1e-10 * std::min(1.0, this->kappa)){
          if (by > 0){
            this->message = "tau vanished with b^T y - u^T v > 0";
            return SOPStatus::Infeasible;
          }
          if (cx < 0) return SOPStatus::Unbounded;
        }
        // The gap of (x, z) / tau is about mu / tau^2: judge "vanished" on that scale.
        if (mu < 1e-14 * std::min(1.0, this->tau * this->tau)){
          this->message = "the barrier parameter vanished without an optimal solution or a certificate";
          return SOPStatus::NumericalTrouble;
        }
        if (this->iterations >= this->max_iterations) return SOPStatus::IterationLimit;

        for (int j = 0; j < n; ++j){
          double inv = this->z(j) / this->x(j);
          if (this->bounded[j]) inv += this->v(j) / this->w(j);
          theta(j) = 1.0 / inv;
        }
        if (!factorize(theta)){
          this->message = "the normal equations could not be factorized";
          return SOPStatus::NumericalTrouble;
        }
        Direction d2 = direction(theta, this->b, this->u0, this->cost, zero, zero);
        double denominator = -this->cost.dot(d2.dx) + (m ? this->b.dot(d2.dy) : 0.0) - this->u0.dot(d2.dv) + this->kappa / this->tau;

        // predictor: affine scaling direction
        for (int j = 0; j < n; ++j){
          r_xz(j) = -this->x(j) * this->z(j);
          r_wv(j) = this->bounded[j] ? -this->w(j) * this->v(j) : 0.0;
        }
        Step affine = embedding_direction(theta, 1.0, r_p, r_u, r_d, r_g, r_xz, r_wv, -this->tau * this->kappa, d2, denominator);
        double alpha = step_length(affine);
        double mu_affine = (complementarity(this->x + alpha * affine.d.dx, this->w + alpha * affine.d.dw, this->z + alpha * affine.d.dz,
                                            this->v + alpha * affine.d.dv) +
                            (this->tau + alpha * affine.dtau) * (this->kappa + alpha * affine.dkappa)) / count;
        double sigma = std::min(1.0, std::pow(std::max(0.0, mu_affine) / mu, 3));

        // corrector: aim at sigma * mu, correct the second-order term
        for (int j = 0; j < n; ++j){
          r_xz(j) = sigma * mu - this->x(j) * this->z(j) - affine.d.dx(j) * affine.d.dz(j);
          r_wv(j) = this->bounded[j] ? sigma * mu - this->w(j) * this->v(j) - affine.d.dw(j) * affine.d.dv(j) : 0.0;
        }
        double r_tk = sigma * mu - this->tau * this->kappa - affine.dtau * affine.dkappa;
        Step s = embedding_direction(theta, 1.0 - sigma, r_p, r_u, r_d, r_g, r_xz, r_wv, r_tk, d2, denominator);
        if (!s.d.dx.allFinite() || !s.d.dy.allFinite() || !s.d.dz.allFinite() || !std::isfinite(s.dtau)){
          this->message = "the search direction is not finite";
          return SOPStatus::NumericalTrouble;
        }
        alpha = std::min(1.0, std::min(0.9995, std::max(0.9, 1.0 - 10.0 * mu)) * step_length(s));

        this->x += alpha * s.d.dx;
        this->w += alpha * s.d.dw;
        this->y += alpha * s.d.dy;
        this->z += alpha * s.d.dz;
        this->v += alpha * s.d.dv;
        this->tau += alpha * s.dtau;
        this->kappa += alpha * s.dkappa;
        this->iterations++;
        last_p = alpha;

        stalled = alpha < 1e-8 ? stalled + 1 : 0;
        if (stalled >= 5){
          this->message = "the steps have become too short to make progress";
          return SOPStatus::NumericalTrouble;
        }
      }
    }

    static constexpr double kRayTol = 1e-8;
    static constexpr double kRegularization = 1e-10;  // first try for delta  // relative size of the residual of an infeasibility certificate

    // Values of the model's variables from the (unscaled) x.
    std::vector<double> solution() const {
      std::vector<double> values(this->var_map.size());
      for (std::size_t j = 0; j < values.size(); ++j){
        const VarMap& map = this->var_map[j];
        double value = map.value;
        if (map.col >= 0) value += map.sign * this->x(map.col) / this->tau * this->col_scale(map.col);
        if (map.col2 >= 0) value -= this->x(map.col2) / this->tau * this->col_scale(map.col2);
        values[j] = value;
      }
      return values;
    }
};

#endif
