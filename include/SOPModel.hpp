#ifndef _SOPMODEL_H_
#define _SOPMODEL_H_

#include "SOPMatrix.hpp"

// The simplex method works on  min c^T y,  A y <= b,  y >= 0.  Variables may
// have any bounds: create_basis() writes each variable x_j as nonnegative
// columns y (x_j = shift_j + sum of +-y over its columns):
//   lb finite:           x = lb + y          (plus the row y <= ub - lb if ub is finite)
//   lb = -inf, ub finite: x = ub - y
//   free:                 x = y+ - y-          (two columns)
// get_solution() and get_objective_value() translate back to the variables.
// An lb <= -INT_MAX counts as -infinity, an ub >= INT_MAX as +infinity.
class SOPModel {
private:
    // A row  sum values[k] * x_ids[k] <= rhs  of the "<=" form the simplex method works on.
    struct Row {
      std::vector<int> ids;
      std::vector<double> values;
      double rhs;
    };

    int num_rows = 0;
    int num_cols = 0;  // columns y; equals num_vars until create_basis()
    int num_vars = 0;  // variables x created with create_nonbasic
    std::vector<SOPVariables> variables;           // the variables x, by id
    std::vector<double> shift;                     // per variable: x_j = shift_j + ...
    std::vector<std::vector<int>> var_columns;     // per variable: its columns
    std::vector<double> column_sign;               // per column: +1 or -1
    SOPVector var_cost;                            // per variable: objective coefficient, as minimized
    std::vector<SOPVariables> nonbasic;
    std::vector<SOPVariables> basic;
    SOPObjective obj;
    std::vector<SOPRange> cons;
    std::vector<Row> rows;  // collected by addLe/addGe/addEq, turned into matrices by create_basis
    bool basis_created = false;
    SOPVector b;
    SOPVector b0;           // right-hand sides of the rows (after the shifts), for refactor()
    SOPVector c;
    SOPMatrix A;
    SOPMatrix N;
    SOPMatrix B;
    SOPMatrix eta;
    int eta_index = -1;     // column of eta that differs from the identity
    double basis_rcond = 1.0;
    SOPVector cost;         // per column: objective coefficient, as minimized
    bool maximize = false;  // the objective was given to addMax: report its value negated
    std::vector<double> solution;  // set by set_solution (network simplex); overrides the basis
    bool has_solution = false;

    // Adds the row  sign * con <= sign * rhs.
    void add_row(SOPExpression& con, double sign, double rhs){
      Row row;
      for (int k = 0; k < con.getSize(); ++k){
        row.ids.push_back(con.get_var(k).get_var_id());
        row.values.push_back(sign * con.get_coef(k));
      }
      row.rhs = sign * rhs;
      this->rows.push_back(row);
      this->num_rows++;
    }

    SOPRange record(SOPExpression& con, double rhs, char direction, const std::string& con_name){
      SOPRange new_con = SOPRange(con.get_all_coef(), con.get_all_vars(), rhs, direction, con_name);
      this->cons.push_back(new_con);
      con.clear();
      return new_con;
    }

    // var_cost[id] = sign * (coefficient of variable id); variables without a term cost 0.
    void set_objective(SOPObjective& objective, double sign){
      int size = this->num_vars;
      for (int k = 0; k < objective.getSize(); ++k) size = std::max(size, objective.get_var(k).get_var_id() + 1);
      this->var_cost = SOPVector::Zero(size);
      for (int k = 0; k < objective.getSize(); ++k) this->var_cost(objective.get_var(k).get_var_id()) += sign * objective.get_coef(k);
      this->c = this->var_cost;
      this->cost = this->c;
    }

    static bool infinite_lb(double lb){
      return !(lb > -INT_MAX);
    }

    static bool infinite_ub(double ub){
      return !(ub < INT_MAX);
    }

    void add_column(int var_id, double sign, const std::string& name){
      int k = (int)this->column_sign.size();
      this->column_sign.push_back(sign);
      this->var_columns[var_id].push_back(k);
      this->nonbasic.push_back(SOPVariables(name, this->variables[var_id].get_type(), k, 0, INT_MAX));
    }

protected:
public:
    SOPModel() {
    }

    // Variables must get ids 0, 1, 2, ... in the order they are created.
    // lb may be negative or -infinity (-INT_MAX or below), ub +infinity (INT_MAX or above).
    SOPVariables create_nonbasic(std::string name, char type, int id, double lb, double ub){
      if (id != this->num_vars)
        throw std::invalid_argument("variable '" + name + "' has id " + std::to_string(id) + ", expected " +
                                    std::to_string(this->num_vars) + " (ids must follow creation order)");
      SOPVariables new_var = SOPVariables(name, type, id, lb, ub);
      this->variables.push_back(new_var);
      this->nonbasic.push_back(new_var);
      this->num_vars++;
      this->num_cols++;

      return new_var;
    }

    void addMax(SOPObjective _obj){
      set_objective(_obj, -1.0);
      this->maximize = true;
      _obj.clear();
    }

    void addMin(SOPObjective _obj){
      set_objective(_obj, 1.0);
      this->maximize = false;
      _obj.clear();
    }

    // con <= rhs
    SOPRange addLe(SOPExpression& con, double rhs, std::string con_name){
      add_row(con, 1.0, rhs);
      return record(con, rhs, 'L', con_name);
    }

    // con >= rhs, stored as -con <= -rhs
    SOPRange addGe(SOPExpression& con, double rhs, std::string con_name){
      add_row(con, -1.0, rhs);
      return record(con, rhs, 'G', con_name);
    }

    // con = rhs, stored as the two rows con <= rhs and -con <= -rhs
    SOPRange addEq(SOPExpression& con, double rhs, std::string con_name){
      add_row(con, 1.0, rhs);
      add_row(con, -1.0, rhs);
      return record(con, rhs, 'E', con_name);
    }

    // Call once all variables, the objective and the constraints are added
    // (SOPlpSolve::solve calls it for the primal and dual simplex method).
    // Writes the variables as nonnegative columns (see the class comment),
    // builds A = [N | I] with one row per constraint row and per two-sided
    // bound, and makes the slack variables (ids num_cols, num_cols + 1, ...)
    // the starting basis.
    void create_basis(){
      if (this->basis_created) return;
      this->basis_created = true;

      // columns
      this->nonbasic.clear();
      this->column_sign.clear();
      this->var_columns.assign(this->num_vars, std::vector<int>());
      this->shift.assign(this->num_vars, 0.0);
      std::vector<int> bounded;  // variables needing the row y <= ub - lb
      for (int j = 0; j < this->num_vars; ++j){
        SOPVariables var = this->variables[j];
        double lb = var.get_lb(), ub = var.get_ub();
        if (!infinite_lb(lb)){
          this->shift[j] = lb;
          add_column(j, 1.0, var.get_var_name());
          if (!infinite_ub(ub)) bounded.push_back(j);
        }
        else if (!infinite_ub(ub)){
          this->shift[j] = ub;
          add_column(j, -1.0, var.get_var_name());
        }
        else{
          add_column(j, 1.0, var.get_var_name() + "+");
          add_column(j, -1.0, var.get_var_name() + "-");
        }
      }
      this->num_cols = (int)this->column_sign.size();

      // rows: a^T x <= rhs  becomes  sum_j a_j sum_k sign_k y_k <= rhs - a^T shift
      int n = this->num_cols;
      int m = (int)this->rows.size() + (int)bounded.size();
      this->num_rows = m;
      this->N = SOPMatrix::Zero(m, n);
      this->b = SOPVector(m);
      for (std::size_t i = 0; i < this->rows.size(); ++i){
        double rhs = this->rows[i].rhs;
        for (std::size_t k = 0; k < this->rows[i].ids.size(); ++k){
          int j = this->rows[i].ids[k];
          if (j < 0 || j >= this->num_vars) throw std::invalid_argument("a constraint uses a variable the model does not have");
          double a = this->rows[i].values[k];
          rhs -= a * this->shift[j];
          for (int col : this->var_columns[j]) this->N(i, col) += a * this->column_sign[col];
        }
        this->b(i) = rhs;
      }
      for (std::size_t r = 0; r < bounded.size(); ++r){
        int j = bounded[r], i = (int)this->rows.size() + (int)r;
        this->N(i, this->var_columns[j][0]) = 1.0;
        this->b(i) = this->variables[j].get_ub() - this->variables[j].get_lb();
      }
      this->b0 = this->b;
      this->B = SOPMatrix::Identity(m, m);
      this->A.resize(m, n + m);
      this->A << this->N, this->B;

      this->basic.clear();
      for (int i = 0; i < m; ++i)
        this->basic.push_back(SOPVariables("x" + std::to_string(n + i + 1), 'R', n + i, 0, INT_MAX));

      // costs per column; variables created after the objective cost 0
      if (this->var_cost.size() < this->num_vars){
        int old_size = this->var_cost.size();
        this->var_cost.conservativeResize(this->num_vars);
        this->var_cost.tail(this->num_vars - old_size).setZero();
      }
      this->cost = SOPVector::Zero(n);
      for (int j = 0; j < this->num_vars; ++j)
        for (int col : this->var_columns[j]) this->cost(col) = this->column_sign[col] * this->var_cost(j);
      this->c = this->cost;
    }

    // Back to the starting basis (all slacks basic), as right after create_basis().
    void reset_basis(){
      this->basis_created = false;
      create_basis();
      this->basis_rcond = 1.0;
    }

    int get_num_rows(){
      return this->num_rows;
    }

    // Columns y of the model: after create_basis() one per variable, two for a free one.
    int get_num_cols(){
      return this->num_cols;
    }

    // Variables x created with create_nonbasic.
    int get_num_variables(){
      return this->num_vars;
    }

    // Constraints as given to addLe/addGe/addEq, in order.
    const std::vector<SOPRange>& get_constraints() const {
      return this->cons;
    }

    int get_num_constraints() const {
      return (int)this->cons.size();
    }

    // The variable with this id, with the bounds it was created with.
    SOPVariables get_variable(int id) const {
      return this->variables.at(id);
    }

    // Objective coefficient of variable id in minimization form (negated for addMax).
    double get_var_cost(int id) const {
      return id < this->var_cost.size() ? this->var_cost(id) : 0.0;
    }

    bool is_maximize() const {
      return this->maximize;
    }

    // Stores values of the variables (by id) found without the basis, as the
    // network simplex method does; get_solution() returns them from then on.
    void set_solution(const std::vector<double>& x){
      if ((int)x.size() != this->num_vars) throw std::invalid_argument("set_solution needs one value per variable");
      this->solution = x;
      this->has_solution = true;
    }

    // Back to reading the solution from the basis.
    void clear_solution(){
      this->solution.clear();
      this->has_solution = false;
    }

    int get_num_nonbasic(){
      return this->nonbasic.size();
    }

    int get_num_basic(){
      return this->basic.size();
    }

    int get_all_variables(){
      return this->nonbasic.size()+this->basic.size();
    }

    SOPVariables get_nonbasic(int position){
      return this->nonbasic[position];
    }

    SOPVariables get_basic(int position){
      return this->basic[position];
    }

    // Reduced costs z_N* of the nonbasic variables, by nonbasic position.
    const SOPVector& get_header(){
      return this->c;
    }

    // Values x_B* of the basic variables, by basic position.
    const SOPVector& get_rhs(){
      return this->b;
    }

    // [original constraint matrix | identity for the slacks], one column per variable id.
    const SOPMatrix& get_all_range(){
      return this->A;
    }

    // The inverse of the basis matrix, B^{-1}.
    const SOPMatrix& get_basis(){
      return this->B;
    }

    // Column j holds the constraint column of the nonbasic variable at position j.
    const SOPMatrix& get_N(){
      return this->N;
    }

    // Objective coefficient (minimization form) of the column with this id; 0 for slacks.
    double get_cost(int column_id){
      return column_id < this->cost.size() ? this->cost(column_id) : 0.0;
    }

    // Values of the variables x (by id): those given to set_solution, else
    // those of the current basic solution (available after create_basis()).
    std::vector<double> get_solution(){
      if (this->has_solution) return this->solution;
      std::vector<double> x(this->num_vars, 0.0);
      if (!this->basis_created) return x;
      std::vector<double> y(this->num_cols, 0.0);
      for (int i = 0; i < get_num_basic(); ++i){
        int id = this->basic[i].get_var_id();
        if (id < this->num_cols) y[id] = this->b(i);
      }
      for (int j = 0; j < this->num_vars; ++j){
        x[j] = this->shift[j];
        for (int col : this->var_columns[j]) x[j] += this->column_sign[col] * y[col];
      }
      return x;
    }

    // Objective value of the current basic solution, in the sense given to addMin/addMax.
    double get_objective_value(){
      std::vector<double> x = get_solution();
      double value = 0.0;
      for (int j = 0; j < this->num_vars; ++j) value += get_var_cost(j) * x[j];
      return this->maximize ? -value : value;
    }

    void set_header(int position, double value){
      this->c(position) = value;
    }

    void set_rhs(int position, double value){
      this->b(position) = value;
    }

    void set_N_column(int position, const SOPVector& column){
      this->N.col(position) = column;
    }

    void set_nonbasic(int position, SOPVariables var){
      this->nonbasic[position] = var;
    }

    void set_basic(int position, SOPVariables var){
      this->basic[position] = var;
    }

    void set_eta(int leaving_index, std::vector<double> delta_x_B){
      this->eta_index = leaving_index;
      this->eta.resize(this->num_rows, this->num_rows);
      this->eta.setZero();
      this->eta.diagonal().array() += 1;
      for (int i = 0; i < this->num_rows; ++i){
        double value = 0;
        if (i != leaving_index){
          value = -(delta_x_B[i] / delta_x_B[leaving_index]);
        }
        else{
          value = 1 / delta_x_B[leaving_index];
        }
        this->eta(i, leaving_index) = value;
      }
    }

    // Recomputes B^{-1} from scratch: an LU factorization (partial pivoting)
    // of the basic variables' columns of A, instead of the product of all eta
    // updates since the start, whose rounding errors pile up. Also resets
    // x_B = B^{-1} b from the original right-hand sides and N from A.
    // Returns false (changing nothing) if B is singular (a zero pivot in the
    // LU factors, or an inverse that is not finite). A small condition number
    // estimate alone is no reason: unscaled data make it small even when B is
    // well-conditioned after scaling its rows.
    bool refactor(){
      int m = this->num_rows;
      if (m == 0) return true;
      bool slack_basis = true;  // B = I, as at the start: nothing to factor
      for (int i = 0; i < m && slack_basis; ++i) slack_basis = this->basic[i].get_var_id() == this->num_cols + i;
      if (slack_basis){
        this->B = SOPMatrix::Identity(m, m);
        this->b = this->b0;
        for (int j = 0; j < (int)this->nonbasic.size(); ++j) this->N.col(j) = this->A.col(this->nonbasic[j].get_var_id());
        this->basis_rcond = 1.0;
        return true;
      }
      SOPMatrix basis(m, m);
      for (int i = 0; i < m; ++i) basis.col(i) = this->A.col(this->basic[i].get_var_id());
      Eigen::PartialPivLU<SOPMatrix> lu(basis);
      if ((lu.matrixLU().diagonal().array() == 0.0).any()) return false;
      SOPMatrix inverse = lu.inverse();
      SOPVector values = lu.solve(this->b0);
      if (!inverse.allFinite() || !values.allFinite()) return false;
      double rcond = lu.rcond();
      this->B = inverse;
      this->b = values;
      for (int j = 0; j < (int)this->nonbasic.size(); ++j) this->N.col(j) = this->A.col(this->nonbasic[j].get_var_id());
      this->basis_rcond = rcond;
      return true;
    }

    // Basis repair after refactor() found B singular: keeps a largest set of
    // linearly independent basic columns (in basis order, each tested against
    // the ones kept before it by twice-applied Gram-Schmidt with a relative
    // tolerance) and replaces each dependent one by the slack of a row they
    // leave uncovered, which then becomes basic in its place. Call refactor()
    // afterwards. Returns the number of columns replaced (0: none was found
    // dependent).
    int repair_basis(double tol = 1e-9){
      int m = this->num_rows, n = this->num_cols;
      SOPMatrix kept(m, m);  // orthonormal basis of the span of the columns kept so far
      int rank = 0;
      auto independent = [&](SOPVector v){
        double norm = v.norm();
        if (norm == 0.0 || !std::isfinite(norm)) return false;
        v /= norm;
        for (int pass = 0; pass < 2; ++pass)
          for (int k = 0; k < rank; ++k) v -= kept.col(k).dot(v) * kept.col(k);
        double rest = v.norm();
        if (rest <= tol) return false;
        kept.col(rank++) = v / rest;
        return true;
      };
      std::vector<int> dependent;  // basic positions
      for (int i = 0; i < m; ++i)
        if (!independent(this->A.col(this->basic[i].get_var_id()))) dependent.push_back(i);
      std::size_t next = 0;
      for (int j = 0; j < (int)this->nonbasic.size() && next < dependent.size(); ++j){
        int id = this->nonbasic[j].get_var_id();
        if (id < n || !independent(this->A.col(id))) continue;  // a slack is the unit column e_(id-n)
        std::swap(this->basic[dependent[next++]], this->nonbasic[j]);
      }
      return (int)next;
    }

    // Right-hand sides b of the rows  A y <= b  (after the shifts of create_basis()).
    const SOPVector& get_original_rhs() const {
      return this->b0;
    }

    // Estimated reciprocal condition number of B at the last refactor() (1 for the slack basis).
    double get_basis_rcond() const {
      return this->basis_rcond;
    }

    // B^{-1} <- eta * B^{-1}. eta is the identity except in column r, so the
    // product is B^{-1} + (eta e_r - e_r) (row r of B^{-1}): O(m^2) instead of O(m^3).
    void update_basis(){
      int r = this->eta_index;
      SOPVector column = this->eta.col(r);
      column(r) -= 1.0;
      SOPVector row = this->B.row(r).transpose();
      this->B.noalias() += column * row.transpose();
    }

    void clear();
};

class SOPSolver {
private:
protected:
public:
    SOPSolver() {
    }

    bool solve(SOPModel model, int algorithm){
      return true;
    }
};

#endif
