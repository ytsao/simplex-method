#ifndef _SOPMODEL_H_
#define _SOPMODEL_H_

#include "SOPMatrix.hpp"

class SOPModel {
private:
    // A row  sum values[k] * x_ids[k] <= rhs  of the "<=" form the simplex method works on.
    struct Row {
      std::vector<int> ids;
      std::vector<double> values;
      double rhs;
    };

    int num_rows = 0;
    int num_cols = 0;
    std::vector<SOPVariables> nonbasic;
    std::vector<SOPVariables> basic;
    SOPObjective obj;
    std::vector<SOPRange> cons;
    std::vector<Row> rows;  // collected by addLe/addGe/addEq, turned into matrices by create_basis
    bool basis_created = false;
    SOPVector b;
    SOPVector c;
    SOPMatrix A;
    SOPMatrix N;
    SOPMatrix B;
    SOPMatrix eta;
    int eta_index = -1;     // column of eta that differs from the identity
    SOPVector cost;         // objective coefficient of each original variable, as minimized
    bool maximize = false;  // the objective was given to addMax: report its value negated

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

    // c[id] = sign * (coefficient of variable id); variables without a term cost 0.
    void set_objective(SOPObjective& objective, double sign){
      int size = this->num_cols;
      for (int k = 0; k < objective.getSize(); ++k) size = std::max(size, objective.get_var(k).get_var_id() + 1);
      this->c = SOPVector::Zero(size);
      for (int k = 0; k < objective.getSize(); ++k) this->c(objective.get_var(k).get_var_id()) += sign * objective.get_coef(k);
      this->cost = this->c;
    }

protected:
public:
    SOPModel() {
    }

    // Variables must get ids 0, 1, 2, ... in the order they are created. The
    // simplex method needs lb >= 0; an upper bound below INT_MAX and a positive
    // lower bound become rows of the model in create_basis().
    SOPVariables create_nonbasic(std::string name, char type, int id, double lb, double ub){
      if (id != this->num_cols)
        throw std::invalid_argument("variable '" + name + "' has id " + std::to_string(id) + ", expected " +
                                    std::to_string(this->num_cols) + " (ids must follow creation order)");
      if (!(lb >= 0.0))
        throw std::invalid_argument("variable '" + name + "' has lower bound " + std::to_string(lb) +
                                    ", but SOPModel only supports variables with x >= 0");
      SOPVariables new_var = SOPVariables(name, type, id, lb, ub);
      this->nonbasic.push_back(new_var);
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

    // Call once all variables, the objective and the constraints are added.
    // Adds the bound rows (-x_j <= -lb_j for lb_j > 0, x_j <= ub_j for
    // ub_j < INT_MAX), builds A = [N | I] and makes the slack variables (ids
    // num_cols, num_cols + 1, ...) the starting basis.
    void create_basis(){
      if (this->basis_created) return;
      this->basis_created = true;

      for (int j = 0; j < this->num_cols; ++j){
        SOPVariables var = this->nonbasic[j];
        if (var.get_lb() > 0.0){
          this->rows.push_back(Row{{j}, {-1.0}, -var.get_lb()});
          this->num_rows++;
        }
        if (var.get_ub() < INT_MAX){
          this->rows.push_back(Row{{j}, {1.0}, var.get_ub()});
          this->num_rows++;
        }
      }

      int n = this->num_cols, m = this->num_rows;
      this->N = SOPMatrix::Zero(m, n);
      this->b = SOPVector(m);
      for (int i = 0; i < m; ++i){
        for (std::size_t k = 0; k < this->rows[i].ids.size(); ++k){
          int id = this->rows[i].ids[k];
          if (id < 0 || id >= n) throw std::invalid_argument("a constraint uses a variable the model does not have");
          this->N(i, id) += this->rows[i].values[k];
        }
        this->b(i) = this->rows[i].rhs;
      }
      this->B = SOPMatrix::Identity(m, m);
      this->A.resize(m, n + m);
      this->A << this->N, this->B;

      this->basic.clear();
      for (int i = 0; i < m; ++i)
        this->basic.push_back(SOPVariables("x" + std::to_string(n + i + 1), 'R', n + i, 0, INT_MAX));

      if (this->c.size() < n){  // variables created after the objective cost 0
        int old_size = this->c.size();
        this->c.conservativeResize(n);
        this->c.tail(n - old_size).setZero();
        this->cost = this->c;
      }
    }

    int get_num_rows(){
      return this->num_rows;
    }

    int get_num_cols(){
      return this->num_cols;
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

    // Objective coefficient (minimization form) of the variable with this id; 0 for slacks.
    double get_cost(int var_id){
      return var_id < this->cost.size() ? this->cost(var_id) : 0.0;
    }

    // Values of the original variables (by id) in the current basic solution.
    std::vector<double> get_solution(){
      std::vector<double> x(this->num_cols, 0.0);
      for (int i = 0; i < get_num_basic(); ++i){
        int id = this->basic[i].get_var_id();
        if (id < this->num_cols) x[id] = this->b(i);
      }
      return x;
    }

    // Objective value of the current basic solution, in the sense given to addMin/addMax.
    double get_objective_value(){
      std::vector<double> x = get_solution();
      double value = 0.0;
      for (int j = 0; j < this->num_cols; ++j) value += get_cost(j) * x[j];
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
