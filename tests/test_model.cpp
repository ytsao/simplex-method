// Tests for building an SOPModel by hand (include/SOPModel.hpp,
// include/SOPMatrix.hpp) and solving it. Run with ctest, or: ./test_model

#include "SOPlpsolver.hpp"

static int failures = 0;
static int checks = 0;

#define CHECK(cond)                                                                    \
  do {                                                                                 \
    ++checks;                                                                          \
    if (!(cond)) {                                                                     \
      ++failures;                                                                      \
      std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond << std::endl; \
    }                                                                                  \
  } while (0)

static bool near(double a, double b){
  return std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b));
}

static SOPStatus solve(SOPModel& model, int algorithm){
  model.create_basis();
  SOPlpSolve solver;
  return solver.solve(model, algorithm);
}

// min x  s.t.  x >= 2
static void test_add_ge(){
  for (int algorithm : {1, 2}){
    SOPModel model;
    SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
    SOPObjective obj;
    obj.addTerm(1, x);
    model.addMin(obj);
    SOPExpression expr;
    expr.addTerm(1, x);
    model.addGe(expr, 2, "c");
    CHECK(solve(model, algorithm) == SOPStatus::Optimal);
    CHECK(near(model.get_objective_value(), 2.0));
  }
}

// min 2x + 3y  s.t.  x + y = 4,  x <= 3   ->  x = 3, y = 1, objective 9
static void test_add_eq(){
  for (int algorithm : {1, 2}){
    SOPModel model;
    SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
    SOPVariables y = model.create_nonbasic("y", 'R', 1, 0, INT_MAX);
    SOPObjective obj;
    obj.addTerm(2, x);
    obj.addTerm(3, y);
    model.addMin(obj);
    SOPExpression expr;
    expr.addTerm(1, x);
    expr.addTerm(1, y);
    model.addEq(expr, 4, "e");
    expr.addTerm(1, x);
    model.addLe(expr, 3, "u");
    CHECK(solve(model, algorithm) == SOPStatus::Optimal);
    std::vector<double> sol = model.get_solution();
    CHECK(near(model.get_objective_value(), 9.0));
    CHECK(near(sol[0], 3.0) && near(sol[1], 1.0));
  }
  // An equality that cannot hold: x + y = -1 with x, y >= 0.
  SOPModel model;
  SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
  SOPVariables y = model.create_nonbasic("y", 'R', 1, 0, INT_MAX);
  SOPObjective obj;
  obj.addTerm(1, x);
  model.addMin(obj);
  SOPExpression expr;
  expr.addTerm(1, x);
  expr.addTerm(1, y);
  model.addEq(expr, -1, "e");
  CHECK(solve(model, 1) == SOPStatus::Infeasible);
}

// Objective terms given out of variable order, or only for some variables.
static void test_objective_order(){
  SOPModel model;
  SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
  SOPVariables y = model.create_nonbasic("y", 'R', 1, 0, INT_MAX);
  SOPVariables z = model.create_nonbasic("z", 'R', 2, 0, INT_MAX);
  SOPObjective obj;
  obj.addTerm(5, z);
  obj.addTerm(1, x);  // y has no term: cost 0
  model.addMin(obj);
  CHECK(model.get_header().size() == 3);
  CHECK(model.get_header()(0) == 1.0 && model.get_header()(1) == 0.0 && model.get_header()(2) == 5.0);

  // min x + 5z  s.t.  x + z >= 2  ->  x = 2, objective 2
  SOPExpression expr;
  expr.addTerm(1, x);
  expr.addTerm(1, z);
  model.addGe(expr, 2, "c");
  CHECK(solve(model, 2) == SOPStatus::Optimal);
  CHECK(near(model.get_objective_value(), 2.0));
}

// A variable created after a constraint, and the objective before it exists.
static void test_variable_after_constraint(){
  SOPModel model;
  SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
  SOPExpression expr;
  expr.addTerm(1, x);
  model.addLe(expr, 4, "c1");           // x <= 4
  SOPVariables y = model.create_nonbasic("y", 'R', 1, 0, INT_MAX);
  expr.addTerm(1, x);
  expr.addTerm(1, y);
  model.addLe(expr, 6, "c2");           // x + y <= 6
  SOPObjective obj;
  obj.addTerm(-1, x);
  obj.addTerm(-2, y);
  model.addMin(obj);                    // min -x - 2y  ->  x = 0, y = 6, objective -12
  CHECK(solve(model, 1) == SOPStatus::Optimal);
  CHECK(model.get_N()(0, 1) == 0.0);    // c1 has no y term
  CHECK(near(model.get_objective_value(), -12.0));
  for (int i = 0; i < model.get_num_rows(); ++i)  // slack ids follow the variables
    CHECK(model.get_basic(i).get_var_id() >= 2 || model.get_basic(i).get_var_id() == 1);
}

// Bounds given to create_nonbasic are kept and enforced.
static void test_bounds(){
  SOPVariables v("v", 'R', 0, 1.5, 7.0);
  CHECK(v.get_lb() == 1.5 && v.get_ub() == 7.0);

  // max x + y  with 1 <= x <= 3, 0 <= y <= 2, x + y >= 1  ->  objective 5
  // min x + y  with the same bounds                       ->  objective 1
  for (bool maximize : {true, false}){
    SOPModel model;
    SOPVariables x = model.create_nonbasic("x", 'R', 0, 1, 3);
    SOPVariables y = model.create_nonbasic("y", 'R', 1, 0, 2);
    SOPObjective obj;
    obj.addTerm(1, x);
    obj.addTerm(1, y);
    if (maximize) model.addMax(obj);
    else model.addMin(obj);
    SOPExpression expr;
    expr.addTerm(1, x);
    expr.addTerm(1, y);
    model.addGe(expr, 1, "c");
    CHECK(solve(model, 1) == SOPStatus::Optimal);
    CHECK(near(model.get_objective_value(), maximize ? 5.0 : 1.0));
  }
}

static void test_expression_helpers(){
  SOPVariables vars[3] = {SOPVariables("a", 'R', 0), SOPVariables("b", 'R', 1), SOPVariables("c", 'R', 2)};
  double coefs[3] = {1.5, -2.0, 4.0};
  SOPExpression expr;
  expr.addTerms(coefs, vars, 3);
  CHECK(expr.getSize() == 3);
  CHECK(expr.get_coef(1) == -2.0 && expr.get_var(2).get_var_name() == "c");

  SOPModel model;
  SOPVariables x = model.create_nonbasic("x", 'R', 0, 0, INT_MAX);
  SOPExpression e;
  e.addTerm(3, x);
  SOPRange range = model.addLe(e, 4, "c");
  CHECK(range.getSize() == 1 && range.get_coef(0) == 3.0);
  CHECK(range.get_rhs() == 4.0 && range.get_direction() == 'L' && range.get_name() == "c");
}

static const double INF_UB = INT_MAX;
static const double INF_LB = -std::numeric_limits<double>::infinity();

// Builds  min/max obj^T x  s.t. rows (coefs . x  sense  rhs),  lb <= x <= ub  and solves it.
struct TestRow { std::vector<double> coefs; char sense; double rhs; };
static SOPStatus solve_bounded(bool maximize, const std::vector<double>& obj, const std::vector<double>& lb,
                               const std::vector<double>& ub, const std::vector<TestRow>& rows, int algorithm,
                               std::vector<double>* x = nullptr, double* objective = nullptr){
  SOPModel model;
  std::vector<SOPVariables> vars;
  for (std::size_t j = 0; j < obj.size(); ++j)
    vars.push_back(model.create_nonbasic("x" + std::to_string(j), 'R', (int)j, lb[j], ub[j]));
  SOPObjective o;
  for (std::size_t j = 0; j < obj.size(); ++j) o.addTerm(obj[j], vars[j]);
  if (maximize) model.addMax(o);
  else model.addMin(o);
  for (const TestRow& row : rows){
    SOPExpression e;
    for (std::size_t j = 0; j < row.coefs.size(); ++j)
      if (row.coefs[j] != 0) e.addTerm(row.coefs[j], vars[j]);
    if (row.sense == 'L') model.addLe(e, row.rhs, "r");
    else if (row.sense == 'G') model.addGe(e, row.rhs, "r");
    else model.addEq(e, row.rhs, "r");
  }
  SOPStatus status = solve(model, algorithm);
  if (x) *x = model.get_solution();
  if (objective) *objective = model.get_objective_value();
  return status;
}

// Variables with negative, infinite or shifted domains.
static void test_negative_domains(){
  for (int algorithm : {1, 2}){
    std::vector<double> x;
    double objective;

    // min x with x >= -5
    CHECK(solve_bounded(false, {1}, {-5}, {INF_UB}, {}, algorithm, &x, &objective) == SOPStatus::Optimal);
    CHECK(near(x[0], -5.0) && near(objective, -5.0));

    // max x + y,  -5 <= x <= -1,  y >= -3,  x + 2y <= 1  ->  x = -1, y = 1, objective 0
    CHECK(solve_bounded(true, {1, 1}, {-5, -3}, {-1, INF_UB}, {{{1, 2}, 'L', 1}}, algorithm, &x, &objective) == SOPStatus::Optimal);
    CHECK(near(x[0], -1.0) && near(x[1], 1.0) && near(objective, 0.0));

    // x <= 4 and no lower bound: max x = 4, min x is unbounded
    CHECK(solve_bounded(true, {1}, {INF_LB}, {4}, {}, algorithm, &x, &objective) == SOPStatus::Optimal);
    CHECK(near(x[0], 4.0) && near(objective, 4.0));
    CHECK(solve_bounded(false, {1}, {INF_LB}, {4}, {}, algorithm) == SOPStatus::Unbounded);

    // free x, -2 <= y <= 3:  min 2x - y,  x + y >= 1,  x - y <= 2  ->  x = -2, y = 3, objective -7
    CHECK(solve_bounded(false, {2, -1}, {INF_LB, -2}, {INF_UB, 3}, {{{1, 1}, 'G', 1}, {{1, -1}, 'L', 2}}, algorithm, &x, &objective)
          == SOPStatus::Optimal);
    CHECK(near(x[0], -2.0) && near(x[1], 3.0) && near(objective, -7.0));

    // free x: max x with x <= 7 as a constraint; min x is unbounded
    CHECK(solve_bounded(true, {1}, {INF_LB}, {INF_UB}, {{{1}, 'L', 7}}, algorithm, &x, &objective) == SOPStatus::Optimal);
    CHECK(near(x[0], 7.0));
    CHECK(solve_bounded(false, {1}, {INF_LB}, {INF_UB}, {{{1}, 'L', 7}}, algorithm) == SOPStatus::Unbounded);

    // free x and y with x + y = -4, x - y = 2  ->  x = -1, y = -3
    CHECK(solve_bounded(false, {0, 0}, {INF_LB, INF_LB}, {INF_UB, INF_UB}, {{{1, 1}, 'E', -4}, {{1, -1}, 'E', 2}}, algorithm, &x)
          == SOPStatus::Optimal);
    CHECK(near(x[0], -1.0) && near(x[1], -3.0));

    // -1 <= x <= 1 cannot satisfy x >= 3; lb > ub is infeasible too
    CHECK(solve_bounded(false, {1}, {-1}, {1}, {{{1}, 'G', 3}}, algorithm) == SOPStatus::Infeasible);
    CHECK(solve_bounded(false, {1}, {2}, {1}, {}, algorithm) == SOPStatus::Infeasible);
  }
}

int main(){
  test_add_ge();
  test_add_eq();
  test_objective_order();
  test_variable_after_constraint();
  test_bounds();
  test_expression_helpers();
  test_negative_domains();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
