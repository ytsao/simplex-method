// Tests for the primal and dual simplex method (include/SOPlpsolver.hpp) on
// small LPs with known answers. Run with ctest, or directly: ./test_simplex

#include "SOPModelBuilder.hpp"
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

struct Result {
  SOPStatus status;
  double objective;
  std::vector<double> x;
  SOPVector reduced_costs;
};

static Result solve_lp(const std::string& lp, int algorithm, size_t iteration_limit = 100000, int bland_after = 50){
  SOPModel model;
  SOPModelBuilder::build(SOPReader::parse_lp(lp), model);
  SOPlpSolve solver;
  solver.set_iteration_limit(iteration_limit);
  solver.set_bland_after(bland_after);
  Result r;
  r.status = solver.solve(model, algorithm);
  r.objective = model.get_objective_value();
  r.x = model.get_solution();
  r.reduced_costs = model.get_header();
  return r;
}

// main.cpp's example: max -2 x1 - x2 with optimum x = (0.6, 1.2). The start
// x = 0 is infeasible (b < 0) but dual feasible (c >= 0): dual simplex starts
// right away, primal simplex needs Phase 1.
static const char* kExample =
    "Maximize\n obj: -2 x1 - x2\nSubject To\n"
    " c1: -3 x1 - x2 <= -3\n c2: -4 x1 - 3 x2 <= -6\n c3: -x1 - 2 x2 <= -3\nEnd\n";

static void test_example(){
  for (int algorithm : {1, 2}){
    Result r = solve_lp(kExample, algorithm);
    CHECK(r.status == SOPStatus::Optimal);
    CHECK(near(r.objective, -2.4));
    CHECK(near(r.x[0], 0.6) && near(r.x[1], 1.2));
  }
  // Duals of c1 and c2 (the nonbasic slacks): 3 y1 + 4 y2 = 2, y1 + 3 y2 = 1.
  Result r = solve_lp(kExample, 2);
  CHECK(near(r.reduced_costs(0), 0.4) && near(r.reduced_costs(1), 0.2));
}

static void test_primal_feasible_start(){
  const char* lp = "Maximize\n obj: 3 x1 + 2 x2\nSubject To\n c1: x1 + x2 <= 4\n c2: x1 + 3 x2 <= 6\n c3: x1 <= 3\nEnd\n";
  for (int algorithm : {1, 2}){
    Result r = solve_lp(lp, algorithm);
    CHECK(r.status == SOPStatus::Optimal);
    CHECK(near(r.objective, 11.0));
    CHECK(near(r.x[0], 3.0) && near(r.x[1], 1.0));
  }
}

static void test_equality_and_bounds(){
  // x + y = 4 and x <= 3: minimizing 2x + 3y = 12 - x puts x at 3.
  const char* lp = "Minimize\n obj: 2 x + 3 y\nSubject To\n e: x + y = 4\n g: x - y >= 1\nBounds\n x <= 3\nEnd\n";
  for (int algorithm : {1, 2}){
    Result r = solve_lp(lp, algorithm);
    CHECK(r.status == SOPStatus::Optimal);
    CHECK(near(r.objective, 9.0));
    CHECK(near(r.x[0], 3.0) && near(r.x[1], 1.0));
  }
}

static void test_unbounded_and_infeasible(){
  const char* unbounded = "Maximize\n obj: x1\nSubject To\n c1: -x1 + x2 <= 1\nEnd\n";
  const char* infeasible = "Minimize\n obj: x1 + x2\nSubject To\n c1: x1 + x2 <= -1\nEnd\n";
  const char* infeasible2 = "Minimize\n obj: x\nSubject To\n a: x + y >= 5\n b: x + y <= 3\nEnd\n";
  for (int algorithm : {1, 2}){
    CHECK(solve_lp(unbounded, algorithm).status == SOPStatus::Unbounded);
    CHECK(solve_lp(infeasible, algorithm).status == SOPStatus::Infeasible);
    CHECK(solve_lp(infeasible2, algorithm).status == SOPStatus::Infeasible);
  }
}

static void test_degenerate(){
  // b has zeros: the start is degenerate, and zero reduced costs/values are optimal.
  const char* lp = "Maximize\n obj: x1 + x2\nSubject To\n c1: x1 - x2 <= 0\n c2: x2 <= 3\nEnd\n";
  for (int algorithm : {1, 2}){
    Result r = solve_lp(lp, algorithm);
    CHECK(r.status == SOPStatus::Optimal && near(r.objective, 6.0));
  }
  // Beale's example, on which Dantzig's rule with smallest-index tie-breaking
  // cycles; optimum -5/4.
  const char* beale =
      "Minimize\n obj: -0.75 x4 + 20 x5 - 0.5 x6 + 6 x7\nSubject To\n"
      " c1: 0.25 x4 - 8 x5 - x6 + 9 x7 <= 0\n c2: 0.5 x4 - 12 x5 - 0.5 x6 + 3 x7 <= 0\n c3: x6 <= 1\nEnd\n";
  for (int algorithm : {1, 2}){
    Result r = solve_lp(beale, algorithm);
    CHECK(r.status == SOPStatus::Optimal && near(r.objective, -1.25));
  }
}

// Bland's rule normally only takes over after many degenerate pivots; force it
// from the first pivot so its code path is tested too.
static void test_bland_rule(){
  const char* lps[] = {
      kExample,
      "Maximize\n obj: 3 x1 + 2 x2\nSubject To\n c1: x1 + x2 <= 4\n c2: x1 + 3 x2 <= 6\n c3: x1 <= 3\nEnd\n",
      "Minimize\n obj: 2 x + 3 y\nSubject To\n e: x + y = 4\n g: x - y >= 1\nBounds\n x <= 3\nEnd\n",
  };
  double optimum[] = {-2.4, 11.0, 9.0};
  for (int k = 0; k < 3; ++k)
    for (int algorithm : {1, 2}){
      Result r = solve_lp(lps[k], algorithm, 100000, 0);
      CHECK(r.status == SOPStatus::Optimal && near(r.objective, optimum[k]));
    }
  CHECK(solve_lp("Maximize\n obj: x1\nSubject To\n c1: -x1 + x2 <= 1\nEnd\n", 1, 100000, 0).status == SOPStatus::Unbounded);
}

static void test_iteration_limit(){
  const char* lp = "Maximize\n obj: 3 x1 + 2 x2\nSubject To\n c1: x1 + x2 <= 4\n c2: x1 + 3 x2 <= 6\n c3: x1 <= 3\nEnd\n";
  CHECK(solve_lp(lp, 1, 1).status == SOPStatus::IterationLimit);
}

static void test_hand_built_model(){
  // The model built by hand in main.cpp, with addMax.
  SOPModel model;
  SOPExpression expr;
  SOPVariables x1 = model.create_nonbasic("x1", 'F', 0, 0, INT_MAX);
  SOPVariables x2 = model.create_nonbasic("x2", 'F', 1, 0, INT_MAX);
  SOPObjective obj;
  obj.addTerm(-2, x1);
  obj.addTerm(-1, x2);
  model.addMax(obj);
  expr.addTerm(-3, x1); expr.addTerm(-1, x2); model.addLe(expr, -3, "cons1");
  expr.addTerm(-4, x1); expr.addTerm(-3, x2); model.addLe(expr, -6, "cons2");
  expr.addTerm(-1, x1); expr.addTerm(-2, x2); model.addLe(expr, -3, "cons3");
  model.create_basis();

  SOPlpSolve solver;
  CHECK(solver.solve(model, 2) == SOPStatus::Optimal);
  CHECK(solver.get_iterations() == 2);
  CHECK(near(model.get_objective_value(), -2.4));
}

int main(){
  test_example();
  test_primal_feasible_start();
  test_equality_and_bounds();
  test_unbounded_and_infeasible();
  test_degenerate();
  test_bland_rule();
  test_iteration_limit();
  test_hand_built_model();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
