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

// Badly scaled LPs (coefficients from 0.001 to 9000). On the first one the
// basis turns singular after 16 pivots (a pivot on an element that is 0 in
// exact arithmetic): the basis is repaired and the solve goes on to the
// right answer, unbounded (without the repair it stops with NumericalTrouble).
static void test_badly_scaled(){
  const char* singular =
      "Minimize\n obj: 2 x0 - 1 x1 + 6 x2 + 5 x3 + 7 x4 - 2 x5 + 7 x6 + 6 x7 + 2 x8 + 3 x9 - 9 x10 + 6 x11 + 9 x12\n"
      "Subject To\n"
      " r0: -200 x1 - 80 x4 + 8 x5 - 500 x10 >= 8\n"
      " r1: 20 x0 - 20 x2 + 0.8 x3 - 300 x7 - 8000 x9 + 9000 x10 - 0.02 x12 >= 4\n"
      " r2: -7000 x0 - 3 x1 - 0.006 x2 + 2000 x3 - 0.08 x5 + 0.002 x8 + 200 x9 >= -7\n"
      " r3: 5 x1 - 8 x2 + 6000 x3 - 30 x4 - 0.005 x6 - 0.003 x7 + 0.7 x8 - 0.01 x9 - 0.02 x11 - 3 x12 >= 4\n"
      " r4: -500 x0 - 4 x6 - 3000 x7 - 900 x11 + 0.07 x12 = -2\n"
      " r5: 0.5 x2 - 0.003 x3 + 6000 x5 - 0.2 x7 + 4 x10 + 6000 x11 >= 20\n"
      " r6: -1 x3 + 1 x4 - 2 x5 + 5000 x7 + 0.001 x8 - 0.01 x9 - 800 x10 <= -2\n"
      " r7: 800 x0 - 0.3 x1 + 4000 x6 - 90 x7 - 0.009 x9 - 5000 x11 + 9 x12 <= -10\n"
      " r8: -7000 x0 + 9 x1 - 200 x2 - 4000 x4 - 0.09 x5 + 2 x7 + 1000 x8 + 0.5 x10 + 5 x12 >= 18\n"
      "End\n";
  const char* optimal =  // optimum from SCIP
      "Maximize\n obj: -4 x0 - 7 x1 + 0 x2 - 9 x3 - 5 x4 - 3 x5 + 0 x6 + 6 x7 + 8 x8 - 7 x9 - 2 x10 + 1 x11\n"
      "Subject To\n"
      " r0: 0.07 x0 - 7000 x2 + 60 x4 + 0.09 x6 + 10 x7 - 0.03 x9 - 60 x11 = -10\n"
      " r1: 5 x0 + 0.002 x1 - 0.02 x4 - 2000 x7 - 0.03 x9 + 0.8 x10 - 0.3 x11 = -1\n"
      " r2: -0.08 x3 + 0.09 x4 - 0.5 x8 - 0.02 x10 + 900 x11 = -18\n"
      " r3: -3000 x0 + 0.001 x1 - 0.005 x2 - 0.006 x6 - 0.4 x7 - 20 x8 + 0.9 x10 = 17\n"
      "End\n";
  for (int algorithm : {1, 2}){
    CHECK(solve_lp(singular, algorithm).status == SOPStatus::Unbounded);
    Result r = solve_lp(optimal, algorithm);
    CHECK(r.status == SOPStatus::Optimal);
    CHECK(std::fabs(r.objective - (-716.8396222194689)) <= 1e-7 * 716.84);
  }
}

// Refactoring B^{-1} after every pivot (instead of every max(100, rows/4))
// must not change the answers.
static void test_refactor_every_pivot(){
  const char* lps[] = {
      kExample,
      "Maximize\n obj: 3 x1 + 2 x2\nSubject To\n c1: x1 + x2 <= 4\n c2: x1 + 3 x2 <= 6\n c3: x1 <= 3\nEnd\n",
      "Minimize\n obj: x1 + x2\nSubject To\n c1: x1 + x2 >= 2\n c2: x1 - x2 = 0\nEnd\n",
  };
  for (const char* lp : lps)
    for (int algorithm : {1, 2}){
      Result usual = solve_lp(lp, algorithm);
      SOPModel model;
      SOPModelBuilder::build(SOPReader::parse_lp(lp), model);
      SOPlpSolve solver;
      solver.set_refactor_every(1);
      CHECK(solver.solve(model, algorithm) == usual.status);
      CHECK(near(model.get_objective_value(), usual.objective));
      CHECK(solver.get_refactorizations() >= solver.get_iterations());
    }
}

// A singular starting basis (x1 and x2 basic, with parallel columns) is
// repaired: one of them is swapped for a slack.
static void test_basis_repair(){
  const char* lp = "Maximize\n obj: x1 + x2\nSubject To\n c1: x1 + x2 <= 4\n c2: 2 x1 + 2 x2 <= 8\nEnd\n";
  auto singular_basis = [&](SOPModel& model){
    SOPModelBuilder::build(SOPReader::parse_lp(lp), model);
    model.create_basis();
    for (int i = 0; i < 2; ++i){  // swap slack i and x_(i+1)
      SOPVariables slack = model.get_basic(i), x = model.get_nonbasic(i);
      model.set_basic(i, x);
      model.set_nonbasic(i, slack);
    }
  };
  SOPModel model;
  singular_basis(model);
  CHECK(!model.refactor());
  CHECK(model.repair_basis() == 1);
  CHECK(model.refactor());

  // and solve() does the same when it is given a singular basis
  SOPModel model2;
  singular_basis(model2);
  SOPlpSolve solver;
  CHECK(solver.solve(model2, 1) == SOPStatus::Optimal);
  CHECK(near(model2.get_objective_value(), 4.0));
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
  test_badly_scaled();
  test_refactor_every_pivot();
  test_basis_repair();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
