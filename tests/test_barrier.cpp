// Tests for the barrier (interior point) method: include/SOPBarrier.hpp and
// solve(model, 4). Run with ctest, or: ./test_barrier

#include "SOPlpsolver.hpp"
#include "SOPParser.hpp"
#include "SOPModelBuilder.hpp"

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

// The barrier stops at relative accuracy 1e-8, so compare with some slack.
static bool near(double a, double b, double tol = 1e-6){
  return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b));
}

struct Result {
  SOPStatus status;
  double objective;
  std::vector<double> x;
  std::string message;
};

static Result solve_lp(const std::string& lp, int algorithm = 4){
  SOPProblem problem = SOPReader::parse_lp(lp);
  SOPModel model;
  SOPModelBuilder::build(problem, model);
  SOPlpSolve solver;
  Result r;
  r.status = solver.solve(model, algorithm);
  r.objective = model.get_objective_value() + problem.objective_offset;
  r.x = model.get_solution();
  r.message = solver.get_message();
  return r;
}

// Largest violation of the problem's bounds and constraints at x.
static double violation(const std::string& lp, const std::vector<double>& x){
  SOPProblem p = SOPReader::parse_lp(lp);
  double worst = 0.0;
  for (int j = 0; j < p.num_variables(); ++j) worst = std::max({worst, p.variables[j].lb - x[j], x[j] - p.variables[j].ub});
  for (const auto& con : p.constraints){
    double a = 0.0;
    for (std::size_t k = 0; k < con.indices.size(); ++k) a += con.values[k] * x[con.indices[k]];
    worst = std::max({worst, a - con.rhs, con.lhs - a});
  }
  return worst;
}

static void test_small_optima(){
  // main.cpp's example: max -2 x1 - x2, optimum -2.4 at (0.6, 1.2)
  std::string lp = "Maximize\n obj: -2 x1 - x2\nSubject To\n c1: -3 x1 - x2 <= -3\n c2: -4 x1 - 3 x2 <= -6\n"
                   " c3: -x1 - 2 x2 <= -3\nEnd\n";
  Result r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal);
  CHECK(near(r.objective, -2.4) && near(r.x[0], 0.6) && near(r.x[1], 1.2));

  // Chvatal's textbook example: max 5x + 4y + 3z, optimum 13
  lp = "Maximize\n obj: 5 x + 4 y + 3 z\nSubject To\n c1: 2 x + 3 y + z <= 5\n c2: 4 x + y + 2 z <= 11\n"
       " c3: 3 x + 4 y + 2 z <= 8\nEnd\n";
  r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, 13));
  CHECK(violation(lp, r.x) < 1e-6);

  // Every kind of domain: fixed, free, upper bound only, negative range, shifted.
  lp = "Minimize\n obj: a + 2 b - c + d - 3 e\nSubject To\n r1: a + b + c + d + e = 4\n r2: a - c >= -6\n"
       " r3: -3 <= b + d <= 7\nBounds\n a = 1\n b free\n -inf <= c <= 2\n -5 <= d <= -1\n 2 <= e <= 3\nEnd\n";
  Result barrier = solve_lp(lp), primal = solve_lp(lp, 1);
  CHECK(barrier.status == SOPStatus::Optimal && primal.status == SOPStatus::Optimal);
  CHECK(near(barrier.objective, primal.objective));
  CHECK(violation(lp, barrier.x) < 1e-6);

  // A face of optima: the barrier lands inside it (not at a vertex), with the right value.
  lp = "Maximize\n obj: x + y\nSubject To\n c: x + y <= 4\nBounds\n x <= 3\n y <= 3\nEnd\n";
  r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, 4) && near(r.x[0] + r.x[1], 4));
  CHECK(r.x[0] > 0.9 && r.x[1] > 0.9);  // the analytic center of the face is (2, 2)
}

static void test_special_structure(){
  // Duplicate and dependent equality rows (A without full row rank).
  std::string lp = "Minimize\n obj: x + 2 y + 3 z\nSubject To\n r1: x + y + z = 6\n r2: x + y + z = 6\n"
                   " r3: 2 x + 2 y + 2 z = 12\n r4: x - y >= 1\nEnd\n";
  Result r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, 6));

  // Rows whose variables are all fixed: checked, then dropped. 0 x >= -1 is empty.
  lp = "Minimize\n obj: x + y\nSubject To\n r1: x + y >= 2\n r2: y <= 5\n r3: 0 x >= -1\nBounds\n y = 1\nEnd\n";
  r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, 2) && near(r.x[0], 1));

  // Nothing left to solve: every variable fixed.
  lp = "Minimize\n obj: 3 x - y\nSubject To\n r: x + y <= 10\nBounds\n x = 2\n y = 4\nEnd\n";
  r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, 2));

  // No constraints at all: each variable goes to its cheaper bound.
  lp = "Minimize\n obj: x - y\nBounds\n -1 <= x <= 1\n -2 <= y <= 3\nEnd\n";
  r = solve_lp(lp);
  CHECK(r.status == SOPStatus::Optimal && near(r.objective, -4));
}

static void test_infeasible_and_unbounded(){
  Result r = solve_lp("Minimize\n obj: x\nSubject To\n r1: x + y >= 5\n r2: x + y <= 3\nEnd\n");
  CHECK(r.status == SOPStatus::Infeasible);

  // Inconsistent dependent equalities: x1 = 3 makes r0 and r7 disagree on x0.
  r = solve_lp("Maximize\n obj: x0 - 5 x1 - 3 x2\nSubject To\n r0: -5 x0 - 6 x1 = 10\n r1: -9 x0 + 5 x1 + 9 x2 <= -20\n"
               " r3: -5 x1 = -15\n r5: 3 x0 >= 2\n r7: 4 x0 + 4 x1 = 6\nBounds\n x0 <= 14\n x2 <= 22\nEnd\n");
  CHECK(r.status == SOPStatus::Infeasible);

  // Bounds that cannot hold together with a constraint.
  r = solve_lp("Minimize\n obj: x + y\nSubject To\n r: x + y >= 5\nBounds\n x <= 2\n y <= 2\nEnd\n");
  CHECK(r.status == SOPStatus::Infeasible);

  // An empty row that excludes 0.
  r = solve_lp("Minimize\n obj: x\nSubject To\n r: 0 x >= 1\nEnd\n");
  CHECK(r.status == SOPStatus::Infeasible && !r.message.empty());

  r = solve_lp("Maximize\n obj: x + y\nSubject To\n r: x - y <= 1\nEnd\n");
  CHECK(r.status == SOPStatus::Unbounded);
  r = solve_lp("Minimize\n obj: x\nSubject To\n r: x - y = 1\nBounds\n x free\n y free\nEnd\n");
  CHECK(r.status == SOPStatus::Unbounded);

  // A primal ray exists (x can grow at a profit) but the constraints contradict:
  // the feasibility run says infeasible, not unbounded.
  r = solve_lp("Maximize\n obj: x\nSubject To\n r1: y >= 3\n r2: y <= 1\nEnd\n");
  CHECK(r.status == SOPStatus::Infeasible);
}

static void test_iteration_limit_and_log(){
  SOPProblem p = SOPReader::parse_lp("Maximize\n obj: 5 x + 4 y + 3 z\nSubject To\n c1: 2 x + 3 y + z <= 5\n"
                                     " c2: 4 x + y + 2 z <= 11\n c3: 3 x + 4 y + 2 z <= 8\nEnd\n");
  SOPModel model;
  SOPModelBuilder::build(p, model);
  SOPlpSolve solver;
  solver.set_iteration_limit(2);
  std::ostringstream log;
  solver.set_log(&log);
  CHECK(solver.solve(model, 4) == SOPStatus::IterationLimit && solver.get_iterations() == 2);
  CHECK(log.str().find("primal obj") != std::string::npos);
}

// " + 3 x0" or " - 3 x0"
static std::string term(double coef, const std::string& name){
  std::ostringstream out;
  out << (coef < 0 ? " - " : " + ") << std::fabs(coef) << " " << name;
  return out.str();
}

// Random LPs with mixed rows and domains, compared with primal simplex.
static void test_random_against_simplex(){
  std::mt19937 rng(2024);
  auto uniform = [&](int lo, int hi){ return std::uniform_int_distribution<int>(lo, hi)(rng); };
  int agree = 0, compared = 0;
  for (int round = 0; round < 200; ++round){
    int m = uniform(1, 8), n = uniform(1, 8);
    std::ostringstream lp;
    lp << (uniform(0, 1) ? "Minimize" : "Maximize") << "\n obj:";
    for (int j = 0; j < n; ++j) lp << term(uniform(-9, 9), "x" + std::to_string(j));
    lp << "\nSubject To\n";
    for (int i = 0; i < m; ++i){
      lp << " r" << i << ":";
      bool any = false;
      for (int j = 0; j < n; ++j)
        if (uniform(0, 1)){
          lp << term(uniform(-9, 9), "x" + std::to_string(j));
          any = true;
        }
      if (!any) lp << " + 1 x0";
      const char* sense[] = {" <= ", " >= ", " = "};
      lp << sense[uniform(0, 2)] << uniform(-20, 20) << "\n";
    }
    lp << "Bounds\n";
    for (int j = 0; j < n; ++j){
      int kind = uniform(0, 6), lo = uniform(-10, 5);
      std::string x = "x" + std::to_string(j);
      if (kind == 1) lp << " " << x << " free\n";
      else if (kind == 2) lp << " -inf <= " << x << " <= " << uniform(-10, 10) << "\n";
      else if (kind == 3) lp << " " << lo << " <= " << x << " <= " << lo + uniform(0, 10) << "\n";
      else if (kind == 4) lp << " " << x << " >= " << -uniform(1, 10) << "\n";
      else if (kind == 5) lp << " " << x << " = " << uniform(-5, 5) << "\n";
    }
    lp << "End\n";

    Result barrier = solve_lp(lp.str()), primal = solve_lp(lp.str(), 1);
    bool same = barrier.status == primal.status;
    if (same) ++agree;
    else std::cerr << "round " << round << ": barrier " << sop_status_name(barrier.status) << ", primal "
                   << sop_status_name(primal.status) << "\n" << lp.str();
    CHECK(same);
    if (same && barrier.status == SOPStatus::Optimal){
      ++compared;
      CHECK(near(barrier.objective, primal.objective));
      CHECK(violation(lp.str(), barrier.x) < 1e-6);
    }
  }
  std::cout << "random: " << agree << "/200 statuses agree, " << compared << " optima compared" << std::endl;
}

int main(){
  test_small_optima();
  test_special_structure();
  test_infeasible_and_unbounded();
  test_iteration_limit_and_log();
  test_random_against_simplex();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
