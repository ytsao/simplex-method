// Tests for the network simplex method (include/SOPNetwork.hpp) and for
// solve(model, 3). Run with ctest, or: ./test_network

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

static bool near(double a, double b, double tol = 1e-7){
  return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b));
}

static const double INF = SOPNetwork::INF;

// Flow conservation, bounds and optimality (reduced costs vs. bounds) of a solved network.
static bool certified(const SOPNetwork& net, const SOPNetworkSimplex& solver){
  const double tol = 1e-7;
  std::vector<double> balance(net.num_nodes(), 0.0);
  double cost = 0.0;
  for (int a = 0; a < net.num_arcs(); ++a){
    const SOPNetwork::Arc& arc = net.get_arc(a);
    double x = solver.get_flow(a);
    if (x < arc.lower - tol || x > arc.upper + tol) return false;
    balance[arc.src] += x;
    balance[arc.dst] -= x;
    cost += arc.cost * x;
    double reduced = arc.cost - solver.get_potential(arc.src) + solver.get_potential(arc.dst);
    double scale = tol * (1.0 + std::fabs(solver.get_potential(arc.src)) + std::fabs(arc.cost));
    if (x > arc.lower + tol && reduced > scale) return false;  // could decrease profitably
    if (x < arc.upper - tol && reduced < -scale) return false; // could increase profitably
  }
  for (int i = 0; i < net.num_nodes(); ++i)
    if (std::fabs(balance[i] - net.get_supply(i)) > tol * (1.0 + std::fabs(net.get_supply(i)))) return false;
  return near(cost, solver.get_objective_value());
}

// Transportation problem, 2 plants x 3 markets, optimum 1020.
static void test_transportation(){
  SOPNetwork net;
  int s1 = net.add_node(20), s2 = net.add_node(30);
  int d1 = net.add_node(-10), d2 = net.add_node(-25), d3 = net.add_node(-15);
  int cost[2][3] = {{8, 6, 10}, {9, 12, 13}};
  int sources[2] = {s1, s2}, sinks[3] = {d1, d2, d3};
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 3; ++j) net.add_arc(sources[i], sinks[j], cost[i][j]);
  SOPNetworkSimplex solver;
  CHECK(solver.solve(net) == SOPStatus::Optimal);
  // plant 1 serves market 2 (20), plant 2 serves 10 / 5 / 15: 120 + 90 + 60 + 195
  CHECK(near(solver.get_objective_value(), 465.0));
  CHECK(certified(net, solver));
}

// Shortest path 0 -> 3 as a flow of one unit, with a cheaper detour.
static void test_shortest_path(){
  SOPNetwork net;
  for (int i = 0; i < 4; ++i) net.add_node();
  net.set_supply(0, 1);
  net.set_supply(3, -1);
  int direct = net.add_arc(0, 3, 10);
  net.add_arc(0, 1, 2);
  net.add_arc(1, 2, 3);
  net.add_arc(2, 3, 1);
  net.add_arc(1, 3, 7);
  SOPNetworkSimplex solver;
  CHECK(solver.solve(net) == SOPStatus::Optimal);
  CHECK(near(solver.get_objective_value(), 6.0));
  CHECK(near(solver.get_flow(direct), 0.0));
  CHECK(certified(net, solver));
}

// Capacities force flow onto dearer arcs; lower bounds force flow on others.
static void test_bounds(){
  SOPNetwork net;
  int s = net.add_node(10), t = net.add_node(-10);
  int cheap = net.add_arc(s, t, 1, 0, 4);
  int mid = net.add_arc(s, t, 2, 0, 3);
  int dear = net.add_arc(s, t, 5, 2, INF);  // at least 2
  SOPNetworkSimplex solver;
  CHECK(solver.solve(net) == SOPStatus::Optimal);
  CHECK(near(solver.get_flow(cheap), 4) && near(solver.get_flow(mid), 3) && near(solver.get_flow(dear), 3));
  CHECK(near(solver.get_objective_value(), 4 + 6 + 15));
  CHECK(certified(net, solver));

  // Negative flows: an arc with bounds [-5, 5] carries flow backwards.
  SOPNetwork back;
  int a = back.add_node(-3), b = back.add_node(3);
  int both = back.add_arc(a, b, 1, -5, 5);
  CHECK(solver.solve(back) == SOPStatus::Optimal);
  CHECK(near(solver.get_flow(both), -3) && near(solver.get_objective_value(), -3));

  // Only an upper bound, and free arcs.
  SOPNetwork upper;
  int u = upper.add_node(0), v = upper.add_node(0);
  int capped = upper.add_arc(u, v, -1, -INF, 7);   // wants to be large, capped at 7
  int free_arc = upper.add_arc(v, u, 2, -INF, INF);  // flow 7 back... at cost 2: no, -7 is cheaper
  CHECK(solver.solve(upper) == SOPStatus::Unbounded);  // x_free -> -inf, x_capped -> -inf: cost -1*x + 2*y with x = -y
  (void)capped;
  (void)free_arc;

  SOPNetwork capped_cycle;
  u = capped_cycle.add_node(0);
  v = capped_cycle.add_node(0);
  capped = capped_cycle.add_arc(u, v, -1, -INF, 7);
  free_arc = capped_cycle.add_arc(v, u, 0.5, -INF, INF);
  CHECK(solver.solve(capped_cycle) == SOPStatus::Optimal);
  CHECK(near(solver.get_flow(capped), 7) && near(solver.get_flow(free_arc), 7));
  CHECK(near(solver.get_objective_value(), -3.5));
  CHECK(certified(capped_cycle, solver));
}

static void test_infeasible_and_unbounded(){
  SOPNetworkSimplex solver;

  SOPNetwork unbalanced;  // supplies do not add up to 0
  int a = unbalanced.add_node(5), b = unbalanced.add_node(-4);
  unbalanced.add_arc(a, b, 1);
  CHECK(solver.solve(unbalanced) == SOPStatus::Infeasible);

  SOPNetwork too_small;  // capacity 3 < demand 5
  a = too_small.add_node(5);
  b = too_small.add_node(-5);
  too_small.add_arc(a, b, 1, 0, 3);
  CHECK(solver.solve(too_small) == SOPStatus::Infeasible);

  SOPNetwork crossed;  // lower > upper
  a = crossed.add_node(0);
  crossed.add_arc(a, a, 1, 2, 1);
  CHECK(solver.solve(crossed) == SOPStatus::Infeasible);

  SOPNetwork negative_cycle;
  a = negative_cycle.add_node(1);
  b = negative_cycle.add_node(-1);
  int c = negative_cycle.add_node(0);
  negative_cycle.add_arc(a, b, 1);
  negative_cycle.add_arc(b, c, -2);
  negative_cycle.add_arc(c, b, 1);
  CHECK(solver.solve(negative_cycle) == SOPStatus::Unbounded);

  // An unbounded cycle, but the supplies cannot be met: infeasible wins.
  SOPNetwork both;
  a = both.add_node(1);
  b = both.add_node(-1);
  c = both.add_node(0);
  both.add_arc(b, c, -2);
  both.add_arc(c, b, 1);
  CHECK(solver.solve(both) == SOPStatus::Infeasible);

  SOPNetwork loop;  // a loop with negative cost and no capacity
  a = loop.add_node(0);
  loop.add_arc(a, a, -1);
  CHECK(solver.solve(loop) == SOPStatus::Unbounded);
  SOPNetwork capped_loop;
  a = capped_loop.add_node(0);
  int l = capped_loop.add_arc(a, a, -1, 0, 4);
  CHECK(solver.solve(capped_loop) == SOPStatus::Optimal);
  CHECK(near(solver.get_flow(l), 4) && near(solver.get_objective_value(), -4));
}

// A highly degenerate assignment problem (every supply and demand 1).
static void test_assignment(){
  const int n = 12;
  SOPNetwork net;
  for (int i = 0; i < n; ++i) net.add_node(1);
  for (int j = 0; j < n; ++j) net.add_node(-1);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) net.add_arc(i, n + j, (i * 7 + j * 13) % 10 + std::abs(i - j));
  SOPNetworkSimplex solver;
  CHECK(solver.solve(net) == SOPStatus::Optimal);
  CHECK(certified(net, solver));
  for (int a = 0; a < net.num_arcs(); ++a)  // network LPs with integer data have integer optima
    CHECK(std::fabs(solver.get_flow(a) - std::round(solver.get_flow(a))) < 1e-9);
}

static double solve_model(const std::string& lp, int algorithm, SOPStatus& status, std::vector<double>* x = nullptr,
                          std::string* message = nullptr){
  SOPModel model;
  SOPProblem problem = SOPReader::parse_lp(lp);
  SOPModelBuilder::build(problem, model);
  SOPlpSolve solver;
  status = solver.solve(model, algorithm);
  if (x) *x = model.get_solution();
  if (message) *message = solver.get_message();
  return model.get_objective_value() + problem.objective_offset;
}

// solve(model, 3) on LPs whose rows are networks in disguise.
static void test_model_extraction(){
  SOPStatus status;
  std::vector<double> x;

  // Transportation written as <= supply, >= demand, maximizing negative cost.
  std::string lp =
      "Maximize\n obj: -8 x11 - 6 x12 - 10 x13 - 9 x21 - 12 x22 - 13 x23\nSubject To\n"
      " s1: x11 + x12 + x13 <= 20\n s2: x21 + x22 + x23 <= 30\n"
      " d1: x11 + x21 >= 10\n d2: x12 + x22 >= 25\n d3: x13 + x23 >= 15\nEnd\n";
  CHECK(near(solve_model(lp, 3, status), -465) && status == SOPStatus::Optimal);
  CHECK(near(solve_model(lp, 1, status), -465) && status == SOPStatus::Optimal);

  // Scaled rows and columns: 2 x - 4 y = 6 is x - 2 y = 3, and y appears as -2 y and +6 y.
  lp = "Minimize\n obj: x + y + 3 z\nSubject To\n r1: 2 x - 4 y = 6\n r2: 6 y - 3 z >= -3\n"
       " r3: 1 <= z <= 4\nBounds\n x <= 10\n -2 <= y <= 8\nEnd\n";
  double network = solve_model(lp, 3, status, &x);
  CHECK(status == SOPStatus::Optimal);
  double primal = solve_model(lp, 1, status);
  CHECK(status == SOPStatus::Optimal && near(network, primal));
  CHECK(near(2 * x[0] - 4 * x[1], 6) && 6 * x[1] - 3 * x[2] >= -3 - 1e-7 && x[2] >= 1 - 1e-7 && x[2] <= 4 + 1e-7);

  // A ranged row (the builder splits it in two; extraction merges it back),
  // a free variable, a variable with no constraint and an empty-but-satisfied row.
  lp = "Minimize\n obj: a - b + 2 c - d\nSubject To\n r1: -2 <= a - b <= 5\n r2: b + c = 4\n r3: 0 a >= -1\n"
       "Bounds\n a free\n b <= 3\n -1 <= d <= 2\nEnd\n";
  network = solve_model(lp, 3, status, &x);
  CHECK(status == SOPStatus::Optimal);
  primal = solve_model(lp, 1, status);
  CHECK(status == SOPStatus::Optimal && near(network, primal));
  CHECK(near(x[3], 2));

  // Not a network: x is in three rows.
  std::string message;
  lp = "Minimize\n obj: x + y\nSubject To\n r1: x + y >= 1\n r2: x - y <= 2\n r3: x >= 0.5\nEnd\n";
  solve_model(lp, 3, status, nullptr, &message);
  CHECK(status == SOPStatus::NotNetwork && message.find("'x' appears in 3") != std::string::npos);

  // Not a network: the coefficient ratios disagree around the cycle r1 - r2 - r3.
  lp = "Minimize\n obj: x + y + z\nSubject To\n r1: x + y >= 1\n r2: y + z >= 1\n r3: z + x >= 1\nEnd\n";
  solve_model(lp, 3, status, nullptr, &message);
  CHECK(status == SOPStatus::NotNetwork && message.find("cannot be scaled") != std::string::npos);
  // ... but x - y, y - z, z - x is one.
  lp = "Minimize\n obj: x + y + z\nSubject To\n r1: x - y >= 1\n r2: y - z >= 1\n r3: z - x >= -5\nEnd\n";
  CHECK(near(solve_model(lp, 3, status), solve_model(lp, 1, status)));

  // Infeasible and unbounded models.
  lp = "Minimize\n obj: x\nSubject To\n r1: x + y >= 5\n r2: x + y <= 3\nEnd\n";
  solve_model(lp, 3, status);
  CHECK(status == SOPStatus::Infeasible);
  lp = "Minimize\n obj: x\nSubject To\n r1: x - y = 1\nBounds\n x free\n y free\nEnd\n";
  solve_model(lp, 3, status);
  CHECK(status == SOPStatus::Unbounded);
  lp = "Minimize\n obj: x + y\nSubject To\n r1: x + y >= 5\nBounds\n x <= 2\n y <= 2\nEnd\n";
  solve_model(lp, 3, status);
  CHECK(status == SOPStatus::Infeasible);
}

// " + 3 x0" or " - 3 x0"
static std::string term(double coef, const std::string& name){
  std::ostringstream out;
  out << (coef < 0 ? " - " : " + ") << std::fabs(coef) << " " << name;
  return out.str();
}

// Random min-cost flow LPs written as model rows in random forms (signs,
// scales, <=/>=/=, ranges, bounds of every kind), compared with primal simplex.
static void test_random_against_simplex(){
  std::mt19937 rng(12345);
  auto uniform = [&](int lo, int hi){ return std::uniform_int_distribution<int>(lo, hi)(rng); };
  int compared = 0, statuses_agree = 0;
  for (int round = 0; round < 300; ++round){
    int n = uniform(2, 7), m = uniform(1, 14);
    std::vector<int> src(m), dst(m);
    std::ostringstream lp;
    lp << "Minimize\n obj:";
    for (int a = 0; a < m; ++a){
      src[a] = uniform(0, n);  // node n means "no row" (a column with one entry)
      dst[a] = uniform(0, n);
      if (src[a] == dst[a]) dst[a] = n;
      lp << term(uniform(-5, 10), "x" + std::to_string(a));
    }
    lp << "\nSubject To\n";
    for (int i = 0; i < n; ++i){
      double row_scale = uniform(1, 3) * (uniform(0, 1) ? 1 : -1);
      std::ostringstream row;
      bool any = false;
      for (int a = 0; a < m; ++a){
        int coef = (src[a] == i) - (dst[a] == i);
        if (coef == 0) continue;
        row << term(row_scale * coef * ((a % 3) + 1), "x" + std::to_string(a));  // column a scaled by (a % 3) + 1
        any = true;
      }
      if (!any) continue;
      double supply = uniform(-6, 6) * row_scale;
      int form = uniform(0, 3);
      if (form == 0) lp << " r" << i << ":" << row.str() << " = " << supply << "\n";
      else if (form == 1) lp << " r" << i << ":" << row.str() << " <= " << supply + uniform(0, 3) * std::fabs(row_scale) << "\n";
      else if (form == 2) lp << " r" << i << ":" << row.str() << " >= " << supply - uniform(0, 3) * std::fabs(row_scale) << "\n";
      else lp << " r" << i << ": " << supply - std::fabs(row_scale) << " <=" << row.str() << " <= " << supply + 2 * std::fabs(row_scale) << "\n";
    }
    lp << "Bounds\n";
    for (int a = 0; a < m; ++a){
      int kind = uniform(0, 4);
      if (kind == 1) lp << " x" << a << " <= " << uniform(0, 8) << "\n";
      else if (kind == 2) lp << " " << -uniform(0, 4) << " <= x" << a << " <= " << uniform(0, 6) << "\n";
      else if (kind == 3) lp << " -inf <= x" << a << " <= " << uniform(-3, 5) << "\n";
      else if (kind == 4) lp << " x" << a << " >= " << uniform(-4, 3) << "\n";
    }
    lp << "End\n";

    SOPStatus network_status, primal_status, dual_status;
    double network = solve_model(lp.str(), 3, network_status);
    double primal = solve_model(lp.str(), 1, primal_status);
    double dual = solve_model(lp.str(), 2, dual_status);
    CHECK(network_status != SOPStatus::NotNetwork);
    bool agree = network_status == primal_status && network_status == dual_status;
    if (agree) ++statuses_agree;
    else std::cerr << "round " << round << ": network " << sop_status_name(network_status) << ", primal "
                   << sop_status_name(primal_status) << ", dual " << sop_status_name(dual_status) << "\n" << lp.str();
    CHECK(agree);
    if (agree && network_status == SOPStatus::Optimal){
      ++compared;
      CHECK(near(network, primal, 1e-6));
      if (!near(network, primal, 1e-6))
        std::cerr << "round " << round << ": network " << network << " vs primal " << primal << "\n" << lp.str();
    }
  }
  std::cout << "random: " << statuses_agree << "/300 statuses agree, " << compared << " optima compared" << std::endl;
}

int main(){
  test_transportation();
  test_shortest_path();
  test_bounds();
  test_infeasible_and_unbounded();
  test_assignment();
  test_model_extraction();
  test_random_against_simplex();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
