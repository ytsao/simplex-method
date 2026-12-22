// Tests for the MPS / LP readers (include/SOPParser.hpp) and for loading a
// parsed problem into an SOPModel (include/SOPModelBuilder.hpp).
// Run with ctest, or directly: ./test_parser

#include "SOPModelBuilder.hpp"

#include <functional>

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

#define CHECK_THROWS(expr, fragment) check_throws([&] { (void)(expr); }, fragment, __LINE__)

static void check_throws(const std::function<void()>& fn, const std::string& fragment, int line){
  ++checks;
  try{
    fn();
  }
  catch (const std::exception& e){
    if (std::string(e.what()).find(fragment) != std::string::npos) return;
    ++failures;
    std::cerr << __FILE__ << ":" << line << ": wrong error: '" << e.what() << "', expected '" << fragment << "'" << std::endl;
    return;
  }
  ++failures;
  std::cerr << __FILE__ << ":" << line << ": expected an error containing '" << fragment << "'" << std::endl;
}

static const double INF = SOP_INFINITY;

// Coefficient of variable `var` in constraint `con`, 0 if absent.
static double coef(const SOPProblem& p, const std::string& con, const std::string& var){
  const SOPProblem::Constraint& c = p.constraints.at(p.find_constraint(con));
  int j = p.find_variable(var);
  for (std::size_t k = 0; k < c.indices.size(); ++k)
    if (c.indices[k] == j) return c.values[k];
  return 0.0;
}

static const SOPProblem::Variable& var(const SOPProblem& p, const std::string& name){
  return p.variables.at(p.find_variable(name));
}

static const SOPProblem::Constraint& con(const SOPProblem& p, const std::string& name){
  return p.constraints.at(p.find_constraint(name));
}

static bool same_problem(const SOPProblem& a, const SOPProblem& b){
  if (a.sense != b.sense || a.objective_offset != b.objective_offset) return false;
  if (a.num_variables() != b.num_variables() || a.num_constraints() != b.num_constraints()) return false;
  for (int j = 0; j < a.num_variables(); ++j){
    const SOPProblem::Variable& x = a.variables[j];
    const SOPProblem::Variable& y = b.variables[j];
    if (x.name != y.name || x.lb != y.lb || x.ub != y.ub || x.type != y.type || a.objective[j] != b.objective[j]) return false;
  }
  for (int i = 0; i < a.num_constraints(); ++i){
    const SOPProblem::Constraint& x = a.constraints[i];
    const SOPProblem::Constraint& y = b.constraints[i];
    if (x.name != y.name || x.lhs != y.lhs || x.rhs != y.rhs || x.indices != y.indices || x.values != y.values) return false;
  }
  return true;
}

static void test_mps(){
  const std::string text =
      "* comment line\n"
      "NAME          TESTMPS\n"
      "OBJSENSE\n"
      "    MAX\n"
      "ROWS\n"
      " N  cost\n"
      " L  lim1\n"
      " G  lim2\n"
      " E  myeqn\n"
      " E  eqpos\n"
      " E  eqneg\n"
      " L  rngl\n"
      " N  unused\n"
      "COLUMNS\n"
      "    MARKER                 'MARKER'                 'INTORG'\n"
      "    xone      cost         1.0   lim1         1.0\n"
      "    xone      lim2         1.0\n"
      "    MARKER                 'MARKER'                 'INTEND'\n"
      "    ytwo      cost         2.0   lim1         1.0\n"
      "    ytwo      myeqn       -1.0   unused       5.0\n"
      "    ytwo      lim1         2.0\n"  // repeated entry: added up
      "    zthree    cost        -1.0   myeqn        1.0\n"
      "    zthree    eqpos        1.0   eqneg        1.0\n"
      "    zthree    rngl         1.0   lim2         0.0\n"
      "    MARKER                 'MARKER'                 'INTORG'\n"
      "    w4        cost         1.0\n"
      "    w5        cost         1.0\n"
      "    MARKER                 'MARKER'                 'INTEND'\n"
      "    f6        cost         1.0\n"
      "    m7        cost         1.0\n"
      "    n8        cost         1.0\n"
      "    b9        cost         1.0\n"
      "RHS\n"
      "    RHS       cost        -4.5   lim1         4.0\n"
      "    lim2         1.0\n"  // no set name
      "    RHS       myeqn        7.0   eqpos        2.0\n"
      "    RHS       eqneg        2.0   rngl         6.0\n"
      "RANGES\n"
      "    RNG       eqpos        3.0   eqneg       -3.0\n"
      "    RNG       rngl         2.5\n"
      "BOUNDS\n"
      " UP BND       xone         4.0\n"
      " LO BND       ytwo        -1.0\n"
      " UP BND       ytwo         1.0\n"
      " MI BND       zthree\n"
      " UP BND       zthree       1e30\n"
      " UP BND       w5           10\n"
      " FR BND       f6\n"
      " UP           m7          -2.0\n"  // negative upper bound: lower bound becomes -inf
      " FX BND       n8           3.5\n"
      " BV BND       b9\n"
      "ENDATA\n";

  SOPProblem p = SOPReader::parse_mps(text);
  CHECK(p.name == "TESTMPS");
  CHECK(p.sense == SOPProblem::Sense::Maximize);
  CHECK(p.objective_name == "cost");
  CHECK(p.objective_offset == 4.5);
  CHECK(p.num_variables() == 9);
  CHECK(p.num_constraints() == 6);  // N rows are not constraints
  CHECK(p.find_constraint("unused") == -1);
  CHECK(p.num_nonzeros() == 8);     // explicit zero dropped, repeated entry merged

  CHECK(p.objective[p.find_variable("ytwo")] == 2.0);
  CHECK(p.objective[p.find_variable("zthree")] == -1.0);
  CHECK(coef(p, "lim1", "ytwo") == 3.0);
  CHECK(coef(p, "myeqn", "ytwo") == -1.0);
  CHECK(coef(p, "lim2", "zthree") == 0.0);

  CHECK(con(p, "lim1").lhs == -INF && con(p, "lim1").rhs == 4.0);
  CHECK(con(p, "lim2").lhs == 1.0 && con(p, "lim2").rhs == INF);
  CHECK(con(p, "myeqn").lhs == 7.0 && con(p, "myeqn").rhs == 7.0);
  CHECK(con(p, "eqpos").lhs == 2.0 && con(p, "eqpos").rhs == 5.0);
  CHECK(con(p, "eqneg").lhs == -1.0 && con(p, "eqneg").rhs == 2.0);
  CHECK(con(p, "rngl").lhs == 3.5 && con(p, "rngl").rhs == 6.0);

  CHECK(var(p, "xone").type == SOPProblem::VarType::Integer);
  CHECK(var(p, "xone").lb == 0.0 && var(p, "xone").ub == 4.0);
  CHECK(var(p, "ytwo").type == SOPProblem::VarType::Continuous);
  CHECK(var(p, "ytwo").lb == -1.0 && var(p, "ytwo").ub == 1.0);
  CHECK(var(p, "zthree").lb == -INF && var(p, "zthree").ub == INF);
  CHECK(var(p, "w4").type == SOPProblem::VarType::Integer);
  CHECK(var(p, "w4").lb == 0.0 && var(p, "w4").ub == 1.0);   // integer without bounds: binary
  CHECK(var(p, "w5").lb == 0.0 && var(p, "w5").ub == 10.0);
  CHECK(var(p, "f6").lb == -INF && var(p, "f6").ub == INF);
  CHECK(var(p, "m7").lb == -INF && var(p, "m7").ub == -2.0);
  CHECK(var(p, "n8").lb == 3.5 && var(p, "n8").ub == 3.5);
  CHECK(var(p, "b9").type == SOPProblem::VarType::Integer);
  CHECK(var(p, "b9").lb == 0.0 && var(p, "b9").ub == 1.0);
  CHECK(p.num_integer_variables() == 4);
  CHECK(p.num_binary_variables() == 2);

  // Free-format variants: OBJSENSE on one line, data starting in column 1, CRLF line ends.
  SOPProblem q = SOPReader::parse_mps(
      "NAME\r\nOBJSENSE MINIMIZE\r\nROWS\r\nN obj\r\nG c\r\nCOLUMNS\r\nx obj 1 c 1\r\nRHS\r\nrhs c 2\r\n"
      "BOUNDS\r\nUP bnd x 8\r\nENDATA\r\n");  // "rhs c 2": data, not a section header
  CHECK(q.sense == SOPProblem::Sense::Minimize);
  CHECK(q.num_variables() == 1 && q.num_constraints() == 1);
  CHECK(q.constraints[0].lhs == 2.0 && q.variables[0].ub == 8.0);

  // OBJNAME picks the objective among several N rows.
  SOPProblem r = SOPReader::parse_mps(
      "NAME t\nOBJNAME\n    second\nROWS\n N  first\n N  second\nCOLUMNS\n    x  first  1  second  5\nENDATA\n");
  CHECK(r.objective_name == "second" && r.objective[0] == 5.0);
}

static void test_mps_errors(){
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nCOLUMNS\n    x  nosuchrow  1\nENDATA\n"), "line 4: unknown row 'nosuchrow'");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nCOLUMNS\n    x  obj  abc\nENDATA\n"), "expected a number");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\n X c\nENDATA\n"), "unknown row type");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\n L c\n L c\nENDATA\n"), "duplicate row");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nCOLUMNS\n    x  obj  1\nBOUNDS\n UP BND y 1\nENDATA\n"), "unknown column 'y'");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nCOLUMNS\n    x  obj  1\nBOUNDS\n SC BND x 1\nENDATA\n"), "semi-continuous");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nCOLUMNS\n    x  obj  1\nQUADOBJ\n    x x 1\nENDATA\n"), "QUADOBJ is not supported");
  CHECK_THROWS(SOPReader::parse_mps("ROWS\n N obj\nSOS\n S1 SOS s1 1\nENDATA\n"), "SOS is not supported");
  CHECK_THROWS(SOPReader::parse_mps("FOO\n"), "unknown MPS section 'FOO'");
}

static void test_lp(){
  const std::string text =
      "\\ Problem name: lptest\n"
      "MAXIMIZE\n"
      " total: 3 x + 2 y - z\n"
      "   + 0.5 w + 4 \\ constant term\n"
      "Subject To\n"
      " c1: x + y + z\n"         // expression spanning lines
      "     + w <= 10\n"
      " c2: x - y >= -2\n"
      " -x + 3 y - 3 y + 2 z = 4\n"  // unnamed; y cancels out
      " c4: 2 <= x + w <= 8\n"   // ranged
      " c5: 3 x =< 7\n"
      " c6: y => 1\n"
      " c7: 2 x + 5 > 1\n"       // constant on the left side moves to the right
      " c8: 5 >= z\n"
      "Bounds\n"
      " x <= 40\n"
      " -5 <= y <= 5\n"
      " z free\n"
      " w >= -inf\n"
      " -infinity <= v <= +infinity\n"
      " 2 >= u\n"
      " k = 3\n"
      "Generals\n"
      " x u\n"
      "Binary\n"
      " b\n"
      "End\n";

  SOPProblem p = SOPReader::parse_lp(text);
  CHECK(p.sense == SOPProblem::Sense::Maximize);
  CHECK(p.objective_name == "total");
  CHECK(p.objective_offset == 4.0);
  CHECK(p.num_constraints() == 8);
  CHECK(p.objective[p.find_variable("x")] == 3.0);
  CHECK(p.objective[p.find_variable("y")] == 2.0);
  CHECK(p.objective[p.find_variable("z")] == -1.0);
  CHECK(p.objective[p.find_variable("w")] == 0.5);

  CHECK(con(p, "c1").lhs == -INF && con(p, "c1").rhs == 10.0);
  CHECK(con(p, "c1").indices.size() == 4);
  CHECK(con(p, "c2").lhs == -2.0 && con(p, "c2").rhs == INF);
  CHECK(coef(p, "c2", "y") == -1.0);
  CHECK(con(p, "c3").lhs == 4.0 && con(p, "c3").rhs == 4.0);
  CHECK(con(p, "c3").indices.size() == 2 && coef(p, "c3", "x") == -1.0 && coef(p, "c3", "z") == 2.0);
  CHECK(con(p, "c4").lhs == 2.0 && con(p, "c4").rhs == 8.0);
  CHECK(con(p, "c5").rhs == 7.0 && coef(p, "c5", "x") == 3.0);
  CHECK(con(p, "c6").lhs == 1.0);
  CHECK(con(p, "c7").lhs == -4.0 && coef(p, "c7", "x") == 2.0);
  CHECK(con(p, "c8").rhs == 5.0 && con(p, "c8").lhs == -INF);

  CHECK(var(p, "x").ub == 40.0 && var(p, "x").type == SOPProblem::VarType::Integer);
  CHECK(var(p, "y").lb == -5.0 && var(p, "y").ub == 5.0);
  CHECK(var(p, "z").lb == -INF && var(p, "z").ub == INF);
  CHECK(var(p, "w").lb == -INF && var(p, "w").ub == INF);
  CHECK(var(p, "v").lb == -INF && var(p, "v").ub == INF);
  CHECK(var(p, "u").lb == 0.0 && var(p, "u").ub == 2.0 && var(p, "u").type == SOPProblem::VarType::Integer);
  CHECK(var(p, "k").lb == 3.0 && var(p, "k").ub == 3.0);
  CHECK(var(p, "b").lb == 0.0 && var(p, "b").ub == 1.0 && var(p, "b").type == SOPProblem::VarType::Integer);
  CHECK(p.num_binary_variables() == 1);

  // Variables are numbered in order of first appearance.
  CHECK(p.find_variable("x") == 0 && p.find_variable("y") == 1 && p.find_variable("z") == 2 && p.find_variable("w") == 3);

  // Keyword spellings, an empty objective, a negative upper bound (lower bound stays 0, as in CPLEX and Gurobi).
  SOPProblem q = SOPReader::parse_lp("minimise\nst\n a: x >= 1\nbound\n x <= -1\nbinaries\nend\n");
  CHECK(q.sense == SOPProblem::Sense::Minimize);
  CHECK(q.num_constraints() == 1 && q.objective[0] == 0.0);
  CHECK(q.variables[0].lb == 0.0 && q.variables[0].ub == -1.0);
  CHECK(SOPReader::parse_lp("Min\n obj: x\nSuch That\n x >= 1\nEnd\n").num_constraints() == 1);

  // Names the format forbids but SCIP writes (e.g. for Netlib models): leading digits, digits only, '*'.
  SOPProblem s = SOPReader::parse_lp(
      "Minimize\n Obj: +303.6 10018000 +2 1MINHCO1 + FLAV*1 + 2 * x[1]\n"
      "Subject to\n 3001: +1 10018000 +1 1MINHCO1 <= +47500\n 0BBBC1: +1 FLAV*1 >= 2\n"
      "Bounds\n 0.5 <= 10018000 <= 2\n 1MINHCO1 free\n 10018000 <= 1.5\n -inf <= FLAV*1 <= 7\n"
      "Generals\n 10018000\nEnd\n");
  CHECK(s.num_variables() == 4 && s.num_constraints() == 2);
  CHECK(s.objective[s.find_variable("10018000")] == 303.6);
  CHECK(s.objective[s.find_variable("1MINHCO1")] == 2.0);
  CHECK(s.objective[s.find_variable("FLAV*1")] == 1.0);
  CHECK(s.objective[s.find_variable("x[1]")] == 2.0);
  CHECK(con(s, "3001").rhs == 47500.0 && coef(s, "3001", "1MINHCO1") == 1.0);
  CHECK(con(s, "0BBBC1").lhs == 2.0);
  CHECK(var(s, "10018000").lb == 0.5 && var(s, "10018000").ub == 1.5);
  CHECK(var(s, "10018000").type == SOPProblem::VarType::Integer);
  CHECK(var(s, "1MINHCO1").lb == -INF && var(s, "1MINHCO1").ub == INF);
  CHECK(var(s, "FLAV*1").lb == -INF && var(s, "FLAV*1").ub == 7.0);

  // Gurobi style: coefficient 1 omitted before a digits-only name; objective constant as "Constant".
  SOPProblem g = SOPReader::parse_lp(
      "Minimize\n  3 10209000 + 2 x + 7.5 Constant\nSubject To\n R1: 10209000 - x >= 1\n"
      "Bounds\n Constant = 1\nEnd\n");
  CHECK(g.num_variables() == 2 && g.find_variable("Constant") == -1);
  CHECK(g.objective_offset == 7.5);
  CHECK(coef(g, "R1", "10209000") == 1.0 && coef(g, "R1", "x") == -1.0 && con(g, "R1").lhs == 1.0);
}

static void test_lp_errors(){
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x + [ x ^ 2 ]\nEnd\n"), "quadratic");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nSubject To\n c1: x + y\nEnd\n"), "line 4: expected '<=', '>=' or '=' in constraint 'c1'");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nSubject To\n c1: b = 1 -> x <= 3\nEnd\n"), "indicator");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nSubject To\n c1: x <= y\nEnd\n"), "expected a number");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nSOS\n s1: S1:: x:1\nEnd\n"), "SOS");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nSemi-Continuous\n x\nEnd\n"), "semi-continuous");
  CHECK_THROWS(SOPReader::parse_lp("Minimize\n obj: x\nGeneral Constraints\nEnd\n"), "general constraints");
  CHECK_THROWS(SOPReader::parse_lp("x + y\nMinimize\n obj: x\nEnd\n"), "expected 'Minimize' or 'Maximize'");
  CHECK_THROWS(SOPReader::read("problem.txt"), "cannot tell the format");
  CHECK_THROWS(SOPReader::read("/nonexistent/problem.mps"), "cannot open");
}

// examples/example.mps and examples/example.lp hold the problem that main.cpp
// builds by hand; both must parse to it, and loading it must give the same model.
static void test_examples_and_builder(){
  std::string dir = SOP_EXAMPLES_DIR;
  SOPProblem from_mps = SOPReader::read(dir + "/example.mps");
  SOPProblem from_lp = SOPReader::read(dir + "/example.lp");
  CHECK(from_mps.name == "EXAMPLE");
  from_mps.name.clear();
  CHECK(same_problem(from_mps, from_lp));

  SOPModel by_hand;
  SOPExpression expr;
  SOPVariables x1 = by_hand.create_nonbasic("x1", 'F', 0, 0, INT_MAX);
  SOPVariables x2 = by_hand.create_nonbasic("x2", 'F', 1, 0, INT_MAX);
  SOPObjective obj;
  obj.addTerm(2, x1);
  obj.addTerm(1, x2);
  by_hand.addMin(obj);
  expr.addTerm(-3, x1); expr.addTerm(-1, x2); by_hand.addLe(expr, -3, "cons1");
  expr.addTerm(-4, x1); expr.addTerm(-3, x2); by_hand.addLe(expr, -6, "cons2");
  expr.addTerm(-1, x1); expr.addTerm(-2, x2); by_hand.addLe(expr, -3, "cons3");
  by_hand.create_basis();

  SOPModel loaded;
  SOPModelBuilder::build(from_lp, loaded);
  loaded.create_basis();
  CHECK(loaded.get_num_rows() == 3 && loaded.get_num_cols() == 2);
  CHECK(loaded.get_header() == by_hand.get_header());
  CHECK(loaded.get_rhs() == by_hand.get_rhs());
  CHECK(loaded.get_all_range() == by_hand.get_all_range());
  CHECK(loaded.get_N() == by_hand.get_N());

  // Sparse rows and ranges become "<=" rows; columns missing from a row are zero.
  // z >= 1 is written z = 1 + z' (shifting the right-hand sides), x <= 5 adds a row.
  SOPProblem p = SOPReader::parse_lp(
      "Minimize\n obj: x + 2 y + 3 z\nSubject To\n r1: 1 <= x + z <= 4\n r2: y = 2\nBounds\n x <= 5\n z >= 1\nEnd\n");
  SOPModel model;
  SOPModelBuilder::build(p, model);
  model.create_basis();
  SOPMatrix expected_N(5, 3);
  expected_N << 1, 0, 1,     // r1:  x + z' <= 4 - 1
               -1, 0, -1,    // r1: -x - z' <= -1 + 1
                0, 1, 0,     // r2:  y <= 2
                0, -1, 0,    // r2: -y <= -2
                1, 0, 0;     // x <= 5
  SOPVector expected_b(5);
  expected_b << 3, 0, 2, -2, 5;
  CHECK(model.get_N() == expected_N);
  CHECK(model.get_rhs() == expected_b);

  // A free variable becomes two columns, x = x+ - x-.
  SOPModel free_model;
  SOPModelBuilder::build(SOPReader::parse_lp("Minimize\n obj: x\nBounds\n x free\nEnd\n"), free_model);
  free_model.create_basis();
  CHECK(free_model.get_num_variables() == 1 && free_model.get_num_cols() == 2);
  CHECK(free_model.get_header()(0) == 1.0 && free_model.get_header()(1) == -1.0);
}

int main(){
  test_mps();
  test_mps_errors();
  test_lp();
  test_lp_errors();
  test_examples_and_builder();

  std::cout << checks - failures << "/" << checks << " checks passed" << std::endl;
  return failures == 0 ? 0 : 1;
}
