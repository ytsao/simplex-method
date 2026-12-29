#include "include/SOPMatrix.hpp"
#include "include/SOPModel.hpp"
#include "include/SOPlpsolver.hpp"
#include "include/SOPParser.hpp"
#include "include/SOPModelBuilder.hpp"

// ./simplex problem.mps [algorithm]   (also .lp, .mps.gz, .lp.gz)
// Reads a problem file and loads its LP relaxation into an SOPModel; with an algorithm number
// (1 primal, 2 dual, 3 network simplex, 4 barrier, as in SOPlpSolve::solve) it also runs the solver on it.
static int solve_file(const std::string& path, int algorithm) {
    SOPProblem problem;
    try {
        problem = SOPReader::read(path);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << std::endl;
        return 1;
    }
    problem.print_summary(std::cout);
    if (problem.num_integer_variables() > 0)
        std::cout << "note: integrality is ignored (the model holds the LP relaxation)" << std::endl;

    SOPModel model;
    try {
        SOPModelBuilder::build(problem, model);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << std::endl;
        return 1;
    }
    std::cout << "model: " << model.get_num_constraints() << " constraints, " << model.get_num_variables() << " variables" << std::endl;

    if (algorithm == 0) return 0;

    SOPlpSolve lpsolver;
    if (algorithm == 4) lpsolver.set_log(&std::cout);
    SOPStatus status = lpsolver.solve(model, algorithm);
    std::cout << "status: " << sop_status_name(status) << " after " << lpsolver.get_iterations() << " iterations" << std::endl;
    if (!lpsolver.get_message().empty()) std::cout << "reason: " << lpsolver.get_message() << std::endl;
    if (status != SOPStatus::Optimal) return 2;
    std::cout << "objective: " << std::setprecision(10) << model.get_objective_value() + problem.objective_offset << std::endl;
    return 0;
}

int main(int argc, char** argv) {
    if (argc > 1) return solve_file(argv[1], argc > 2 ? std::atoi(argv[2]) : 0);

#pragma region Mathematical Programming Modeling
    SOPModel model;
    SOPExpression expr;

    // create decision variables
    SOPVariables x1 = model.create_nonbasic("x1", 'F', 0, 0, INT_MAX);
    SOPVariables x2 = model.create_nonbasic("x2", 'F', 1, 0, INT_MAX);

    std::cout << x1.get_var_name() << std::endl;
    std::cout << x2.get_var_name() << std::endl;

    // create objective function
    SOPObjective obj;
    obj.addTerm(-2, x1);
    obj.addTerm(-1, x2);
    model.addMax(obj);

    std::cout << "header: " << model.get_header() << std::endl;

    // create bunch of constraints
    expr.addTerm(-3, x1);
    expr.addTerm(-1, x2);
    model.addLe(expr, -3, "cons1");

    expr.addTerm(-4, x1);
    expr.addTerm(-3, x2);
    model.addLe(expr, -6, "cons2");

    expr.addTerm(-1, x1);
    expr.addTerm(-2, x2);
    model.addLe(expr, -3, "cons3");

    model.create_basis();
    std::cout << "basis: " << model.get_basis() << std::endl;
    std::cout << "all ranges: " << model.get_all_range() << std::endl;
    std::cout << "N: " << model.get_N() << std::endl;
    std::cout << "rhs: " << model.get_rhs() << std::endl;

    for (int i = 0; i < 2; i++) std::cout << "basic variable index: " << model.get_basic(i).get_var_id() << std::endl;

#pragma endregion

#pragma region solve linear program
    SOPlpSolve lpsolver;
    SOPStatus status = lpsolver.solve(model, 2);
    std::cout << "status: " << sop_status_name(status) << ", objective: " << model.get_objective_value() << std::endl;
    std::cout << "after solving, rhs: " << model.get_rhs() << std::endl;
    for (int i = 0; i < 2; i++) std::cout << "basic variable index: " << model.get_basic(i).get_var_id() << std::endl;
#pragma endregion

    std::cout << "finish" << std::endl;
    return 0;
}
