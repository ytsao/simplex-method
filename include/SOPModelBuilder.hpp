#ifndef _SOPMODELBUILDER_H_
#define _SOPMODELBUILDER_H_

#include "SOPMatrix.hpp"
#include "SOPModel.hpp"
#include "SOPParser.hpp"

// Loads an SOPProblem (e.g. read from an MPS or LP file) into an SOPModel,
// which works with the dense form
//
//     min c^T x   subject to   A x <= b,   x >= 0.
//
// The problem is rewritten into that form:
//   * a maximization objective is negated (addMax; get_objective_value()
//     still reports it in the maximization sense);
//   * a row lhs <= a^T x <= rhs becomes addLe / addGe / addEq, two rows for a
//     range with two finite, different sides;
//   * bounds go to create_nonbasic, and SOPModel turns them into rows.
// Integrality is dropped (the LP relaxation is loaded) and so is the objective
// constant; both stay available in the SOPProblem. Variables with a negative
// or infinite lower bound cannot be expressed with x >= 0 and are rejected.
//
// The model is dense, so this is meant for small instances.
class SOPModelBuilder {
private:
    static SOPExpression row(const std::vector<SOPVariables>& vars, const SOPProblem::Constraint& con){
      SOPExpression expr;
      for (std::size_t k = 0; k < con.indices.size(); ++k) expr.addTerm(con.values[k], vars[con.indices[k]]);
      return expr;
    }

public:
    // `model` must be freshly constructed. On return the basis is set up
    // (create_basis() has been called) and the model is ready to solve.
    // Throws std::invalid_argument for a variable with a negative or infinite lower bound.
    static void build(const SOPProblem& problem, SOPModel& model){
      std::vector<SOPVariables> vars;
      vars.reserve(problem.variables.size());
      for (int j = 0; j < problem.num_variables(); ++j){
        const SOPProblem::Variable& var = problem.variables[j];
        char type = var.type == SOPProblem::VarType::Integer ? 'I' : 'R';
        double ub = std::isinf(var.ub) ? INT_MAX : var.ub;
        vars.push_back(model.create_nonbasic(var.name, type, j, var.lb, ub));
      }

      SOPObjective obj;
      for (int j = 0; j < problem.num_variables(); ++j) obj.addTerm(problem.objective[j], vars[j]);
      if (problem.sense == SOPProblem::Sense::Maximize) model.addMax(obj);
      else model.addMin(obj);

      for (const SOPProblem::Constraint& con : problem.constraints){
        SOPExpression expr = row(vars, con);
        if (con.lhs == con.rhs){
          model.addEq(expr, con.rhs, con.name);
          continue;
        }
        if (!std::isinf(con.rhs)){
          model.addLe(expr, con.rhs, con.name);
          expr = row(vars, con);  // addLe clears the expression
        }
        if (!std::isinf(con.lhs)) model.addGe(expr, con.lhs, con.name);
      }

      model.create_basis();
    }
};

#endif
