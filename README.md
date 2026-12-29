# Simplex method
A well-known method for solving linear programming, simplex method.

For implementing issue, I used C++ with Eigen Library to do complicate linear algebra more efficient.

The ultimate goal is to build a geneal MIP Solver.

In current version, only include "primal simplex method", "dual simplex method", "network simplex method" and "barrier (interior point) method"
During the developing, I am still studying some classical textbook to strengthen my professional knowledge about discrete & combinatorial opitmization.

## Dependency
1. Eigen3+
```cmd
git clone https://gitlab.com/libeigen/eigen.git
cd eigen
mkdir build
cd build
cmake ..
sudo make install
sudo cp -r /usr/local/include/eigen3/Eigen usr/local/include
```	

## How to use?
```cmd
git clone https://github.com/ytsao/simplex-method.git
cd simplex-method 
mkdir build 
cd build 
cmake .. 
make 
./simplex_method
```

## Reading MPS and LP files
`include/SOPParser.hpp` reads the file formats used by MIPLIB, Netlib and the MILP solvers:
MPS (free and fixed format) and the CPLEX LP format, optionally gzip-compressed (`.mps.gz`, `.lp.gz`, needs zlib).
```cpp
#include "SOPParser.hpp"
#include "SOPModelBuilder.hpp"

SOPProblem problem = SOPReader::read("afiro.mps.gz");  // or .mps, .lp, .lp.gz
problem.print_summary(std::cout);

SOPModel model;
SOPModelBuilder::build(problem, model);  // LP relaxation; variables may have any bounds (free, negative, ...)
```
`SOPProblem` keeps the whole problem (bounds, ranges, integrality, objective constant) in sparse form.
`SOPModelBuilder` turns it into an `SOPModel`. The primal and dual simplex code builds dense matrices from it, so it suits small instances;
the network simplex method and the barrier method do not, and handle large problems.
Quadratic terms, SOS, semi-continuous variables and indicator constraints are rejected with an error.

From the command line:
```cmd
./simplex problem.mps       # read the file and print its size
./simplex problem.mps 2     # ... and run the solver on it (1: primal, 2: dual, 3: network simplex, 4: barrier)
ctest                       # run the tests (in the build directory)
```

## Network simplex method
`include/SOPNetwork.hpp` solves minimum-cost flow problems: build an `SOPNetwork` (nodes with supplies,
arcs with cost and bounds, which may be negative or infinite) and call `SOPNetworkSimplex::solve`.
```cpp
SOPNetwork net;
int s = net.add_node(10), t = net.add_node(-10);  // supply 10 at s, demand 10 at t
int a = net.add_arc(s, t, 2.0, 0, 6);             // cost 2, flow in [0, 6]
net.add_arc(s, t, 5.0);                           // cost 5, flow in [0, inf)
SOPNetworkSimplex solver;
if (solver.solve(net) == SOPStatus::Optimal)
  std::cout << solver.get_flow(a) << " " << solver.get_objective_value() << std::endl;  // 6 32
```
`SOPlpSolve::solve(model, 3)` (or `./simplex problem.lp 3`) recognizes an LP whose constraint matrix is a
network matrix once rows and columns are scaled (every variable in at most two constraints, with coefficients
that can be made +k and -k), solves it as a flow problem and writes the solution back to the model.
Otherwise it returns `SOPStatus::NotNetwork` and `get_message()` says why.

## Barrier (interior point) method
`include/SOPBarrier.hpp`, used by `SOPlpSolve::solve(model, 4)` (or `./simplex problem.mps 4`, which also
prints one line per iteration), is a primal-dual interior point method: Mehrotra's predictor-corrector on the
homogeneous self-dual embedding, so infeasible and unbounded problems are recognized from certificates rather
than guessed. It works on a sparse copy of the model (Eigen's sparse LDL^T on the normal equations, with
scaling, regularization and iterative refinement), so it handles LPs far beyond what the dense simplex code
can. The result is accurate to a relative 1e-8 (`SOPBarrier::set_tolerance`) and lies inside the optimal face:
it is not necessarily a vertex, since there is no crossover. Integrality is ignored, as everywhere else.
