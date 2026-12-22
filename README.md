# Simplex method
A well-known method for solving linear programming, simplex method.

For implementing issue, I used C++ with Eigen Library to do complicate linear algebra more efficient.

The ultimate goal is to build a geneal MIP Solver.

In current version, only include "primal simplex method" & "dual simplex method"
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
`SOPModelBuilder` turns it into the dense `SOPModel` the simplex code uses, so it suits small instances.
Quadratic terms, SOS, semi-continuous variables and indicator constraints are rejected with an error.

From the command line:
```cmd
./simplex problem.mps       # read the file and print its size
./simplex problem.mps 2     # ... and run the solver on it (1: primal, 2: dual simplex)
ctest                       # run the parser tests (in the build directory)
```
