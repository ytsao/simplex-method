#ifndef _SOPPARSER_H_
#define _SOPPARSER_H_

// Readers for the two plain-text formats used by the LP/MILP community
// (MIPLIB, Netlib, ...), producing an SOPProblem:
//
//   * MPS, free and fixed format (fixed format is tried when a file does not
//     parse as free format, e.g. Netlib files whose names contain spaces).
//   * CPLEX LP format, as written by CPLEX, Gurobi, SCIP, HiGHS, ...
//
// Files ending in .gz are decompressed on the fly when the program is built
// with zlib (SOP_HAVE_ZLIB defined, done by CMakeLists.txt when zlib exists).
//
// Usage:
//     SOPProblem problem = SOPReader::read("markshare_4_0.mps.gz");
//     problem.print_summary(std::cout);
//
// Quadratic terms, SOS, semi-continuous variables, indicator and other
// general constraints are rejected with an SOPParseError, as is any other
// malformed input; the error message carries the line number.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef SOP_HAVE_ZLIB
#include <zlib.h>
#endif

inline constexpr double SOP_INFINITY = std::numeric_limits<double>::infinity();

class SOPParseError : public std::runtime_error {
private:
    std::string message;
    int line_number;

    static std::string format(const std::string& file, int line, const std::string& msg){
      std::string where = file;
      if (line > 0) where += (where.empty() ? "line " : ":") + std::to_string(line);
      return where.empty() ? msg : where + ": " + msg;
    }

public:
    SOPParseError(const std::string& msg, int line = 0, const std::string& file = "")
      : std::runtime_error(format(file, line, msg)), message(msg), line_number(line) {
    }

    int line() const {
      return this->line_number;
    }

    // The same error, reported against the given file.
    SOPParseError in_file(const std::string& file) const {
      return SOPParseError(this->message, this->line_number, file);
    }
};

// A linear (mixed-integer) program in a solver-independent sparse form:
//
//     min or max   objective^T x + objective_offset
//     subject to   lhs_i <= sum_j a_ij x_j <= rhs_i    for every constraint i
//                  lb_j  <= x_j <= ub_j                for every variable j
//                  x_j integer                         for integer variables
//
// Missing bounds are +-SOP_INFINITY: a "<=" row has lhs = -SOP_INFINITY, an
// equality row has lhs == rhs. Binary variables are integer variables with
// bounds [0, 1].
struct SOPProblem {
    enum class Sense { Minimize, Maximize };
    enum class VarType { Continuous, Integer };

    struct Variable {
      std::string name;
      double lb = 0.0;
      double ub = SOP_INFINITY;
      VarType type = VarType::Continuous;
    };

    struct Constraint {
      std::string name;
      std::vector<int> indices;    // variable indices, increasing, no duplicates
      std::vector<double> values;  // nonzero coefficients, same order as indices
      double lhs = -SOP_INFINITY;
      double rhs = SOP_INFINITY;
    };

    std::string name;
    std::string objective_name;
    Sense sense = Sense::Minimize;
    double objective_offset = 0.0;
    std::vector<double> objective;  // objective[j] is the cost of variables[j]
    std::vector<Variable> variables;
    std::vector<Constraint> constraints;

    int num_variables() const {
      return (int)this->variables.size();
    }

    int num_constraints() const {
      return (int)this->constraints.size();
    }

    long long num_nonzeros() const {
      long long nnz = 0;
      for (const Constraint& con : this->constraints) nnz += (long long)con.indices.size();
      return nnz;
    }

    int num_integer_variables() const {
      int count = 0;
      for (const Variable& var : this->variables)
        if (var.type == VarType::Integer) count++;
      return count;
    }

    int num_binary_variables() const {
      int count = 0;
      for (const Variable& var : this->variables)
        if (var.type == VarType::Integer && var.lb == 0.0 && var.ub == 1.0) count++;
      return count;
    }

    // Index of the variable with this name, or -1.
    int find_variable(const std::string& var_name) const {
      for (int j = 0; j < num_variables(); ++j)
        if (this->variables[j].name == var_name) return j;
      return -1;
    }

    // Index of the constraint with this name, or -1.
    int find_constraint(const std::string& con_name) const {
      for (int i = 0; i < num_constraints(); ++i)
        if (this->constraints[i].name == con_name) return i;
      return -1;
    }

    void print_summary(std::ostream& os) const {
      int integers = num_integer_variables();
      int binaries = num_binary_variables();
      os << "problem    : " << (this->name.empty() ? "(unnamed)" : this->name) << "\n"
         << "objective  : " << (this->sense == Sense::Minimize ? "minimize" : "maximize");
      if (this->objective_offset != 0.0) os << " (constant " << this->objective_offset << ")";
      os << "\n"
         << "variables  : " << num_variables() << " (" << binaries << " binary, "
         << integers - binaries << " integer, " << num_variables() - integers << " continuous)\n"
         << "constraints: " << num_constraints() << "\n"
         << "nonzeros   : " << num_nonzeros() << "\n";
    }
};

namespace sop_detail {

// Values at or beyond this magnitude mean "no bound", as in most solvers.
inline constexpr double kInfinityThreshold = 1e30;

inline double clamp_infinity(double value){
  if (value >= kInfinityThreshold) return SOP_INFINITY;
  if (value <= -kInfinityThreshold) return -SOP_INFINITY;
  return value;
}

inline std::string to_upper(std::string s){
  for (char& ch : s) ch = (char)std::toupper((unsigned char)ch);
  return s;
}

inline std::string to_lower(std::string s){
  for (char& ch : s) ch = (char)std::tolower((unsigned char)ch);
  return s;
}

inline bool ends_with(const std::string& s, const std::string& suffix){
  return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline bool is_space(char ch){
  return std::isspace((unsigned char)ch) != 0;
}

inline std::vector<std::string> split_whitespace(const std::string& line){
  std::vector<std::string> tokens;
  std::size_t i = 0;
  while (i < line.size()){
    while (i < line.size() && is_space(line[i])) ++i;
    std::size_t start = i;
    while (i < line.size() && !is_space(line[i])) ++i;
    if (i > start) tokens.push_back(line.substr(start, i - start));
  }
  return tokens;
}

// Parses the whole string as a number ("1.5", "-2e3", "Inf", ...).
inline bool parse_number(const std::string& s, double& out){
  if (s.empty() || is_space(s[0])) return false;
  char* end = nullptr;
  double value = std::strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size() || std::isnan(value)) return false;
  out = value;
  return true;
}

// Sorts a row by variable index, adds up repeated variables and drops zeros.
inline void normalize_row(std::vector<int>& indices, std::vector<double>& values){
  std::vector<std::pair<int, double>> entries;
  entries.reserve(indices.size());
  for (std::size_t k = 0; k < indices.size(); ++k) entries.emplace_back(indices[k], values[k]);
  std::sort(entries.begin(), entries.end(),
            [](const std::pair<int, double>& a, const std::pair<int, double>& b){ return a.first < b.first; });

  indices.clear();
  values.clear();
  for (std::size_t k = 0; k < entries.size();){
    int index = entries[k].first;
    double sum = 0.0;
    for (; k < entries.size() && entries[k].first == index; ++k) sum += entries[k].second;
    if (sum != 0.0){
      indices.push_back(index);
      values.push_back(sum);
    }
  }
}

// ---------------------------------------------------------------------------
// MPS
// ---------------------------------------------------------------------------

class MpsParser {
private:
    enum class Section { None, ObjSense, ObjName, Rows, Columns, Rhs, Ranges, Bounds };

    // Row bookkeeping: L, G and E rows become constraints, the objective row
    // (the first N row unless OBJNAME says otherwise) feeds the objective,
    // and all other N rows are free rows that are dropped.
    static constexpr int kObjectiveRow = -1;
    static constexpr int kFreeRow = -2;

    struct Row {
      std::string name;
      char type;
      double rhs = 0.0;
      double range = 0.0;
      bool has_range = false;
      std::vector<int> indices;
      std::vector<double> values;
    };

    SOPProblem problem;
    bool fixed_format;
    Section section = Section::None;
    int line_number = 0;
    std::vector<Row> rows;
    std::unordered_map<std::string, int> row_index;
    std::unordered_map<std::string, int> column_index;
    std::vector<bool> lower_bound_given;  // per column: lower bound set in BOUNDS
    std::vector<bool> any_bound_given;    // per column: mentioned in BOUNDS
    std::vector<bool> from_marker;        // per column: declared inside INTORG/INTEND
    std::string wanted_objective;         // from OBJNAME
    bool have_objective = false;
    bool in_integer_block = false;

    [[noreturn]] void fail(const std::string& msg) const {
      throw SOPParseError(msg, this->line_number);
    }

    double number(const std::string& s) const {
      double value;
      if (!parse_number(s, value)) fail("expected a number, found '" + s + "'");
      return value;
    }

    void set_sense(const std::string& word){
      std::string w = to_upper(word);
      if (w == "MIN" || w == "MINIMIZE" || w == "MINIMISE") problem.sense = SOPProblem::Sense::Minimize;
      else if (w == "MAX" || w == "MAXIMIZE" || w == "MAXIMISE") problem.sense = SOPProblem::Sense::Maximize;
      else fail("unknown objective sense '" + word + "'");
    }

    int find_row(const std::string& name) const {
      auto it = row_index.find(name);
      if (it == row_index.end()) fail("unknown row '" + name + "'");
      return it->second;
    }

    int find_column(const std::string& name) const {
      auto it = column_index.find(name);
      if (it == column_index.end()) fail("unknown column '" + name + "'");
      return it->second;
    }

    int column(const std::string& name){
      auto it = column_index.find(name);
      if (it != column_index.end()) return it->second;

      SOPProblem::Variable var;
      var.name = name;
      if (in_integer_block) var.type = SOPProblem::VarType::Integer;
      int index = (int)problem.variables.size();
      problem.variables.push_back(var);
      problem.objective.push_back(0.0);
      lower_bound_given.push_back(false);
      any_bound_given.push_back(false);
      from_marker.push_back(in_integer_block);
      column_index.emplace(name, index);
      return index;
    }

    // Returns true if the line opened a new section, false if it holds data.
    bool header(const std::string& line, const std::vector<std::string>& tokens){
      std::string key = to_upper(tokens[0]);
      // Free MPS lets data lines start in column 1, so "RHS  c1  5" is data
      // (RHS is the usual set name), while a section keyword stands alone.
      bool data_section = section != Section::None && section != Section::ObjSense && section != Section::ObjName;
      if (tokens.size() > 1 && data_section &&
          (key == "ROWS" || key == "COLUMNS" || key == "RHS" || key == "RANGES" || key == "BOUNDS"))
        return false;

      if (key == "NAME"){
        std::size_t start = line.find_first_not_of(" \t", 4);
        std::size_t end = line.find_last_not_of(" \t");
        problem.name = start == std::string::npos ? "" : line.substr(start, end - start + 1);
        section = Section::None;
      }
      else if (key == "OBJSENSE" || key == "OBJSENCE"){
        section = Section::ObjSense;
        if (tokens.size() > 1) set_sense(tokens[1]);
      }
      else if (key == "OBJNAME"){
        if (!rows.empty() || have_objective) fail("OBJNAME must come before ROWS");
        section = Section::ObjName;
        if (tokens.size() > 1) wanted_objective = tokens[1];
      }
      else if (key == "ROWS") section = Section::Rows;
      else if (key == "COLUMNS") section = Section::Columns;
      else if (key == "RHS") section = Section::Rhs;
      else if (key == "RANGES") section = Section::Ranges;
      else if (key == "BOUNDS") section = Section::Bounds;
      else if (key == "QUADOBJ" || key == "QSECTION" || key == "QMATRIX" || key == "QCMATRIX" ||
               key == "SOS" || key == "SETS" || key == "INDICATORS" || key == "GENCONS" ||
               key == "PWLOBJ" || key == "CSECTION" || key == "DELAYEDROWS" || key == "LAZYCONS" ||
               key == "USERCUTS" || key == "MODELCUTS" || key == "BRANCH")
        fail("MPS section " + key + " is not supported (only linear (MI)LPs are)");
      else if (section == Section::None)
        fail("unknown MPS section '" + tokens[0] + "'");
      else
        return false;  // free MPS allows data lines to start in column 1
      return true;
    }

    void rows_line(const std::vector<std::string>& tokens){
      if (tokens.size() != 2 || tokens[0].size() != 1) fail("expected a row type (N, L, G, E) and a row name");
      const std::string& name = tokens[1];
      if (row_index.count(name)) fail("duplicate row '" + name + "'");

      char type = (char)std::toupper((unsigned char)tokens[0][0]);
      if (type == 'N'){
        if (!have_objective && (wanted_objective.empty() || wanted_objective == name)){
          have_objective = true;
          problem.objective_name = name;
          row_index.emplace(name, kObjectiveRow);
        }
        else{
          row_index.emplace(name, kFreeRow);
        }
      }
      else if (type == 'L' || type == 'G' || type == 'E'){
        row_index.emplace(name, (int)rows.size());
        Row row;
        row.name = name;
        row.type = type;
        rows.push_back(row);
      }
      else{
        fail("unknown row type '" + tokens[0] + "'");
      }
    }

    void columns_line(const std::vector<std::string>& tokens){
      if (tokens.size() >= 3 && to_upper(tokens[1]) == "'MARKER'"){
        std::string marker = to_upper(tokens[2]);
        if (marker == "'INTORG'") in_integer_block = true;
        else if (marker == "'INTEND'") in_integer_block = false;
        else fail("unknown marker " + tokens[2]);
        return;
      }
      if (tokens.size() != 3 && tokens.size() != 5)
        fail("expected a column name followed by one or two (row, value) pairs");

      int col = column(tokens[0]);
      for (std::size_t k = 1; k + 1 < tokens.size(); k += 2){
        int row = find_row(tokens[k]);
        double value = number(tokens[k + 1]);
        if (row == kObjectiveRow) problem.objective[col] += value;
        else if (row >= 0){
          rows[row].indices.push_back(col);
          rows[row].values.push_back(value);
        }
      }
    }

    // RHS and RANGES lines: [set name] row value [row value]. The set name
    // is optional, so an odd number of tokens means it is present.
    void rhs_or_ranges_line(const std::vector<std::string>& tokens, bool is_rhs){
      std::size_t first = tokens.size() % 2;
      if (tokens.size() - first < 2 || tokens.size() - first > 4)
        fail(std::string("expected [set name] followed by one or two (row, value) pairs in ") +
             (is_rhs ? "RHS" : "RANGES"));

      for (std::size_t k = first; k + 1 < tokens.size(); k += 2){
        int row = find_row(tokens[k]);
        double value = number(tokens[k + 1]);
        if (row < 0){
          // The objective's RHS is minus its constant term; ranges on N rows are meaningless.
          if (is_rhs && row == kObjectiveRow) problem.objective_offset = -value;
        }
        else if (is_rhs){
          rows[row].rhs = value;
        }
        else{
          rows[row].range = value;
          rows[row].has_range = true;
        }
      }
    }

    // BOUNDS lines: type [set name] column [value].
    void bounds_line(const std::vector<std::string>& tokens){
      std::string type = to_upper(tokens[0]);
      bool needs_value = type == "UP" || type == "LO" || type == "FX" || type == "LI" || type == "UI";
      bool takes_no_value = type == "FR" || type == "MI" || type == "PL" || type == "BV";
      if (type == "SC") fail("semi-continuous bounds (SC) are not supported");
      if (!needs_value && !takes_no_value) fail("unknown bound type '" + tokens[0] + "'");

      std::string col_name, value_text;
      if (needs_value){
        if (tokens.size() == 4){ col_name = tokens[2]; value_text = tokens[3]; }
        else if (tokens.size() == 3){ col_name = tokens[1]; value_text = tokens[2]; }
        else fail("expected " + type + " [set name] column value");
      }
      else{
        // Some writers append a (meaningless) value, so "FR x 0" and "FR BND x"
        // both have 3 tokens: it is a set name unless the second token is a column.
        double ignored;
        if (tokens.size() == 2) col_name = tokens[1];
        else if (tokens.size() == 3)
          col_name = column_index.count(tokens[1]) && parse_number(tokens[2], ignored) ? tokens[1] : tokens[2];
        else if (tokens.size() == 4) col_name = tokens[2];
        else fail("expected " + type + " [set name] column");
      }

      int col = find_column(col_name);
      SOPProblem::Variable& var = problem.variables[col];
      double value = needs_value ? clamp_infinity(number(value_text)) : 0.0;
      any_bound_given[col] = true;

      if (type == "UP" || type == "UI"){
        var.ub = value;
        // CPLEX/Gurobi convention: a negative upper bound without a lower
        // bound makes the lower bound -infinity instead of an infeasible 0.
        if (value < 0.0 && !lower_bound_given[col]) var.lb = -SOP_INFINITY;
      }
      else if (type == "LO" || type == "LI"){
        var.lb = value;
        lower_bound_given[col] = true;
      }
      else if (type == "FX"){
        var.lb = value;
        var.ub = value;
        lower_bound_given[col] = true;
      }
      else if (type == "FR"){
        var.lb = -SOP_INFINITY;
        var.ub = SOP_INFINITY;
        lower_bound_given[col] = true;
      }
      else if (type == "MI"){
        var.lb = -SOP_INFINITY;
        lower_bound_given[col] = true;
      }
      else if (type == "PL"){
        var.ub = SOP_INFINITY;
      }
      else if (type == "BV"){
        var.lb = 0.0;
        var.ub = 1.0;
        lower_bound_given[col] = true;
      }

      if (type == "BV" || type == "LI" || type == "UI") var.type = SOPProblem::VarType::Integer;
    }

    void finish(){
      // As in CPLEX, Gurobi and SCIP, integer columns declared between
      // INTORG/INTEND markers that get no bound at all are binary.
      for (int j = 0; j < problem.num_variables(); ++j)
        if (from_marker[j] && !any_bound_given[j]) problem.variables[j].ub = 1.0;

      problem.constraints.reserve(rows.size());
      for (Row& row : rows){
        SOPProblem::Constraint con;
        con.name = row.name;
        double r = row.range;
        if (row.type == 'L'){
          con.rhs = row.rhs;
          if (row.has_range) con.lhs = row.rhs - std::fabs(r);
        }
        else if (row.type == 'G'){
          con.lhs = row.rhs;
          if (row.has_range) con.rhs = row.rhs + std::fabs(r);
        }
        else{
          con.lhs = row.rhs;
          con.rhs = row.rhs;
          if (row.has_range && r > 0.0) con.rhs = row.rhs + r;
          if (row.has_range && r < 0.0) con.lhs = row.rhs + r;
        }
        con.lhs = clamp_infinity(con.lhs);
        con.rhs = clamp_infinity(con.rhs);
        con.indices = std::move(row.indices);
        con.values = std::move(row.values);
        normalize_row(con.indices, con.values);
        problem.constraints.push_back(std::move(con));
      }
    }

    // Fixed-format MPS places fields in columns 2-3, 5-12, 15-22, 25-36,
    // 40-47 and 50-61, so names may contain spaces. Returns the non-empty
    // fields in the order the free-format handlers expect.
    std::vector<std::string> fixed_fields(const std::string& line) const {
      auto field = [&line](std::size_t first_col, std::size_t last_col){
        if (line.size() < first_col) return std::string();
        std::string f = line.substr(first_col - 1, last_col - first_col + 1);
        std::size_t b = f.find_first_not_of(" \t");
        if (b == std::string::npos) return std::string();
        return f.substr(b, f.find_last_not_of(" \t") - b + 1);
      };
      std::vector<std::string> words = split_whitespace(line);
      if (section == Section::ObjSense || section == Section::ObjName ||
          (section == Section::Columns && words.size() >= 3 && to_upper(words[1]) == "'MARKER'"))
        return words;

      std::string f[6] = {field(2, 3), field(5, 12), field(15, 22), field(25, 36), field(40, 47), field(50, 61)};
      std::vector<std::string> out;
      auto add = [&out](const std::string& v){ if (!v.empty()) out.push_back(v); };
      if (section == Section::Rows){ add(f[0]); add(f[1]); }
      else if (section == Section::Bounds){ add(f[0]); add(f[1]); add(f[2]); add(f[3]); }
      else if (section == Section::Columns){
        out.push_back(f[1]); out.push_back(f[2]); out.push_back(f[3]);
        if (!f[4].empty()){ out.push_back(f[4]); out.push_back(f[5]); }
      }
      else{  // RHS, RANGES: the set name (field 2) may be blank
        add(f[1]); out.push_back(f[2]); out.push_back(f[3]);
        if (!f[4].empty()){ out.push_back(f[4]); out.push_back(f[5]); }
      }
      return out;
    }

public:
    explicit MpsParser(bool fixed) : fixed_format(fixed) {
    }

    SOPProblem parse(const std::string& text){
      std::istringstream in(text);
      std::string line;
      while (std::getline(in, line)){
        ++line_number;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::size_t first = line.find_first_not_of(" \t");
        if (first == std::string::npos || line[first] == '*') continue;

        std::vector<std::string> tokens = split_whitespace(line);
        if (first == 0){
          if (to_upper(tokens[0]) == "ENDATA") break;
          if (header(line, tokens)) continue;
        }
        if (fixed_format) tokens = fixed_fields(line);

        switch (section){
          case Section::None:
            fail("data line outside of any section");
          case Section::ObjSense:
            set_sense(tokens[0]);
            break;
          case Section::ObjName:
            if (!rows.empty() || have_objective) fail("OBJNAME must come before ROWS");
            wanted_objective = tokens[0];
            break;
          case Section::Rows:
            rows_line(tokens);
            break;
          case Section::Columns:
            columns_line(tokens);
            break;
          case Section::Rhs:
            rhs_or_ranges_line(tokens, true);
            break;
          case Section::Ranges:
            rhs_or_ranges_line(tokens, false);
            break;
          case Section::Bounds:
            bounds_line(tokens);
            break;
        }
      }
      finish();
      return std::move(problem);
    }
};

// ---------------------------------------------------------------------------
// CPLEX LP format
// ---------------------------------------------------------------------------

struct LpToken {
    enum class Kind { Name, Number, Operator, Colon };
    Kind kind;
    std::string text;
    double value = 0.0;
    int line = 0;
};

class LpParser {
private:
    enum class Section { None, Objective, Constraints, UserCuts, Bounds, Generals, Binaries, End };

    struct LinearExpr {
      std::vector<int> indices;
      std::vector<double> values;
      double constant = 0.0;
    };

    SOPProblem problem;
    std::unordered_map<std::string, int> column_index;
    std::vector<LpToken> tokens;
    std::size_t pos = 0;
    bool seen_objective = false;
    bool in_objective = false;

    [[noreturn]] static void fail(const std::string& msg, int line){
      throw SOPParseError(msg, line);
    }

    // ---- tokens -----------------------------------------------------------

    // Names end at whitespace or an operator. '*', '[' and ']' are operators
    // only at the start of a token, so names such as "FLAV*1" or "x[3]" work.
    static bool ends_name(char ch){
      return is_space(ch) || ch == '+' || ch == '-' || ch == '^' || ch == ':' ||
             ch == '<' || ch == '>' || ch == '=' || ch == '\\';
    }

    static void tokenize(const std::string& s, std::size_t from, int line, std::vector<LpToken>& out){
      std::size_t i = from, n = s.size();
      while (i < n){
        char ch = s[i];
        if (is_space(ch)){ ++i; continue; }

        LpToken tok;
        tok.line = line;
        if (std::isdigit((unsigned char)ch) || (ch == '.' && i + 1 < n && std::isdigit((unsigned char)s[i + 1]))){
          // digits [. digits] [e [+-] digits]
          std::size_t j = i;
          while (j < n && std::isdigit((unsigned char)s[j])) ++j;
          if (j < n && s[j] == '.'){
            ++j;
            while (j < n && std::isdigit((unsigned char)s[j])) ++j;
          }
          if (j < n && (s[j] == 'e' || s[j] == 'E')){
            std::size_t k = j + 1;
            if (k < n && (s[k] == '+' || s[k] == '-')) ++k;
            if (k < n && std::isdigit((unsigned char)s[k])){
              j = k;
              while (j < n && std::isdigit((unsigned char)s[j])) ++j;
            }
          }
          if (j < n && !ends_name(s[j]) && s[j] != '*' && s[j] != '[' && s[j] != ']'){
            // A name starting with digits, such as "1MINHCO1". The format
            // forbids these, but SCIP writes them and Netlib models have them.
            // (So a coefficient must be separated from its variable: "3 x".)
            while (j < n && !ends_name(s[j])) ++j;
            tok.kind = LpToken::Kind::Name;
            tok.text = s.substr(i, j - i);
          }
          else{
            tok.kind = LpToken::Kind::Number;
            tok.text = s.substr(i, j - i);
            tok.value = std::strtod(tok.text.c_str(), nullptr);
          }
          i = j;
        }
        else if (s.compare(i, 3, "<->") == 0){
          fail("indicator constraints are not supported", line);
        }
        else if (s.compare(i, 2, "<=") == 0 || s.compare(i, 2, ">=") == 0 || s.compare(i, 2, "=<") == 0 ||
                 s.compare(i, 2, "=>") == 0 || s.compare(i, 2, "->") == 0){
          tok.kind = LpToken::Kind::Operator;
          tok.text = s.substr(i, 2);
          i += 2;
        }
        else if (ch == '+' || ch == '-' || ch == '*' || ch == '^' || ch == '<' || ch == '>' || ch == '=' ||
                 ch == '[' || ch == ']'){
          tok.kind = LpToken::Kind::Operator;
          tok.text = std::string(1, ch);
          ++i;
        }
        else if (ch == ':'){
          tok.kind = LpToken::Kind::Colon;
          tok.text = ":";
          ++i;
        }
        else{
          std::size_t j = i;
          while (j < n && !ends_name(s[j])) ++j;
          tok.kind = LpToken::Kind::Name;
          tok.text = s.substr(i, j - i);
          i = j;
        }
        out.push_back(std::move(tok));
      }
    }

    bool at_end() const {
      return pos >= tokens.size();
    }

    const LpToken& peek(std::size_t ahead = 0) const {
      return tokens[pos + ahead];
    }

    bool has(std::size_t ahead) const {
      return pos + ahead < tokens.size();
    }

    int current_line() const {
      if (tokens.empty()) return 0;
      return at_end() ? tokens.back().line : peek().line;
    }

    bool is_operator(std::size_t ahead, const char* op) const {
      return has(ahead) && peek(ahead).kind == LpToken::Kind::Operator && peek(ahead).text == op;
    }

    // A name, or a number where only a name can stand (names made of digits only, e.g. "3001").
    bool is_name(std::size_t ahead) const {
      return has(ahead) && (peek(ahead).kind == LpToken::Kind::Name || peek(ahead).kind == LpToken::Kind::Number);
    }

    bool is_label(std::size_t ahead) const {
      return is_name(ahead) && has(ahead + 1) && peek(ahead + 1).kind == LpToken::Kind::Colon;
    }

    bool is_sense(std::size_t ahead = 0) const {
      if (!has(ahead) || peek(ahead).kind != LpToken::Kind::Operator) return false;
      const std::string& t = peek(ahead).text;
      return t == "<=" || t == ">=" || t == "=" || t == "<" || t == ">" || t == "=<" || t == "=>";
    }

    // 'L' for <=, 'G' for >=, 'E' for =
    char read_sense(const std::string& context){
      if (is_operator(0, "->")) fail("indicator constraints are not supported", current_line());
      if (!is_sense()) fail("expected '<=', '>=' or '=' " + context, current_line());
      const std::string& t = peek().text;
      ++pos;
      if (t[0] == '<' || t == "=<") return 'L';
      if (t[0] == '>' || t == "=>") return 'G';
      return 'E';
    }

    static char flip(char sense){
      return sense == 'L' ? 'G' : sense == 'G' ? 'L' : 'E';
    }

    static bool is_infinity_word(const std::string& word){
      std::string w = to_lower(word);
      return w == "inf" || w == "infinity";
    }

    // [+|-]... (number | inf | infinity)
    double read_value(const std::string& context){
      double sign = 1.0;
      while (is_operator(0, "+") || is_operator(0, "-")){
        if (peek().text == "-") sign = -sign;
        ++pos;
      }
      if (!at_end() && peek().kind == LpToken::Kind::Number){
        double value = sign * peek().value;
        ++pos;
        return clamp_infinity(value);
      }
      if (!at_end() && peek().kind == LpToken::Kind::Name && is_infinity_word(peek().text)){
        ++pos;
        return sign * SOP_INFINITY;
      }
      fail("expected a number " + context, current_line());
    }

    int column(const std::string& name){
      auto it = column_index.find(name);
      if (it != column_index.end()) return it->second;

      SOPProblem::Variable var;
      var.name = name;
      int index = (int)problem.variables.size();
      problem.variables.push_back(var);
      problem.objective.push_back(0.0);
      column_index.emplace(name, index);
      return index;
    }

    void reject_nonlinear(){
      if (is_operator(0, "^") || is_operator(0, "*"))
        fail("quadratic terms are not supported", current_line());
    }

    // Gurobi writes the objective constant as a term "+ 7.5 Constant" and
    // fixes Constant to 1 in Bounds; that pseudo-variable is not kept.
    static constexpr const char* kGurobiConstant = "Constant";

    void add_term(LinearExpr& expr, const std::string& name, double coef){
      if (in_objective && name == kGurobiConstant && !column_index.count(name)){
        expr.constant += coef;
        return;
      }
      expr.indices.push_back(column(name));
      expr.values.push_back(coef);
    }

    // Reads a sum of terms "[+|-] [coefficient] [variable]". Stops at a
    // comparison operator, at the end of the section, or at a term without a
    // leading sign after the first: that is where the next constraint starts.
    void read_expression(LinearExpr& expr){
      bool first = true;
      while (!at_end()){
        if (is_sense()) break;
        if (is_operator(0, "[")) fail("quadratic terms are not supported", current_line());
        if (is_operator(0, "->")) fail("indicator constraints are not supported", current_line());

        double sign = 1.0;
        bool signed_term = false;
        while (is_operator(0, "+") || is_operator(0, "-")){
          if (peek().text == "-") sign = -sign;
          signed_term = true;
          ++pos;
        }
        if (!first && !signed_term) break;
        if (at_end()) fail("expected a term after '+' or '-'", current_line());
        if (is_label(0)){
          if (signed_term) fail("unexpected label '" + peek().text + ":'", current_line());
          break;
        }

        const LpToken& tok = peek();
        if (tok.kind == LpToken::Kind::Number){
          double coef = sign * tok.value;
          ++pos;
          if (is_operator(0, "*") && is_name(1)) ++pos;
          if (is_name(0) && !is_label(0)){  // a number right after a coefficient is a variable name
            add_term(expr, peek().text, coef);
            ++pos;
            reject_nonlinear();
          }
          else if (column_index.count(tok.text)){
            // Gurobi omits coefficients of 1 even for names made of digits:
            // "20063000: 10209000 + 10359001 - C0063000 = 0"
            add_term(expr, tok.text, sign);
            reject_nonlinear();
          }
          else{
            expr.constant += coef;
          }
        }
        else if (tok.kind == LpToken::Kind::Name){
          add_term(expr, tok.text, sign);
          ++pos;
          reject_nonlinear();
        }
        else if (tok.kind == LpToken::Kind::Operator && tok.text == "["){
          fail("quadratic terms are not supported", tok.line);
        }
        else{
          fail("unexpected '" + tok.text + "'", tok.line);
        }
        first = false;
      }
    }

    static void apply(SOPProblem::Constraint& con, char sense, double value){
      if (sense != 'G') con.rhs = std::min(con.rhs, value);
      if (sense != 'L') con.lhs = std::max(con.lhs, value);
    }

    static void apply_bound(SOPProblem::Variable& var, char sense, double value){
      if (sense != 'G') var.ub = value;
      if (sense != 'L') var.lb = value;
    }

    // ---- sections ---------------------------------------------------------

    void parse_objective(){
      if (is_label(0)){
        problem.objective_name = peek().text;
        pos += 2;
      }
      LinearExpr expr;
      in_objective = true;
      read_expression(expr);
      in_objective = false;
      if (!at_end()) fail("unexpected '" + peek().text + "' in objective", current_line());
      for (std::size_t k = 0; k < expr.indices.size(); ++k) problem.objective[expr.indices[k]] += expr.values[k];
      problem.objective_offset += expr.constant;
    }

    // [name:] expression sense value
    // [name:] value sense expression [sense value]     (ranged constraint)
    void parse_constraints(){
      while (!at_end()){
        SOPProblem::Constraint con;
        if (is_label(0)){
          con.name = peek().text;
          pos += 2;
        }
        else{
          con.name = "c" + std::to_string(problem.constraints.size() + 1);
        }
        std::string where = "in constraint '" + con.name + "'";

        LinearExpr left;
        read_expression(left);
        char first_sense = read_sense(where);

        LinearExpr* expr = &left;
        LinearExpr middle;
        if (!left.indices.empty()){
          apply(con, first_sense, read_value(where) - left.constant);
        }
        else{
          read_expression(middle);
          if (middle.indices.empty()){
            // A row without variables, e.g. "r: = 0" (SCIP writes empty rows that way).
            apply(con, first_sense, middle.constant - left.constant);
            problem.constraints.push_back(std::move(con));
            continue;
          }
          apply(con, flip(first_sense), left.constant - middle.constant);
          if (is_sense()){
            char second_sense = read_sense(where);
            apply(con, second_sense, read_value(where) - middle.constant);
          }
          expr = &middle;
        }
        if (is_operator(0, "->")) fail("indicator constraints are not supported", current_line());

        con.indices = std::move(expr->indices);
        con.values = std::move(expr->values);
        normalize_row(con.indices, con.values);
        problem.constraints.push_back(std::move(con));
      }
    }

    // x <= v | x >= v | x = v | v <= x | v <= x <= w | x free
    void parse_bounds(){
      while (!at_end()){
        bool numeric = peek().kind == LpToken::Kind::Number;
        bool free_follows = has(1) && peek(1).kind == LpToken::Kind::Name && to_lower(peek(1).text) == "free";
        bool named = peek().kind == LpToken::Kind::Name && !is_infinity_word(peek().text);
        if (named || (numeric && free_follows)){
          std::string name = peek().text;
          ++pos;
          if (free_follows){
            ++pos;
            SOPProblem::Variable& var = problem.variables[column(name)];
            var.lb = -SOP_INFINITY;
            var.ub = SOP_INFINITY;
            continue;
          }
          std::string where = "in bound of '" + name + "'";
          char sense = read_sense(where);
          double value = read_value(where);
          if (name == kGurobiConstant && !column_index.count(name)) continue;  // "Constant = 1"
          apply_bound(problem.variables[column(name)], sense, value);
          continue;
        }

        std::string first_text = peek().text;
        double value = read_value("or variable in bounds");
        char sense = read_sense("in bounds");
        if (!is_name(0)) fail("expected a variable name in bounds", current_line());
        const LpToken& second = peek();
        ++pos;
        if (numeric && second.kind == LpToken::Kind::Number && !is_sense() &&
            column_index.count(first_text) && !column_index.count(second.text)){
          // "3001 <= 5": an upper bound on the variable named 3001
          apply_bound(problem.variables[column(first_text)], sense, clamp_infinity(second.value));
          continue;
        }
        std::string name = second.text;
        std::string where = "in bound of '" + name + "'";
        apply_bound(problem.variables[column(name)], flip(sense), value);
        if (is_sense()){
          sense = read_sense(where);
          double upper = read_value(where);
          apply_bound(problem.variables[column(name)], sense, upper);
        }
      }
    }

    void parse_integers(bool binary){
      for (; !at_end(); ++pos){
        if (!is_name(0))
          fail("expected a variable name, found '" + peek().text + "'", current_line());
        SOPProblem::Variable& var = problem.variables[column(peek().text)];
        var.type = SOPProblem::VarType::Integer;
        if (binary){
          var.lb = std::max(var.lb, 0.0);
          var.ub = std::min(var.ub, 1.0);
        }
      }
    }

    void parse_section(Section section){
      pos = 0;
      switch (section){
        case Section::None:
          if (!tokens.empty()) fail("expected 'Minimize' or 'Maximize' before '" + tokens[0].text + "'", tokens[0].line);
          break;
        case Section::Objective: parse_objective(); break;
        case Section::Constraints: parse_constraints(); break;
        case Section::UserCuts: break;  // cuts only tighten the LP relaxation; the problem is unchanged
        case Section::Bounds: parse_bounds(); break;
        case Section::Generals: parse_integers(false); break;
        case Section::Binaries: parse_integers(true); break;
        case Section::End: break;
      }
      tokens.clear();
    }

    // Section keywords are recognized as the first word(s) of a line. Returns
    // false if the line does not start a section; otherwise sets `section`
    // and `rest` to where the remainder of the line (e.g. "obj: x + y") starts.
    bool section_keyword(const std::string& line, int line_number, Section& section, std::size_t& rest){
      std::size_t b1 = line.find_first_not_of(" \t");
      if (b1 == std::string::npos) return false;
      std::size_t e1 = b1;
      while (e1 < line.size() && !is_space(line[e1])) ++e1;
      std::size_t b2 = e1;
      while (b2 < line.size() && is_space(line[b2])) ++b2;
      std::size_t e2 = b2;
      while (e2 < line.size() && !is_space(line[e2])) ++e2;
      std::string w1 = to_lower(line.substr(b1, e1 - b1));
      std::string w2 = to_lower(line.substr(b2, e2 - b2));

      if ((w1 == "subject" && w2 == "to") || (w1 == "such" && w2 == "that") || (w1 == "lazy" && w2 == "constraints")){
        section = Section::Constraints;
        rest = e2;
        return true;
      }
      if (w1 == "user" && w2 == "cuts"){
        section = Section::UserCuts;
        rest = e2;
        return true;
      }
      if ((w1 == "general" || w1 == "gen") && w2 == "constraints")
        fail("general constraints are not supported", line_number);

      if (w1 == "minimize" || w1 == "minimise" || w1 == "minimum" || w1 == "min" ||
          w1 == "maximize" || w1 == "maximise" || w1 == "maximum" || w1 == "max"){
        if (w2 == "multi-objectives") fail("multiple objectives are not supported", line_number);
        if (seen_objective) fail("more than one objective section", line_number);
        seen_objective = true;
        problem.sense = w1.compare(0, 3, "max") == 0 ? SOPProblem::Sense::Maximize : SOPProblem::Sense::Minimize;
        section = Section::Objective;
      }
      else if (w1 == "st" || w1 == "s.t." || w1 == "st.") section = Section::Constraints;
      else if (w1 == "bounds" || w1 == "bound") section = Section::Bounds;
      else if (w1 == "general" || w1 == "generals" || w1 == "gen") section = Section::Generals;
      else if (w1 == "binary" || w1 == "binaries" || w1 == "bin") section = Section::Binaries;
      else if (w1 == "end") section = Section::End;
      else if (w1 == "semi-continuous" || w1 == "semicontinuous" || w1 == "semis" || w1 == "semi")
        fail("semi-continuous variables are not supported", line_number);
      else if (w1 == "sos" || w1 == "sos1" || w1 == "sos2")
        fail("SOS constraints are not supported", line_number);
      else if (w1 == "pwlobj")
        fail("piecewise-linear objectives are not supported", line_number);
      else return false;
      rest = e1;
      return true;
    }

public:
    SOPProblem parse(const std::string& text){
      std::istringstream in(text);
      std::string line;
      int line_number = 0;
      Section section = Section::None;
      while (std::getline(in, line)){
        ++line_number;
        std::size_t comment = line.find('\\');
        if (comment != std::string::npos) line.erase(comment);

        Section next;
        std::size_t rest = 0;
        if (section_keyword(line, line_number, next, rest)){
          parse_section(section);  // a section's expressions may span lines
          section = next;
          if (section == Section::End) break;
        }
        tokenize(line, rest, line_number, tokens);
      }
      parse_section(section);
      return std::move(problem);
    }
};

}  // namespace sop_detail

// Auto reads free-format MPS and falls back to fixed-format column positions
// when that fails (needed for names containing spaces).
enum class SOPMpsFormat { Auto, Free, Fixed };

class SOPReader {
public:
    // Picks the format from the file name: *.mps, *.lp, optionally followed by .gz.
    static SOPProblem read(const std::string& path){
      std::string name = sop_detail::to_lower(path);
      if (sop_detail::ends_with(name, ".gz")) name.resize(name.size() - 3);
      if (sop_detail::ends_with(name, ".mps")) return read_mps(path);
      if (sop_detail::ends_with(name, ".lp")) return read_lp(path);
      throw SOPParseError("cannot tell the format of '" + path + "' from its name: expected .mps, .lp, .mps.gz or .lp.gz");
    }

    static SOPProblem read_mps(const std::string& path, SOPMpsFormat format = SOPMpsFormat::Auto){
      try{
        return parse_mps(read_file(path), format);
      }
      catch (const SOPParseError& e){
        throw e.in_file(path);
      }
    }

    static SOPProblem read_lp(const std::string& path){
      try{
        return parse_lp(read_file(path));
      }
      catch (const SOPParseError& e){
        throw e.in_file(path);
      }
    }

    // Parse file contents that are already in memory.
    static SOPProblem parse_mps(const std::string& text, SOPMpsFormat format = SOPMpsFormat::Auto){
      if (format != SOPMpsFormat::Auto) return sop_detail::MpsParser(format == SOPMpsFormat::Fixed).parse(text);
      try{
        return sop_detail::MpsParser(false).parse(text);
      }
      catch (const SOPParseError& free_error){
        // Fixed-format files whose names contain spaces only parse by column
        // position; if that fails too, the free-format error is the useful one.
        try{
          return sop_detail::MpsParser(true).parse(text);
        }
        catch (const SOPParseError&){
          throw free_error;
        }
      }
    }

    static SOPProblem parse_lp(const std::string& text){
      return sop_detail::LpParser().parse(text);
    }

    static std::string read_file(const std::string& path){
      if (sop_detail::ends_with(sop_detail::to_lower(path), ".gz")){
#ifdef SOP_HAVE_ZLIB
        gzFile file = gzopen(path.c_str(), "rb");
        if (file == nullptr) throw SOPParseError("cannot open '" + path + "'");
        std::string text;
        std::vector<char> buffer(1 << 16);
        int count;
        while ((count = gzread(file, buffer.data(), (unsigned)buffer.size())) > 0) text.append(buffer.data(), count);
        bool failed = count < 0;
        gzclose(file);
        if (failed) throw SOPParseError("cannot decompress '" + path + "'");
        return text;
#else
        throw SOPParseError("cannot read '" + path + "': built without zlib, decompress it first (gunzip)");
#endif
      }
      std::ifstream file(path, std::ios::binary);
      if (!file) throw SOPParseError("cannot open '" + path + "'");
      std::ostringstream text;
      text << file.rdbuf();
      return text.str();
    }
};

#endif
