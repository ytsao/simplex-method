#ifndef _SOPNETWORK_H_
#define _SOPNETWORK_H_

#include "SOPStatus.hpp"
#include "SOPModel.hpp"

// Minimum-cost flow problem on a directed graph:
//   min  sum_a cost_a x_a
//   s.t. sum_{a leaving i} x_a - sum_{a entering i} x_a = supply_i   for every node i
//        lower_a <= x_a <= upper_a                                  for every arc a
// A node with positive supply sends flow, one with negative supply (a demand)
// receives it. Bounds may be infinite: lower = -SOPNetwork::INF and
// upper = SOPNetwork::INF (any |value| >= 1e30 counts as infinite). Arcs may be
// parallel or loops (src == dst).
class SOPNetwork {
public:
    struct Arc {
      int src;
      int dst;
      double cost;
      double lower;
      double upper;
    };

    static constexpr double INF = std::numeric_limits<double>::infinity();

    int add_node(double supply = 0.0){
      this->supplies.push_back(supply);
      return (int)this->supplies.size() - 1;
    }

    void set_supply(int node, double supply){
      check_node(node);
      this->supplies[node] = supply;
    }

    int add_arc(int src, int dst, double cost, double lower = 0.0, double upper = INF){
      check_node(src);
      check_node(dst);
      this->arcs.push_back(Arc{src, dst, cost, lower, upper});
      return (int)this->arcs.size() - 1;
    }

    int num_nodes() const { return (int)this->supplies.size(); }
    int num_arcs() const { return (int)this->arcs.size(); }
    double get_supply(int node) const { return this->supplies.at(node); }
    const Arc& get_arc(int arc) const { return this->arcs.at(arc); }

private:
    std::vector<double> supplies;
    std::vector<Arc> arcs;

    void check_node(int node) const {
      if (node < 0 || node >= num_nodes())
        throw std::out_of_range("node " + std::to_string(node) + " does not exist");
    }
};

// Primal network simplex method for SOPNetwork (Ahuja, Magnanti, Orlin,
// "Network Flows", ch. 11; the bookkeeping follows LEMON's NetworkSimplex).
//
// Internally every arc gets lower bound 0 (x = lower + y; an arc with only an
// upper bound is reversed, x = upper - y; a free arc becomes two opposite
// arcs). A basis is a spanning tree: tree arcs may have any flow, every other
// arc sits at its lower (0) or upper bound. The start is an artificial root
// joined to every node by an artificial arc of big-M cost carrying the node's
// supply. Node potentials pi make every tree arc's reduced cost
// cost + pi[src] - pi[dst] zero; an arc at its lower bound with negative
// reduced cost (or at its upper bound with positive) enters the tree, flow is
// pushed around the cycle it closes, and a blocking arc leaves.
//
//   pricing:  block search, the most violating arc in the next block of
//             about sqrt(#arcs) arcs (the first block with one wins);
//   leaving:  Cunningham's rule, the last blocking arc met when walking the
//             cycle from its apex in the direction of the flow. The tree stays
//             strongly feasible, so the method cannot cycle.
//
// If artificial flow remains at the optimum the problem is infeasible. If the
// flow can grow forever along a cycle while artificial flow remains, a
// second run with costs 0 (real arcs) and 1 (artificial arcs) decides
// between infeasible and unbounded.
class SOPNetworkSimplex {
public:
    SOPNetworkSimplex() {
    }

    SOPStatus solve(const SOPNetwork& net){
      this->iterations = 0;
      this->num_nodes = net.num_nodes();
      this->root = this->num_nodes;
      this->flows.assign(net.num_arcs(), 0.0);
      this->potentials.assign(net.num_nodes(), 0.0);
      this->objective = 0.0;

      this->supply.assign(this->num_nodes, 0.0);
      double scale = 0.0;  // largest supply or finite bound, for the flow tolerance
      for (int i = 0; i < this->num_nodes; ++i){
        double s = net.get_supply(i);
        if (!(std::fabs(s) < kBig)) throw std::invalid_argument("node " + std::to_string(i) + " has an infinite supply");
        this->supply[i] = s;
        scale = std::max(scale, std::fabs(s));
      }

      // arcs with lower bound 0 (see the class comment)
      this->src.clear();
      this->dst.clear();
      this->real_cost.clear();
      this->real_cap.clear();
      this->arc_map.assign(net.num_arcs(), ArcMap());
      bool contradictory = false;
      for (int a = 0; a < net.num_arcs(); ++a){
        const SOPNetwork::Arc& arc = net.get_arc(a);
        double lo = arc.lower, hi = arc.upper;
        if (!(lo < kBig) || !(hi > -kBig) || lo > hi){  // lower = +inf, upper = -inf or lower > upper
          contradictory = true;
          continue;
        }
        if (!(std::fabs(arc.cost) < kBig)) throw std::invalid_argument("arc " + std::to_string(a) + " has an infinite cost");
        bool lo_inf = lo <= -kBig, hi_inf = hi >= kBig;
        ArcMap& map = this->arc_map[a];
        if (!lo_inf){
          map.first = add_internal_arc(arc.src, arc.dst, arc.cost, hi_inf ? SOPNetwork::INF : hi - lo);
          map.offset = lo;
        }
        else if (!hi_inf){
          map.first = add_internal_arc(arc.dst, arc.src, -arc.cost, SOPNetwork::INF);
          map.offset = hi;
          map.sign = -1.0;
        }
        else{
          map.first = add_internal_arc(arc.src, arc.dst, arc.cost, SOPNetwork::INF);
          map.second = add_internal_arc(arc.dst, arc.src, -arc.cost, SOPNetwork::INF);
        }
        // x = offset + ...: the offset leaves src and enters dst
        this->supply[arc.src] -= map.offset;
        this->supply[arc.dst] += map.offset;
        if (!lo_inf) scale = std::max(scale, std::fabs(lo));
        if (!hi_inf) scale = std::max(scale, std::fabs(hi));
      }
      if (contradictory) return SOPStatus::Infeasible;
      this->num_real = (int)this->src.size();
      this->flow_tol = 1e-9 * (1.0 + scale);

      SOPStatus status = run(false);
      if (status == SOPStatus::Unbounded && artificial_flow()){
        // A cycle of unbounded descent exists, but is there a feasible flow at all?
        SOPStatus feasibility = run(true);
        if (feasibility == SOPStatus::IterationLimit) return feasibility;
        if (artificial_flow()) return SOPStatus::Infeasible;
        return SOPStatus::Unbounded;
      }
      if (status == SOPStatus::Optimal && artificial_flow()) return SOPStatus::Infeasible;
      if (status == SOPStatus::Optimal){
        for (int a = 0; a < net.num_arcs(); ++a){
          const ArcMap& map = this->arc_map[a];
          double x = map.offset + map.sign * this->flow[map.first];
          if (map.second >= 0) x -= this->flow[map.second];
          this->flows[a] = x;
          this->objective += net.get_arc(a).cost * x;
        }
        for (int i = 0; i < this->num_nodes; ++i) this->potentials[i] = -this->pi[i];
      }
      return status;
    }

    // Flow on each arc of the network (after an optimal solve).
    const std::vector<double>& get_flows() const { return this->flows; }
    double get_flow(int arc) const { return this->flows.at(arc); }

    // Node potentials p (the duals of the node rows) after an optimal solve:
    // the reduced cost cost - p[src] + p[dst] of every arc is >= 0 if its flow
    // is at the lower bound, <= 0 at the upper bound and 0 in between.
    const std::vector<double>& get_potentials() const { return this->potentials; }
    double get_potential(int node) const { return this->potentials.at(node); }

    double get_objective_value() const { return this->objective; }

    size_t get_iterations() const { return this->iterations; }

    void set_iteration_limit(size_t limit){
      this->max_iterations = limit;
    }

private:
    enum : signed char { TREE = 0, LOWER = 1, UPPER = -1 };
    static constexpr double kBig = 1e30;        // |value| >= kBig counts as infinite
    static constexpr double kCostTol = 1e-9;    // relative tolerance on reduced costs

    // user arc -> internal arcs: x = offset + sign * flow[first] - flow[second]
    struct ArcMap {
      int first = -1;
      int second = -1;
      double offset = 0.0;
      double sign = 1.0;
    };

    int num_nodes = 0;  // real nodes 0 .. num_nodes - 1; the root is num_nodes
    int root = 0;
    int num_real = 0;   // internal arcs 0 .. num_real - 1 are real, then one artificial arc per node
    std::vector<ArcMap> arc_map;
    std::vector<double> supply;      // per node, after the bound shifts
    std::vector<int> src, dst;       // per internal arc
    std::vector<double> real_cost, real_cap;
    std::vector<double> cost, cap, flow;
    std::vector<signed char> state;

    // spanning tree rooted at `root`: pred[u] is the arc between u and parent[u],
    // up[u] tells whether it points to the parent (u -> parent[u])
    std::vector<int> parent, pred, depth, first_child, next_sibling, prev_sibling;
    std::vector<char> up;
    std::vector<double> pi;
    std::vector<int> stack;

    std::vector<double> flows, potentials;
    double objective = 0.0;
    double flow_tol = 1e-9;
    double cost_tol = 1e-9;
    int next_arc = 0;
    size_t iterations = 0;
    size_t max_iterations = std::numeric_limits<size_t>::max();

    int add_internal_arc(int s, int t, double c, double capacity){
      this->src.push_back(s);
      this->dst.push_back(t);
      this->real_cost.push_back(c);
      this->real_cap.push_back(capacity);
      return (int)this->src.size() - 1;
    }

    bool artificial_flow() const {
      for (int a = this->num_real; a < (int)this->flow.size(); ++a)
        if (this->flow[a] > this->flow_tol) return true;
      return false;
    }

    void add_child(int p, int u){
      this->next_sibling[u] = this->first_child[p];
      this->prev_sibling[u] = -1;
      if (this->first_child[p] >= 0) this->prev_sibling[this->first_child[p]] = u;
      this->first_child[p] = u;
    }

    void remove_child(int p, int u){
      if (this->prev_sibling[u] >= 0) this->next_sibling[this->prev_sibling[u]] = this->next_sibling[u];
      else this->first_child[p] = this->next_sibling[u];
      if (this->next_sibling[u] >= 0) this->prev_sibling[this->next_sibling[u]] = this->prev_sibling[u];
    }

    // Starts from the artificial tree and runs the simplex method. With
    // `feasibility`, real arcs cost 0 and artificial arcs 1 (instead of big-M).
    SOPStatus run(bool feasibility){
      int n = this->num_nodes, m = this->num_real;
      int total = m + n;
      this->src.resize(total);
      this->dst.resize(total);
      this->cost.assign(total, 0.0);
      this->cap.assign(total, SOPNetwork::INF);
      this->flow.assign(total, 0.0);
      this->state.assign(total, LOWER);

      double max_cost = 0.0;
      for (int a = 0; a < m; ++a){
        this->cost[a] = feasibility ? 0.0 : this->real_cost[a];
        this->cap[a] = this->real_cap[a];
        max_cost = std::max(max_cost, std::fabs(this->cost[a]));
      }
      // Big-M: dearer than any path of real arcs, so artificial flow stays at
      // the optimum only if no feasible flow exists.
      double art_cost = feasibility ? 1.0 : (max_cost + 1.0) * (n + 1);
      this->cost_tol = kCostTol * (1.0 + max_cost);

      int nodes = n + 1;
      this->parent.assign(nodes, -1);
      this->pred.assign(nodes, -1);
      this->depth.assign(nodes, 0);
      this->first_child.assign(nodes, -1);
      this->next_sibling.assign(nodes, -1);
      this->prev_sibling.assign(nodes, -1);
      this->up.assign(nodes, 0);
      this->pi.assign(nodes, 0.0);
      for (int i = 0; i < n; ++i){
        int a = m + i;
        this->cost[a] = art_cost;
        this->state[a] = TREE;
        // Zero-flow arcs point to the root, so the tree is strongly feasible.
        if (this->supply[i] >= 0){
          this->src[a] = i;
          this->dst[a] = this->root;
          this->flow[a] = this->supply[i];
          this->up[i] = 1;
          this->pi[i] = -art_cost;
        }
        else{
          this->src[a] = this->root;
          this->dst[a] = i;
          this->flow[a] = -this->supply[i];
          this->up[i] = 0;
          this->pi[i] = art_cost;
        }
        this->parent[i] = this->root;
        this->pred[i] = a;
        this->depth[i] = 1;
        add_child(this->root, i);
      }

      this->next_arc = 0;
      int block = std::max(10, (int)std::sqrt((double)m));
      while (true){
        int entering = find_entering(block);
        if (entering < 0) return SOPStatus::Optimal;
        if (this->iterations >= this->max_iterations) return SOPStatus::IterationLimit;
        if (!pivot(entering)) return SOPStatus::Unbounded;
        this->iterations++;
      }
    }

    // Block search pricing; -1 if no real arc violates its optimality condition.
    int find_entering(int block){
      int m = this->num_real;
      int best = -1, count = 0;
      double best_violation = -this->cost_tol;
      for (int k = 0; k < m; ++k){
        int a = this->next_arc;
        if (++this->next_arc == m) this->next_arc = 0;
        if (this->state[a] != TREE){
          double violation = this->state[a] * (this->cost[a] + this->pi[this->src[a]] - this->pi[this->dst[a]]);
          if (violation < best_violation){
            best_violation = violation;
            best = a;
          }
        }
        if (++count == block){
          if (best >= 0) return best;
          count = 0;
        }
      }
      return best;
    }

    int find_join(int u, int v) const {
      while (u != v){
        if (this->depth[u] > this->depth[v]) u = this->parent[u];
        else if (this->depth[v] > this->depth[u]) v = this->parent[v];
        else{
          u = this->parent[u];
          v = this->parent[v];
        }
      }
      return u;
    }

    // Flows within flow_tol of a bound are put on it.
    void snap(int a){
      if (this->flow[a] < this->flow_tol) this->flow[a] = 0.0;
      else if (this->flow[a] > this->cap[a] - this->flow_tol) this->flow[a] = this->cap[a];
    }

    // Pivots arc `in` into the tree; false if the flow can grow forever (unbounded).
    bool pivot(int in){
      // The cycle: `in` from `first` to `second`, up the tree to the apex `join`, down to `first`.
      int first = this->state[in] == LOWER ? this->src[in] : this->dst[in];
      int second = this->state[in] == LOWER ? this->dst[in] : this->src[in];
      int join = find_join(first, second);

      // Cunningham's rule: on ties, the blocking arc met last when walking
      // from join down to first, across `in`, and up from second to join.
      double delta = this->cap[in];
      int u_out = -1, side = 0;
      for (int u = first; u != join; u = this->parent[u]){
        int a = this->pred[u];
        double d = std::max(0.0, this->up[u] ? this->flow[a] : this->cap[a] - this->flow[a]);
        if (d < delta - this->flow_tol){
          delta = d;
          u_out = u;
          side = 1;
        }
      }
      for (int u = second; u != join; u = this->parent[u]){
        int a = this->pred[u];
        double d = std::max(0.0, this->up[u] ? this->cap[a] - this->flow[a] : this->flow[a]);
        if (d <= delta + this->flow_tol){
          delta = d;
          u_out = u;
          side = 2;
        }
      }
      if (std::isinf(delta)) return false;

      if (delta > 0){
        double value = this->state[in] * delta;  // change of the flow on `in`
        this->flow[in] += value;
        for (int u = this->src[in]; u != join; u = this->parent[u]){
          int a = this->pred[u];
          this->flow[a] -= this->up[u] ? value : -value;
          snap(a);
        }
        for (int u = this->dst[in]; u != join; u = this->parent[u]){
          int a = this->pred[u];
          this->flow[a] += this->up[u] ? value : -value;
          snap(a);
        }
      }

      if (side == 0){  // `in` reaches its other bound before any tree arc blocks
        this->state[in] = -this->state[in];
        this->flow[in] = this->state[in] == LOWER ? 0.0 : this->cap[in];
        return true;
      }

      // The leaving arc drops to 0 or rises to its capacity.
      int out = this->pred[u_out];
      bool to_zero = (side == 1) == (this->up[u_out] != 0);
      this->flow[out] = to_zero ? 0.0 : this->cap[out];
      this->state[out] = to_zero ? LOWER : UPPER;

      // Removing `out` cuts off the subtree of u_out, which holds u_in; it is
      // re-hung from v_in by `in`, reversing the tree path u_in .. u_out.
      int u_in = side == 1 ? first : second;
      int v_in = side == 1 ? second : first;
      double reduced = this->cost[in] + this->pi[this->src[in]] - this->pi[this->dst[in]];
      double sigma = u_in == this->src[in] ? -reduced : reduced;  // potential shift of the subtree

      remove_child(this->parent[u_out], u_out);
      int u = u_in, new_parent = v_in, new_pred = in;
      char new_up = this->src[in] == u_in;
      while (true){
        int old_parent = this->parent[u], old_pred = this->pred[u];
        char old_up = this->up[u];
        if (u != u_out) remove_child(old_parent, u);
        this->parent[u] = new_parent;
        this->pred[u] = new_pred;
        this->up[u] = new_up;
        add_child(new_parent, u);
        if (u == u_out) break;
        new_parent = u;
        new_pred = old_pred;
        new_up = !old_up;
        u = old_parent;
      }
      this->state[in] = TREE;

      // depths and potentials of the moved subtree
      this->stack.clear();
      this->stack.push_back(u_in);
      while (!this->stack.empty()){
        int v = this->stack.back();
        this->stack.pop_back();
        this->depth[v] = this->depth[this->parent[v]] + 1;
        this->pi[v] += sigma;
        for (int c = this->first_child[v]; c >= 0; c = this->next_sibling[c]) this->stack.push_back(c);
      }
      return true;
    }
};

// Recognizes an LP held in an SOPModel as a minimum-cost flow problem.
//
// Constraints with the same coefficients up to a factor (as the two halves of
// a ranged row) are merged into one row  L <= a^T x <= U. The rows are then
// scaled by factors s_r != 0 so that every variable's column reads (+k, -k)
// (it appears in two rows), (+-k) (one row) or nothing; the variable becomes
// the flow k * x on an arc between its rows, between its row and a ground node
// G, or a loop at G. Each row is a node: an equality row has supply L,
// otherwise a slack arc G -> row carries the row's value within [L, U].
// G supplies what the other nodes need in total. A model passes when this
// works: every variable has at most two nonzeros (after merging) and the
// ratios of its two coefficients agree around every cycle of rows.
class SOPModelNetwork {
public:
    // False (reason in get_message()) if the model is not a network problem.
    bool extract(SOPModel& model){
      this->network = SOPNetwork();
      this->message.clear();
      this->infeasible = false;
      int nv = model.get_num_variables();

      // merged rows
      std::vector<Row> rows;
      std::map<std::pair<std::vector<int>, std::vector<double>>, int> index;
      for (const SOPRange& con : model.get_constraints()){
        std::vector<std::pair<int, double>> terms;
        for (int k = 0; k < con.getSize(); ++k){
          int j = con.get_var(k).get_var_id();
          if (j < 0 || j >= nv) throw std::invalid_argument("constraint '" + con.get_name() + "' uses a variable the model does not have");
          terms.push_back({j, con.get_coef(k)});
        }
        std::sort(terms.begin(), terms.end());
        Row row;
        row.name = con.get_name();
        for (std::size_t k = 0; k < terms.size(); ++k){
          if (!row.ids.empty() && row.ids.back() == terms[k].first) row.values.back() += terms[k].second;
          else{
            row.ids.push_back(terms[k].first);
            row.values.push_back(terms[k].second);
          }
        }
        for (std::size_t k = row.ids.size(); k-- > 0;)
          if (row.values[k] == 0.0){
            row.ids.erase(row.ids.begin() + k);
            row.values.erase(row.values.begin() + k);
          }
        double rhs = con.get_rhs();
        char dir = con.get_direction();
        row.lower = dir == 'L' ? -SOPNetwork::INF : rhs;
        row.upper = dir == 'G' ? SOPNetwork::INF : rhs;
        if (row.ids.empty()){
          if (row.lower > kTol || row.upper < -kTol) contradiction("constraint '" + row.name + "' has no terms and excludes 0");
          continue;
        }
        // divide by the first coefficient
        double a0 = row.values[0];
        for (double& v : row.values) v /= a0;
        row.lower /= a0;
        row.upper /= a0;
        if (a0 < 0) std::swap(row.lower, row.upper);

        auto key = std::make_pair(row.ids, row.values);
        auto found = index.find(key);
        if (found == index.end()){
          index.emplace(key, (int)rows.size());
          rows.push_back(row);
          continue;
        }
        Row& merged = rows[found->second];
        merged.lower = std::max(merged.lower, row.lower);
        merged.upper = std::min(merged.upper, row.upper);
      }
      for (Row& row : rows){
        if (row.lower > row.upper + kTol * (1.0 + std::fabs(row.lower))){
          contradiction("constraint '" + row.name + "' contradicts another one with the same terms");
          row.upper = row.lower;
        }
        else if (row.lower > row.upper) row.upper = row.lower;
      }

      // columns: (row, coefficient) per variable
      int nr = (int)rows.size();
      std::vector<std::vector<std::pair<int, double>>> columns(nv);
      for (int r = 0; r < nr; ++r)
        for (std::size_t k = 0; k < rows[r].ids.size(); ++k) columns[rows[r].ids[k]].push_back({r, rows[r].values[k]});
      for (int j = 0; j < nv; ++j)
        if (columns[j].size() > 2){
          this->message = "variable '" + model.get_variable(j).get_var_name() + "' appears in " +
                          std::to_string(columns[j].size()) + " constraints (a network variable is in at most 2)";
          return false;
        }

      // row scales: s_p a_p + s_q a_q = 0 for every variable in rows p and q
      std::vector<std::vector<int>> by_row(nr);
      for (int j = 0; j < nv; ++j)
        if (columns[j].size() == 2){
          by_row[columns[j][0].first].push_back(j);
          by_row[columns[j][1].first].push_back(j);
        }
      std::vector<double> scale(nr, 0.0);
      std::vector<int> queue;
      for (int start = 0; start < nr; ++start){
        if (scale[start] != 0.0) continue;
        scale[start] = 1.0;
        queue.assign(1, start);
        for (std::size_t head = 0; head < queue.size(); ++head){
          int p = queue[head];
          for (int j : by_row[p]){
            std::pair<int, double> mine = columns[j][0], other = columns[j][1];
            if (mine.first != p) std::swap(mine, other);
            int q = other.first;
            double want = -scale[p] * mine.second / other.second;
            if (scale[q] == 0.0){
              scale[q] = want;
              queue.push_back(q);
            }
            else if (std::fabs(scale[q] - want) > kTol * std::max(std::fabs(scale[q]), std::fabs(want))){
              this->message = "the coefficients of variable '" + model.get_variable(j).get_var_name() +
                              "' cannot be scaled to +k and -k together with the other variables of constraints '" +
                              rows[p].name + "' and '" + rows[q].name + "'";
              return false;
            }
          }
        }
      }

      // nodes: one per row, then the ground node
      double total = 0.0;
      for (int r = 0; r < nr; ++r){
        double s = scale[r];
        double lower = s > 0 ? s * rows[r].lower : s * rows[r].upper;
        double upper = s > 0 ? s * rows[r].upper : s * rows[r].lower;
        if (lower == upper){
          this->network.add_node(lower);
          total += lower;
        }
        else this->network.add_node(0.0);
        rows[r].lower = lower;
        rows[r].upper = upper;
      }
      int ground = this->network.add_node(-total);
      for (int r = 0; r < nr; ++r)
        if (rows[r].lower != rows[r].upper) this->network.add_arc(ground, r, 0.0, rows[r].lower, rows[r].upper);

      // arcs: one per variable, flow = k * x
      this->var_arc.assign(nv, -1);
      this->var_scale.assign(nv, 1.0);
      for (int j = 0; j < nv; ++j){
        SOPVariables var = model.get_variable(j);
        double lb = var.get_lb() <= -INT_MAX ? -SOPNetwork::INF : var.get_lb();
        double ub = var.get_ub() >= INT_MAX ? SOPNetwork::INF : var.get_ub();
        int from = ground, to = ground;
        double k = 1.0;
        if (!columns[j].empty()){
          double kp = scale[columns[j][0].first] * columns[j][0].second;  // > 0: leaves this row
          int p = columns[j][0].first;
          int q = columns[j].size() == 2 ? columns[j][1].first : ground;
          k = std::fabs(kp);
          from = kp > 0 ? p : q;
          to = kp > 0 ? q : p;
        }
        this->var_scale[j] = k;
        this->var_arc[j] = this->network.add_arc(from, to, model.get_var_cost(j) / k, k * lb, k * ub);
      }
      return true;
    }

    const SOPNetwork& get_network() const { return this->network; }

    // Why extract() failed, or why the model is infeasible.
    const std::string& get_message() const { return this->message; }

    // extract() found constraints no point can satisfy.
    bool is_infeasible() const { return this->infeasible; }

    // Values of the model's variables, given the flows of an optimal solution.
    std::vector<double> solution(const std::vector<double>& flows) const {
      std::vector<double> x(this->var_arc.size());
      for (std::size_t j = 0; j < x.size(); ++j) x[j] = flows[this->var_arc[j]] / this->var_scale[j];
      return x;
    }

    // The arc of variable j and the factor k with flow = k * x_j.
    int get_arc(int j) const { return this->var_arc.at(j); }
    double get_scale(int j) const { return this->var_scale.at(j); }

private:
    static constexpr double kTol = 1e-9;

    struct Row {
      std::string name;
      std::vector<int> ids;
      std::vector<double> values;
      double lower;
      double upper;
    };

    SOPNetwork network;
    std::string message;
    bool infeasible = false;
    std::vector<int> var_arc;
    std::vector<double> var_scale;

    void contradiction(const std::string& why){
      if (!this->infeasible) this->message = why;
      this->infeasible = true;
    }
};

#endif
