#ifndef _SOPSTATUS_H_
#define _SOPSTATUS_H_

// Outcome of a solve (SOPlpSolve::solve, SOPNetworkSimplex::solve).
enum class SOPStatus { Optimal, Infeasible, Unbounded, IterationLimit, NotImplemented, NotNetwork };

inline const char* sop_status_name(SOPStatus status){
  switch (status){
    case SOPStatus::Optimal: return "optimal";
    case SOPStatus::Infeasible: return "infeasible";
    case SOPStatus::Unbounded: return "unbounded";
    case SOPStatus::IterationLimit: return "iteration limit reached";
    case SOPStatus::NotImplemented: return "not implemented";
    case SOPStatus::NotNetwork: return "not a network problem";
  }
  return "unknown";
}

#endif
