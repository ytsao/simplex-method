#ifndef _SOPSTATUS_H_
#define _SOPSTATUS_H_

// Outcome of a solve (SOPlpSolve::solve, SOPNetworkSimplex::solve, SOPBarrier::solve).
enum class SOPStatus { Optimal, Infeasible, Unbounded, IterationLimit, NotImplemented, NotNetwork,
                       NumericalTrouble };

inline const char* sop_status_name(SOPStatus status){
  switch (status){
    case SOPStatus::Optimal: return "optimal";
    case SOPStatus::Infeasible: return "infeasible";
    case SOPStatus::Unbounded: return "unbounded";
    case SOPStatus::IterationLimit: return "iteration limit reached";
    case SOPStatus::NotImplemented: return "not implemented";
    case SOPStatus::NotNetwork: return "not a network problem";
    case SOPStatus::NumericalTrouble: return "stopped by numerical trouble";
  }
  return "unknown";
}

#endif
