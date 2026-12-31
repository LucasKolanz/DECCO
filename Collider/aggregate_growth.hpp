#ifndef DECCO_AGGREGATE_GROWTH_HPP
#define DECCO_AGGREGATE_GROWTH_HPP

#include "ball_group.hpp"

// Growth orchestration. Target may be centered or have its collision speed updated.
// Returned groups retain Ball_group's existing manual ownership/copy semantics.
namespace aggregate_growth {
// Resolve numeric placeholders in a projectile directory template.
std::string get_rand_projectile_folder(const std::string& folder);
void wait_for_projectile(const std::string projectile_folder, const int index, const double max_wait_time);
Ball_group make_bpca_projectile(Ball_group& target);
Ball_group make_bcca_projectile(Ball_group& target, const bool symmetric);
Ball_group make_bapa_projectile(Ball_group& target);
Ball_group append_projectile(Ball_group& target, const simType simtype);
/// Production overload for a job with its physics already selected.
template<class Physics>
Ball_group append_projectile(Physics, Ball_group& target, const simType simtype);
}

#endif
