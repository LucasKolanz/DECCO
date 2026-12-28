/**
 * @file connectivity.cpp
 * @brief Traverses contacts on demand to avoid storing a dense adjacency graph.
 * @details Breadth-first traversal starts at particle zero. Testing neighbors as needed avoids
 * storing a full contact graph. Visited flags and the queue require linear space, while scanning
 * all candidates can require quadratic time.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "connectivity.hpp"
#include "MPI_utilities.hpp"
#include "vec3.hpp"
#include <iostream>
#include <vector>

namespace connectivity {

bool is_connected(const vec3* positions, const double* radii, int count)
{
    if (count <= 0) {
        MPIsafe_print(std::cerr, "Cannot check connectivity of an empty group.\n");
        MPIsafe_exit(-1);
    }

    // Discover contacts from the component of particle zero. Each particle
    // enters the queue once, so dense groups still need only O(count) storage.
    constexpr double contact_factor = 1.01;
    std::vector<bool> visited(count, false);
    std::vector<int> queue;
    queue.reserve(count);
    visited[0] = true;
    queue.push_back(0);
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const int i = queue[head];
        for (int j = 0; j < count; ++j) {
            if (visited[j]) continue;
            const double distance = (positions[j] - positions[i]).norm();
            if (contact_factor * (radii[i] + radii[j]) - distance > 0) {
                visited[j] = true;
                queue.push_back(j);
                if (queue.size() == visited.size()) return true;
            }
        }
    }
    return queue.size() == visited.size();
}

} // namespace connectivity
