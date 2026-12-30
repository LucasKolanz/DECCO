/**
 * @file ball_group_storage.cpp
 * @brief Manages host arrays and remaps pair history when joining aggregates.
 * @details The tuples below group pointers by extent. Allocation and copying use each extent
 * separately. Moving and releasing storage use their union.
 * @ingroup decco_ball_group
 * @see @ref decco_storage_guide
 */

#include "ball_group.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace {
// These lists describe storage layout, not force laws. Keep each owned array
// in exactly one list so copy, move, and cleanup use the same inventory.
/// @brief Base fields with one entry per particle.
constexpr auto particles = std::make_tuple(
    &Ball_group::pos, &Ball_group::vel, &Ball_group::velh, &Ball_group::acc,
    &Ball_group::w, &Ball_group::wh, &Ball_group::aacc,
    &Ball_group::R, &Ball_group::m, &Ball_group::moi, &Ball_group::group);
/// @brief Distance history with one entry per unordered pair.
constexpr auto pairs = std::make_tuple(&Ball_group::distances);
/// @brief Material and orientation fields for each JKR particle.
constexpr auto jkr_particles = std::make_tuple(
    &Ball_group::nu, &Ball_group::G, &Ball_group::E,
    &Ball_group::gamma, &Ball_group::density, &Ball_group::q);
/// @brief Contact coefficients for each unordered JKR pair.
constexpr auto jkr_pairs = std::make_tuple(
    &Ball_group::a0, &Ball_group::reducedE, &Ball_group::reducedG,
    &Ball_group::reducedGstar, &Ball_group::reducedR, &Ball_group::reducedGamma);
/// @brief Two body-frame normals per JKR pair.
constexpr auto contact_normals = std::make_tuple(&Ball_group::n_hats);
/// @brief Complete inventory of owned raw host arrays.
constexpr auto host_arrays = std::tuple_cat(
    particles, pairs, jkr_particles, jkr_pairs, contact_normals);

/**
 * @brief Visits each pointer-to-member in an inventory.
 * @tparam Tuple Inventory type.
 * @tparam Function Visitor type.
 * @param[in] members Fields to visit.
 * @param[in] fn Visitor called once per field.
 */
template<class Tuple, class Function>
void each(const Tuple& members, Function fn)
{
    std::apply([&](auto... member) { (fn(member), ...); }, members);
}

/**
 * @brief Computes a pair count that also permits signed indexing of twice that count.
 * @param[in] n Particle count.
 * @return Number of unordered pairs.
 * @throws std::invalid_argument For a negative count.
 * @throws std::length_error If twice the pair count would exceed INT_MAX.
 */
int pair_count(int n)
{
    if (n < 0) throw std::invalid_argument("Negative particle count");
    const long long count = static_cast<long long>(n) * (n - 1) / 2;
    // Existing JKR loops also use signed int for 2*num_pairs.
    if (count > std::numeric_limits<int>::max() / 2)
        throw std::length_error("Particle count exceeds pair-index capacity");
    return static_cast<int>(count);
}

/**
 * @brief Maps a pair into the packed lower triangle.
 * @param[in] a Larger particle index.
 * @param[in] b Smaller particle index.
 * @pre 0 <= b < a within the allocated group.
 * @return Zero-based slot a*(a-1)/2 + b.
 */
int pair_index(int a, int b)
{
    return static_cast<int>(static_cast<long long>(a) * (a - 1) / 2 + b);
}

/**
 * @brief Allocates value-initialized arrays in a temporary owner.
 * @tparam Tuple Inventory type.
 * @param[in,out] dst Owner with empty slots for these fields.
 * @param[in] members Fields of equal length.
 * @param[in] count Elements per field.
 */
template<class Tuple>
void allocate_arrays(Ball_group& dst, const Tuple& members, std::size_t count)
{
    each(members, [&](auto member) {
        using T = std::remove_pointer_t<std::decay_t<decltype(dst.*member)>>;
        // Value initialization makes newly allocated history and group IDs defined.
        dst.*member = new T[count]{};
    });
}

/**
 * @brief Copies each present array into independent storage.
 * @tparam Tuple Inventory type.
 * @param[in,out] dst Owner with empty slots for these fields.
 * @param[in] src Owner to read.
 * @param[in] members Fields of equal length.
 * @param[in] count Elements per field.
 */
template<class Tuple>
void copy_arrays(Ball_group& dst, const Ball_group& src,
                 const Tuple& members, std::size_t count)
{
    each(members, [&](auto member) {
        if (!(src.*member)) return;
        using T = std::remove_pointer_t<std::decay_t<decltype(dst.*member)>>;
        dst.*member = new T[count]{};
        if (count) std::copy_n(src.*member, count, dst.*member);
    });
}

/**
 * @brief Transfers each pointer and clears its source slot.
 * @tparam Tuple Inventory type.
 * @param[in,out] dst New owner with empty slots.
 * @param[in,out] src Owner relinquishing the fields.
 * @param[in] members Fields to transfer.
 */
template<class Tuple>
void take_arrays(Ball_group& dst, Ball_group& src, const Tuple& members)
{
    each(members, [&](auto member) {
        dst.*member = std::exchange(src.*member, nullptr);
    });
}

/**
 * @brief Checks required storage before a merge writes any elements.
 * @tparam Tuple Inventory type.
 * @param[in] state Group to inspect.
 * @param[in] members Required fields.
 * @throws std::logic_error If a required pointer is null.
 */
template<class Tuple>
void require_arrays(const Ball_group& state, const Tuple& members)
{
    each(members, [&](auto member) {
        if (!(state.*member))
            throw std::logic_error("Merge requires allocated particle/pair storage");
    });
}
} // namespace

Ball_group::~Ball_group()
{
    release_host_storage();
}

Ball_group::Ball_group(const Ball_group& rhs) : Ball_group()
{
    // Delegation ensures cleanup of partially copied arrays if allocation fails.
    attrs = rhs.attrs;
    attrs.num_pairs = rhs.attrs.num_pairs;
    attrs.world_rank = rhs.attrs.world_rank;
    attrs.world_size = rhs.attrs.world_size;
    attrs.num_writes = 0;
    const int count = pair_count(attrs.num_particles);
    if (attrs.allocated && attrs.num_pairs != count)
        throw std::logic_error("Cannot copy inconsistent pair count");
    mom = rhs.mom;
    ang_mom = rhs.ang_mom;
    PE = rhs.PE;
    KE = rhs.KE;
    rigid = rhs.rigid;
    copy_arrays(*this, rhs, particles, attrs.num_particles);
    copy_arrays(*this, rhs, pairs, count);
    copy_arrays(*this, rhs, jkr_particles, attrs.num_particles);
    copy_arrays(*this, rhs, jkr_pairs, count);
    copy_arrays(*this, rhs, contact_normals, 2 * static_cast<std::size_t>(count));
    // A physical copy (e.g. a symmetric projectile) must never share a writer
    // or replay the source's pending output. init_data() attaches a new writer.
}

Ball_group& Ball_group::operator=(const Ball_group& rhs)
{
    if (this != &rhs) {
        Ball_group copy(rhs);
        *this = std::move(copy);
    }
    return *this;
}

Ball_group::Ball_group(Ball_group&& rhs) : Ball_group()
{
    *this = std::move(rhs);
}

Ball_group& Ball_group::operator=(Ball_group&& rhs)
{
    if (this == &rhs) return *this;
    // Attribute assignment does all potentially throwing string work before
    // changing counts. No storage is released or transferred until it succeeds.
    attrs = rhs.attrs;
    attrs.num_pairs = rhs.attrs.num_pairs;
    attrs.world_rank = rhs.attrs.world_rank;
    attrs.world_size = rhs.attrs.world_size;
    release_host_storage();
    take_arrays(*this, rhs, host_arrays);
    rigid = std::move(rhs.rigid);
    data = std::exchange(rhs.data, nullptr);
    buffers = std::move(rhs.buffers);
    mom = std::exchange(rhs.mom, vec3{});
    ang_mom = std::exchange(rhs.ang_mom, vec3{});
    PE = std::exchange(rhs.PE, 0.0);
    KE = std::exchange(rhs.KE, 0.0);
    rhs.rigid.release();
    rhs.buffers = {};
    rhs.reset_storage_counts();
    return *this;
}

void Ball_group::release_host_storage() noexcept
{
    each(host_arrays, [&](auto member) {
        delete[] (this->*member);
        this->*member = nullptr;
    });
    rigid.release();
    delete data;
    data = nullptr;
    buffers = {};
    // Device allocations/mappings belong to the existing GPU execution path.
    // They must not be copied, moved, or released as host new[] allocations.
}

void Ball_group::reset_storage_counts() noexcept
{
    attrs.allocated = false;
    attrs.num_particles = 0;
    attrs.num_pairs = 0;
    attrs.num_particles_added = 0;
    attrs.num_groups = 0;
    attrs.num_writes = 0;
}

void Ball_group::freeMemory()
{
    release_host_storage();
    reset_storage_counts();
    mom = {};
    ang_mom = {};
    PE = KE = 0;
}

void Ball_group::allocate_group(const int nBalls)
{
    const int count = pair_count(nBalls);
    if (attrs.allocated) {
        if (attrs.num_particles != nBalls || attrs.num_pairs != count)
            throw std::logic_error("Release existing storage before changing its size");
        return;
    }
    // Stage allocations so failure leaves the destination unchanged.
    Ball_group storage;
    allocate_arrays(storage, particles, nBalls);
    allocate_arrays(storage, pairs, count);
    if (attrs.weld) storage.rigid.resize(attrs.num_groups, nBalls);
    take_arrays(*this, storage, particles);
    take_arrays(*this, storage, pairs);
    if (attrs.weld) rigid = std::move(storage.rigid);
    attrs.num_particles = nBalls;
    attrs.num_pairs = count;
    attrs.num_particles_added = 0;
    attrs.allocated = true;
}

void Ball_group::allocate_group_JKR(const int nBalls)
{
    const int count = pair_count(nBalls);
    if (!attrs.allocated || attrs.num_particles != nBalls || attrs.num_pairs != count)
        throw std::logic_error("JKR allocation requires matching base particle storage");
    if (q) {
        attrs.interactions.models = interactions::wada;
        return; // Already allocated; do not leak or erase existing contact state.
    }
    Ball_group storage;
    allocate_arrays(storage, jkr_particles, nBalls);
    allocate_arrays(storage, jkr_pairs, count);
    allocate_arrays(storage, contact_normals, 2 * static_cast<std::size_t>(count));
    take_arrays(*this, storage, jkr_particles);
    take_arrays(*this, storage, jkr_pairs);
    take_arrays(*this, storage, contact_normals);
    attrs.interactions.models = interactions::wada;
}

void Ball_group::allocate_weld_group(const int num_groups)
{
    if (num_groups < 0) throw std::invalid_argument("Negative welded-group count");
    rigid.resize(num_groups, attrs.num_particles);
    attrs.num_groups = num_groups;
}

void Ball_group::merge_ball_group(const Ball_group& src, const bool includeRadius)
{
    const int offset = attrs.num_particles_added;
    const int count = src.attrs.num_particles;
    if (offset < 0 || count < 0 || offset > attrs.num_particles ||
        count > attrs.num_particles - offset)
        throw std::out_of_range("Merged particles exceed destination storage");
    if (count == 0) return;
    if (this == &src) throw std::invalid_argument("Cannot merge a group into itself");
    if (!attrs.allocated || !src.attrs.allocated ||
        attrs.num_pairs != pair_count(attrs.num_particles) ||
        src.attrs.num_pairs != pair_count(count))
        throw std::logic_error("Merge requires consistent allocated storage");
    require_arrays(*this, particles);
    require_arrays(src, particles);
    require_arrays(*this, pairs);
    require_arrays(src, pairs);
    if (attrs.interactions.models.uses_wada()) {
        require_arrays(*this, jkr_particles);
        require_arrays(src, jkr_particles);
        require_arrays(*this, jkr_pairs);
        require_arrays(src, jkr_pairs);
        require_arrays(*this, contact_normals);
        require_arrays(src, contact_normals);
    }
    // Validate everything above before modifying any destination field.
    each(particles, [&](auto member) {
        std::copy_n(src.*member, count, (this->*member) + offset);
    });
    if (attrs.interactions.models.uses_wada()) each(jkr_particles, [&](auto member) {
        std::copy_n(src.*member, count, (this->*member) + offset);
    });

    // Pair storage uses A*(A-1)/2+B, not a per-particle offset. Preserve
    // internal history and initialize new cross-aggregate separations.
    for (int a = 0; a < count; ++a) {
        for (int b = 0; b < offset; ++b) {
            const int dst = pair_index(a + offset, b);
            distances[dst] = (pos[a + offset] - pos[b]).norm();
            if (attrs.interactions.models.uses_wada()) {
                each(jkr_pairs, [&](auto member) { (this->*member)[dst] = 0; });
                n_hats[2 * dst] = {};
                n_hats[2 * dst + 1] = {};
            }
        }
        for (int b = 0; b < a; ++b) {
            const int from = pair_index(a, b);
            const int to = pair_index(a + offset, b + offset);
            distances[to] = src.distances[from];
            if (attrs.interactions.models.uses_wada()) {
                each(jkr_pairs, [&](auto member) {
                    (this->*member)[to] = (src.*member)[from];
                });
                n_hats[2 * to] = src.n_hats[2 * from];
                n_hats[2 * to + 1] = src.n_hats[2 * from + 1];
            }
        }
    }
    attrs.num_particles_added += count;
    if (attrs.num_particles_added == attrs.num_particles) calc_helpfuls(includeRadius);
    // Existing callers rebuild reduced JKR properties/initial forces and rigid
    // state after merging. Cross-pair material values above are placeholders.
}
