/**
 * @file MPI_utilities.hpp
 * @brief Rank queries, diagnostics and collective operations on MPI_COMM_WORLD.
 * @details With MPI_ENABLE, call after MPI initialization and before finalization.
 * All ranks enter collectives in the same order with the same root.
 * Serial builds use one rank and leave broadcast values unchanged.
 * Printing is local to rank zero. Broadcasts, barriers and agreement checks require participation
 * from every rank. Keep those calls outside rank-specific branches.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#pragma once

#include <iosfwd>
#include <string>

/// @brief Returns the communicator size, or one in serial builds.
int getSize();
/// @brief Returns the calling rank, or zero in serial builds.
int getRank();
/**
 * @brief Writes a message only on rank zero.
 * @param[in,out] stream Output stream borrowed from the caller.
 * @param[in] message Text to insert verbatim, including any desired newline.
 */
void MPIsafe_print(std::ostream& stream, const std::string& message);
/**
 * @brief Aborts MPI_COMM_WORLD or exits the serial process.
 * @param[in] exit_code Status passed to MPI_Abort or std::exit.
 * @warning This call never returns.
 */
[[noreturn]] void MPIsafe_exit(int exit_code);

/// @brief Waits for all ranks to arrive. Serial execution continues immediately.
void MPIsafe_barrier();
/**
 * @brief Combines validation results across all ranks.
 * @param[in] local Result on this rank.
 * @return True on every rank only if all inputs are true. Serial builds return @p local.
 */
bool MPIsafe_all_true(bool local);
/**
 * @brief Broadcasts a string including embedded null bytes from one rank.
 * @param[in,out] s Source on the root and destination on all other ranks.
 * @param[in] root Rank supplying the value.
 * @pre The root belongs to MPI_COMM_WORLD.
 * @throws std::length_error The root string exceeds the MPI integer count limit.
 */
void MPIsafe_bcast_string(std::string& s, int root);
/**
 * @brief Broadcasts an integer from one rank.
 * @param[in,out] value Source on the root and destination on all other ranks.
 * @param[in] root Rank supplying the value.
 * @pre The root belongs to MPI_COMM_WORLD.
 */
void MPIsafe_bcast_int(int& value, int root);
/**
 * @brief Broadcasts a double from one rank.
 * @param[in,out] value Source on the root and destination on all other ranks.
 * @param[in] root Rank supplying the value.
 * @pre The root belongs to MPI_COMM_WORLD.
 */
void MPIsafe_bcast_double(double& value, int root);
