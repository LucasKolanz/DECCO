/**
 * @file MPI_utilities.cpp
 * @brief Isolates MPI calls and supplies single-process behavior in serial builds.
 * @details The serial implementations preserve the same call sites in a one-process build. MPI
 * string broadcasts communicate the length first so receivers can allocate storage and every rank
 * can reject an oversized message consistently.
 * @see @ref decco_utilities_guide
 * @ingroup decco_utilities
 */

#include "MPI_utilities.hpp"
#include <cstdlib>
#include <limits>
#include <ostream>
#include <stdexcept>
#ifdef MPI_ENABLE
#include <mpi.h>
#endif

int getSize()
{
    int size = 1;
#ifdef MPI_ENABLE
    MPI_Comm_size(MPI_COMM_WORLD, &size);
#endif
    return size;
}

int getRank()
{
    int rank = 0;
#ifdef MPI_ENABLE
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    return rank;
}

void MPIsafe_print(std::ostream& stream, const std::string& message)
{
    if (getRank() == 0) stream << message;
}

[[noreturn]] void MPIsafe_exit(int exit_code)
{
#ifdef MPI_ENABLE
    MPI_Abort(MPI_COMM_WORLD, exit_code);
#endif
    std::exit(exit_code);
}

void MPIsafe_barrier()
{
#ifdef MPI_ENABLE
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

bool MPIsafe_all_true(bool local)
{
#ifdef MPI_ENABLE
    const int value = local ? 1 : 0;
    int result = 0;
    MPI_Allreduce(&value, &result, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return result != 0;
#else
    return local;
#endif
}

#ifdef MPI_ENABLE
void MPIsafe_bcast_int(int& value, int root)
{
    MPI_Bcast(&value, 1, MPI_INT, root, MPI_COMM_WORLD);
}

void MPIsafe_bcast_double(double& value, int root)
{
    MPI_Bcast(&value, 1, MPI_DOUBLE, root, MPI_COMM_WORLD);
}

void MPIsafe_bcast_string(std::string& text, int root)
{
    // Broadcast an invalid length before throwing so every rank takes the same path.
    int length = text.size() > std::numeric_limits<int>::max() ? -1 : static_cast<int>(text.size());
    MPIsafe_bcast_int(length, root);
    if (length < 0) throw std::length_error("String exceeds MPI broadcast count limit");
    text.resize(length);
    if (length > 0) MPI_Bcast(text.data(), length, MPI_CHAR, root, MPI_COMM_WORLD);
}
#else
void MPIsafe_bcast_int(int&, int) {}
void MPIsafe_bcast_double(double&, int) {}
void MPIsafe_bcast_string(std::string&, int) {}
#endif
