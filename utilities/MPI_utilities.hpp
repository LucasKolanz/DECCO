#pragma once

#include <iosfwd>
#include <string>

// Serial builds report one process at rank zero. MPI builds use MPI_COMM_WORLD.
int getSize();
int getRank();
void MPIsafe_print(std::ostream& stream, const std::string& message);
[[noreturn]] void MPIsafe_exit(int exit_code);

// Collectives must be called in the same order by all ranks.
void MPIsafe_barrier();
// True only when every rank supplies true. In serial this returns the input.
bool MPIsafe_all_true(bool local);
// Broadcasts leave the supplied value unchanged in serial builds.
void MPIsafe_bcast_string(std::string& s, int root);
void MPIsafe_bcast_int(int& value, int root);
void MPIsafe_bcast_double(double& value, int root);
