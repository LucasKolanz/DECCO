#pragma once

#include <iosfwd>
#include <string>

int getSize();
int getRank();
void MPIsafe_print(std::ostream& stream, const std::string& message);
void MPIsafe_exit(int exit_code);
void MPIsafe_barrier();
void MPIsafe_bcast_string(std::string& s, int root);
void MPIsafe_bcast_int(int& value, int root);
void MPIsafe_bcast_double(double& value, int root);
