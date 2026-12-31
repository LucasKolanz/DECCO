



CXX = CC
CXX = nvcc
CXX = mpic++
CXX = nvc++
CXX = g++


# Base CXXFLAGS, without HDF5-specific flags
# CXXFLAGS = -g -O2 -std=c++17 -fopenmp -fopenacc -foffload=nvptx-none -#-fopenacc 
CXXFLAGS = -g -O2 -std=c++17 -fopenmp #-fopenacc 
# CXXFLAGS = -g -O0 -fsanitize=address,undefined -fno-omit-frame-pointer -std=c++17 -fopenmp #debug CXXFLAGS

# Detect HDF5
# HDF5_TEST := $(shell ldconfig -p | grep hdf5 >/dev/null 2>&1 && echo 1 || echo 0)
HDF5_TEST = 1
MPI_TEST = 0
GPU_TEST = 0
EXPERIMENTAL_FILESYSTEM = 0

# LIBS += -L$(LD_LIBRARY_PATH)

# Conditional HDF5 flags
ifeq ($(HDF5_TEST), 1)

# 	HDF5_CXXFLAGS = -I/usr/include/hdf5/serial #Perlmutter

    HDF5_CXXFLAGS = -I/usr/include/hdf5/serial
    HDF5_LIBS = -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lhdf5 -lhdf5_cpp

	#For Perlmutter and Novus

# 	HDF5_CXXFLAGS = -I${HDF5_DIR}/include 
# 	HDF5_LIBS = -L${HDF5_DIR}/lib -lhdf5 -lhdf5_cpp

	CXXFLAGS += $(HDF5_CXXFLAGS) -DHDF5_ENABLE
	LIBS += $(HDF5_LIBS)
# else
# 	LIBS =
endif

ifeq ($(MPI_TEST), 1)
# 	#Works for Engr
# 	CXXFLAGS += -DMPI_ENABLE #-I$(CRAY_MPICH_DIR)/include
# 	LIBS += -lmpi
	#Works for Novus
	CXXFLAGS += -DMPI_ENABLE -I$(MPI_DIR)/include
	LIBS += -lmpi -L$(MPI_DIR)/lib


# 	LIBS += -L$(CRAY_MPICH_DIR)/lib
# 	CXXFLAGS += -DMPI_ENABLE -I/apps/intel/compilers_and_libraries_2017.4.196/linux/mpi/mic/lib/release/libmpi.so.12/include
# 	CXXFLAGS += -DMPI_ENABLE 
# 	LIBS += -lmpi
endif

ifeq ($(GPU_TEST), 1)
	#Novus
#     CXXFLAGS += -DGPU_ENABLE -Wl,-znoexecstack #-fopt-info-omp -gpu=cuda11.8
    CXXFLAGS += -DGPU_ENABLE -acc=gpu -Minfo=accel -Wl,-znoexecstack #-fopt-info-omp -gpu=cuda11.8
#     CXXFLAGS += -DGPU_ENABLE -acc=gpu -Minfo=accel -Wl,-znoexecstack -gpu=cuda11.8
#     CXXFLAGS += -DGPU_ENABLE -Wl,-znoexecstack #-fopt-info-omp -gpu=cuda11.8
# 	CXXFLAGS += -DGPU_ENABLE -Wl,-znoexecstack -fdump-tree-optimized
endif

ifeq ($(EXPERIMENTAL_FILESYSTEM),1)
	CXXFLAGS += -DEXPERIMENTAL_FILESYSTEM
	LIBS += -lstdc++fs
endif

# Source files
DATA_SOURCES = ../data/data_io.cpp ../data/DECCOData.cpp ../data/data_csv.cpp ../data/data_hdf5.cpp \
               ../data/data_metadata.cpp ../data/data_discovery.cpp ../data/legacy_io.cpp ../data/v2_csv.cpp ../data/v2_hdf5.cpp
UTILITY_SOURCES = ../utilities/MPI_utilities.cpp ../utilities/vec3.cpp ../utilities/rotation.cpp \
                  ../utilities/formatting.cpp ../utilities/json_io.cpp ../utilities/random_engine.cpp \
                  ../utilities/random_sampling.cpp ../utilities/connectivity.cpp ../utilities/matrix3.cpp \
                  ../utilities/collision_geometry.cpp
COMMON_SOURCES = ball_group.cpp ball_group_storage.cpp interactions/interaction_state.cpp aggregate_growth.cpp \
                 interactions/interaction_initialization.cpp interactions/interaction_validation.cpp particle_initialization.cpp \
                 initial_forces.cpp contact_forces.cpp motion_integration.cpp jkr_initialization.cpp \
                 aggregate_properties.cpp potential_energy.cpp aggregate_transformations.cpp timestep_control.cpp \
                 collision_setup.cpp rigid_body_dynamics.cpp rigid_body_state.cpp simulation_config.cpp \
                 simulation_initialization.cpp simulation_runner.cpp simulation_io.cpp simulation_restart.cpp \
                 simulation_workflow.cpp $(UTILITY_SOURCES) $(DATA_SOURCES)
SOURCES = Collider.cpp $(COMMON_SOURCES)
TEST_SOURCES = testing.cpp $(COMMON_SOURCES)
HPP += interactions/interaction_restart.hpp
HPP += interactions/pair_interactions.hpp interactions/interaction_dispatch.hpp
HPP += interactions/jkr_normal.hpp interactions/wada_tangential.hpp interactions/wada_contact.hpp
HPP += interactions/van_der_waals.hpp interactions/linear_hysteretic.hpp
HPP += interactions/interaction_initialization.hpp interactions/interaction_validation.hpp
HPP += interactions/interaction_state.hpp interactions/interaction_parameters.hpp interactions/interaction_models.hpp ../data/legacy_particle.hpp ../data/DECCOData.hpp ../data/data_io.hpp ../data/legacy_io.hpp ../data/v2_csv.hpp ../data/v2_hdf5.hpp ball_group.hpp aggregate_growth.hpp particle_initialization.hpp initial_forces.hpp contact_forces.hpp motion_integration.hpp jkr_initialization.hpp aggregate_properties.hpp potential_energy.hpp aggregate_transformations.hpp timestep_control.hpp collision_setup.hpp rigid_body_dynamics.hpp rigid_body_state.hpp simulation_config.hpp simulation_initialization.hpp simulation_runner.hpp simulation_io.hpp simulation_restart.hpp simulation_workflow.hpp ../data/resume.hpp $(wildcard ../utilities/*.hpp)

# Object directory
OBJDIR = objs

# Extract the base names of the source files
SOURCE_NAMES = $(notdir $(SOURCES))
TEST_SOURCE_NAMES = $(notdir $(TEST_SOURCES))

# Object files in OBJDIR
OBJECTS = $(addprefix $(OBJDIR)/, $(SOURCE_NAMES:.cpp=.o))

# Object files in OBJDIR
TEST_OBJECTS = $(addprefix $(OBJDIR)/,  $(TEST_SOURCE_NAMES:.cpp=.o))

# Source directories
SRC_DIRS = $(sort $(dir $(SOURCES)))

# VPATH to find source files
VPATH = $(SRC_DIRS)

# Executable name
EXEC = Collider.x
TEST_EXEC = testing.x

# Default target
all: $(OBJDIR) $(HPP) $(EXEC)

# test target
# test: $(OBJDIR) $(HPP) $(TEST_EXEC)
test: $(TEST_EXEC)

# Create OBJDIR if it doesn't exist
$(OBJDIR):
	mkdir -p $(OBJDIR)

# Linking the executable
$(EXEC): $(OBJECTS) $(HPP)
	$(CXX) $(CXXFLAGS) -o $(EXEC) $(OBJECTS) $(LIBS)

# Linking test.x
$(TEST_EXEC): $(TEST_OBJECTS)
	$(CXX) $(CXXFLAGS) -o $(TEST_EXEC) $(TEST_OBJECTS) $(LIBS)

# Collider.x is often copied into a job directory. Anchor defaults at the
# build checkout, independent of the executable and working directories.
$(OBJDIR)/simulation_config.o: private override CXXFLAGS += -DDECCO_DEFAULT_INPUT_PATH='"$(CURDIR)/../default_files/default_input.json"'

# Compile rule
# $(OBJDIR)/%.o: %.cpp $(HPP)
$(OBJDIR)/%.o: %.cpp $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@


# Clean
clean:
	rm -f $(OBJDIR)/utilities_test
	rm -f $(OBJDIR)/decco_convert $(OBJDIR)/stage_io_test $(OBJDIR)/restart_test $(OBJDIR)/rng_state_test $(OBJDIR)/data_io_test $(OBJDIR)/*.o $(EXEC) $(TEST_EXEC) $(OBJDIR)/config_io_test $(OBJDIR)/rigid_motion_test $(OBJDIR)/rigid_state_test $(OBJDIR)/step_recording_test $(OBJDIR)/collision_setup_test $(OBJDIR)/rigid_dynamics_test $(OBJDIR)/timestep_control_test $(OBJDIR)/aggregate_properties_test $(OBJDIR)/particle_initialization_test $(OBJDIR)/jkr_initialization_test $(OBJDIR)/initial_forces_test $(OBJDIR)/motion_integration_test $(OBJDIR)/aggregate_transformations_test $(OBJDIR)/contact_forces_test $(OBJDIR)/simulation_initialization_test $(OBJDIR)/simulation_runner_test $(OBJDIR)/potential_energy_test $(OBJDIR)/cpu_step_test $(OBJDIR)/constructor_dispatch_test $(OBJDIR)/ball_group_storage_test
# Regression checks that use temporary files rather than simulation job folders.
.PHONY: check-config-io
CONFIG_IO_OBJECTS = $(filter-out $(OBJDIR)/Collider.o,$(OBJECTS))
$(OBJDIR)/config_io_test: ../VerificationTesting/test_config_io.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-config-io: $(OBJDIR)/config_io_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/config_io_test "$$tmp" "$${DECCO_DEFAULT_INPUT:-../default_files/default_input.json}"

# Rigid-body ownership and public-interface motion regression tests.
.PHONY: check-rigid-body
$(OBJDIR)/rigid_motion_test: ../VerificationTesting/test_rigid_motion.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

$(OBJDIR)/rigid_state_test: ../VerificationTesting/test_rigid_state.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-rigid-body: $(OBJDIR)/rigid_motion_test $(OBJDIR)/rigid_state_test
	./$(OBJDIR)/rigid_motion_test > /dev/null
	./$(OBJDIR)/rigid_state_test

.PHONY: check-step-recording
$(OBJDIR)/step_recording_test: ../VerificationTesting/test_step_recording.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-step-recording: $(OBJDIR)/step_recording_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/step_recording_test "$$tmp" > /dev/null && echo "Step recording checks passed."

.PHONY: check-collision-setup
$(OBJDIR)/collision_setup_test: ../VerificationTesting/test_collision_setup.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-collision-setup: $(OBJDIR)/collision_setup_test
	@log=$$(mktemp); trap 'rm -f "$$log"' EXIT; if ./$(OBJDIR)/collision_setup_test > "$$log" 2>&1; then echo "Collision setup checks passed."; else cat "$$log"; exit 1; fi

.PHONY: check-rigid-dynamics
$(OBJDIR)/rigid_dynamics_test: ../VerificationTesting/test_rigid_dynamics.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-rigid-dynamics: $(OBJDIR)/rigid_dynamics_test
	./$(OBJDIR)/rigid_dynamics_test

.PHONY: check-timestep-control
$(OBJDIR)/timestep_control_test: ../VerificationTesting/test_timestep_control.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-timestep-control: $(OBJDIR)/timestep_control_test
	./$(OBJDIR)/timestep_control_test

.PHONY: check-aggregate-properties
$(OBJDIR)/aggregate_properties_test: ../VerificationTesting/test_aggregate_properties.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-aggregate-properties: $(OBJDIR)/aggregate_properties_test
	./$(OBJDIR)/aggregate_properties_test

.PHONY: check-particle-initialization
$(OBJDIR)/particle_initialization_test: ../VerificationTesting/test_particle_initialization.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-particle-initialization: $(OBJDIR)/particle_initialization_test
	./$(OBJDIR)/particle_initialization_test

.PHONY: check-jkr-initialization
$(OBJDIR)/jkr_initialization_test: ../VerificationTesting/test_jkr_initialization.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-jkr-initialization: $(OBJDIR)/jkr_initialization_test
	./$(OBJDIR)/jkr_initialization_test

.PHONY: check-initial-forces
$(OBJDIR)/initial_forces_test: ../VerificationTesting/test_initial_forces.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-initial-forces: $(OBJDIR)/initial_forces_test
	./$(OBJDIR)/initial_forces_test

.PHONY: check-motion-integration
$(OBJDIR)/motion_integration_test: ../VerificationTesting/test_motion_integration.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-motion-integration: $(OBJDIR)/motion_integration_test
	./$(OBJDIR)/motion_integration_test

.PHONY: check-aggregate-transformations
$(OBJDIR)/aggregate_transformations_test: ../VerificationTesting/test_aggregate_transformations.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-aggregate-transformations: $(OBJDIR)/aggregate_transformations_test
	./$(OBJDIR)/aggregate_transformations_test

.PHONY: check-contact-forces
$(OBJDIR)/contact_forces_test: ../VerificationTesting/test_contact_forces.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-contact-forces: $(OBJDIR)/contact_forces_test
	./$(OBJDIR)/contact_forces_test

.PHONY: check-simulation-initialization
$(OBJDIR)/simulation_initialization_test: ../VerificationTesting/test_simulation_initialization.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-simulation-initialization: $(OBJDIR)/simulation_initialization_test
	./$(OBJDIR)/simulation_initialization_test

.PHONY: check-simulation-runner
$(OBJDIR)/simulation_runner_test: ../VerificationTesting/test_simulation_runner.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-simulation-runner: $(OBJDIR)/simulation_runner_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/simulation_runner_test "$$tmp"

.PHONY: check-potential-energy
$(OBJDIR)/potential_energy_test: ../VerificationTesting/test_potential_energy.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-potential-energy: $(OBJDIR)/potential_energy_test
	./$(OBJDIR)/potential_energy_test

.PHONY: check-speed-estimation
$(OBJDIR)/speed_estimation_test: ../VerificationTesting/test_speed_estimation.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-speed-estimation: $(OBJDIR)/speed_estimation_test
	./$(OBJDIR)/speed_estimation_test

.PHONY: check-aggregate-metadata
$(OBJDIR)/aggregate_metadata_test: ../VerificationTesting/test_aggregate_metadata.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-aggregate-metadata: $(OBJDIR)/aggregate_metadata_test
	./$(OBJDIR)/aggregate_metadata_test

check-overlap-removal: $(OBJDIR)/overlap_removal_test
	./$(OBJDIR)/overlap_removal_test

.PHONY: check-collision-placement
$(OBJDIR)/collision_placement_test: ../VerificationTesting/test_collision_placement.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-collision-placement: $(OBJDIR)/collision_placement_test
	./$(OBJDIR)/collision_placement_test

.PHONY: check-cpu-step
$(OBJDIR)/cpu_step_test: ../VerificationTesting/test_cpu_step.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-cpu-step: $(OBJDIR)/cpu_step_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/cpu_step_test "$$tmp"

.PHONY: check-constructor-dispatch
$(OBJDIR)/constructor_dispatch_test: ../VerificationTesting/test_constructor_dispatch.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-constructor-dispatch: $(OBJDIR)/constructor_dispatch_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/constructor_dispatch_test "$$tmp" "$${DECCO_DEFAULT_INPUT:-../default_files/default_input.json}"

.PHONY: check-ball-group-storage
$(OBJDIR)/ball_group_storage_test: ../VerificationTesting/test_ball_group_storage.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-ball-group-storage: $(OBJDIR)/ball_group_storage_test
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; ./$(OBJDIR)/ball_group_storage_test "$$tmp"

.PHONY: check-data-io
$(OBJDIR)/data_io_test: ../VerificationTesting/test_data_io.cpp ../data/data_io.hpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-data-io: $(OBJDIR)/data_io_test
	@tmp=$$(mktemp -d) || exit 1; trap 'rm -rf "$$tmp"' EXIT; $(OBJDIR)/data_io_test "$$tmp"

# Standalone utility tests share production objects with Collider.
UTILITY_OBJECTS = $(addprefix $(OBJDIR)/,$(notdir $(UTILITY_SOURCES:.cpp=.o)))
UTILITY_HEADERS = $(wildcard ../utilities/*.hpp)

$(OBJDIR)/rng_state_test: ../VerificationTesting/test_rng_state.cpp $(UTILITY_OBJECTS) $(UTILITY_HEADERS) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(UTILITY_OBJECTS) $(filter-out $(HDF5_LIBS),$(LIBS))

$(OBJDIR)/utilities_test: ../VerificationTesting/test_utilities.cpp $(UTILITY_OBJECTS) $(UTILITY_HEADERS) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(UTILITY_OBJECTS) $(filter-out $(HDF5_LIBS),$(LIBS))

.PHONY: check-utility-headers check-rng-state check-utilities
check-utility-headers:
	@set -e; for header in $(UTILITY_HEADERS); do \
	    printf '#include "%s"\n' "$$header" | $(CXX) $(CXXFLAGS) -x c++ -fsyntax-only -; \
	done

check-rng-state: $(OBJDIR)/rng_state_test
	$(OBJDIR)/rng_state_test

check-utilities: check-utility-headers check-rng-state $(OBJDIR)/utilities_test
	@tmp=$$(mktemp -d) || exit 1; trap 'rm -rf "$$tmp"' EXIT; $(OBJDIR)/utilities_test "$$tmp"

.PHONY: check-restart
$(OBJDIR)/restart_test: ../VerificationTesting/test_restart.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

.PHONY: check-stage-io
$(OBJDIR)/stage_io_test: ../VerificationTesting/test_stage_io.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -UNDEBUG -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-restart: $(OBJDIR)/restart_test
	@tmp=$$(mktemp -d) || exit 1; trap 'rm -rf "$$tmp"' EXIT; $(OBJDIR)/restart_test "$$tmp"

check-stage-io: $(OBJDIR)/stage_io_test
	@tmp=$$(mktemp -d) || exit 1; trap 'rm -rf "$$tmp"' EXIT; $(OBJDIR)/stage_io_test "$$tmp"

.PHONY: convert check-conversion
convert: $(OBJDIR)/decco_convert

$(OBJDIR)/decco_convert: ../data/convert.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)

check-conversion: $(OBJDIR)/decco_convert
	python3 ../VerificationTesting/check_conversion.py $< $(HDF5_TEST)

# Separate object directories keep verification builds independent of Collider.x.
.PHONY: interaction-probe
interaction-probe: $(OBJDIR)/interaction_probe
$(OBJDIR)/interaction_probe: ../VerificationTesting/interaction_probe.cpp $(CONFIG_IO_OBJECTS) $(HPP) | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -o $@ $< $(CONFIG_IO_OBJECTS) $(LIBS)
