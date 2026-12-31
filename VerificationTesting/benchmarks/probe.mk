# Loaded after Collider/makefile in an isolated export of each revision.
# The probe includes simulation_runner.cpp to access that revision's internal loop.
probe_objects = $(filter-out $(OBJDIR)/simulation_runner.o,$(CONFIG_IO_OBJECTS))
probe: integration_probe.cpp $(probe_objects) $(HPP) simulation_runner.cpp
	$(CXX) $(CXXFLAGS) $(PROBE_FLAGS) -o $@ $< $(probe_objects) $(LIBS)
