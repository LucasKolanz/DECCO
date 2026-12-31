DECCO
=====

DECCO is a soft-sphere discrete element code for simulating particle
collisions and aggregate growth. Older scripts and paths may use the
project name SpaceLab.

Start with docs/user_guide.md. The walkthrough grows a four-particle
aggregate, collides the saved three- and four-particle stages and plots
the results. It uses one CPU thread, v2 CSV output and no external
aggregate files.

First build on Linux
--------------------

From the repository root with Git, GNU Make and a C++17 compiler with
OpenMP support, run

    git submodule update --init external/json
    make -C Collider -j4 HDF5_TEST=0 OBJDIR=objs/csv EXEC=objs/csv/Collider.x

Continue with section 2 of docs/user_guide.md. The example uses Python 3
to create input.json in a new job directory. Pass that directory to
Collider/objs/csv/Collider.x. The CSV build requires dataFormat set
to "csv" because the shared template defaults to "h5".

Local configuration
-------------------

The walkthrough leaves the checkout defaults unchanged. For a persistent
local setup, python3 config.py initializes submodules, rewrites
project_directory and data_directory in default_files/default_input.json
and creates a figure directory under the sibling data root. Review local
paths before running it on an existing installation.

Keep a copy of the input, corresponding defaults, seed, source aggregates
and build revision with research results. Use a separate directory for
each realization. An existing v2 directory can resume or skip a stage.

Further reading
---------------

    docs/configuration_defaults.md           Input resolution and overrides
    docs/data_formats.md                     CSV and HDF5 layouts
    docs/simulation_restart.md               CPU v2 continuation
    docs/developer_guide/verification.md     Tests and regression reports
    VerificationTesting/README_verification_jobs.md
                                             Job generators and benchmarks

Older batch layouts and analysis scripts
----------------------------------------

The make_*.py scripts can organize jobs under a data root by job set,
particle count, temperature and realization. Check each generator's
output settings before launching a batch. The following notes describe
the older analysis workflow.

Generating/analyzing data:
Data for each job is generated with gen_data.py. This data is stored in the individual folders. Then, if you want to plot some of the data, you can loop through the folders you want to include and pick up data as you go.
	gen_data.py
		Given a job set, this file loops through all directories in that job set. It calculates all the individual values for a run (i.e. porosity, fractal dimension, etc) and stores them in a file called job_data.csv.
			job_data.csv is formatted as a line saying how much balls are in the data represented on the two lines below it, followed by a header line which says what each entry is and the following line is the actual values. Usually, there will only be a few N values in each individual job_data.csv file since we are usually only interested in the final state.

			For example:

				N=299
				Porosity abc, Porosity KBM, Fractal Dimension, average number of contacts
				0.72,0.81,1.56,4.36

				N=300
				Porosity abc, Porosity KBM, Fractal Dimension, average number of contacts
				0.72,0.81,1.56,4.36




Assumptions:
Groups are numbered starting at zero, increasing by 1 each time
