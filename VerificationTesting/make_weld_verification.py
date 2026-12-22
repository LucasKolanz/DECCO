import os
import json
import multiprocessing as mp
import subprocess
import re
import argparse
import random
import sys

from pathlib import Path

project_path = Path(__file__).resolve().parent.parent
sys.path.append(str(project_path / "utilities"))



def run_job(location):
	output_file = location + "sim_output.txt"
	error_file = location + "sim_errors.txt"
	cmd = [f"{location}Collider.x",location]

	with open(output_file,"a") as out, open(error_file,"a") as err:
		subprocess.run(cmd,stdout=out,stderr=err)

if __name__ == '__main__':

	#load default input file
	with open(f"{project_path}/default_files/default_input.json",'r') as fp:
		input_json = json.load(fp)
	parser = argparse.ArgumentParser(
	description="Prepare DEM jobs and optionally submit them via Slurm."
	)

	parser.add_argument(
	    "-aid",
	    "--attempt-id",
	    type=int,
	    default=0,
	    help="ID to be appended to job name.",
	)
	parser.add_argument(
	    "-th",
	    "--num-threads",
	    type=int,
	    default=1,
	    help="Total number of threads per node in the simulation simulation.",
	)
	parser.add_argument(
	    "-n",
	    "--num-writes",
	    type=int,
	    default=500,
	    help="Total number of simulation outputs.",
	)
	parser.add_argument(
	    "-t",
	    "--tot-time",
	    type=float,
	    default=0.00025,
	    help="Total time for the simulation to run in seconds.",
	)
	parser.add_argument(
	    "-N",
	    "--N-collide",
	    type=int,
	    default=150,
	    help="Aggregate size to collide.",
	)
	parser.add_argument(
		"-r",
		"--run",
		action="store_true",
		help="Actually submit jobs with sbatch (otherwise do a dry run).",
	)
	parser.add_argument(
	    "-c",
	    "--compute",
	    type=str,
	    default="local",
	    help="Compute mode, 'local' for running locally, 'slurm' for submitting with sbatch. (default: %(default)s).",
	)

	parser.add_argument("--executable", type=Path)
	parser.add_argument("--data-dir", type=Path)
	parser.add_argument("--job-list", type=Path)
	parser.add_argument("--data-schema", choices=("legacy", "v2"), default="legacy")
	parser.add_argument("--data-format", choices=("csv", "h5"), default="csv")
	args = parser.parse_args()
	if args.compute == "slurm":
		import utils as u
	if args.job_list and (not args.run or args.compute != "local"):
		parser.error("--job-list requires --run --compute local")
	if args.data_dir:
		input_json["data_directory"] = str(args.data_dir.expanduser().resolve()) + "/"

	try:
		if args.executable is None:
			subprocess.run(["make","-C",f"{project_path}/Collider"], check=True)
	except:
		print('compilation failed')
		exit(-1)
		
	job_set_name = "weldCollisionVerification"

	attempt = args.attempt_id 
	folders = []

	totalNodes = 1
	MPITasksPerNode = 1
	totalMPITasks = totalNodes*MPITasksPerNode
	threadsPerTask = args.num_threads

	runs_at_once = 1
	
		
	# job = curr_folder + 'jobs/' + job_set_name + str(attempt) + '/'
	job = input_json["data_directory"] + 'testJobs/' + job_set_name + '_' + str(attempt) + '/'
	
	job_name = f"WELDVerification_a={attempt}"

	if not os.path.exists(job):
		os.makedirs(job)
	else:
		print(f"Job already exists: {job}")


	if os.path.exists(job+"timing.txt"):
		previous = json.loads(Path(job, "input.json").read_text())
		if (previous.get("dataSchema", "legacy"), previous["dataFormat"]) != (args.data_schema, args.data_format):
			raise ValueError("Existing output uses a different format. Choose a new --attempt-id")
		print(f"Sim already complete: {job}")

	elif args.compute == "slurm" and u.on_queue(job_name):
		print(f"Sim already on queue: {job}")
	else:

		####################################
		######Change input values here######
		# input_json['temp'] = 3
		# input_json['N'] = 5
		input_json['seed'] = 101
		# input_json['weld'] = 'false'
		input_json['weld'] = 'true'
		input_json['JKR'] = "false"
		input_json['output_folder'] = job
		input_json['OMPthreads'] = threadsPerTask
		input_json['MPInodes'] = totalMPITasks

		# input_json['simTimeSeconds'] = 0.001  
		# input_json['timeResolution'] = 1e-5

		input_json['simTimeSeconds'] = args.tot_time
		input_json['timeResolution'] = args.tot_time/(float(args.num_writes))

		input_json['v_custom'] = '5'
		# input_json['h_min'] = 0.5
		input_json["dataFormat"] = args.data_format
		input_json["dataSchema"] = args.data_schema
		# input_json['simType'] = "BPCA"
		input_json['simType'] = "collider"
		input_json['impactParameter'] = 0.5
		
		input_json['projectileName'] = input_json["data_directory"]+f"testData/lognorm_0/N_300/T_1000/{args.N_collide}_simData.csv"
		input_json['targetName'] = input_json["data_directory"]+f"testData/lognorm_1/N_300/T_1000/{args.N_collide}_simData.csv"

		####################################
		if args.job_list:
			from verification_jobs import missing_inputs
			missing = missing_inputs(input_json)
			if missing:
				raise ValueError("Missing collision inputs: " + ", ".join(missing))
			if any(any(Path(job).glob(p)) for p in ("*_simData.csv", "*_trajectory.csv", "*_data.h5")) or Path(job, "sim_errors.txt").exists():
				raise ValueError("Existing partial run; use a new --attempt-id: " + job)
		with open(job + "input.json",'w') as fp:
			json.dump(input_json,fp,indent=4)


		if args.compute == "slurm":
			sbatchfile = ""
			sbatchfile += "#!/bin/bash\n"
			# sbatchfile += "#SBATCH -A m2651\n"
			# sbatchfile += "#SBATCH -C gpu\n"
			# sbatchfile += "#SBATCH -q regular\n"
			# sbatchfile += "#SBATCH -t 0:10:00\n"
			# sbatchfile += f'#SBATCH --partition=dri.q\n'
			sbatchfile += f"#SBATCH -J {job_name}\n"
			sbatchfile += f"#SBATCH --nodes {totalNodes}\n"
			sbatchfile += f"#SBATCH --ntasks-per-node {totalMPITasks}\n"
			sbatchfile += f"#SBATCH --cpus-per-task {threadsPerTask}\n\n"
			# sbatchfile += "#SBATCH -N {}\n".format(1)#(node)

			# sbatchfile += "#SBATCH -G {}\n".format(node)
			# sbatchfile += 'module load gpu\n'

			sbatchfile += 'export OMP_NUM_THREADS={}\n'.format(threadsPerTask)
			# sbatchfile += 'export SLURM_CPU_BIND="socket"\n'
			# sbatchfile += 'module load hdf5/1.14.3\n'
			# sbatchfile += 'module load hdf5/1.10.8\n'
			# sbatchfile += 'module load gnu12/12.3.0\n'
			# sbatchfile += 'module load openmpi4/4.1.6\n'
			# sbatchfile += 'module swap openmpi4/4.1.6 mpich\n'

			
			sbatchfile += f"srun -n {totalMPITasks} -c {threadsPerTask} --cpu-bind=cores {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"srun --ntasks-per-node={MPITasksPerNode} --cpus-per-task={threadsPerTask} --cpu-bind=socket numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"mpirun --bind-to socket --map-by node numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"mpirun -n {totalMPITasks} numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"mpirun -n {totalMPITasks} {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"


			
			with open(job+"sbatchMulti.bash",'w') as sfp:
				sfp.write(sbatchfile)

		import shutil
		shutil.copy2(args.executable or project_path / "Collider/Collider.x", Path(job) / "Collider.x")

		folders.append(job)



	print(folders)

	if args.job_list:
		with args.job_list.open("a") as stream:
			for folder in folders:
				stream.write(json.dumps(str(Path(folder).resolve())) + "\n")
	elif args.run:
		###############For running locally
		if args.compute == "local":
			with mp.Pool(processes=runs_at_once) as pool:
				for folder in folders:
					# input_data = inputs[i:i+runs_at_once]
					pool.apply_async(run_job, (folder,))

				pool.close()
				pool.join()

		###############For running on a cluster with slurm
		elif args.compute == "slurm":
			cwd = os.getcwd()
			for folder in folders:
				os.chdir(folder)
				os.system('sbatch sbatchMulti.bash')
			os.chdir(cwd)
		else:
			print("Job not submitted. compute options are 'slurm' or 'local'.")
	
