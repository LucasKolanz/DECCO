import os
import json
import multiprocessing as mp
import subprocess
import re
import argparse
import random
import sys


relative_path = "../"
relative_path = '/'.join(__file__.split('/')[:-1]) + '/' + relative_path
project_path = os.path.abspath(relative_path) + '/'

sys.path.append(project_path+"utilities/")
import utils as u


def run_job(location):
	output_file = location + "sim_output.txt"
	error_file = location + "sim_errors.txt"
	cmd = [f"{location}Collider.x",location]

	with open(output_file,"a") as out, open(error_file,"a") as err:
		subprocess.run(cmd,stdout=out,stderr=err)

if __name__ == '__main__':

	#load default input file
	with open(project_path+"default_files/default_input.json",'r') as fp:
		input_json = json.load(fp)
	parser = argparse.ArgumentParser(
	description="Prepare DEM jobs and optionally submit them via Slurm."
	)
	parser.add_argument(
		"-r",
		"--run",
		action="store_true",
		help="Actually submit jobs with sbatch (otherwise do a dry run).",
	)

	args = parser.parse_args()

	try:
		# os.chdir("{}ColliderSingleCore".format(curr_folder))
		subprocess.run(["make","-C",project_path+"Collider"], check=True)
	except:
		print('compilation failed')
		exit(-1)
		
	job_set_name = "weldVerificationCollision"

	# folder_name_scheme = "T_"

	# SPECIAL_FOLDER = ""#"/home/lucas/Desktop/SpaceLab_data/largejob/"

	N = [300] #final size
	# M = [20,30,50,60,75,150] #starting sizes
	# M = [150] #starting sizes
	# Temps = [1000]
	attempts = [0]

	# attempts = [100] 
	folders = []

	totalNodes = 1
	MPITasksPerNode = 1
	totalMPITasks = totalNodes*MPITasksPerNode
	threadsPerTask = 16

	job_template = input_json["data_directory"] + 'jobs/' + job_set_name + '_{a}/'
	
	for attempt in attempts:
		n = N[0]

		job = job_template.replace('{a}',str(attempt))

		job_name = f"WELDVerification_a={attempt}"

		

		if not os.path.exists(job):
			os.makedirs(job)
		else:
			print(f"Job already exists: {job}")


		if os.path.exists(job+"timing.txt"):
			print(f"Sim already complete: {job}")

		if os.path.exists(job+"timing.txt"):
			print(f"Sim already complete: {job}")

		elif u.on_queue(job_name):
			print(f"Sim already on queue: {job}")
		else:
			print(f"(Re)Starting job: {job}")

			####################################
			######Change input values here######
			# input_json['temp'] = 1000
			input_json['N'] = n
			# input_json['M'] = m
			# input_json['seed'] = u.rand_seed()
			input_json['seed'] = 101
			# input_json['weld'] = 'false'
			input_json['weld'] = 'true'
			input_json["contactModel"] = "linearHysteretic"
			input_json["attractionModel"] = "vdw"
			input_json['output_folder'] = job
			input_json['OMPthreads'] = threadsPerTask

			input_json['simTimeSeconds'] = 0.00025
			input_json['timeResolution'] = 0.00025/(500.0)

			# input_json['timeResolution'] = 1e-5
			# input_json['simTimeSeconds'] = 5e-4

			input_json['v_custom'] = '5'
			# input_json['h_min'] = 0.5
			input_json['dataFormat'] = "csv"
			input_json['simType'] = "collider"
			# input_json['random_folder_template'] = input_json['data_directory']+"localLognormData/lognorm_{a}/N_300/T_1000/"

			input_json['impactParameter'] = 0.5
			
			input_json['projectileName'] = f"{input_json['data_directory']}localLognormData/lognorm0/N_300/T_1000/150_simData.csv"
			input_json['targetName'] = f"{input_json['data_directory']}localLognormData/lognorm1/N_300/T_1000/150_simData.csv"

			####################################
			with open(job + "input.json",'w') as fp:
				json.dump(input_json,fp,indent=4)

			sbatchfile = ""
			sbatchfile += "#!/bin/bash\n"
			# sbatchfile += "#SBATCH -A m2651\n"
			# sbatchfile += "#SBATCH -C gpu\n"
			# sbatchfile += "#SBATCH -q regular\n"
			# sbatchfile += "#SBATCH -t 0:10:00\n"
			sbatchfile += f'#SBATCH --account=lazzati\n'
			sbatchfile += f'#SBATCH --partition=lazzati.q\n'

			#NAME ORDER needs to be same as the file path order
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
			# sbatchfile += 'module load gnu12/12.3.0\n'
			# sbatchfile += 'module load hdf5/1.10.8\n'
			# sbatchfile += 'module load openmpi4/4.1.6\n'
			# # sbatchfile += 'module swap openmpi4/4.1.6 mpich\n'

			
			# sbatchfile += f"srun -n {totalMPITasks} -c {threadsPerTask} --cpu-bind=cores {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"srun -n {totalMPITasks} -c {threadsPerTask} --cpu-bind=cores numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"srun --ntasks-per-node={MPITasksPerNode} --cpus-per-task={threadsPerTask} --cpu-bind=socket numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"mpirun --bind-to socket --map-by node numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			sbatchfile += f"mpirun -n {totalMPITasks} numactl --interleave=all {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"
			# sbatchfile += f"mpirun -n {totalMPITasks} {job}Collider.x {job} 2>>sim_err.log 1>>sim_out.log\n"


			
			with open(job+"sbatchMulti.bash",'w') as sfp:
				sfp.write(sbatchfile)

			os.system(f"rm -f {job}Collider.x")
			os.system(f"cp {project_path}Collider/Collider.x {job}Collider.x")
				
			folders.append(job)




	print(folders)

	if args.run:
		cwd = os.getcwd()
		for folder in folders:
			os.chdir(folder)
			os.system('sbatch sbatchMulti.bash')
		os.chdir(cwd)

	
	
