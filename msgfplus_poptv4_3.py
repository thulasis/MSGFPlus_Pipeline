import shutil
import pandas as pd
import subprocess
import os
import glob
import multiprocessing
import argparse
import sys
import time
import uuid
#local modules
import masic_merger
from inputfile_generator import generate_or_update_tsv
from dbcurator import remove_redundancy
from MASIC_wrapper import run_masic_batch

from concurrent.futures import ThreadPoolExecutor, as_completed

#Kodiak's Version
# Argument Parser
parser = argparse.ArgumentParser(description='Process general file path and configuration file path.')
parser.add_argument('-f', '--fixed_base_path', help='Base path for all fixed file paths', required=True)
parser.add_argument('-c', '--conf_loc', help='Path to the configuration file (conf_loc)', required=True)
args = parser.parse_args()

# Check if no arguments are provided or -h/--help is used, then display help message
if len(sys.argv) == 1 or (len(sys.argv) == 2 and (sys.argv[1] == '-h' or sys.argv[1] == '--help')):
    parser.print_help()
    sys.exit()

# Define paths dynamically based on the fixed base path
fixed_base_path = args.fixed_base_path
inputfile = os.path.join(fixed_base_path, "inputfile.tsv")
datapath = os.path.join(fixed_base_path, "data/")
print(datapath, flush=True)
database_path = os.path.join(fixed_base_path, "database/")
QCdir = os.path.join(fixed_base_path, "QCdir/")
SICdir = os.path.join(fixed_base_path, "SICdir")
resultpath = os.path.join(fixed_base_path, "results/")

if not os.path.exists(datapath):
    print(f"Error: Data directory not found at {datapath}")
    sys.exit(1)

if not os.path.exists(database_path):
    print(f"Error: Database directory not found at {database_path}")
    sys.exit(1)

# Now check / generate the input file (directories are confirmed to exist)
if not os.path.exists(inputfile):
    print(f"Input file not found at {inputfile}, generating it...")
    try:
        generate_or_update_tsv(inputfile, fixed_base_path)
    except Exception as e:
        print(f"Error: Failed to generate input file: {e}")
        sys.exit(1)

    if os.path.exists(inputfile):
        print(f"Successfully generated input file at {inputfile}")
    else:
        print(f"Error: Generator ran but input file was not created at {inputfile}")
        sys.exit(1)
else:
    print(f"Input file found at {inputfile}")

if not os.path.exists(resultpath):
    os.makedirs(resultpath)  
    print(f"Created result directory at {resultpath}", flush=True)

if not os.path.exists(QCdir):
    os.makedirs(QCdir)

conf_loc = args.conf_loc if args.conf_loc else 'MSGFPlus_Params.txt'  # Use provided or default

if not os.path.exists(SICdir):
    os.makedirs(SICdir)

decoder = inputfile
decoder = pd.read_csv(decoder, sep='\t', header=0)
print(decoder, flush=True)

print('version HPC-4.3') ## MASIC Console time was fixed

start_time = time.time()

#Step-0: File conversion with QC plots
#Loop through the data
processed_db = set()
for index, row in decoder.iterrows():
    msfile = str(row['msfilename'])
    msraw = msfile + '.raw'
    msmzml = msfile + '.mzML'
    db_name = str(row['database'])
    outname = str(row['QCplot']) + '.png'

    print('---------------------------------', flush=True)
    print(msraw, flush=True)

    if db_name not in processed_db:
        input_fasta = os.path.join(database_path, db_name)
        output_fasta = input_fasta
        try:
            print(f"Processing {db_name} for redundancy...")
            remove_redundancy(input_fasta, output_fasta)
            print(f"Finished removing redundancy for {db_name}")
            processed_db.add(db_name)  # Mark as processed
        except FileNotFoundError:
            print(f"File {input_fasta} not found. Skipping redundancy removal...")
            continue

    if not os.path.exists(f"{datapath}{msmzml}"):
        print("No mzML files were detected", flush=True)
        subprocess.run(
            f'mono ThermoRawFileParser/ThermoRawFileParser.exe -i {datapath}{msraw} -f 2 -L 1-',
            shell=True,
            check=True
        )
    subprocess.run(f'''
        # Run Python script for plot
        python3 tic_plot.py {datapath}{msmzml} {QCdir}{outname}''', shell=True)

#Step-1: Running MSGFPLUS
#Path to mzML files — mapping and filtering happen below after mzML_to_db is built
mzML_to_db = {}
# To ensure MSGF+ running against the specified database
for index, row in decoder.iterrows():
    msfile = str(row['msfilename'])
    msmzml = msfile + '.mzML'
    db_name = str(row['database'])
    mzML_to_db[msmzml] = db_name

# Bug fix: only submit mzML files that are mapped in the decoder;
# unmapped files (e.g. from prior partial runs) would cause a KeyError.
all_mzML_files = [f for f in os.listdir(datapath) if f.endswith(".mzML")]
unmapped = [f for f in all_mzML_files if f not in mzML_to_db]
if unmapped:
    print(f"Warning: {len(unmapped)} mzML file(s) in {datapath} are not in inputfile.tsv "
          f"and will be skipped: {unmapped}", flush=True)
mzML_files = [f for f in all_mzML_files if f in mzML_to_db]

num_files = len(mzML_files)
if num_files == 0:
    print("No mzML files matching inputfile.tsv found in data directory. Nothing to search.", flush=True)
    sys.exit(1)

num_cores = multiprocessing.cpu_count()
num_jobs = max(1, min(num_files, num_cores))  # Bug fix: ensure max_workers >= 1

def run_msgfplus(mzML, db_name, i):
    mzid_file = os.path.splitext(mzML)[0] + ".mzid"
    mzid_path = os.path.join(datapath, mzid_file)
    # skips running MSGF+ again if already we have .mzid - saves time 
    if os.path.exists(mzid_path):
        print(f"Skipping {mzML}: {mzid_file} already exists.", flush=True)
        return True
    
    temp_fasta = os.path.join(database_path, f"temp_database_{uuid.uuid4().hex[:6]}.fasta")
    try:
        shutil.copyfile(os.path.join(database_path, db_name), temp_fasta)

        cmd = [
            "java", "-Xmx4G",
            "-jar", "MSGFPlus.jar",
            "-s", os.path.join(datapath, mzML),
            "-d", temp_fasta,
            "-conf", conf_loc,
            "-addFeatures", "1",
            "-tda", "1"
        ]
        print(f"Running MSGFPlus for {mzML} with {temp_fasta}", flush=True)

        process = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            universal_newlines=True,
            bufsize=1
        )

        for line in iter(process.stdout.readline, ''):
            sys.stdout.write(f"[{mzML}] {line}")
            sys.stdout.flush()

        for line in iter(process.stderr.readline, ''):
            sys.stderr.write(f"[{mzML} ERROR] {line}")
            sys.stderr.flush()

        process.wait()  # Wait for process to complete
    
        if process.returncode != 0:
            raise subprocess.CalledProcessError(process.returncode, cmd)

        print(f"Success: {mzML}", flush=True)
        return True
    
    except Exception as e:
        print(f"Failed: {mzML}\nError: {e}", file=sys.stderr, flush=True)
        return False
    finally:
        if os.path.exists(temp_fasta):
            os.remove(temp_fasta)

with ThreadPoolExecutor(max_workers=num_jobs) as executor:
    futures = [
        executor.submit(run_msgfplus, mzML, mzML_to_db[mzML], i)
        for i, mzML in enumerate(mzML_files)
    ]
    for future in as_completed(futures):
        future.result()

# Clean up the temporary database files
temp_files = [os.path.join(database_path, f) for f in os.listdir(database_path) if 'temp_database' in f]
for file_path in temp_files:
    try:
        os.remove(file_path)
        print(f"Deleted temporary database file: {file_path}")
    except Exception as e:
        print(f"Error deleting temporary database file {file_path}: {e}")
print("All processes completed successfully.", flush=True)

subprocess.run(['mkdir', '-p', resultpath])  # Create result path

# #Step-2: Mzid to tsv conversion
mzid_files = glob.glob(os.path.join(datapath, "*.mzid"))

for mzid in mzid_files:

    filename = os.path.basename(mzid)
    filename_no_ext = os.path.splitext(filename)[0]
    tsv_out = os.path.join(resultpath, f"{filename_no_ext}.tsv")

    subprocess.run([
        "java", "-Xmx4G",
        "-cp", "MSGFPlus.jar",
        "edu.ucsd.msjava.ui.MzIDToTsv",
        "-i", mzid,
        "-o", tsv_out,
        "-showDecoy", "1",
        "-unroll", "1"
    ], check=True,
    stdout=subprocess.PIPE,
    stderr=subprocess.STDOUT)

    print(f"Converted: {mzid} -> {tsv_out}")
    print("All TSV files moved to result directory.", flush=True)

# Ensure PHRP output directory exists
PHRPOut = os.path.join(resultpath, 'PHRPOut')
if not os.path.exists(PHRPOut):
    os.makedirs(PHRPOut)

# Step-3: Run PHRP pipeline for all TSV files
print("Starting PHRP processing...", flush=True)
tsv_files = [f for f in os.listdir(resultpath) if f.endswith(".tsv")]

for tsv_file in tsv_files:
    tsv_path = os.path.join(resultpath, tsv_file)
    base_name = os.path.splitext(tsv_file)[0]  # Extract the base name of the file
    sample_output_dir = os.path.join(PHRPOut, base_name)

    # Create a subdirectory for each sample within PHRPOut to store its results temporarily
    if not os.path.exists(sample_output_dir):
        os.makedirs(sample_output_dir)

    print(f"Processing {tsv_file} with PHRP...")

    # Extract base filename without extension to match with decoder
    base_filename = os.path.splitext(tsv_file)[0]
    
    # Find matching row in decoder for this file
    db_name = None
    for _, row in decoder.iterrows():
        if str(row['msfilename']) == base_filename:
            db_name = str(row['database'])
            break
    
    if db_name is None:
        print(f"Warning: Could not find database for {tsv_file}, using first database in decoder")
        db_name = str(decoder.iloc[0]['database'])
    
    print(f"Processing with database: {db_name}", flush=True)
    
    subprocess.run(
        f'mono PHRP/PeptideHitResultsProcRunner.exe /I:{tsv_path} '
        f'/M:PHRP/MSGFPlus_Example/MSGFDB_Mods.txt /N:{conf_loc} '
        f'/T:PHRP/MSGFPlus_Example/Mass_Correction_Tags.txt '
        f'/F:{database_path}{db_name} '
        f'/O:{sample_output_dir}',
        shell=True
    )
    print(f"PHRP processing completed for {tsv_file}. Outputs saved temporarily in {sample_output_dir}.")

# Move all output files from individual sample directories to the main PHRPOut folder
for sample_dir in os.listdir(PHRPOut):
    sample_dir_path = os.path.join(PHRPOut, sample_dir)
    if os.path.isdir(sample_dir_path):  # Only process directories
        for file in os.listdir(sample_dir_path):
            old_path = os.path.join(sample_dir_path, file)
            new_path = os.path.join(PHRPOut, file)  # Move file without renaming
            shutil.move(old_path, new_path)
        # Remove the now-empty subdirectory
        os.rmdir(sample_dir_path)

print("All PHRP outputs have been moved into the PHRPOut directory and subfolders have been removed.")
# ===========================================================================
# STEP 4 - SIC generation with MASIC
# ===========================================================================
MasicOut = os.path.join(resultpath, 'MasicOut')
os.makedirs(MasicOut, exist_ok=True)

msraw_files = [f for f in os.listdir(datapath) if f.endswith('.raw')]
if not msraw_files:
    print('No .raw files found in the directory.')
    sys.exit(1)

masic_done = (
    os.path.isdir(MasicOut) and bool(os.listdir(MasicOut))
    and all(
        any(f.startswith(os.path.splitext(raw)[0]) for f in os.listdir(MasicOut))
        for raw in msraw_files
    )
)
if masic_done:
    print('[SKIP] Step-4: MASIC outputs already exist.', flush=True)
else:
    print('Starting parallel processing for SICs generation...', flush=True)
    successful, failed, skipped = run_masic_batch(
        datapath, MasicOut,
        workers=4,
        masic_exe='MASIC/MASIC_Console.exe',
        masic_params='MASICParameters.xml',
    )
    print(f'MASIC: {successful} succeeded, {failed} failed, {skipped} skipped.',
          flush=True)

#Step-5: Masic Merger module
try:
    temp_merger = os.path.join(resultpath, "temp_merger")
    masic_merger.copy_files_to_temp(PHRPOut, MasicOut, temp_merger)
    masic_merger.merge_files(temp_merger, SICdir)
    print("All intensity merging completed.")
except Exception as e:
    print(f"Error in MASIC merger: {e}")

end_time = time.time()
elapsed_time = end_time - start_time
elapsed_time_hours = elapsed_time / 3600

print()
print("*" * 55)
print()
print(f"Pipeline completed! Time taken: {elapsed_time_hours:.2f} hours")
print()
print("*" * 55)