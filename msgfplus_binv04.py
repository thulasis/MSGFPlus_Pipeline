"""
msgfplus_binv1.py  —  MS-GF+ binned-database proteomics pipeline
"""
import shutil
import glob
import pandas as pd
import numpy as np
import subprocess
import os
import multiprocessing
import argparse
import sys
import time
import re
import uuid
import masic_merger
from dbcurator import remove_redundancy
from MASIC_wrapper import run_masic_batch
from concurrent.futures import ThreadPoolExecutor, as_completed

# ---------------------------------------------------------------------------
# Argument parser
# ---------------------------------------------------------------------------
parser = argparse.ArgumentParser(
    description='MS-GF+ binned-database proteomics pipeline v05'
)
parser.add_argument('-f', '--fixed_base_path',
                    help='Base path for all fixed file paths', required=True)
parser.add_argument('-c', '--conf_loc',
                    help='Path to the configuration file', required=True)
parser.add_argument('--java_mem', type=str, default='4G',
                    help='Java heap per MS-GF+ process, e.g. 4G, 8G (default: 4G)')
args = parser.parse_args()

# [F9] conf_loc is required=True — no fallback needed
conf_loc  = args.conf_loc
java_mem  = args.java_mem

DECOY_PREFIX = 'XXX_'
SPECEVALUE_THRESHOLD = 1e-8

# ---------------------------------------------------------------------------
# Path setup
# ---------------------------------------------------------------------------
fixed_base_path = args.fixed_base_path
inputfile = os.path.join(fixed_base_path, 'inputfile.tsv')
datapath = os.path.join(fixed_base_path, 'data/')
database_path  = os.path.join(fixed_base_path, 'database/')
QCdir = os.path.join(fixed_base_path, 'QCdir/')
SICdir = os.path.join(fixed_base_path, 'SICdir')
resultpath = os.path.join(fixed_base_path, 'results/')
parts_tsv_dir= os.path.join(fixed_base_path, 'parts_tsv/')  # per-part TSVs for correction

print(datapath, flush=True)

# Validate required input paths
for label, path in [('inputfile',     inputfile),
                     ('datapath',      datapath),
                     ('database_path', database_path)]:
    if not os.path.exists(path):
        print(f'Error: {label} not found at {path}')
        sys.exit(1)

# Create output directories
for path in [resultpath, QCdir, SICdir, parts_tsv_dir]:
    os.makedirs(path, exist_ok=True)

# ---------------------------------------------------------------------------
# Load input manifest
# ---------------------------------------------------------------------------
decoder = pd.read_csv(inputfile, sep='\t', header=0)
print(decoder, flush=True)

start_time = time.time()

# ===========================================================================
# E-VALUE CORRECTION UTILITIES 
# ===========================================================================
def count_amino_acids(fasta_path: str) -> int:
    """
    Count total amino acids in a FASTA file.
    MS-GF+ suffix array scales with AA count, not sequence count,
    so this is the correct database size proxy for E-value correction.
    """
    count = 0
    with open(fasta_path, 'r') as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith('>'):
                count += len(line)
    return count

def get_db_aa_counts(db_name: str, split_dbs: list) -> tuple:
    """
    Return (N_full_aa, [N_part_aa, ...]) for a database.
    If split_dbs exist, N_full_aa = sum of all parts
    (full DB may not be on disk yet at this pipeline stage).
    """
    if split_dbs:
        part_counts = [count_amino_acids(p) for p in split_dbs]
        full_count  = sum(part_counts)
    else:
        full_db_path = os.path.join(database_path, db_name)
        full_count   = count_amino_acids(full_db_path)
        part_counts  = [full_count]
    return full_count, part_counts

def correct_specevalue(df: pd.DataFrame,
                        n_full_aa: int,
                        n_part_aa: int) -> pd.DataFrame:
    """
    Apply multiplicative correction to SpecEValue and EValue.

    Derivation:
        SpecEValue = p(score) x N_candidates
        N_candidates proportional to AA count searched.
        SpecEValue_corrected = SpecEValue_split x (N_full_aa / N_part_aa)

    Corrected value is always >= split value (more conservative).
    EValue carries the same proportional error so same factor applies.
    """
    factor = n_full_aa / n_part_aa
    df = df.copy()
    if 'MSGFDB_SpecEValue' in df.columns:
        df['MSGFDB_SpecEValue'] = df['MSGFDB_SpecEValue'] * factor
    if 'EValue' in df.columns:
        df['EValue'] = df['EValue'] * factor
    df['CorrectionFactor'] = factor  # audit column
    return df

def is_decoy(protein_str: str) -> bool:
    """
    Return True if ALL proteins for this PSM are decoys.
    Protein column may contain semicolon-delimited entries.
    """
    proteins = [p.strip() for p in str(protein_str).split(';')]
    return all(p.startswith(DECOY_PREFIX) for p in proteins)

def compute_qvalue(df: pd.DataFrame,
                   score_col: str = 'MSGFDB_SpecEValue',
                   decoy_col: str = '_IsDecoy') -> np.ndarray:
    """
    Compute PSM-level QValue using standard target-decoy FDR formula.

    Recomputation is required because correcting SpecEValues and
    re-ranking PSMs across splits changes the competitive landscape.
    """
    order    = df[score_col].argsort()
    is_dec   = df[decoy_col].values[order]
    n_decoy  = np.cumsum(is_dec)
    n_target = np.cumsum(~is_dec)
    fdr      = np.where(n_target > 0, n_decoy / n_target, 1.0)

    # Monotone minimum from worst to best score
    qvalue_ordered = np.minimum.accumulate(fdr[::-1])[::-1]

    qvalue          = np.empty(len(df))
    qvalue[order]   = qvalue_ordered
    return qvalue

def compute_pep_qvalue(df: pd.DataFrame,
                        score_col:   str = 'MSGFDB_SpecEValue',
                        decoy_col:   str = '_IsDecoy',
                        peptide_col: str = 'Peptide') -> np.ndarray:
    """
    Compute peptide-level QValue (PepQValue).
    """
    df = df.copy()
    # Remove flanking residues (X.PEPTIDE.Y format) then non-AA chars
    df['_coreseq'] = (
        df[peptide_col]
        .str.replace(r'^[A-Z-]\.|\.[ A-Z-]$', '', regex=True)
        .str.replace(r'[^A-Z]', '', regex=True)
    )

    best_idx = df.groupby('_coreseq')[score_col].idxmin()
    best_df  = df.loc[best_idx].copy().reset_index(drop=True)
    best_df['_PepQValue'] = compute_qvalue(best_df, score_col, decoy_col)

    pep_qval_map = best_df.set_index('_coreseq')['_PepQValue'].to_dict()
    return df['_coreseq'].map(pep_qval_map).values

def merge_and_correct_parts(msfile: str,
                             split_dbs: list,
                             db_name: str):
    """
    Option A correction for one sample:

      1. Locate _part*.mzid files for this sample
      2. Count AAs in full DB and each part
      3. Convert each part mzid → TSV (MzIDToTsv, showDecoy=1)
      4. Apply SpecEValue / EValue correction per part
      5. Concatenate corrected part TSVs
      6. Keep best corrected SpecEValue per spectrum (SpecFile + ScanNum)
      7. Recompute QValue (PSM-level) and PepQValue (peptide-level)
      8. Write corrected merged TSV → resultpath/

    Returns output TSV path on success, None on failure.
    """
    base_name = os.path.splitext(msfile)[0]

    # 1. Locate part mzids
    part_mzids = sorted(
        glob.glob(os.path.join(datapath, f'{base_name}_part*.mzid')),
        key=lambda p: int(m.group(1))
        if (m := re.search(r'_part(\d+)', os.path.basename(p))) else 0,
    )
    if not part_mzids:
        print(f'[WARNING] No part mzids found for {msfile}', flush=True)
        return None

    # 2. Count amino acids
    n_full_aa, part_aa_counts = get_db_aa_counts(db_name, split_dbs)
    print(f'  DB size: {n_full_aa:,} AA across {len(split_dbs)} part(s)', flush=True)

    if len(part_aa_counts) != len(part_mzids):
        print(
            f'[ERROR] {msfile}: {len(part_mzids)} mzid parts but '
            f'{len(part_aa_counts)} FASTA parts — cannot correct.',
            flush=True,
        )
        return None

    # 3 & 4. Convert each part mzid → TSV, apply correction
    corrected_frames = []

    for part_idx, (mzid_path, n_part_aa) in enumerate(
        zip(part_mzids, part_aa_counts), start=1
    ):
        tsv_part = os.path.join(parts_tsv_dir, f'{base_name}_part{part_idx}.tsv')

        if not os.path.exists(tsv_part):
            print(
                f'  Converting part {part_idx}/{len(part_mzids)}: '
                f'{os.path.basename(mzid_path)} → TSV',
                flush=True,
            )
            subprocess.run(
                [
                    'java', f'-Xmx{java_mem}',
                    '-cp', 'MSGFPlus.jar',
                    'edu.ucsd.msjava.ui.MzIDToTsv',
                    '-i', mzid_path,
                    '-o', tsv_part,
                    '-showDecoy', '1',
                    '-unroll',    '1',
                ],
                check=True,
            )
        else:
            print(f'  [SKIP] TSV already exists for part {part_idx}', flush=True)

        df_part = pd.read_csv(tsv_part, sep='\t', low_memory=False)
        df_part = correct_specevalue(df_part, n_full_aa, n_part_aa)
        df_part['_PartIdx'] = part_idx

        factor = n_full_aa / n_part_aa
        print(
            f'  Part {part_idx}: {n_part_aa:,} AA | '
            f'factor: {factor:.4f} | {len(df_part):,} PSMs',
            flush=True,
        )
        corrected_frames.append(df_part)

    if not corrected_frames:
        return None

    # 5. Concatenate
    merged = pd.concat(corrected_frames, ignore_index=True)
    print(f'  Total PSMs after concat: {len(merged):,}', flush=True)

    # 6. Best corrected SpecEValue per spectrum
    #    Use SpecFile + ScanNum as unique spectrum key (multi-file safety)
    specfile_col = merged.columns[0]  # '#SpecFile' is always column 0
    spectrum_key = [specfile_col, 'ScanNum']

    score_col = 'MSGFDB_SpecEValue' if 'MSGFDB_SpecEValue' in merged.columns else 'SpecEValue'

    merged = (
        merged
        .sort_values(score_col, ascending=True)
        .drop_duplicates(subset=spectrum_key, keep='first')
        .reset_index(drop=True)
    )
    print(f'  Unique spectra after best-per-scan: {len(merged):,}', flush=True)

    # 7. Recompute QValue and PepQValue
    merged['_IsDecoy'] = merged['Protein'].apply(is_decoy)
    n_targets = (~merged['_IsDecoy']).sum()
    n_decoys  =   merged['_IsDecoy'].sum()
    print(f'  Targets: {n_targets:,} | Decoys: {n_decoys:,}', flush=True)

    merged['QValue']    = compute_qvalue(merged,     score_col, '_IsDecoy')
    merged['PepQValue'] = compute_pep_qvalue(merged, score_col, '_IsDecoy', 'Peptide')

    # 8. Write output — drop internal working columns
    out_df = merged.drop(
        columns=['_IsDecoy', '_PartIdx', 'CorrectionFactor', '_coreseq'],
        errors='ignore',
    )
    out_tsv = os.path.join(resultpath, f'{base_name}.tsv')
    out_df.to_csv(out_tsv, sep='\t', index=False)

    passing = (out_df[score_col] < SPECEVALUE_THRESHOLD).sum()
    print(
        f'  Written: {out_tsv} | '
        f'PSMs passing {SPECEVALUE_THRESHOLD:.0e}: {passing:,}',
        flush=True,
    )
    return out_tsv

# ===========================================================================
# STEP 0 — File conversion + QC plots
# ===========================================================================
# Check: all expected mzML files and QC plots already exist?
_step0_mzml_exist = all(
    os.path.exists(os.path.join(datapath, str(row['msfilename']) + '.mzML'))
    for _, row in decoder.iterrows()
)
_step0_qc_exist = all(
    os.path.exists(os.path.join(QCdir, str(row['QCplot']) + '.png'))
    for _, row in decoder.iterrows()
)
if _step0_mzml_exist and _step0_qc_exist:
    print('[SKIP] Step-0: all mzML and QC plots already exist.', flush=True)
else:
    processed_db = set()
    for index, row in decoder.iterrows():
        msfile  = str(row['msfilename'])
        msraw   = msfile + '.raw'
        msmzml  = msfile + '.mzML'
        db_name = str(row['database'])
        outname = str(row['QCplot']) + '.png'

        print('---------------------------------', flush=True)
        print(msraw, flush=True)

        if db_name not in processed_db:
            input_fasta = os.path.join(database_path, db_name)
            try:
                print(f'Processing {db_name} for redundancy...')
                remove_redundancy(input_fasta, input_fasta)
                print(f'Finished removing redundancy for {db_name}')
                processed_db.add(db_name)
            except FileNotFoundError:
                print(f'File {input_fasta} not found. Skipping redundancy removal...')

        mzmL_full = os.path.join(datapath, msmzml)
        if not os.path.exists(mzmL_full):
            print('No mzML files were detected', flush=True)
            # [F10] list-based call, no shell=True
            subprocess.run(
                [
                    'mono',
                    'ThermoRawFileParser/ThermoRawFileParser.exe',
                    '-i', os.path.join(datapath, msraw),
                    '-f', '2',
                    '-L', '1-',
                ],
                check=True,
            )

        # [F8] Skip QC plot if already generated
        qc_full = os.path.join(QCdir, outname)
        if not os.path.exists(qc_full):
            subprocess.run(
                ['python3', 'tic_plot.py', mzmL_full, qc_full],
                check=True,
            )
        else:
            print(f'[SKIP] QC plot already exists: {outname}', flush=True)

    print('Step-0 complete.', flush=True)

# ===========================================================================
# STEP 1 — MS-GF+ search (split-DB aware, temp FASTA per thread)
# ===========================================================================
mzML_to_db = {}
for index, row in decoder.iterrows():
    msfile  = str(row['msfilename'])
    msmzml  = msfile + '.mzML'
    db_name = str(row['database'])
    mzML_to_db[msmzml] = db_name

mzML_files = [f for f in os.listdir(datapath) if f.endswith('.mzML')]
num_files  = len(mzML_files)
num_cores  = multiprocessing.cpu_count()
num_jobs   = min(num_files, num_cores)
print(f'Total mzML jobs: {num_jobs}', flush=True)


def run_msgfplus_parts(mzML: str, db_name: str, i: int) -> bool:
    """
    Run MS-GF+ for one mzML against all split DB parts.
    Each part gets its own temp FASTA copy (full UUID) for thread safety.
    Returns True if all parts succeeded, False otherwise.

    [F1]  success_all initialised, returned, checked by caller
    [F3]  Full UUID eliminates temp-file collision risk across threads;
          finally block cleans up each temp file immediately after use
    """
    success_all = True  # [F1]

    db_prefix    = os.path.splitext(db_name)[0]
    db_full_path = os.path.join(database_path, db_name)

    split_dbs = sorted(
        glob.glob(os.path.join(database_path, f'{db_prefix}_part*.fasta')),
        key=lambda p: int(m.group(1))
        if (m := re.search(r'_part(\d+)', os.path.basename(p))) else 0,
    )
    is_split = len(split_dbs) > 0

    if not is_split:
        split_dbs = [db_full_path]

    base_name = os.path.splitext(mzML)[0]

    # Skip check: all expected mzid outputs already exist?
    all_exist = all(
        os.path.exists(os.path.join(datapath, f'{base_name}_part{idx}.mzid'))
        for idx in range(1, len(split_dbs) + 1)
    )
    if all_exist:
        print(f'Skipping {mzML}: all mzid parts already exist.', flush=True)
        return True

    for part_idx, db_part in enumerate(split_dbs, start=1):
        mzid_path = os.path.join(datapath, f'{base_name}_part{part_idx}.mzid')

        if os.path.exists(mzid_path):
            print(f'Skipping {mzML} part {part_idx}: mzid already exists.', flush=True)
            continue

        temp_fasta = os.path.join(
            database_path, f'temp_database_{uuid.uuid4().hex[:6]}.fasta'
        )

        try:
            shutil.copyfile(db_part, temp_fasta)

            cmd = [
                'java', f'-Xmx{java_mem}',
                '-jar', 'MSGFPlus.jar',
                '-s', os.path.join(datapath, mzML),
                '-d', temp_fasta,
                '-o', mzid_path,
                '-conf', conf_loc,
                '-addFeatures', '1',
                '-tda', '1',
            ]
            print(
                f'Running MSGFPlus for {mzML} '
                f'[DB part {part_idx}/{len(split_dbs)}: {os.path.basename(db_part)}]',
                flush=True,
            )

            process = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                universal_newlines=True,
                bufsize=1,
            )
            for line in iter(process.stdout.readline, ''):
                sys.stdout.write(f'[{mzML} part{part_idx}] {line}')
                sys.stdout.flush()
            for line in iter(process.stderr.readline, ''):
                sys.stderr.write(f'[{mzML} part{part_idx} ERROR] {line}')
                sys.stderr.flush()
            process.wait()

            if process.returncode != 0:
                raise subprocess.CalledProcessError(process.returncode, cmd)

            print(f'Success: {mzML} DB part {part_idx}', flush=True)

        except Exception as e:
            print(f'Failed: {mzML} part {part_idx}\nError: {e}',
                  file=sys.stderr, flush=True)
            success_all = False  # [F1]

        finally:
            # [F3] Clean up this thread's temp file immediately
            if os.path.exists(temp_fasta):
                os.remove(temp_fasta)

    return success_all  # [F1]

def _step1_all_outputs_exist() -> bool:
    """Return True only when every expected part mzid already exists on disk."""
    for mzML in mzML_files:
        db_name   = mzML_to_db[mzML]
        db_prefix = os.path.splitext(db_name)[0]
        base_name = os.path.splitext(mzML)[0]
        split_dbs = sorted(glob.glob(
            os.path.join(database_path, f'{db_prefix}_part*.fasta')
        ))
        n_parts = len(split_dbs) if split_dbs else 1
        for idx in range(1, n_parts + 1):
            if not os.path.exists(os.path.join(datapath, f'{base_name}_part{idx}.mzid')):
                return False
    return True

if mzML_files and _step1_all_outputs_exist():
    print('[SKIP] Step-1: all mzid part files already exist.', flush=True)
else:
    failed_jobs = []
    with ThreadPoolExecutor(max_workers=num_jobs) as executor:
        futures = {
            executor.submit(run_msgfplus_parts, mzML, mzML_to_db[mzML], i): mzML
            for i, mzML in enumerate(mzML_files)
        }
        for future in as_completed(futures):
            mzML = futures[future]
            try:
                if not future.result():  # [F1] check return value
                    failed_jobs.append(mzML)
            except Exception as e:
                print(f'Unhandled error for {mzML}: {e}', file=sys.stderr, flush=True)
                failed_jobs.append(mzML)

    if failed_jobs:
        print(f'[WARNING] {len(failed_jobs)} job(s) had failures: {failed_jobs}',
              file=sys.stderr, flush=True)

    # [F12] No post-loop cleanup needed — finally block handles each temp file
    print('All MS-GF+ processes completed successfully.', flush=True)

# ===========================================================================
# STEP 1.5 — Option A: Per-part E-value correction + TSV-level merge
#
# Replaces Step 1.2 (MzidMerger) and Step 2 (MzIDToTsv) entirely.
#
# For each sample:
#   a) Convert each _part*.mzid → _part*.tsv  (showDecoy=1)
#   b) Count AAs per part and derive full DB size
#   c) Correct MSGFDB_SpecEValue and EValue: value x (N_full / N_part)
#   d) Merge corrected TSVs: best corrected SpecEValue per ScanNum
#   e) Recompute QValue (PSM-level) and PepQValue (peptide-level)
#      from target-decoy ratios on the merged corrected set
#   f) Write final corrected TSV → resultpath/
# ===========================================================================
_step1_5_all_tsvs_exist = all(
    os.path.exists(os.path.join(resultpath, f'{os.path.splitext(str(row["msfilename"]).strip())[0]}.tsv'))
    for _, row in decoder.iterrows()
)
if _step1_5_all_tsvs_exist:
    print('[SKIP] Step-1.5: all corrected TSVs already exist.', flush=True)
else:
    correction_failed = []

    for _, row in decoder.iterrows():
        msfile  = str(row['msfilename']).strip()
        db_name = str(row['database'])

        print(f"\n{'='*55}", flush=True)
        print(f'Step-1.5: correcting {msfile}', flush=True)

        out_tsv = os.path.join(resultpath, f'{os.path.splitext(msfile)[0]}.tsv')
        if os.path.exists(out_tsv):
            print(f'[SKIP] Corrected TSV already exists: {out_tsv}', flush=True)
            continue

        db_prefix = os.path.splitext(db_name)[0]
        split_dbs = sorted(
            glob.glob(os.path.join(database_path, f'{db_prefix}_part*.fasta')),
            key=lambda p: int(m.group(1))
            if (m := re.search(r'_part(\d+)', os.path.basename(p))) else 0,
        )

        result = merge_and_correct_parts(msfile, split_dbs, db_name)
        if result is None:
            correction_failed.append(msfile)

    if correction_failed:
        print(f'[WARNING] Correction failed for: {correction_failed}',
              file=sys.stderr, flush=True)
    print('Step-1.5 complete.', flush=True)

# ===========================================================================
# STEP 1.6 — Merge _part*.mzid → single .mzid per sample (for ms2rescore)
#            + remove parts_tsv/ directory (no longer needed)
#
# Note: MzidMerger is used here solely to produce a single mzid input for
# ms2rescore rescoring. The E-value comparability issue does not apply here
# because ms2rescore re-ranks PSMs using spectral features (RT, intensity,
# fragment prediction) and discards the original MS-GF+ scores entirely.
# The corrected TSVs from Step 1.5 remain the authoritative analysis output.
# ===========================================================================
_step1_6_all_mzids_exist = all(
    os.path.exists(os.path.join(
        datapath,
        f'{os.path.splitext(str(row["msfilename"]).strip())[0]}.mzid'
    ))
    for _, row in decoder.iterrows()
)
if _step1_6_all_mzids_exist:
    print('[SKIP] Step-1.6: all merged mzid files already exist.', flush=True)
else:
    merge_failed = []
 
    for _, row in decoder.iterrows():
        msfile  = os.path.splitext(str(row['msfilename']).strip())[0]
        mzid_out = os.path.join(datapath, f'{msfile}.mzid')
 
        if os.path.exists(mzid_out):
            print(f'[SKIP] Merged mzid already exists: {msfile}.mzid', flush=True)
            continue
 
        pattern    = os.path.join(datapath, f'{msfile}_part*.mzid')
        mzid_parts = sorted(
            glob.glob(pattern),
            key=lambda p: int(m.group(1))
            if (m := re.search(r'_part(\d+)', os.path.basename(p))) else 0,
        )
 
        print(f'Searching for part mzids: {pattern}')
 
        if not mzid_parts:
            print(f'[WARNING] No mzid parts found for {msfile}', flush=True)
            merge_failed.append(msfile)
            continue
 
        # Stage parts into a dedicated temp dir for MzidMerger
        tmp_dir = os.path.join(datapath, f'_tmp_mzidmerge_{uuid.uuid4().hex[:6]}')
        os.makedirs(tmp_dir, exist_ok=True)
 
        try:
            for f in mzid_parts:
                shutil.copy2(f, os.path.join(tmp_dir, os.path.basename(f)))
 
            subprocess.run(
                [
                    'mono',
                    'MzidMerger/net472/MzidMerger.exe',
                    '-InDir', tmp_dir,
                    '-Out', mzid_out,
                    '-KeepOnlyBestResults',
                ],
                check=True,
            )
            print(f'Merged mzid → {mzid_out}', flush=True)
 
        except Exception as e:
            print(f'[ERROR] MzidMerger failed for {msfile}: {e}',
                  file=sys.stderr, flush=True)
            merge_failed.append(msfile)
 
        finally:
            # Always clean up the temp staging dir
            shutil.rmtree(tmp_dir, ignore_errors=True)
 
    # Remove parts_tsv/ — all part TSVs have been read and corrected in Step 1.5
    if os.path.exists(parts_tsv_dir):
        shutil.rmtree(parts_tsv_dir)
        print(f'Removed parts_tsv directory: {parts_tsv_dir}', flush=True)
 
    if merge_failed:
        print(f'[WARNING] MzidMerger failed for: {merge_failed}',
              file=sys.stderr, flush=True)
    print('Step-1.6 complete.', flush=True)
 
# ===========================================================================
# STEP 3 pre-pass — Reconstruct split FASTAs once before PHRP loop  [F5]
# ===========================================================================
_all_dbs_exist = all(
    os.path.exists(os.path.join(database_path, str(row['database'])))
    for _, row in decoder.iterrows()
)
if _all_dbs_exist:
    print('[SKIP] DB reconstruction: all full DB files already exist.', flush=True)
else:
    reconstructed = set()
    for _, row in decoder.iterrows():
        db_name = str(row['database'])
        if db_name in reconstructed:
            continue

        db_prefix   = os.path.splitext(db_name)[0]
        expected_db = os.path.join(database_path, db_name)

        split_dbs = sorted(
            glob.glob(os.path.join(database_path, f'{db_prefix}_part*.fasta')),
            key=lambda p: int(m.group(1))
            if (m := re.search(r'_part(\d+)', os.path.basename(p))) else 0,
        )

        if split_dbs:
            print(f'[INFO] Reconstructing {db_name} from {len(split_dbs)} parts ...',
                  flush=True)
            with open(expected_db, 'wb') as outfile:
                for part in split_dbs:
                    with open(part, 'rb') as infile:
                        shutil.copyfileobj(infile, outfile)
            size_mb = os.path.getsize(expected_db) / 1e6
            print(f'[INFO] {db_name} reconstructed ({size_mb:.2f} MB).', flush=True)
            for part in split_dbs:
                os.remove(part)
            print(f'[INFO] Removed {len(split_dbs)} part files.', flush=True)
        else:
            print(f'[INFO] Using existing DB: {db_name}', flush=True)

        reconstructed.add(db_name)

# ===========================================================================
# STEP 3 — PHRP
# ===========================================================================
PHRPOut = os.path.join(resultpath, 'PHRPOut')
os.makedirs(PHRPOut, exist_ok=True)

# [F2] Normalised lookup: stripped msfilename → db_name
decoder_db_lookup = {
    os.path.splitext(str(row['msfilename']))[0]: str(row['database'])
    for _, row in decoder.iterrows()
}

_step3_tsv_files = [f for f in os.listdir(resultpath) if f.endswith('.tsv')]
_step3_phrp_outputs_exist = (
    os.path.isdir(PHRPOut) and bool(os.listdir(PHRPOut))
    and len(os.listdir(PHRPOut)) > 0
    # All input TSVs must have a corresponding PHRP output file in PHRPOut
    and all(
        any(f.startswith(os.path.splitext(tsv)[0]) for f in os.listdir(PHRPOut))
        for tsv in _step3_tsv_files
    )
)
if _step3_phrp_outputs_exist and _step3_tsv_files:
    print('[SKIP] Step-3: PHRP outputs already exist.', flush=True)
else:
    tsv_files = [f for f in os.listdir(resultpath) if f.endswith('.tsv')]
    print(f'Starting PHRP processing for {len(tsv_files)} TSV file(s) ...', flush=True)

    for tsv_file in tsv_files:
        tsv_path  = os.path.join(resultpath, tsv_file)
        base_name = os.path.splitext(tsv_file)[0]
        sample_out_dir = os.path.join(PHRPOut, base_name)
        os.makedirs(sample_out_dir, exist_ok=True)

        print(f'Processing {tsv_file} with PHRP...', flush=True)

        # [F2] Strip extension on both sides before matching
        base_stripped = os.path.splitext(base_name)[0]
        db_name = (
            decoder_db_lookup.get(base_name)
            or decoder_db_lookup.get(base_stripped)
        )
        if db_name is None:
            print(f'Warning: Could not find database for {tsv_file}, '
                  f'using first database in decoder', flush=True)
            db_name = str(decoder.iloc[0]['database'])

        # [F10] list-based call, no shell=True
        subprocess.run(
            [
                'mono',
                'PHRP/PeptideHitResultsProcRunner.exe',
                f'/I:{tsv_path}',
                '/M:PHRP/MSGFPlus_Example/MSGFDB_Mods.txt',
                f'/N:{conf_loc}',
                '/T:PHRP/MSGFPlus_Example/Mass_Correction_Tags.txt',
                f'/F:{os.path.join(database_path, db_name)}',
                '/MSGFPlusSpecEValue:1E-08',
                f'/O:{sample_out_dir}',
            ],
            check=True,
        )
        print(f'PHRP processing completed for {tsv_file}.', flush=True)

    # Flatten per-sample subdirs into PHRPOut/
    for sample_dir in os.listdir(PHRPOut):
        sample_dir_path = os.path.join(PHRPOut, sample_dir)
        if os.path.isdir(sample_dir_path):
            for file in os.listdir(sample_dir_path):
                shutil.move(
                    os.path.join(sample_dir_path, file),
                    os.path.join(PHRPOut, file),
                )
            os.rmdir(sample_dir_path)

    print('All PHRP outputs moved into PHRPOut/.', flush=True)

# ===========================================================================
# STEP 4 — SIC generation with MASIC
# ===========================================================================
MasicOut = os.path.join(resultpath, 'MasicOut')
os.makedirs(MasicOut, exist_ok=True)

msraw_files = [f for f in os.listdir(datapath) if f.endswith('.raw')]
if not msraw_files:
    print('No .raw files found in the directory.')
    sys.exit(1)

_step4_masic_done = (
    os.path.isdir(MasicOut) and bool(os.listdir(MasicOut))
    and all(
        any(f.startswith(os.path.splitext(raw)[0]) for f in os.listdir(MasicOut))
        for raw in msraw_files
    )
)
if _step4_masic_done:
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

# ===========================================================================
# STEP 5 — MASIC merger
# ===========================================================================
_step5_sic_done = os.path.isdir(SICdir) and bool(os.listdir(SICdir))
if _step5_sic_done:
    print('[SKIP] Step-5: merged SIC outputs already exist.', flush=True)
else:
    try:
        temp_merger = os.path.join(resultpath, 'temp_merger')
        masic_merger.copy_files_to_temp(PHRPOut, MasicOut, temp_merger)
        masic_merger.merge_files(temp_merger, SICdir)
        print('All intensity merging completed.', flush=True)
    except Exception as e:
        print(f'Error in MASIC merger: {e}', file=sys.stderr, flush=True)
# ===========================================================================
# Summary
# ===========================================================================
end_time     = time.time()
elapsed_time = (end_time - start_time) / 3600

print()
print('*' * 55)
print()
print(f'Pipeline completed! Time taken: {elapsed_time:.2f} hours')
print()
print('*' * 55)