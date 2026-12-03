import pandas as pd
import json
import gzip
import ast
from pathlib import Path
import os
from os.path import join
import glob
import shutil
import sys
from subprocess import run as _run

CLUSTER_PREFIX = Path("/insomnia001")
LOCAL_PREFIX = Path(os.environ.get("INSOMNIA_MOUNT", "~/insomnia001")).expanduser()

def bamok(bam_path: str) -> bool:
    result = _run(
        ["samtools", "quickcheck", bam_path],
        capture_output=True,
        text=True,
    )
    return_code = result.returncode
    return return_code == 0

def make_bash_template(name, time, mem, thread):
    return f"""#!/bin/bash 
#SBATCH --job-name={name}
#SBATCH --time={time}
#SBATCH --mem={mem}
#SBATCH --account=pmg
#SBATCH --cpus-per-task={thread}
    """

def get_temp_local(bam, subdir='ic2465'):
    if 'LOCAL_JOB_DIR' in os.environ:
        return os.environ['LOCAL_JOB_DIR']
    else:
        return os.path.basename(bam)


def printit(func):
    def wrapper(*args, **kwargs):
        print(args[0] if args else kwargs.get('cmd'), flush=True)
        return None
    return wrapper

def run(cmd):
    _run(cmd, shell=True)

def add_cmd(cmd, script):
    return script + f"\n{cmd}\n"
def move(src, dest):
    shutil.move(src, dest)
def soft_link(src, dst):
    if not os.path.exists(dst):
        run(f'ln -f -s {src} {dst}')

def print_and_return(s):
    print(s,flush=True,end='')
    return s

def write_done_flag(binner_dir, name):
    Path(os.path.join(binner_dir, f'{name}_DONE')).touch()

def get_contig_name(hdr):
    """get contig name from fasta header."""
    c = hdr.strip().split()[0]
    if c.startswith('>'):
        c = c[1:]
    return c

def remove_fasta_ext(s):
    return s.replace('.fasta', '').replace('.fa', '')

def parse_maggie_db(file):
    df = pd.read_csv(file)
    for e in [
        'StrainCID', 'SpeciesCID', 'isSpeciesRepr', 
        'isStrainRepr', 'StrainRepr', 'FileLocation'
    ]:
        assert e in df.columns
    return df
        
def parse_read_counts(file):
    df = pd.read_csv(file)
    assert ['target', 'count'] == df.columns.to_list()
    df.set_index('target',inplace=True)
    return df

def parse_contig_properties(file):
    df = pd.read_csv(file)
    for e in ['contig', 'sample']:
        assert e in df.columns
    df['key'] = df.apply(lambda x: f'{df.sample}:{df.contig}', axis=1)
    return df

def parse_binning_mode_datasets(file):
    df = pd.read_csv(file)
    assert ['target', 'dataset'] == df.columns.to_list()
    return df

def parse_quality_control_table(file):
    df = pd.read_csv(file)
    return df

def flatten(elem):
    x = list()
    _flatten(elem,x)
    return tuple(x)

def _flatten(elem, newl):
    if type(elem) != tuple:
        newl.append(elem)
    else:
        for subl in elem:
            _flatten(subl, newl)

def decompress(genomes, exe='unpigz', script=None):
    cmd = f'{exe} -f {genomes}'
    if script:
        return add_cmd(cmd, script)
    run(cmd)

def compress(genomes, exe='pigz', script=None):
    cmd = f'{exe} -f {genomes}'
    if script:
        return add_cmd(cmd, script)
    run(cmd)

def manifest_get(field, x):
    json.loads(x)[field]

def rm_file(file):
    if os.path.exists(file):
        os.remove(file)
def rm_dir(dir, remake=False):
    try:
        if os.path.exists(dir) and os.path.isdir(dir):
            shutil.rmtree(dir)
            if remake:
                os.makedirs(dir)
    except FileNotFoundError:
        if remake:
            os.makedirs(dir)
    except OSError as e:
        print(f'error deleting {dir}: {e}')
        sys.exit()

class Fasta:
    def __init__(self, hdr, seq, fold=80):
        self.hdr = hdr
        self.seq = seq
        self.fold = fold

    def write(self, fs):
        fs.write(
            f'>{self.hdr}\n' +
            '\n'.join([self.seq[i:i+self.fold] for i in range(0, len(self.seq), self.fold)]) +
            '\n'
        )

def parse_fasta(fs, gzipped=False):
    '''Input: list of contig fasta file names.'''

    decode = lambda x: x if not gzipped else x.decode('utf-8')
    line = decode(next(fs))
    while line[0] == '>':
        # strip header, get rid of '>', and split by ':'
        hdr = line.strip()[1:]
        line = decode(next(fs))  # move to seq
        seq = list()
        while line[0] != '>':
            seq.append(line.strip())
            line = next(fs, False)
            if not line:
                break
            line = decode(line)
        # reached header for next elem
        yield Fasta(hdr, ''.join(seq))
        if not line:
            break

def not_empty(file):
    return os.path.exists(file) and os.path.getsize(file)>0

def n50(file, gz=False):
    fin = open(file) if not gz else gzip.open(file)
    lens = [len(fa.seq) for fa in parse_fasta(fin, gz)]
    lens = sorted(lens, reverse=True)
    half_sum = sum(lens)/2
    s = 0 
    for i in range(len(lens)):
        s += lens[i]
        if s >= half_sum:
            return lens[i]

def tupleize(obj):
    if isinstance(obj, list):
        return tuple(tupleize(item) for item in obj)
    return obj

def resolve_path(p, must_exist=False):
    if p == []:
        return list()
    """Map a hardcoded cluster path to the local mount when not on the cluster."""
    p = Path(p).expanduser()

    try:
        rel = p.relative_to(CLUSTER_PREFIX)
    except ValueError:
        return p                      # not a cluster path, leave it alone

    if CLUSTER_PREFIX.exists():       # on the cluster (or /insomnia001 resolves locally)
        out = p
    else:                             # on the Mac via the mount
        out = LOCAL_PREFIX / rel

    if must_exist and not out.exists():
        raise FileNotFoundError(
            f"{out} not found. Is the sshfs mount up? (mapped from {p})"
        )
    return out