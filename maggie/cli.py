import typer
from os.path import exists, join
from os import remove
from sys import exit
from typer.core import TyperGroup
from pathlib import Path
from .project import Project
from .utils import resolve_path

class OrderedGroup(TyperGroup):
    def list_commands(self, ctx):
        return list(self.commands)

app = typer.Typer(help='MAG-E -- Metagenome Assembled Genome Evaluator',cls=OrderedGroup)

def add_new_project_to_cache(name, directory):
    import pandas as pd
    MAGE_dir = Path(__file__).parent.parent
    cache_name = join(MAGE_dir, '.project_cache.tsv')
    record = {'name':name, 'directory': directory, 'is_current':False}
    if not exists(cache_name):
        # if its the first project in existence, set is current to true
        record['is_current'] = True
        df = pd.DataFrame([record])
    else:
        df = pd.read_csv(cache_name, sep='\t')
        assert df[(df.name == name)].empty, Exception(f'Project already exists with name {name}, pick another name.')
        df.loc[len(df)] = [name, directory, False]
    df.to_csv(cache_name, sep='\t', index=None)

def set_current(name):
    import pandas as pd
    MAGE_dir = Path(__file__).parent.parent
    cache_name = join(MAGE_dir, '.project_cache.tsv')
    df = pd.read_csv(cache_name, sep='\t')
    assert df.is_current.sum() == 1 # exactly one current allowed
    df.is_current = False # reset

    # Set the new current
    assert name in df.name.to_list(), Exception(f'{name} not in cached projects.')
    current_idx = df.index[df.name == name]
    df.loc[current_idx.item(), 'is_current'] = True
    df.to_csv(cache_name, sep='\t', index=None)

def _get_project(name):
    import pandas as pd
    MAGE_dir = Path(__file__).parent.parent
    cache_name = join(MAGE_dir, '.project_cache.tsv')
    df = pd.read_csv(cache_name, sep='\t')
    df.directory = df.directory.apply(resolve_path)
    # grabbing a specific project
    if name:
        assert (df.name == name).any(), Exception(f"{name} is not the name of a project in the cache.") # project should be valid
        return df[df.name == name].name.item(), df[df.name == name].directory.item()
    # grabbing the current
    else:
        return df[df.is_current].name.item(), df[df.is_current].directory.item()

@app.command()
def initialize_project(
    directory: Path = typer.Argument(..., help="Project directory."),
    name: str = typer.Argument(..., help="New MAG-E project name."),
    use_api: str = typer.Option('yes', help="Will use API classes only (yes), not at all (no), or when available (when_possible)")
):
    "Creates new project with an empty configuration file."
    assert use_api in ['yes', 'no', 'when_possible']
    Project.create_empty(name, directory, use_api)
    add_new_project_to_cache(name, directory/name)
    set_current(name)

@app.command()
def get_project():
    "Prints the name and path of the project currently operating on."
    names, dirs = _get_project(name=None)
    print(f'{names}\t{dirs}', flush=True)

@app.command()
def set_project(
    name: str = typer.Argument(..., help="MAG-E will operate on this project.")
):
    "Changes the current project to the one specified."
    set_current(name)

@app.command()
def reset_cache():
    remove(join(Path(__file__).parent.parent,'.project_cache.tsv'))

@app.command()
def build_core_directories(
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    "Verifies the config, and populates the project with the required directories."
    _, directory = _get_project(project_name)
    project = Project.load(directory, verify=False)
    project.build_core_directories()

@app.command()
def verify_project(
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    "Verifies the config, and populates the project with the required directories."
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.config.verify_config()

@app.command()
def make_maggie_db(
    threads: int = typer.Option(8, help='Threads to run dRep clustering and sylph'),
    ani: float = typer.Option(0.98, help='ANI for strain clustering'),
    c: int = typer.Option(200, help='Sylph sketch density.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Constructs the MAG-E database for the project.
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.make_database(threads, ani, c, write_to_disk=True)


@app.command()
def make_mirrors(
    threads: int = typer.Option(8, help='Threads to run dRep clustering and sylph'),
    c: int = typer.Option(200, help='Sylph sketch density.'),
    seed: int = typer.Option(37, help='Random seed value for strain abundance draws.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Constructs a mirror specification for each sample in the directory.
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.make_mirrors(threads, c, seed)

@app.command()
def simulate_mgx(
    threads: int = typer.Option(8, help='Threads to run InSilicoSeq'),
    n_reads: str = typer.Option('auto', help='Number of reads to simulate for each sample. Default matches the sample.'),
    seed: int= typer.Option(37, help='Random seed value passed to insilico seq'),
    print_script: bool = typer.Option(False, help='Writes slurm scripts (rather than running sequentially).'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Simulated metagenomes using the mirror specifications.
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.simulate_mgx(threads, n_reads, seed, print_script)

@app.command()
def construct_manifest(
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Constructs a task manifest, listing all MAG generation tasks to be run.
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.construct_tasks()

@app.command()
def query(
    type: str = typer.Argument(..., help='Either dir, list'),
    target: str = typer.Option(None, help='Target sample.'),
    assembler: str = typer.Option(None, help='An assembler in config.'),
    assembler_options: str = typer.Option('default', help='CLI option string.'),
    binner: str = typer.Option(None, help='A binner in config.'),
    binner_options: str = typer.Option('default', help='CLI option string.'),
    binning_mode: str = typer.Option(None, help='Binning mode in config'),
    coverage: str = typer.Option(None, help='A coverage in config.'),
    coverage_options: str = typer.Option('default', help='CLI option string'),
    refiner: str = typer.Option(None, help='A refiner in.'),
    refiner_options: str = typer.Option('default', help='CLI option string'),
    binner_set: str = typer.Option(None, help='String specifying set of binners for refiners.'),
    simulations: bool = typer.Option(False, help='Return directory of simulated metagenomes.'),
    genomes: bool = typer.Option(False, help='Return the directory of db genomes.'),
    evaluations: bool = typer.Option(False, help='Return the directory of pipeline evaluations.'),
    of: str = typer.Option(None, help='Provide the list of...'),
    within: str = typer.Option(None, help='CLI options within a tool or samples within a mode.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Prints either the assembly task directory or the bin task directory 
    associated with a particular MAG pipeline combination. 
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    # refiners treated as binners under the hood
    if refiner:
        binner = refiner
        binner_options = refiner_options
        assert (binner_set)

    project.query(
        type, target, of, within, simulations, genomes, evaluations, assembler=assembler, aopt=assembler_options, binner=binner, bopt=binner_options, binning_mode=binning_mode, coverage=coverage, copt=coverage_options, binner_set=binner_set
    )

@app.command()
def task_report(
    type: str = typer.Argument(..., help='Either: assembler, coverage, binner, refiner, or qctool.'),
    stage: str = typer.Argument(..., help='Either: prep, main, all.'),
    tool : str = typer.Option(None, help='Either: a particular tool.'),
    to_file: bool = typer.Option(False, help='Either: prep, main, all.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
    ):
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    # refiners treated as binners under the hood
    project.report(type, stage, tool, to_file)


@app.command()
def run(
    target: str = typer.Option(None, help='Target sample.'),
    assembler: str = typer.Option(None, help='An assembler in config.'),
    assembler_options: str = typer.Option('default', help='CLI option string.'),
    binner: str = typer.Option(None, help='A binner in config.'),
    binner_options: str = typer.Option('default', help='CLI option string.'),
    binning_mode: str = typer.Option(None, help='Binning mode in config'),
    coverage: str = typer.Option(None, help='A coverage in config.'),
    coverage_options: str = typer.Option('default', help='CLI option string'),
    cov_sample: str = typer.Option(None, help='The sample to calculate coverage against the target assembly.'),
    refiner: str = typer.Option(None, help='A refiner in.'),
    refiner_options: str = typer.Option('default', help='CLI option string'),
    binner_set: str = typer.Option(None, help='String specifying the binner set for refiners.'),
    qctool: str = typer.Option(None, help='A quality control tool in the config'),
    stage: str = typer.Option('all', help='Either prep, main, or all.'),
    force: bool = typer.Option(False, help='Force run the stage.'),
    threads: int  = typer.Option(8, help='Number of threads to launch tasks with'),
    check_done: bool = typer.Option(False, help='Check whether task done.'),
    real_reads: bool = typer.Option(False, help='Map real reads when constructing coverage.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    _, directory = _get_project(project_name)
    project = Project.load(directory)

    # Internally, refiners just get treated like binners
    if refiner:
        binner = refiner
        binner_options = refiner_options
        assert (binner_set)
    assert stage in ['all', 'main', 'prep']
    ret_code = project.run_task(
        target, assembler, assembler_options, coverage, coverage_options, cov_sample, 
        binner, binner_options, binning_mode, binner_set, qctool, project.config, stage, force, threads, check_done, real_reads
    )
    exit(ret_code)



#@app.command()
#def run_quality_control(
#    threads: int = typer.Option(8,help='Number of threads to run each binning task.'),
#):
#    """
#    Runs quality control tools.
#    """
#    _, directory = get_current_project()
#    project = Project.load(directory)
#    project.run_quality_control(threads)

@app.command()
def construct_ground_truth(
    target: str = typer.Option(None, help='Target sample.'),
    assembler: str = typer.Option(None, help='An assembler in config.'),
    assembler_options: str = typer.Option('default', help='CLI option string.'),
    min_contig_len: int = typer.Option(100, help='Minimum length of contigs that can contribute to ground truth metrics.'), 
    min_pident: float = typer.Option(99, help='Minimum percent identity for a ground truth match'),
    min_aln_prop: float = typer.Option(99, help='alignment_length >= contig_length*(min_aln_prop) for a ground truth match'),
    max_aln_prop: float = typer.Option(101, help='alignment_length <= contig_length*(max_aln_prop) for a ground truth match'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project'),
    path_to_genomes: str = typer.Option(None, help='Path to the directory of genomes used to construct each sample.'),
    threads: int = typer.Option(8, help='threads')
):
    """
    Constructs the ground truth for each assembly.
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.construct_ground_truth(target, assembler, assembler_options, min_contig_len, min_pident, min_aln_prop, max_aln_prop, threads, path_to_genomes)

@app.command()
def calculate_metrics(
    level: str = typer.Argument(...,help='Either genome-level or contig-level.'),
    target: str = typer.Option(None, help='Target sample.'),
    assembler: str = typer.Option(None, help='An assembler in config.'),
    assembler_options: str = typer.Option('default', help='CLI option string.'),
    binner: str = typer.Option(None, help='A binner in config.'),
    binner_options: str = typer.Option('default', help='CLI option string.'),
    binning_mode: str = typer.Option(None, help='Binning mode in config'),
    coverage: str = typer.Option(None, help='A coverage in config.'),
    coverage_options: str = typer.Option('default', help='CLI option string'),
    refiner: str = typer.Option(None, help='A refiner in.'),
    refiner_options: str = typer.Option('default', help='CLI option string'),
    binner_set: str = typer.Option(None, help='String specifying the binner set for refiners.'),
    task_hash: str = typer.Option(None, help='Hash name of the task'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project'),
    long_read_genome_info: str = typer.Option(None, help='Path to long read genome info.')
):
    if refiner:
        binner = refiner
        binner_options = refiner_options
        assert (binner_set)
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.calculate_metrics(
        level, target, assembler, assembler_options, coverage, coverage_options, 
        binner, binner_options, binning_mode, binner_set, task_hash, long_read_genome_info
    )

@app.command()
def evaluate(
    level: str = typer.Argument(...,help='Either genome-level or contig-level.'),
    precision: float = typer.Option(0.9, help='Minimum MAG-E precision for the recoverable set.'),
    recall: float = typer.Option(0.7, help='Minimum MAG-E recall for the recoverable set.'),
    isolates_only: bool = typer.Option(True, help='True: Only eval on isolates. False: Eval on isolates and MAGs.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.run_evaluation(level, precision, recall, isolates_only)


@app.command()
def calc_contig_level_metrics(
    precision: float = typer.Option(0.9, help='Minimum MAG-E precision for the recoverable set.'),
    recall: float = typer.Option(0.7, help='Minimum MAG-E recall for the recoverable set.'),
    project_name: str = typer.Option(None, help='The name of an initialized MAG-E project')
):
    """
    Calculate MAG-E recall, precision, F-score of contig groups. 
    """
    _, directory = _get_project(project_name)
    project = Project.load(directory)
    project.calc_contig_level_metrics(precision, recall)


@app.command()
def compare_quality_control(
    no_plots: bool = typer.Option(True, help='No plots will be produced.'),
    precision = typer.Argument(..., help='Minimum MAG-E precision for the recoverable set.'),
    recall = typer.Argument(..., help='Minimum MAG-E recall for the recoverable set.')
):
    """
    Builds a linear mixed model of the per-genome metrics over all MAG-pipelines.
    Estimated marginal means (and other values) from model are reported and plotted.
    """
