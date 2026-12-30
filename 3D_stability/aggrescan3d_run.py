import subprocess
import pandas as pd
import os
import numpy as np
import networkx as nx
from scipy.spatial.distance import cdist

def parse_atom_line(line):

    if line[0:6].strip() not in ("ATOM", "HETATM"):
        raise ValueError("Not a valid atomic record")

    line = line.rstrip("\r\n").ljust(80)

    atom = {
        "record": line[0:6].strip(),
        "serial": int(line[6:11]),
        "atom_name": line[12:16].strip(),
        "alt_loc": line[16:17].strip(),
        "residue": line[17:20].strip(),
        "chain": line[21:22].strip(),
        "residue_number": int(line[22:26]),
        "insertion_code": line[26:27].strip(),
        "x": float(line[30:38]),
        "y": float(line[38:46]),
        "z": float(line[46:54]),
        "occupancy": float(line[54:60]),
        "b_factor": float(line[60:66]),
        "element": line[76:78].strip(),
        "charge": line[78:80].strip()
    }

    return atom

def read_cdr_file(file):
    file_type = file.split(".")[-1]
    
    if file_type == "csv":
        cdr_table = pd.read_csv(file, sep=";")
        cdr_numbers = cdr_table[["First", "Last"]]
        cdr_list = [(cdr_numbers.iloc[i,0], cdr_numbers.iloc[i,1]) for i in range(len(cdr_numbers))]

        return cdr_list

def generate_foldx_arg(pdb_file, command, output_dir=None):

    #pdb_file = os.path.abspath(pdb_file)
    pdb_dir = os.path.dirname(pdb_file)
  
 
    cmd_command = 'foldx --command="{}" --pdb="{}"'.format(
        command,
        pdb_file
    )

    if output_dir is not None:

        #output_dir = os.path.abspath(output_dir)

        cmd_command += ' --output-dir="{}"'.format(output_dir)

    #compiled = subprocess.list2cmdline(cmd_command)

    return cmd_command
    

# define CDRs for antibody preservation
def generate_am_argument(exclude = None, n_residues = 3, n_cores=4, chain='A'):
    """
    Function to generate an -am argument for aggrescan based on residues that are not to be touched
    \nArgs:
    exclude: list of tuples containing the ranges of residues to be excluded from in silico mutation.\n
    n_residue:\n
    n_cores:\n
    chain:\n
    """
    
    residue = set()
    if exclude:
        for item in exclude:
            if isinstance(item, int):
                residue.add(item)

            elif isinstance(item, tuple):
                first, last = (int(a) for a in item)
                assert isinstance(first, int) and isinstance(last, int), "Only int type values are accepted for residue indexing"
                first = first - 1
                residue.update(range(first, last))

            else:
                raise TypeError("exclude list must contain integers tuples.")

    residue = sorted(residue)

    arg_str = ["{}{}".format(r, chain) for r in residue]

    arguments = [str(n_residues), str(n_cores)]

    arguments.extend(arg_str)

    return " ".join(arguments)


def aggrescan3d_am(pdb, output_folder, exclude=None,
                    n_residues=3, n_cores=4, chain='A', 
                    verbosity=4):
    
    am_argument = generate_am_argument(exclude, n_residues, n_cores, chain)

    command = 'aggrescan -i "{}" -w "{}" -am "{}" -f -v {}'.format(
        pdb,
        output_folder,
        am_argument,
        verbosity
    )
    
    print("Executing:")
    print(command)

    return command

def get_ntop(mut_csv, n=5):

    # check for file separator
    with open(mut_csv) as fh:
    
        line = fh.readline()

        line_dotcomma = line.split(";")
        if len(line_dotcomma) != 1:
            sep = ";"
        
        line_comma = line.split(",")
        if len(line_comma) != 1:
            sep = ","
        
        line_t = line.split("\t")
        if len(line_t) != 1:
            sep = "\t"

    # get mutants from original file
    muts = pd.read_csv(mut_csv, sep=sep)

    muts_list = muts.iloc[:, 0].to_list()

    muts_list = muts_list[:n]

    return muts_list

def dynamic_for_am(pdb, 
                   output_folder,
                   verbosity=4,
                   n_models=3
                   ):
    
    """
    Function
    --------
    Creates the argument for aggrescan3d dynamic mode assessment of the best n (top_mut) mutations. 
    Includes the FoldX repair command.

    Returns
    -------
    A string containing the compiled cmd command to run the analysis.
    """

    print("Executing dynamic mode for listed mutations")

    command = "aggrescan -i {} -w {} -d -f --n_models {} -v {}".format(
        pdb,
        output_folder,
        n_models,
        verbosity
    )

    return command
    
def assess_structure_foldx(pdb_og_path, pdb_mut_path, output_dir, command="Stability"):
    """Submit the result of a dynamic-mode mutated structure 
    evaluation through FoldX to compare against the original structure"""
    
    files = [pdb_og_path, pdb_mut_path]

    for file in files:

        print("Running {} file...".format(file))

        compiled_cmd = generate_foldx_arg(file, command, output_dir)

        subprocess.check_call(compiled_cmd)

    print("Run completed!")



def assess_local_dif(
    pdb_folder,
    pdb_mut_folder,
    neigh_thresh=10
):
    """
    Function
    --------
    Compares local differences in aggregation propensity between a
    dynamically assessed mutated structure and its corresponding
    original structure.

    Structural neighbourhoods are defined using C-alpha distances
    in the original structure. Connected neighbourhoods are merged
    into continuous structural zones.

    Returns
    -------
    pd.DataFrame
        Aggregation score differences and residue composition
        of each independent structural zone.
    """

    if neigh_thresh <= 0:
        raise ValueError("Neighbourhood threshold must be positive")

    if not os.path.isdir(pdb_folder) or not os.path.isdir(pdb_mut_folder):
        raise TypeError("One or more of the passed directories does not exist")
    
    # ---------------------------------------------------------
    # 1. Parse original and mutated PDB files
    # ---------------------------------------------------------

    pdb_filename = "output.pdb"

    pdb_og = os.path.join(pdb_folder, pdb_filename)
    pdb_mut = os.path.join(pdb_mut_folder, pdb_filename)

    pdb_files = [pdb_og, pdb_mut]

    all_dfs = []

    residue_keys = [
        "chain",
        "residue_number",
        "insertion_code"
    ]

    for pdb in pdb_files:

        lines_list = []

        with open(pdb, "r") as fh:

            for line in fh:

                if line.startswith("ATOM"):

                    line_split = parse_atom_line(line)
                    lines_list.append(line_split)

        pdb_df = pd.DataFrame(lines_list)

        # Retain only alpha-carbon atoms
        pdb_df = pdb_df.loc[
            pdb_df["atom_name"] == "CA"
        ].copy()

        # Ensure each residue is represented only once
        pdb_df = pdb_df.drop_duplicates(
            subset=residue_keys
        )

        # Assign unique residue identifiers
        pdb_df = pdb_df.set_index(residue_keys) # multindexing

        all_dfs.append(pdb_df)

    og_df, mut_df = all_dfs

    # ---------------------------------------------------------
    # 2. Align original and mutated structures
    # ---------------------------------------------------------

    if (
        len(og_df.index.difference(mut_df.index)) > 0
        or len(mut_df.index.difference(og_df.index)) > 0
    ):
        raise ValueError(
            "Residue positions do not match between structures"
        )

    mut_df = mut_df.reindex(og_df.index)

    # ---------------------------------------------------------
    # 3. Identify mutated residues
    # ---------------------------------------------------------

    mask_mut = og_df["residue"] != mut_df["residue"]

    mut_res_idx = og_df.index[mask_mut]

    mut_positions = np.where(mask_mut.values)[0]

    if len(mut_positions) == 0:
        raise ValueError("No mutated residues detected")

    # ---------------------------------------------------------
    # 4. Calculate pairwise residue distances
    # ---------------------------------------------------------

    coords = og_df[["x", "y", "z"]].values

    # calculates the euclidian distance between passed coords (in a matrix format)
    dist_matrix = cdist( # 0-diagonal matrix
        coords,
        coords,
        metric="euclidean"
    )

    # Boolean adjacency matrix
    adjacency = dist_matrix <= neigh_thresh

    # ---------------------------------------------------------
    # 5. Identify the neighbourhood of all mutated residues
    # ---------------------------------------------------------

    mask_neighbours = adjacency[:, mut_positions].any(axis=1) # masks the residues that are neighbors with the mutated residues

    neighbour_positions = np.where(mask_neighbours)[0] # fetches the position of those who are neighbors (including residues)

    # ---------------------------------------------------------
    # 6. Assess connectivity between neighbouring residues
    # ---------------------------------------------------------

    # Extract the adjacency matrix corresponding exclusively
    # to mutated residues and their immediate neighbours

    local_adjacency = adjacency[
        np.ix_(neighbour_positions, neighbour_positions) # creates a new matrix with every combination of the other 
    ].copy()

    # Remove self-connections
    np.fill_diagonal(local_adjacency, False)

    # Construct undirected graph
    graph = nx.from_numpy_array(local_adjacency)

    # Identify independent structural zones
    components = list(nx.connected_components(graph))

    # ---------------------------------------------------------
    # 7. Calculate residue-specific aggregation differences
    # ---------------------------------------------------------

    score_diff = (
        mut_df["b_factor"] - og_df["b_factor"]
    )

    burden_diff = (
        mut_df["b_factor"].clip(lower=0)
        - og_df["b_factor"].clip(lower=0)
    )

    # ---------------------------------------------------------
    # 8. Assess each independent structural zone
    # ---------------------------------------------------------

    results = []

    for zone_idx, component in enumerate(components, start=1):

        # Recover original residue positions
        zone_positions = neighbour_positions[
            sorted(component)
        ]

        # Recover residue identifiers
        zone_residues = og_df.index[
            zone_positions
        ].tolist()

        # Identify mutations belonging to the current zone
        zone_mutations = [
            res for res in zone_residues
            if res in mut_res_idx
        ]

        # Extract scores for the current zone
        zone_og_scores = og_df.loc[
            zone_residues, "b_factor"
        ]

        zone_mut_scores = mut_df.loc[
            zone_residues, "b_factor"
        ]

        zone_score_diff = score_diff.loc[zone_residues]

        zone_burden_diff = burden_diff.loc[zone_residues]

        # Separate direct and indirect mutation effects
        zone_neighbours = [
            res for res in zone_residues
            if res not in mut_res_idx
        ]

        direct_diff = score_diff.loc[zone_mutations]

        indirect_diff = score_diff.loc[zone_neighbours]

        # Store results
        results.append({

            "zone": zone_idx,

            "n_residues": len(zone_residues),

            "n_mutations": len(zone_mutations),

            "n_neighbours": len(zone_neighbours),

            "mutations": zone_mutations,

            "residues": zone_residues,

            "mean_wt_score": zone_og_scores.mean(),

            "mean_mut_score": zone_mut_scores.mean(),

            "mean_score_diff": zone_score_diff.mean(),

            "sum_score_diff": zone_score_diff.sum(),

            "mean_direct_diff": direct_diff.mean(),

            "mean_indirect_diff": indirect_diff.mean(),

            "mean_burden_diff": zone_burden_diff.mean(),

            "sum_burden_diff": zone_burden_diff.sum()

        })

    results_df = pd.DataFrame(results) # a df with the score summary for each identified zone (component) of the protein

    return results_df
       
def run_aggregscan_pipeline(pdb, work_dir, n=5, exclude=None,
                    n_residues=3, n_cores=4, chain='A', 
                    verbosity=4, top_muts=5, n_models=3):

    #--------------------------------------
    # 0) Prepare work directory path
    #--------------------------------------
    if not isinstance(exclude, str) and exclude is not None:
        raise TypeError("'exclude' must be the path to a .csv file or None.")

    # Include assert work dir

    work_abs = os.path.abspath(work_dir)
    pdb_abs = os.path.join(work_abs, pdb)

    # define work dir
    os.chdir(work_abs)
    
    cwd = os.getcwd()

    #--------------------------------------
    # 1) Generate a repaired pdb structure
    #--------------------------------------

    repaired_dir = "og_Repaired"

    if not os.path.isdir(repaired_dir):
        os.mkdir(repaired_dir)

    assert os.path.isdir(repaired_dir), "Directory for repaired structure repository not created"

    # Verify work dir
    print("Work directory is: {}\n".format(os.getcwd()))

    repair_cmd = generate_foldx_arg(pdb, "RepairPDB", repaired_dir)

    print("Executing og structure repairment:\n{}".format(repair_cmd))

    process = subprocess.Popen(
        repair_cmd,
        shell=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT
    )

    output, _ = process.communicate()

    if process.returncode != 0:
        raise subprocess.CalledProcessError(
            process.returncode,
            repair_cmd
        )

    #print(output)
    print("Exit code: {}\n".format(process.returncode))

    repaired_name = pdb.split(".")[0] + "_Repair.pdb"

    full_repaired_path = os.path.join(repaired_dir, repaired_name)

    #--------------------------------------
    # 2) Automatic Mutation Sampling
    #--------------------------------------

    # fetch CDR folders, if any
    if exclude!=None:
        exclude_abs = os.path.join(work_abs, exclude)
        print(exclude_abs)
        cdrs = read_cdr_file(exclude_abs)
            
    else:
        cdrs = None
          
    # Run multiple automatic mutation samplin
    screen_output_dir = "Static_screening"

    # Check work dir
    if os.getcwd() != cwd:
        os.chdir(work_abs)
    
    if not os.path.isdir(screen_output_dir):
        os.mkdir(screen_output_dir)

    # check if file has content and, if so, empty it!!!!!

    mut_screen_arg = aggrescan3d_am(pdb=full_repaired_path, 
                                    exclude=cdrs, 
                                    output_folder=screen_output_dir, 
                                    chain=chain, 
                                    n_cores=n_cores, 
                                    n_residues=n_residues)
    
    print("Executing static mutation screening:\n{}".format(mut_screen_arg))

    # run screening for increased stability (non-dynamic)
    process_am = subprocess.Popen(
        mut_screen_arg,
        shell=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT
    )

    output, _ = process_am.communicate()
    
    if process_am.returncode != 0:
        raise subprocess.CalledProcessError(
            process_am.returncode,
            mut_screen_arg
        )

    #print(output)
    print("Exit code: {}\n".format(process_am.returncode))

    #--------------------------------------
    # 3) Dynamic Assessment of Top n Mutants
    #--------------------------------------

    # Check work dir
    if os.getcwd() != cwd:
        os.chdir(work_abs)

    dynamic_dir = "Dynamic_screening"

    if not os.path.isdir(dynamic_dir):
        os.mkdir(dynamic_dir)

    # Verify desired settings
    print("""Current settings for dynamic mode: \n
          n_residues: {}\n
          n_cores: {}\n
          top mutants: {}\n
          n_models: {}\n""".format(
              n_residues, 
              n_cores, 
              top_muts, 
              n_models
          ))

    # Fetch static mutation summary assessment
    mut_sum_path = os.path.join(screen_output_dir, "Mutations_summary.csv")

    if not os.path.isfile(mut_sum_path):
        raise IOError(
            "Mutation summary not found: {}".format(mut_sum_path)
        )

    mut_sum = get_ntop(mut_sum_path, n=n) # list with top n mutations

    mut_sum.append("input")

    # Run dynamic mode for each mutation
    dynamic_output_paths = list()
    
    print("Executing dynamic mutation screening:")

    # run dynamic assessment for each of the top n mutations
    for mutation in mut_sum:
       
        dynamic_input = os.path.join(screen_output_dir, "{}.pdb".format(mutation))
        dynamic_output = os.path.join(dynamic_dir, "{}".format(mutation))

        dynamic_arg = dynamic_for_am(
            dynamic_input, 
            dynamic_output, 
            verbosity=verbosity,
            n_models=n_models
        )

        print("\tRunning code for {}:".format(mutation))
        print("\t{}\n".format(dynamic_arg))

        # run dynamic mode on the mutated structures
        process_d = subprocess.Popen(
            dynamic_arg,
            shell=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT
        )

        output, _ = process_d.communicate()
        
        #print(output)
        if process_d.returncode != 0:
            raise subprocess.CalledProcessError(
                process_d.returncode,
                dynamic_arg
            )

        dynamic_output_paths.append(dynamic_output)

    print("Pipeline completed!")

    return dynamic_output_paths