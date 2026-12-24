# Modules used
import pandas as pd
import re
import plotly.graph_objs as go
import numpy as np
import Aminoacid_bonds as aab

# Useful items
hetatm_dict = {
    'GDP':"Guanosine-5'-diphosphate",
    'HOH':'Water',
    'MG':'Magnesium ion (2+)'    
}

# Functions
def inblank_strip(line:str):
    return ' '.join(line.split( ))

def unique(group):
    new_group = list()
    for element in group:
        if element not in new_group:
            new_group.append(element)
        else:
            continue
    return new_group

# Atoms color scheme
color_scheme = {
    'H':'white',
    'C':'midnightblue',
    'N':'blue',
    'O':'red',
    'S':'yellow',
    'P':'orange',
    'MG':'limegreen'
}

# Classes
class Aminoacid:
    amino_acids = {
                'ALA': 'A',  # Alanine
                'ARG': 'R',  # Arginine
                'ASN': 'N',  # Asparagine
                'ASP': 'D',  # Aspartic acid
                'CYS': 'C',  # Cysteine
                'GLU': 'E',  # Glutamic acid
                'GLN': 'Q',  # Glutamine
                'GLY': 'G',  # Glycine
                'HIS': 'H',  # Histidine
                'ILE': 'I',  # Isoleucine
                'LEU': 'L',  # Leucine
                'LYS': 'K',  # Lysine
                'MET': 'M',  # Methionine
                'PHE': 'F',  # Phenylalanine
                'PRO': 'P',  # Proline
                'SER': 'S',  # Serine
                'THR': 'T',  # Threonine
                'TRP': 'W',  # Tryptophan
                'TYR': 'Y',  # Tyrosine
                'VAL': 'V'   # Valine
            }
    aa_bonds = aab.aa_bonds

    def __init__(self,*,atoms:dict,name:str,number=None):
        
        self.atoms = atoms
        self.CA = self.atoms['CA']
        self.N = self.atoms['N']
        self.C = self.atoms['C']
        self.O = self.atoms['O']
        self.number = number
        self.name_3 = name
        if self.name_3 in Aminoacid.amino_acids.keys():
            self.name_1 = Aminoacid.amino_acids[self.name_3]
        else:
            self.name_1 = 'No equivalent one letter code'
        self.bonds = self.__get_bonds()
    
    @classmethod
    def pdb_instance(cls, group,df_parse=False):
        if df_parse:
            atoms = {}
            for atom in range(group.index[0],group.index[-1]+1):
                atoms[group.loc[atom,'Atom_name'].strip()] = (float(group.loc[atom,'X'].strip()), # get the positional information 
                                                              float(group.loc[atom,'Y'].strip()),
                                                              float(group.loc[atom,'Z'].strip()))
            name = group.loc[group.index[0],'Residue_name'] # get the name of the aa residue
            res_number = group.loc[group.index[0],'Number'] # get the number of the aa residue
            return Aminoacid(atoms=atoms,name=name,number=res_number)
        else:        
            group_split = group.split('\n')
            group_filter = [line  for line in group_split if 'ATOM' in line]      
            atoms = {inblank_strip(line).split(' ')[2]:tuple(float(i) for i in inblank_strip(line).split(' ')[6:9]) for line in group_filter}
            name = inblank_strip(group_filter[0]).split(' ')[3]
            res_number = inblank_strip(group_filter[0]).split(' ')[5]
            return Aminoacid(atoms=atoms,name=name,number=res_number)

    def __repr__(self):
        return f"{self.__class__.__name__}({str(self.atoms)})"

    def __str__(self):
        repstr = [f"{key} at position {val}" for key, val in self.atoms.items()]
        repstr = '\n'.join(repstr)
        return f"{self.name_3}\n\n{repstr}\n"
    
    def __norm(self,x, y, z):
        norm = (x**2+y**2+z**2)**.5
        return norm
    
    def aa_norm(self):
        x, y, z = self.CA
        return self.__norm(x,y,z)
    
    def __get_bonds(self):
        x, y, z = self.atom_position()[:-1]
        bond_pattern = list()
        bonds = Aminoacid.aa_bonds[self.name_3]   
        if self.name_3 not in Aminoacid.aa_bonds.keys():
            bonds = [(0,1),(1,2),(2,3),(1,4)]
        elif len(x) < len(bonds)-1 or self.name_3 not in Aminoacid.aa_bonds.keys():
            bonds = [(0,1),(1,2),(2,3),(1,4)] 
        for bond in bonds:
            bond_pattern.append(go.Scatter3d(
                x=[x[bond[0]], x[bond[1]]],
                y=[y[bond[0]], y[bond[1]]],
                z=[z[bond[0]], z[bond[1]]],
                mode='lines',
                line=dict(color='black', width=2),
                showlegend=False
            ))
        return bond_pattern
  
    def atom_position(self):
        x = list()
        y = list()
        z = list()
        a_type = list()

        for atom in self.atoms.keys():
            position = self.atoms[atom]
            x.append(position[0])
            y.append(position[1])
            z.append(position[2])
            a_type.append(color_scheme[atom[0]])
    
        return x, y, z, a_type

class HeteroAtom:
    def __init__(self,atoms:dict,name:str,number:int):
        self.atoms = atoms
        self.name = name
        self.number = number
        self.bonds = []
    
    @classmethod
    def pdb_instance(cls,group,df_parse=False):
        if df_parse:
            atoms = {}
            for atom in range(group.index[0],group.index[-1]+1):
                atoms[group.loc[atom,'Atom_name'].strip()] = (float(group.loc[atom,'X'].strip()), # get the positional information 
                                                              float(group.loc[atom,'Y'].strip()),
                                                              float(group.loc[atom,'Z'].strip()))
            name = group.loc[group.index[0],'Residue_name'] # get the name of the aa residue
            ha_number = group.loc[group.index[0],'Number'] # get the number of the aa residue
            return HeteroAtom(atoms=atoms,name=name,number=ha_number)
        else:        
            group_split = group.split('\n')
            group_filter = [line  for line in group_split if re.match(r'^HETATM',line)]      
            atoms = {inblank_strip(line).split(' ')[2]:tuple(float(i) for i in inblank_strip(line).split(' ')[6:9]) for line in group_filter}
            name = inblank_strip(group_filter[0]).split(' ')[3]
            res_number = inblank_strip(group_filter[0]).split(' ')[5]
            return HeteroAtom(atoms=atoms,name=name,number=res_number)
        
    def __str__(self):
        repstr = [f"{atom} at position {position}" for atom, position in self.atoms.items()]
        repstr = '\n'.join(repstr)
        return f"\nHetero Atom: ({self.name}, {self.number})\n\n{repstr}"
    
    def atom_position(self):
        x = list()
        y = list()
        z = list()
        h_type = list()
        atom_list = ['C','O','N','P','S']
        for atom in self.atoms.keys():
            position = self.atoms[atom]
            x.append(position[0])
            y.append(position[1])
            z.append(position[2])
            h_type.append(color_scheme[atom[0] if atom[0] in atom_list else atom[:2]])
        return x, y, z, h_type

class Protein:
    def __init__(self,chain:dict,het_chain:dict,gene_name:str):
        self.chain = chain
        self.het_chain = het_chain
        self.name = gene_name

    def __str__(self):
        name = self.name
        chains = len(self.chain)
        which_chains = self.chain.keys()
        chains_length = [len(chain) for chain in self.chain.values()]
        chain_str = ''
        for chain, length in zip(which_chains,chains_length):
            chain_str = chain_str + f' {chain} ({length}) |'
        str_display = f"\nPROTEIN: {name}\nCHAINS:{chain_str}\nNUMBER OF CHAINS: {chains}"
        return str_display
    
    @classmethod
    def __parse_pdb_line(cls,line):

        return {
            'Record': line[0:6].strip(),
            'Atom_number': line[6:11].strip(),
            'Atom_name': line[11:16].strip(),
            'AltLoc': line[16:17].strip(),
            'Residue_name': line[17:20].strip(),
            'Chain': line[20:22].strip(),
            'Number': line[22:26].strip(),
            'Insertion': line[26:27].strip(),
            'X': line[30:38].strip(),
            'Y': line[38:46].strip(),
            'Z': line[46:54].strip(),
            'Occupancy': line[54:60].strip(),
            'TempFactor': line[60:66].strip(),
            'Element': line[76:78].strip(),
            'Charge': line[78:80].strip()
        }

    @classmethod
    def __pdb_to_dataframe(cls,pdb_lines):
        parsed_lines = [cls.__parse_pdb_line(line) for line in pdb_lines]
        df = pd.DataFrame(parsed_lines)
        return df
    
    @classmethod
    def __get_chains_from_pdb(cls,pdb_file):
        chains = list()  # Use a set to store unique chain identifiers
        with open(pdb_file, 'r') as file:
            for line in file:
                if line.startswith('ATOM'): #or line.startswith('HETATM')
                    chain_id = line[21].strip()  # Chain identifier is in column 22 (index 21)
                    if chain_id not in chains:
                        chains.append(chain_id)
        return chains
    
    @classmethod
    def __pdb_processer(cls,file,hetatom=False):
        aa_atoms = list()
        chains_length = dict()
        gene_name = ''
        chains = cls.__get_chains_from_pdb(file)
        with open(file, 'r') as fh:
            for line in fh: # retrieve the gene name
                if 'GENE' in line and 'SOURCE' in line:
                    gene_name = gene_name + line[17:].strip().strip(';').split(',')[0]
                elif re.match(r'^ATOM',line): # retrieve the lines containing the aa
                    aa_atoms.append(line.strip())
                elif re.match(r'^TER ', line): # retrieve the chains' length
                    length_line = line[20:22].strip() #inblank_strip(line).split(' ')[3]
                    for chain in chains:
                        if chain in length_line:
                            chains_length[chain] = int(line[22:26].strip()) #int(inblank_strip(line).split(' ')[4])
                elif hetatom:
                    if re.match(r'^HETATM',line):
                        aa_atoms.append(line.strip())
        aa_atoms_df = cls.__pdb_to_dataframe(aa_atoms)
        return aa_atoms_df, gene_name, chains_length  

    @classmethod
    def pdb_instance(cls,file,hetatom=False):
        aa_atoms_df, gene_name, chains_length = cls.__pdb_processer(file,hetatom=hetatom)
        hetatm = aa_atoms_df.loc[aa_atoms_df['Record']=='HETATM']
        protein_chains = {} # retrieve and instantiate amino acid lines
        protein_hetatm_chains = {}
        for chain in list(chains_length.keys()):
            #print(chain)
            protein_chains[chain] = list()
            protein_hetatm_chains[chain] = list()
            # instatiate each amino acid residue in a protein
            for residue in range(chains_length[chain]):
                if str(residue) in aa_atoms_df.loc[aa_atoms_df['Chain'] == chain]['Number'].tolist():
                    residue_df = aa_atoms_df.loc[(aa_atoms_df['Chain'] == chain) & (aa_atoms_df['Number'] == str(residue))]
                    print(residue_df)
                    res_instance = Aminoacid.pdb_instance(residue_df.loc[residue_df['Record']=='ATOM'],df_parse=True)
                    protein_chains[chain].append(res_instance,)
                else:
                    print(f"Residue number {residue} not found")
                    continue
            # instatiate each hetero atom group in a protein
            hetatm0 = hetatm.loc[hetatm['Chain']==chain]['Number'].tolist()
            hetatm0 = unique(hetatm0)
            #print(hetatm.loc[(hetatm['Chain'] == 'A') & (hetatm['Number'] == '202')])
            for het in hetatm0:
                hetatm_df = hetatm.loc[(hetatm['Chain'] == chain) & (hetatm['Number'] == str(het))]
                het_instance = HeteroAtom.pdb_instance(hetatm_df, df_parse=True)
                protein_hetatm_chains[chain].append(het_instance)

        return Protein(chain=protein_chains,gene_name=gene_name,het_chain=protein_hetatm_chains)
    
    def __chain_bonds(self, chains):
        chains_bonds = []
        for chain in chains:
            chain_bonds = []
            protein_chain = self.chain[chain]
            for residue in protein_chain:
                residue_bond = residue.bonds   
                chain_bonds = chain_bonds + residue_bond   
            chains_bonds.append(chain_bonds)
        
        return chains_bonds

    def __chain_spatial_position(self,chain,plot_hatm = False): # list with the protein's chain
    
        x, y, z, color, res_name = [], [], [], [], []
        
        residues = self.chain[chain]
        hetatm = self.het_chain[chain]
        
        if plot_hatm:
            all_molecules = residues + hetatm
        else:
            all_molecules = residues

        for molecule in all_molecules:
            residue_coord = molecule.atom_position()
            x = x + residue_coord[0]
            y = y + residue_coord[1]
            z = z + residue_coord[2]
            color = color + residue_coord[3]
            for _ in range(len(residue_coord[0])):
                if type(molecule) == Aminoacid:
                    res_name.append(molecule.name_3 + ' ' + molecule.number + ' ' + str(chain))
                elif type(molecule) == HeteroAtom:
                    res_name.append(molecule.name + ' ' + molecule.number + ' ' + str(chain))

        return x, y, z, color, res_name
    
    def __chains_spatial_position(self,chains,plot_hatm = False):
        
        x_chains, y_chains, z_chains, color_chains, res_names = list(), list(), list(), list(), list()

        for chain in chains:
            x, y, z, color, res_name = self.__chain_spatial_position(chain,plot_hatm = plot_hatm)
            x_chains.append(x)
            y_chains.append(y)
            z_chains.append(z)
            color_chains.append(color)
            res_names.append(res_name)

        return x_chains, y_chains, z_chains, color_chains, res_names

    def __plot_shape(self,chains:list,line_color='black',color_atom=True,plot_hatm = False): 
        x_chains = list()
        y_chains = list()
        z_chains = list()
        color_chains = list()
        hover_text_all = list()
        
        for chain in chains:
            x_chain = list()
            y_chain = list()
            z_chain = list()
            colors = list()
            hover_text = list()
            protein = self.chain[chain]        
            for aa in protein:
                x = [aa.N[0],aa.CA[0],aa.C[0]]
                y = [aa.N[1],aa.CA[1],aa.C[1]]
                z = [aa.N[2],aa.CA[2],aa.C[2]]
                color = ['blue', 'midnightblue', 'midnightblue']
                x_chain = x_chain + x
                y_chain = y_chain + y
                z_chain = z_chain + z
                colors = colors + color
                for _ in range(len(x)):
                    if type(aa) == Aminoacid:
                        hover_text.append(aa.name_3 + ' ' + str(aa.number) + ' ' + chain)
                    elif type(aa) == HeteroAtom:
                        hover_text.append(aa.name + ' ' + str(aa.number) + ' ' + chain)
            x_chains.append(x_chain)
            y_chains.append(y_chain)
            z_chains.append(z_chain)
            color_chains.append(colors)
            hover_text_all.append(hover_text)
        return x_chains, y_chains, z_chains, color_chains
    
    def plot_protein(self, chains, plot_aa = False,plot_hatm = False):
        traces = []
        if plot_aa:
            x, y, z, colors, res_names = self.__chains_spatial_position(chains=chains,plot_hatm = plot_hatm)
            #print(res_names)
            chains_bonds = self.__chain_bonds(chains)
            #print(chains_bonds)
            for i in range(len(x)):
                scatter = go.Scatter3d(
                    x=x[i],
                    y=y[i],
                    z=z[i],
                    mode='markers',  # Use 'lines' for only lines, 'markers' for only points 
                    marker=dict(size=5, color=colors[i]),
                    #line=dict(width=2, color='black'),
                    text=res_names[i]  # Include hover text data 
                )
                traces.append(scatter)
            for chain in chains_bonds:
                traces = traces + chain  

        x_chain, y_chain, z_chain, color_chain = self.__plot_shape(chains=chains)
        for i in range(len(x_chain)):
            scatter_2 = go.Scatter3d(
                x=x_chain[i],
                y=y_chain[i],
                z=z_chain[i],
                mode='lines',  # Use 'lines' for only lines, 'markers' for only points 
                #marker=dict(size=5, color=color_chain[i]),
                line=dict(width=4, color='darkgoldenrod'),
                showlegend=False
            )
            traces.append(scatter_2)

        layout = go.Layout(
        title=f"{self.name} Protein",
        scene=dict(
            xaxis_title='X Axis',
            yaxis_title='Y Axis',
            zaxis_title='Z Axis',
            aspectmode='manual',
            aspectratio=dict(x=1, y=1, z=1),  # This ensures equal scaling
            camera=dict(
                eye=dict(x=2, y=2, z=2)  # Adjusts the initial view angle
            )
        ),
        width=800,  # Width of the plot
        height=800  # Height of the plot
        )

        fig = go.Figure(data=traces, layout=layout)
        fig.show()
    
    def find_residue(self,chain,number):
        chain = self.chain[chain]
        for residue in chain:
            if residue.number == str(number):
                return residue
        return f"This chain has no residue Nº {number}"

