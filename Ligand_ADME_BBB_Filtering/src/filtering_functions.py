from rdkit import Chem
from rdkit.Chem import Descriptors
import pandas as pd 

def read_sdf(sdf):
    ligs=Chem.SDMolSupplier(sdf)
    return ligs

def count_molecules(sdf):
    ligs=read_sdf(sdf)
    numm=len(ligs)
    return numm 


def LigProp(sdf):
    
     """ Extract basic ligand information from an SDF file.
     Parameters
     ----------
     sdf : str
        Path to input SDF file.

     Returns
    -------
     pandas.DataFrame
     DataFrame containing:
     ROMol, ID, SMILES, AtomNumber """
    
     ligs=read_sdf(sdf)
     prop=[]
     prname=list(ligs[0].GetPropNames())
     for mol in ligs:
         if mol is None:
             continue
         prop.append({'ROMol':mol,
                       'ID':mol.GetProp(prname[0]),
                       'Smiles':Chem.MolToSmiles(mol),
                       'AtomNumber':mol.GetNumAtoms() })
     dfpr=pd.DataFrame(prop)
     return dfpr
         

def LigDescriptors(sdf):
    """ Calculate molecular descriptors for all ligands in an SDF file.
    Parameters
    ----------
    sdf : str
        Path to input SDF file.

    Returns
    -------
    pandas.DataFrame
        DataFrame containing descriptors including:
        MW, HBA, HBD, logP, TPSA,
        Rotatable Bonds and Aromatic Rings."""
    
    ligs=read_sdf(sdf)
    dsc=[]
    prname=list(ligs[0].GetPropNames())
    for mol in ligs:
        if mol is None:
             continue
        dsc.append({'ROMol': mol,
                    'ID':mol.GetProp(prname[0]),
                    'AtomeNumber':mol.GetNumAtoms(),
                    'MW':Descriptors.MolWt(mol),
                    'HBA':Descriptors.NumHAcceptors(mol),
                    'HBD':Descriptors.NumHDonors(mol),
                    'logP':Descriptors.MolLogP(mol),
                    'TPSA':Descriptors.TPSA(mol),
                    'Rotatable Bonds':Descriptors.NumRotatableBonds(mol),
                    'NumAromaticRing':Descriptors.NumAromaticRings(mol)})
    ddc=pd.DataFrame(dsc)
    return ddc
    

def ADMEfilter(sdf):
    """
Filter ligands according to Lipinski and ADME criteria.

Parameters
----------
da : pandas.DataFrame
    DataFrame containing molecular descriptors.

Returns
-------
pandas.DataFrame
    Filtered ligands that satisfy ADME rules.

Side Effects
------------
Writes the filtered ligands to an SDF file.
"""
    da = LigDescriptors(sdf)
    adme=da[(da['MW']<500) &
             (da['HBA']<= 10) &
             (da['HBD'] <= 5) &
             (da['logP'] < 5) &
             (da['logP'] > -2) &
             (da['TPSA'] < 140) ] 
    
    return  adme



def BBBfilter(sdf):
    """
Filter ligands based on blood-brain barrier (BBB) permeability criteria.

Parameters
----------
db : pandas.DataFrame
    DataFrame containing molecular descriptors.

Returns
-------
pandas.DataFrame
    Ligands that satisfy BBB filtering criteria.

Side Effects
------------
Writes the filtered ligands to an SDF file.
"""
    db=LigDescriptors(sdf)
    bbb=db [(db['MW']<400) &
            (db['HBA']<= 6) &
            (db['HBD'] <= 3) &
            (db['logP'] < 4) &
            (db['logP'] > 2) &
            (db['TPSA'] < 70) & 
            (db['Rotatable Bonds']<=8)]
 
    return bbb


def save_sdf(df, output_file):
    wr=Chem.SDWriter(output_file)
    for mol in df['ROMol']:
        wr.write(mol)
    wr.close()
    print(f'Saved: {output_file}')