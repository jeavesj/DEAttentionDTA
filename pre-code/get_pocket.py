# This module is used to obtain the absolute position of the product, pocket sequence, and pocket
import os
from get_protein import get_pro_seq

def get_poc_seq(pocket_path, protein_path):
    aa_codes = {
        'ALA':'A', 'CYS':'C', 'ASP':'D', 'GLU':'E',
        'PHE':'F', 'GLY':'G', 'HIS':'H', 'LYS':'K',
        'ILE':'I', 'LEU':'L', 'MET':'M', 'ASN':'N',
        'PRO':'P', 'GLN':'Q', 'ARG':'R', 'SER':'S',
        'THR':'T', 'VAL':'V', 'TYR':'Y', 'TRP':'W'}
    poc_seq = ''
    last_resnum = ''  # locator
    position = []
    protein_seq, order = get_pro_seq(protein_path)
    # Build resnum-only fallback for pocket PDBs that lack chain IDs
    resnum_order = {}
    for (chain, resnum), idx in order.items():
        resnum_order[resnum] = idx
    for line in open(pocket_path):
        if line[0:4] == "ATOM":
            # Use fixed-width PDB columns: chain=col22, resnum=cols23-26, resname=cols18-20
            resname = line[17:20].strip()
            chain = line[21].strip()
            resnum = line[22:26].strip()
            if resname not in aa_codes:
                continue
            if resnum != last_resnum:
                last_resnum = resnum
                key = (chain, resnum)
                if key in order:
                    position.append(order[key])
                else:
                    position.append(resnum_order[resnum])
                poc_seq += aa_codes[resname]

    return protein_seq, poc_seq, position