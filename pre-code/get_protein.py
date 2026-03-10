# This module is used to obtain the absolute position information of the entire protein sequence and pockets
def get_pro_seq(path):
    aa_codes = {
        'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E',
        'PHE': 'F', 'GLY': 'G', 'HIS': 'H', 'LYS': 'K',
        'ILE': 'I', 'LEU': 'L', 'MET': 'M', 'ASN': 'N',
        'PRO': 'P', 'GLN': 'Q', 'ARG': 'R', 'SER': 'S',
        'THR': 'T', 'VAL': 'V', 'TYR': 'Y', 'TRP': 'W'}
    seq = ''
    order = {}
    i = 0  # locator
    for line in open(path):
        if line[0:4] == "ATOM":
            # Use fixed-width PDB columns: chain=col22, resnum=cols23-26, resname=cols18-20
            resname = line[17:20].strip()
            chain = line[21].strip()
            resnum = line[22:26].strip()
            if resname not in aa_codes:
                continue
            key = (chain, resnum)
            if key not in order:
                i = i + 1
                order[key] = i
                seq += aa_codes[resname]
    return seq, order

