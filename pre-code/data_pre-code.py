# Batch acquisition of protein sequence, pocket sequence, and absolute position information of pockets
import os
import pandas as pd
from get_pocket import get_poc_seq
import argparse
import time

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', required=True, help='Path to directory containing data in pdbbind directory structure')
    parser.add_argument('--out_csv', required=True, help='Desired path of output sequence data csv')
    args = parser.parse_args()

    pdb_dirs = os.listdir(args.data_dir)
    pdb_id = []
    pdb_smi = []
    pdb_protein = []
    pdb_pocket = []
    pdb_position = []
    times = []
    for cid in pdb_dirs:
        t0 = time.time()
        # Obtain the path for each pdbid
        total_path = os.path.join(args.data_dir, cid)

        # Obtain smile information for each ligand
        mol_path = os.path.join(total_path, f'{cid}_ligand.smi')
        mol = open(mol_path)
        line = mol.readline()
        pdb_smi.append(line.split()[0])

        # Obtain information on each protein sequence, pocket sequence, and pocket location
        protein_path = os.path.join(total_path, f'{cid}_protein.pdb')
        pocket_path = os.path.join(total_path, f'{cid}_pocket.pdb')
        protein_seq, pocket_seq, position = get_poc_seq(pocket_path, protein_path)
        pdb_id.append(cid)
        pdb_protein.append(protein_seq)
        pdb_pocket.append(pocket_seq)
        pdb_position.append(position)
        times.append(time.time()-t0)
    data = {"PDBname":pdb_id, "Smile":pdb_smi, "Sequence":pdb_protein, "Pocket":pdb_pocket, "Position":pdb_position, "t_prep_s": times}
    frame = pd.DataFrame(data)
    frame.to_csv(args.out_csv)


if __name__ == '__main__':
    main()