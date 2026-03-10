from openbabel.pybel import readfile,Outputfile
import os
import argparse

def MolFormatConversion(input_file,output_file,input_format="mol2",output_format="smi"):
    molecules = readfile(input_format,input_file)
    output_file_writer = Outputfile(output_format,output_file, overwrite=True)
    for i,molecule in enumerate(molecules):
        output_file_writer.write(molecule)
    output_file_writer.close()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', required=True, help='Path to directory containing data in pdbbind directory structure')
    args = parser.parse_args()
    
    pdb_dirs = os.listdir(args.data_dir)
    for cid in pdb_dirs:
        ligand_mol2 = os.path.join(args.data_dir, cid, f'{cid}_ligand.mol2')
        protein_pdb = os.path.join(args.data_dir, cid, f'{cid}_protein.pdb')
        smi_path = os.path.join(args.data_dir, cid, f'{cid}_ligand.smi')
        # Convert to SMI format
        MolFormatConversion(ligand_mol2, smi_path)

if __name__ == '__main__':
    main()